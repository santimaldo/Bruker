# -*- coding: utf-8 -*-
"""
Pseudo-2D supercap series acquired with a vdlist that repeats (sine wave echem).

Pulse program ``zg2d_singlescan_sync.sm2974``: every scan waits for the echem
trigger, then 10 s, then the current ``vd`` value, then pulse + acquire. The
vdlist (e.g. ``sm2974.supercap_vd_SINE`` = 0, 0.1, ..., 9.9 s) is shorter than
TD1, so TopSpin wraps around and starts the list again.

Here the delays are made *cumulative*: each time the list starts again, one
period (last vd + step, i.e. 10 s for the SINE list) is added. Example with
vdlist = 0, 0.1, ..., 9.9: scan 101 has vd = 0 but gets t = 10.0 s.

Before running
--------------
Process the 2D in TopSpin with F1 SI >= TD1 (e.g. SI = 2k) and ``xf2``,
otherwise ``2rr`` holds only the first SI rows. Empty rows at the end are
dropped.

Figures
-------
1. Overlay of all the spectra of the first cycle (first pass of the vdlist),
   coloured by vd.
2. Contour plot: x = ppm, y = cumulative time (s).
3. Differential contour plot: ``np.diff`` along time (spec[i+1] - spec[i]),
   plotted at the midpoint time, diverging colour map centred on 0.
4. Integral of each ROI (given as ``roi_centers`` / ``roi_widths``) vs
   cumulative time. The ROIs are also shaded on figure 1.
"""
import os

import matplotlib.pyplot as plt
import numpy as np

import nmrtools as nt
from Datos import DatosProcesados2D
from paths import NMRDATA, HOME

# =========================================================
# USER PARAMETERS
# =========================================================
path_bruker = rf"{NMRDATA}\300neo\Alan\tmp/"
expn = 50
p_dir = 1

ppmRange = [-70, -90]
nucleo = "19F"

# Contour levels: number of levels, and the lowest one as a fraction of the max
n_levels = 30
min_level_frac = 0.02

# Integration ROIs: one (center, width) pair per ROI, in ppm.
# Each ROI goes from center - width/2 to center + width/2.
# roi_centers = [-78.0, -83.0, -80]
# roi_widths = [4.0, 3.0, 10]
roi_centers = [-80]
roi_widths = [10]

# ppm region shown in the differential plot of the averaged spectra (fig. 7).
# The colour scale is set from the max |diff| inside this region only.
diff_ppmRange = [-70, -90]

# Leave the first vd of every cycle out of all plots (the scans are still
# counted when building the cumulative time).
skip_first_vd = True

# Relative difference plot (fig. 10): (spec - ref) / ref. Points where
# |ref| < rel_min_frac * max|ref| (baseline, ref ~ 0) are left blank.
rel_min_frac = 0.2

save = False
savepath = rf"{HOME}\Supercaps\Analysis\2026-11_Alan_tmp\expn-{expn}/"


# =========================================================
# FUNCTIONS
# =========================================================
def cumulative_vd(vdlist, n_scans):
    """
    Cumulative delay axis for a vdlist that is repeated over ``n_scans``.

    Each time the list starts again, one period is added. The period is the
    last value plus the last step (``vd[-1] + (vd[-1] - vd[-2])``), so the
    axis keeps the same spacing across cycles.

    Parameters
    ----------
    vdlist : numpy.ndarray
        Delays of one pass of the list, in seconds.
    n_scans : int
        Number of rows (scans) in the indirect dimension.

    Returns
    -------
    t : numpy.ndarray
        Cumulative delay of every scan, in seconds. Shape ``(n_scans,)``.
    cycle : numpy.ndarray
        Index of the pass of the vdlist each scan belongs to (0 = first).
    period : float
        Value added per cycle, in seconds.

    Examples
    --------
    >>> t, cycle, period = cumulative_vd(np.array([0, 0.1, 0.2]), 5)
    >>> t
    array([0. , 0.1, 0.2, 0.3, 0.4])
    """
    vdlist = np.asarray(vdlist, dtype=float)
    n_vd = vdlist.size
    step = vdlist[-1] - vdlist[-2] if n_vd > 1 else vdlist[-1]
    period = vdlist[-1] + step
    idx = np.arange(n_scans)
    cycle = idx // n_vd
    t = vdlist[idx % n_vd] + cycle * period
    return t, cycle, period


def average_over_cycles(spec, cycle, vd_idx, n_vd, skip_first=True):
    """
    Average all the repetitions of each vd value.

    Scan ``i`` has vd index ``vd_idx[i]`` and belongs to cycle ``cycle[i]``.
    A last cycle that is incomplete is used for the vd values it has.

    Parameters
    ----------
    spec : numpy.ndarray
        Spectra, shape ``(n_scans, n_ppm)``.
    cycle : numpy.ndarray
        Cycle index of every scan, from :func:`cumulative_vd`.
    vd_idx : numpy.ndarray
        Position in the vdlist of every scan (``scan_number % n_vd``).
    n_vd : int
        Number of entries in the vdlist.
    skip_first : bool, optional
        Leave out the first occurrence (cycle 0). Default True.

    Returns
    -------
    spec_avg : numpy.ndarray
        Shape ``(n_vd, n_ppm)``. Row ``j`` is the average for ``vdlist[j]``
        (NaN if no scans were averaged).
    n_avg : numpy.ndarray
        Number of scans averaged for each vd. Shape ``(n_vd,)``.
    """
    use = cycle >= 1 if skip_first else np.ones_like(cycle, dtype=bool)
    if not np.any(use):
        raise ValueError("only one cycle acquired: nothing left after skipping the first")
    spec_avg = np.full((n_vd, spec.shape[1]), np.nan)
    n_avg = np.zeros(n_vd, dtype=int)
    for j in range(n_vd):
        rows = np.where(use & (vd_idx == j))[0]
        n_avg[j] = rows.size
        if rows.size:
            spec_avg[j] = spec[rows].mean(axis=0)
    return spec_avg, n_avg


def integrate_rois(ppm, spec, centers, widths):
    """
    Integral of every spectrum over each ROI.

    Parameters
    ----------
    ppm : numpy.ndarray
        Chemical-shift axis, shape ``(n_ppm,)``. Any order.
    spec : numpy.ndarray
        Spectra, shape ``(n_scans, n_ppm)``.
    centers, widths : sequence of float
        Center and full width of each ROI, in ppm. Same length.

    Returns
    -------
    integrals : numpy.ndarray
        Shape ``(n_rois, n_scans)``. Integral over ppm (positive for a
        positive peak, whatever the order of ``ppm``).
    limits : list of tuple of float
        ``(low, high)`` ppm limits of each ROI.
    """
    if len(centers) != len(widths):
        raise ValueError("roi_centers and roi_widths must have the same length")
    order = np.argsort(ppm)
    ppm_sorted = ppm[order]
    spec_sorted = spec[:, order]
    integrals, limits = [], []
    for c, w in zip(centers, widths):
        low, high = c - w / 2, c + w / 2
        mask = (ppm_sorted >= low) & (ppm_sorted <= high)
        if mask.sum() < 2:
            raise ValueError(f"ROI {c} +- {w / 2} ppm has fewer than 2 points")
        integrals.append(np.trapezoid(spec_sorted[:, mask], ppm_sorted[mask], axis=1))
        limits.append((low, high))
    return np.array(integrals), limits


# =========================================================
# READ DATA
# =========================================================
directorio = f"{path_bruker}{expn}/"
datos = DatosProcesados2D(directorio, p_dir=p_dir, remove_empty=True)
datos.espectro.ppmSelect(ppmRange)
ppm = datos.espectro.ppmAxis
spec = datos.espectro.real

td1 = int(datos.acqu2s.dic["TD"])
n_rows = spec.shape[0]
if n_rows < td1:
    print(f"WARNING: 2rr has {n_rows} rows but TD1 = {td1}. "
          f"Reprocess in TopSpin with F1 SI >= {td1} (xf2) to get all.")
n_scans = min(n_rows, td1)
spec = spec[:n_scans]

vdlist_name = str(datos.acqus.dic["VDLIST"]).strip("<> ")
vdlist = nt.read_vdlist(os.path.join(directorio, "lists", "vd"), vdlist_name)
t, cycle, period = cumulative_vd(vdlist, n_scans)
print(f"vdlist '{vdlist_name}': {vdlist.size} values, period {period:g} s, "
      f"{n_scans} scans = {n_scans / vdlist.size:.2f} cycles")
vd_idx = np.arange(n_scans) % vdlist.size
spec_all = spec.copy()  # every scan, also the skipped ones (used as reference)

# Drop the first vd of every cycle from here on (t already includes them)
if skip_first_vd:
    keep = vd_idx != 0
    spec, t, cycle, vd_idx = spec[keep], t[keep], cycle[keep], vd_idx[keep]
    print(f"skipping vd = {vdlist[0]:g} s in every cycle: {spec.shape[0]} scans left")

# =========================================================
# FIGURE 1: first cycle, overlaid
# =========================================================
first = np.where(cycle == 0)[0]
cmap = plt.get_cmap("viridis")
norm = plt.Normalize(t[first].min(), t[first].max())

fig1, ax1 = plt.subplots(num=1, figsize=(7, 5))
for i in first:
    ax1.plot(ppm, spec[i], color=cmap(norm(t[i])), lw=0.8)
ax1.set_xlim(max(ppmRange), min(ppmRange))
ax1.set_xlabel(f"{nucleo} chemical shift (ppm)")
ax1.set_ylabel("Intensity (a.u.)")
ax1.set_title(f"expn {expn}: first cycle ({first.size} spectra)")
cbar1 = fig1.colorbar(plt.cm.ScalarMappable(norm=norm, cmap=cmap), ax=ax1)
cbar1.set_label("vd (s)")
fig1.tight_layout()

#%%=========================================================
# FIGURE 2: contour, ppm vs cumulative time
# =========================================================
vmax = np.abs(spec).max()
vmax = 0.2e7
levels = np.linspace(min_level_frac * vmax, vmax, n_levels)

fig2, ax2 = plt.subplots(num=2, figsize=(7, 6))
cs = ax2.contourf(ppm, t, spec, levels=levels, cmap="viridis", extend="both")
ax2.set_xlim(max(ppmRange), min(ppmRange))
ax2.set_xlabel(f"{nucleo} chemical shift (ppm)")
ax2.set_ylabel("Cumulative vd (s)")
ax2.set_title(f"expn {expn}: {n_scans} spectra, {period:g} s per cycle")
cbar2 = fig2.colorbar(cs, ax=ax2)
cbar2.set_label("Intensity (a.u.)")
fig2.tight_layout()

# #%%=========================================================
# # FIGURE 3: differential contour, d(spec) between consecutive scans
# # =========================================================
# # Row i of dspec = spec[i+1] - spec[i], plotted at the midpoint time.
# dspec = np.diff(spec, axis=0)
# t_mid = 0.5 * (t[1:] + t[:-1])
# dmax = np.abs(dspec).max()*0.1
# # dmax = 0.5e6
# dlevels = np.linspace(-dmax, dmax, 2 * n_levels + 1)

# fig3, ax3 = plt.subplots(num=3, figsize=(7, 6))
# cs3 = ax3.contourf(ppm, t_mid, dspec,
#                    levels=dlevels,
#                    cmap="RdBu_r")
# #ax3.set_xlim(max(ppmRange), min(ppmRange))
# ax3.set_xlim(-80, -85)
# ax3.set_xlabel(f"{nucleo} chemical shift (ppm)")
# ax3.set_ylabel("Cumulative vd (s)")
# ax3.set_title(f"expn {expn}: differential (spec[i+1] - spec[i])")
# cbar3 = fig3.colorbar(cs3, ax=ax3)
# cbar3.set_label(r"$\Delta$ Intensity (a.u.)")
# fig3.tight_layout()

#%%=========================================================
# FIGURE 4: ROI integrals vs cumulative time
# =========================================================
integrals, roi_limits = integrate_rois(ppm, spec, roi_centers, roi_widths)
roi_colors = plt.get_cmap("tab10").colors

fig4, ax4 = plt.subplots(num=4, figsize=(8, 4.5))
for k, (low, high) in enumerate(roi_limits):
    color = roi_colors[k % len(roi_colors)]
    label = f"{roi_centers[k]:g} ppm ($\\pm${roi_widths[k] / 2:g})"
    ax4.plot(t, integrals[k]/integrals[k][-1], "o-", ms=2, lw=0.8, color=color, label=label)
    # mark the ROI on the overlay of figure 1
    ax1.axvspan(low, high, color=color, alpha=0.15)
ax4.set_xlabel("Cumulative vd (s)")
ax4.set_ylabel("Integral (a.u.)")
ax4.set_title(f"expn {expn}: ROI integrals")
ax4.legend()
fig4.tight_layout()

#%%=========================================================
# FIGURE 5: average over cycles for each vd (first cycle excluded)
# =========================================================
spec_avg, n_avg = average_over_cycles(spec, cycle, vd_idx, vdlist.size, skip_first=True)
print(f"averaged over cycles 1..{cycle.max()}: "
      f"{n_avg[n_avg > 0].min()}-{n_avg.max()} repetitions per vd")

fig5, ax5 = plt.subplots(num=5, figsize=(7, 5))
norm5 = plt.Normalize(vdlist.min(), vdlist.max())
for j in range(vdlist.size):
    if n_avg[j] == 0:
        continue
    ax5.plot(ppm, spec_avg[j], color=cmap(norm5(vdlist[j])), lw=0.8)
ax5.set_xlim(max(ppmRange), min(ppmRange))
ax5.set_xlabel(f"{nucleo} chemical shift (ppm)")
ax5.set_ylabel("Intensity (a.u.)")
ax5.set_title(f"expn {expn}: average per vd, cycles 1-{cycle.max()} "
              f"(first excluded)")
cbar5 = fig5.colorbar(plt.cm.ScalarMappable(norm=norm5, cmap=cmap), ax=ax5)
cbar5.set_label("vd (s)")
fig5.tight_layout()

# Averaged data used in figures 6-8 (vd values with no repetitions dropped)
ok = n_avg > 0
vd_avg = vdlist[ok]
spec_avg_ok = spec_avg[ok]
avg_label = f"average per vd, cycles 1-{cycle.max()}"

#%%=========================================================
# FIGURE 6: contour of the averaged spectra, ppm vs vd
# =========================================================
fig6, ax6 = plt.subplots(num=6, figsize=(7, 6))
cs6 = ax6.contourf(ppm, vd_avg, spec_avg_ok, levels=levels, cmap="viridis", extend="both")
ax6.set_xlim(max(ppmRange), min(ppmRange))
ax6.set_xlabel(f"{nucleo} chemical shift (ppm)")
ax6.set_ylabel("vd (s)")
ax6.set_title(f"expn {expn}: {avg_label}")
cbar6 = fig6.colorbar(cs6, ax=ax6)
cbar6.set_label("Intensity (a.u.)")
fig6.tight_layout()

# #%%=========================================================
# # FIGURE 7: differential contour of the averaged spectra, zoomed ppm region
# # =========================================================
# # Row i of dspec_avg = spec_avg[i+1] - spec_avg[i], plotted at the midpoint vd.
# in_region = (ppm >= min(diff_ppmRange)) & (ppm <= max(diff_ppmRange))
# ppm_diff = ppm[in_region]
# dspec_avg = np.diff(spec_avg_ok[:, in_region], axis=0)
# vd_mid = 0.5 * (vd_avg[1:] + vd_avg[:-1])
# dmax_avg = np.abs(dspec_avg).max() *0.4
# dlevels_avg = np.linspace(-dmax_avg, dmax_avg, 2 * n_levels + 1)

# fig7, ax7 = plt.subplots(num=7, figsize=(7, 6))
# cs7 = ax7.contourf(ppm_diff, vd_mid, dspec_avg, levels=dlevels_avg, cmap="RdBu_r")
# ax7.set_xlim(max(diff_ppmRange), min(diff_ppmRange))
# ax7.set_xlabel(f"{nucleo} chemical shift (ppm)")
# ax7.set_ylabel("vd (s)")
# ax7.set_title(f"expn {expn}: differential, {avg_label}")
# cbar7 = fig7.colorbar(cs7, ax=ax7)
# cbar7.set_label(r"$\Delta$ Intensity (a.u.)")
# fig7.tight_layout()

#%%=========================================================
# FIGURE 8: ROI integrals of the averaged spectra vs vd
# =========================================================
integrals_avg, _ = integrate_rois(ppm, spec_avg_ok, roi_centers, roi_widths)

fig8, ax8 = plt.subplots(num=8, figsize=(8, 4.5))
for k in range(len(roi_centers)):
    color = roi_colors[k % len(roi_colors)]
    label = f"{roi_centers[k]:g} ppm ($\\pm${roi_widths[k] / 2:g})"
    # same normalisation as figure 4 (last point of the full series)
    ax8.plot(vd_avg, integrals_avg[k]/ integrals_avg[k][-1]-1,
             "o-", ms=3, lw=0.8,
             color=color, label=label)
ax8.plot(vd_avg, 0.01*np.sin(0.1*2*np.pi*vd_avg), "k--", lw=0.8, label="0.1 Hz sine")
ax8.set_xlabel("vd (s)")
ax8.set_ylabel(r"$\Delta$ Integral (a.u.)")
ax8.set_title(f"expn {expn}: ROI integrals, {avg_label}")
ax8.legend()
fig8.tight_layout()

#%%=========================================================
# FIGURE 9: averaged spectra minus a reference (first plotted vd)
# =========================================================
# Same ppm region as figure 7. Reference = first row of the averaged series
# (vd_avg[0]; with skip_first_vd this is the second vdlist entry).
ref_vd = vd_avg[0]
in_region = (ppm >= min(diff_ppmRange)) & (ppm <= max(diff_ppmRange))
ppm_diff = ppm[in_region]
spec_ref_diff = spec_avg_ok[:, in_region] - spec_avg_ok[0, in_region]
rmax = np.abs(spec_ref_diff).max() *0.5
rlevels = np.linspace(-rmax, rmax, 2 * n_levels + 1)

fig9, ax9 = plt.subplots(num=9, figsize=(7, 6))
cs9 = ax9.contourf(ppm_diff, vd_avg, spec_ref_diff, levels=rlevels, cmap="RdBu_r")
ax9.set_xlim(max(diff_ppmRange), min(diff_ppmRange))
ax9.set_xlabel(f"{nucleo} chemical shift (ppm)")
ax9.set_ylabel("vd (s)")
ax9.set_title(f"expn {expn}: spec(vd) - spec({ref_vd:g} s), {avg_label}")
cbar9 = fig9.colorbar(cs9, ax=ax9)
cbar9.set_label(r"$\Delta$ Intensity vs reference (a.u.)")
fig9.tight_layout()

#%%=========================================================
# FIGURE 10: every scan (not averaged), relative difference to a reference scan
# =========================================================
# Reference: first vd (vdlist[0]) of the second cycle, i.e. scan number
# vdlist.size, taken from spec_all so it is available even if skip_first_vd.
# Rows plotted are the same as in figures 2-4. Same ppm region as figure 9.
# Relative difference, point by point: (spec - ref) / ref, in %.
ref_scan = vdlist.size
if ref_scan >= spec_all.shape[0]:
    raise ValueError("less than two cycles acquired: no reference for figure 10")
ref_t = vdlist[0] + period  # cumulative time of the reference scan
ref_spec = spec_all[ref_scan, in_region]
ref_ok = np.abs(ref_spec) >= rel_min_frac * np.abs(ref_spec).max()
spec_rel_diff = np.full((spec.shape[0], ref_spec.size), np.nan)
spec_rel_diff[:, ref_ok] = 100 * (spec[:, in_region][:, ref_ok] - ref_spec[ref_ok]) / ref_spec[ref_ok]
spec_rel_diff = np.ma.masked_invalid(spec_rel_diff)
amax = np.abs(spec_rel_diff).max()
alevels = np.linspace(-amax, amax, 2 * n_levels + 1)

fig10, ax10 = plt.subplots(num=10, figsize=(7, 6))
cs10 = ax10.contourf(ppm_diff, t, spec_rel_diff, levels=alevels, cmap="RdBu_r")
ax10.set_xlim(max(diff_ppmRange), min(diff_ppmRange))
ax10.set_xlabel(f"{nucleo} chemical shift (ppm)")
ax10.set_ylabel("Cumulative vd (s)")
ax10.set_ylim(0, 20)
ax10.set_title(f"expn {expn}: relative to spec(vd = {vdlist[0]:g} s, cycle 2; "
               f"t = {ref_t:g} s)")
cbar10 = fig10.colorbar(cs10, ax=ax10)
cbar10.set_label("(spec - ref) / ref (%)")
fig10.tight_layout()

#%%=========================================================
# SAVE
# =========================================================
if save:
    os.makedirs(savepath, exist_ok=True)
    roi_header = "\t".join(f"int_{c:g}ppm_w{w:g}" for c, w in zip(roi_centers, roi_widths))
    fig1.savefig(os.path.join(savepath, f"{nucleo}_first-cycle_overlay.png"), dpi=300)
    fig2.savefig(os.path.join(savepath, f"{nucleo}_contour_vs-cumulative-vd.png"), dpi=300)
    if "fig3" in globals():  # figure may be commented out
        fig3.savefig(os.path.join(savepath, f"{nucleo}_contour_differential.png"), dpi=300)
    fig4.savefig(os.path.join(savepath, f"{nucleo}_integrals_vs-cumulative-vd.png"), dpi=300)
    fig5.savefig(os.path.join(savepath, f"{nucleo}_average-per-vd_overlay.png"), dpi=300)
    np.savetxt(os.path.join(savepath, f"{nucleo}_spectra_average-per-vd.dat"), spec_avg,
               header="rows = vdlist entries (in order), columns = ppm.dat; "
                      "average over cycles 1..N (first cycle excluded)")
    fig6.savefig(os.path.join(savepath, f"{nucleo}_average-per-vd_contour.png"), dpi=300)
    if "fig7" in globals():  # figure may be commented out
        fig7.savefig(os.path.join(savepath, f"{nucleo}_average-per-vd_contour_differential.png"), dpi=300)
    fig8.savefig(os.path.join(savepath, f"{nucleo}_average-per-vd_integrals.png"), dpi=300)
    fig9.savefig(os.path.join(savepath, f"{nucleo}_average-per-vd_contour_minus-ref.png"), dpi=300)
    fig10.savefig(os.path.join(savepath, f"{nucleo}_contour_rel-diff-ref-cycle2.png"), dpi=300)
    np.savetxt(os.path.join(savepath, f"{nucleo}_integrals_average-per-vd.dat"),
               np.column_stack([vd_avg, n_avg[ok], *integrals_avg]),
               header=f"vd(s)\tn_averaged\t{roi_header}")
    np.savetxt(os.path.join(savepath, f"{nucleo}_integrals.dat"),
               np.column_stack([t, *integrals]),
               header=f"t_cumulative(s)\t{roi_header}")
    np.savetxt(os.path.join(savepath, "ppm.dat"), ppm)
    np.savetxt(os.path.join(savepath, "time_vd_cycle.dat"),
               np.column_stack([t, vdlist[vd_idx], cycle]),
               header="t_cumulative(s)\tvd(s)\tcycle")
    np.savetxt(os.path.join(savepath, f"{nucleo}_spectra_real.dat"), spec,
               header="rows = scans (same order as time_vd_cycle.dat), columns = ppm.dat")
    print(f"saved in {savepath}")

plt.show()
