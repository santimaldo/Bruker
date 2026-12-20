# -*- coding: utf-8 -*-
"""
Baseline correction of a T1 pseudo-2D (auxiliary to
``read_T1data-DNP-LiMetal-Gabriel.py``).

Starts from TopSpin's processed spectra (2rr), subtracts a polynomial
baseline from every row with ``kpopt_baseline.baseline_correct_rows`` (the
same correction as in the Kpopt scripts), and checks what it does to the
integrals and to T1. All rows are recorded at the same field, so there is no
BSMS shift: it is passed as zero and the regions are plain ppm.

Figures (saved in ``savepath``)
-------------------------------
- ``baseline_rows.png``: example rows with the fitted baseline and the fit
  regions shaded.
- ``baseline_maps.png``: spectra vs row index before and after, with a
  saturated color scale, and the residual rms of each row.
- ``baseline_integrals.png``: integrals vs tau before and after.
- ``baseline_order_scan.png``: how much the integrals depend on the
  polynomial order.
- ``baseline_T1.png``: monoexponential T1 vs ppm before and after, with the
  spread over the orders in ``T1_orders``.

The corrected spectra stay in memory as ``spec_bc`` (whole ppm axis, same
shape as the TopSpin data), for use in the interactive window.

Notes
-----
Only the real part is corrected. Away from the signal the imaginary part is
the dispersion tail of the signal, not a baseline, and T1 uses the real part
only.

@author: Santi
"""

import os

from paths import NMRDATA, HOME
import matplotlib.pyplot as plt
import numpy as np
from scipy.integrate import simpson
from scipy.optimize import curve_fit
from Datos import *
from kpopt_baseline import baseline_correct_rows


################## Functions ###########################
def integrate_rows(ppmAxis, rows, ppmRange):
    """
    Integrate every row over a ppm range (Simpson's rule).

    Parameters
    ----------
    ppmAxis : np.ndarray
        ppm axis, shape (N_ppm,), in decreasing order.
    rows : np.ndarray
        Spectra, shape (N_rows, N_ppm).
    ppmRange : sequence of two floats
        Limits of the range, in any order.

    Returns
    -------
    np.ndarray
        Integral of each row, positive for positive signal.
    """
    inside = (ppmAxis >= min(ppmRange)) & (ppmAxis <= max(ppmRange))
    return simpson(rows[:, inside][:, ::-1], x=ppmAxis[inside][::-1], axis=1)


def segment_means(ppmAxis, rows, ppmRange, n_segments):
    """
    Average the spectra in equal ppm segments, as the T1 script does.

    Parameters
    ----------
    ppmAxis : np.ndarray
        ppm axis, shape (N_ppm,).
    rows : np.ndarray
        Spectra, shape (N_rows, N_ppm).
    ppmRange : sequence of two floats
        Range to divide, limits in any order.
    n_segments : int
        Number of segments. Points left over at the end are dropped.

    Returns
    -------
    ppm_centers : np.ndarray
        Mean ppm of each segment, shape (n_segments,).
    means : np.ndarray
        Mean signal, shape (N_rows, n_segments).
    """
    inside = (ppmAxis >= min(ppmRange)) & (ppmAxis <= max(ppmRange))
    width = inside.sum() // n_segments
    used = width * n_segments
    ppm_centers = ppmAxis[inside][:used].reshape(n_segments, width).mean(axis=1)
    means = rows[:, inside][:, :used].reshape(len(rows), n_segments, width).mean(axis=2)
    return ppm_centers, means


def local_noise(ppmAxis, rows, mask, width=50):
    """
    Noise rms in the fit regions, without the baseline.

    A straight line is removed in short windows, so a smooth baseline does
    not count. Differences of neighbouring points would underestimate the
    noise, because line broadening and zero filling correlate them.

    Parameters
    ----------
    ppmAxis : np.ndarray
        ppm axis, shape (N_ppm,).
    rows : np.ndarray
        Spectra, shape (N_rows, N_ppm).
    mask : np.ndarray of bool
        Signal-free points, shape (N_ppm,).
    width : float, optional
        Window width in ppm.

    Returns
    -------
    float
        Noise rms, averaged over windows and rows.
    """
    variances = []
    start = ppmAxis.min()
    while start + width <= ppmAxis.max():
        window = (ppmAxis >= start) & (ppmAxis < start + width)
        if np.all(mask[window]):
            x = ppmAxis[window] - start
            y = rows[:, window].T
            line = np.polynomial.polynomial.polyfit(x, y, 1)
            variances.append(np.var(y.T - np.polynomial.polynomial.polyval(x, line)))
        start += width
    return np.sqrt(np.mean(variances))


def T1fit(t, y0, A, T1):
    """
    Monoexponential recovery.

    Parameters
    ----------
    t : array_like
        Recovery delays in s.
    y0, A, T1 : float
        Plateau, amplitude (negative for a recovery) and T1 in s.

    Returns
    -------
    np.ndarray
        Signal at each delay.
    """
    return y0 + A * np.exp(-t/T1)


def fit_T1(tau, curves):
    """
    Monoexponential T1 of every column.

    Parameters
    ----------
    tau : np.ndarray
        Recovery delays in s, shape (N_rows,).
    curves : np.ndarray
        Recovery curves, shape (N_rows, N_curves).

    Returns
    -------
    np.ndarray
        T1 in s, shape (N_curves,); nan where the fit fails.
    """
    T1 = np.full(curves.shape[1], np.nan)
    for jj, y in enumerate(curves.T):
        y = y / np.max(np.abs(y))
        try:
            popt, _ = curve_fit(
                T1fit, tau, y, p0=[y[-1], y[0] - y[-1], (tau[-1] - tau[0]) / 2],
                bounds=([-np.inf, -np.inf, 0], np.inf))
        except (RuntimeError, ValueError):
            continue
        T1[jj] = popt[2]
    return T1

################## end Functions #######################


# Data paths (same as the T1 script)
expn = 29888#27887#19887#
path = rf"{NMRDATA}\400dnp\2026-08-26_1.3mm_Gabriel_gf410_46\{expn}/"
savepath = rf"{HOME}\Gabriel\Analysis\2026-08_staticDNP\cell46_5.2W\T1\baseline"
plotRange = [280, -30]
Nsegments = 100
# integration ranges: single-T1 region (two halves), two-T1 region, ~0 ppm and below
ppmRanges = [[280, 150],
             [150, 45],
             [45, 3],
             [3, -30],
            ]
#- - - - baseline - - - - -
# signal-free regions in ppm; limits past the ends of the spectrum are fine.
# At the longest delays the signal reaches about -100 ppm.
baseline_regions = [[700, 400],
                    [-200, -500],
                   ]
poly_order = 3
scan_orders = range(1, 10)   # orders compared in the order scan
T1_orders = range(3, 8)      # orders used for the spread of T1
rows_to_plot = None   # list of indices, or None: first, middle, last, max and min signal
map_clip = 0.03       # map color limits: +- this fraction of the maximum


os.makedirs(savepath, exist_ok=True)

#---------IMPORT DATA--------------------
datos = DatosProcesadosT1(path)#, vdlist_path="lists/vd/sm2974")
ppmAxis = datos.espectro.ppmAxis
spec = datos.espectro.real
tau = datos.tau / 1000   # s
n_rows = min(len(tau), spec.shape[0])
if len(tau) != spec.shape[0]:
    print(f"WARNING: {len(tau)} delays and {spec.shape[0]} spectra (SI in F1); "
          f"using the first {n_rows}.")
tau = tau[:n_rows]
spec = spec[:n_rows]
index = np.arange(n_rows)
no_shift = np.zeros(n_rows)   # bsms = 0: every row is at the same field
#----------------------------------------

#---------BASELINE-----------------------
spec_bc, baseline, masks, rms_resid = baseline_correct_rows(
    ppmAxis, spec, no_shift, baseline_regions, poly_order)
mask = masks[0]   # the same for every row

integrals = np.array([integrate_rows(ppmAxis, spec, r) for r in ppmRanges]).T
integrals_bc = np.array([integrate_rows(ppmAxis, spec_bc, r) for r in ppmRanges]).T
ppm_centers, curves = segment_means(ppmAxis, spec, plotRange, Nsegments)
_, curves_bc = segment_means(ppmAxis, spec_bc, plotRange, Nsegments)
T1_raw = fit_T1(tau, curves)
T1_bc = fit_T1(tau, curves_bc)
#----------------------------------------

#---------ORDER SCAN---------------------
# largest change of each integral over the rows, in % of its maximum,
# relative to the chosen order
scan_change = np.zeros((len(scan_orders), len(ppmRanges)))
for kk, order in enumerate(scan_orders):
    rows_o = baseline_correct_rows(ppmAxis, spec, no_shift, baseline_regions, order)[0]
    for ii, r in enumerate(ppmRanges):
        diff = integrate_rows(ppmAxis, rows_o, r) - integrals_bc[:, ii]
        scan_change[kk, ii] = (100 * diff[np.argmax(np.abs(diff))]
                               / np.max(np.abs(integrals_bc[:, ii])))

T1_scan = []
for order in T1_orders:
    rows_o = baseline_correct_rows(ppmAxis, spec, no_shift, baseline_regions, order)[0]
    T1_scan.append(fit_T1(tau, segment_means(ppmAxis, rows_o, plotRange, Nsegments)[1]))
T1_scan = np.array(T1_scan)
#----------------------------------------

#---------REPORT-------------------------
print(f"expn {expn}: baseline order {poly_order}, regions {baseline_regions} ppm")
noise = local_noise(ppmAxis, spec, mask)
print(f"residual rms in the fit regions: {rms_resid.min():.3g} to {rms_resid.max():.3g}"
      f" (noise {noise:.3g})")
print("\nLargest change of the integrals with the correction, % of the maximum:")
for ii, r in enumerate(ppmRanges):
    change = np.max(np.abs(integrals_bc[:, ii] - integrals[:, ii]))
    print(f"  {r[0]:4d} to {r[1]:4d} ppm: {100 * change / np.max(np.abs(integrals_bc[:, ii])):.1f}%")
print(f"\nChange of the integrals with the order, % of the maximum (vs order {poly_order}):")
print("  order " + "".join(f"{f'{r[0]} to {r[1]}':>13s}" for r in ppmRanges))
for order, row in zip(scan_orders, scan_change):
    print(f"  {order:5d} " + "".join(f"{c:13.1f}" for c in row))
#----------------------------------------


#%%==================================================================
# Example rows: raw spectrum, fitted baseline, fit regions
#====================================================================
if rows_to_plot is None:
    height = integrate_rows(ppmAxis, spec, plotRange)
    rows = sorted({0, n_rows // 2, n_rows - 1,
                   int(np.argmax(height)), int(np.argmin(height))})
else:
    rows = list(rows_to_plot)

fig_rows, axs = plt.subplots(len(rows), 1, sharex=True,
                             figsize=(10, 2.4 * len(rows)), squeeze=False)
axs = axs[:, 0]
for ax, kk in zip(axs, rows):
    for r in baseline_regions:
        ax.axvspan(min(r), max(r), color="grey", alpha=0.15, lw=0)
    ax.plot(ppmAxis, spec[kk], color="C0", lw=0.6, label="TopSpin (2rr)")
    ax.plot(ppmAxis, spec_bc[kk], color="k", lw=0.4, alpha=0.6, label="corrected")
    ax.plot(ppmAxis, baseline[kk], color="r", lw=1.5,
            label=f"baseline (order {poly_order})")
    ax.axhline(0, color="grey", lw=0.5)
    ax.set_ylim(-map_clip * np.max(spec), 2 * map_clip * np.max(spec))
    ax.set_title(f"index {kk}: tau = {tau[kk]:.3g} s, "
                 f"residual rms = {rms_resid[kk]:.3g}", fontsize=9)
    ax.grid(alpha=.3)
axs[0].legend(fontsize=8, loc="upper right", ncol=3)
axs[-1].set_xlim(ppmAxis[0], ppmAxis[-1])
axs[-1].set_xlabel("ppm")
fig_rows.suptitle(f"expn {expn}: grey = fit regions")
fig_rows.tight_layout()
fig_rows.savefig(os.path.join(savepath, "baseline_rows.png"), dpi=150)


#%%==================================================================
# Maps before/after (saturated color scale shows the baseline)
#====================================================================
vlim = map_clip * np.max(spec)
half = 0.5 * (ppmAxis[1] - ppmAxis[0])
extent = [ppmAxis[0] - half, ppmAxis[-1] + half, -0.5, n_rows - 0.5]

fig_maps, (ax_b, ax_a, ax_r) = plt.subplots(
    1, 3, sharey=True, figsize=(14, 5), gridspec_kw={"width_ratios": [3, 3, 1]})
for ax, data, label in ((ax_b, spec, "TopSpin (2rr)"),
                        (ax_a, spec_bc, "baseline corrected")):
    im = ax.imshow(data, aspect="auto", origin="lower", interpolation="nearest",
                   cmap="RdBu_r", vmin=-vlim, vmax=vlim, extent=extent)
    ax.set_xlabel("ppm")
    ax.set_title(label)
    for r in baseline_regions:
        for edge in r:
            if ppmAxis[-1] < edge < ppmAxis[0]:
                ax.axvline(edge, color="k", ls=":", lw=0.8)
ax_b.set_ylabel("Row index (increasing tau)")
fig_maps.colorbar(im, ax=[ax_b, ax_a], pad=0.01,
                  label=rf"signal (clipped at $\pm${map_clip:g} max)")
ax_r.plot(rms_resid, index, "o-", ms=3, color="k")
ax_r.axvline(noise, color="grey", ls="--", lw=1, label="noise")
ax_r.set_xlabel("residual rms\nin fit regions")
ax_r.locator_params(axis="x", nbins=3)
ax_r.ticklabel_format(axis="x", style="sci", scilimits=(0, 0))
ax_r.legend(fontsize=8)
ax_r.grid(alpha=.3)
fig_maps.suptitle(f"expn {expn}")
fig_maps.savefig(os.path.join(savepath, "baseline_maps.png"), dpi=150,
                 bbox_inches="tight")


#%%==================================================================
# Integrals vs tau, before/after
#====================================================================
fig_int, axs_int = plt.subplots(2, 2, sharex=True, figsize=(11, 7))
for ii, (ax, r) in enumerate(zip(axs_int.flat, ppmRanges)):
    ax.semilogx(tau, integrals[:, ii], "o-", ms=4, color="C0", label="TopSpin (2rr)")
    ax.semilogx(tau, integrals_bc[:, ii], "s-", ms=4, color="k", mfc="none",
                label="baseline corrected")
    ax.axhline(0, color="grey", lw=0.5)
    ax.set_title(f"{r[0]} to {r[1]} ppm", fontsize=10)
    ax.grid(alpha=.3)
axs_int[0, 0].legend(fontsize=8)
for ax in axs_int[:, 0]:
    ax.set_ylabel("Integral [a.u.]")
for ax in axs_int[-1]:
    ax.set_xlabel("tau [s]")
fig_int.suptitle(f"expn {expn}")
fig_int.tight_layout()
fig_int.savefig(os.path.join(savepath, "baseline_integrals.png"), dpi=150)


#%%==================================================================
# Integrals vs polynomial order
#====================================================================
fig_scan, ax = plt.subplots(figsize=(7, 4.5))
for ii, r in enumerate(ppmRanges):
    ax.plot(list(scan_orders), scan_change[:, ii], "o-", label=f"{r[0]} to {r[1]} ppm")
ax.axvline(poly_order, color="grey", ls=":", label="chosen order")
ax.set_xlabel("Polynomial order")
ax.set_ylabel(f"Largest change vs order {poly_order}\n[% of max integral]")
ax.legend(fontsize=8)
ax.grid(alpha=.3)
fig_scan.suptitle(f"expn {expn}")
fig_scan.tight_layout()
fig_scan.savefig(os.path.join(savepath, "baseline_order_scan.png"), dpi=150)


#%%==================================================================
# Monoexponential T1 vs ppm, before/after
#====================================================================
fig_T1, (ax, ax_d) = plt.subplots(2, 1, sharex=True, figsize=(10, 7),
                                  gridspec_kw={"height_ratios": [3, 2]})
orders_label = f"orders {min(T1_orders)} to {max(T1_orders)}"
low, high = np.min(T1_scan, axis=0), np.max(T1_scan, axis=0)
ax.fill_between(ppm_centers, low, high, color="k", alpha=0.2, lw=0, label=orders_label)
ax.plot(ppm_centers, T1_raw, "o-", ms=4, color="C0", label="TopSpin (2rr)")
ax.plot(ppm_centers, T1_bc, "s-", ms=4, color="k", mfc="none",
        label=f"baseline corrected (order {poly_order})")
ax.set_yscale("log")
ax.set_ylabel("T1 (monoexponential) [s]")
ax.legend(fontsize=8)
ax.grid(alpha=.3)

ax_d.fill_between(ppm_centers, 100 * (low / T1_raw - 1), 100 * (high / T1_raw - 1),
                  color="k", alpha=0.2, lw=0)
ax_d.plot(ppm_centers, 100 * (T1_bc / T1_raw - 1), "s-", ms=4, color="k", mfc="none")
ax_d.axhline(0, color="grey", lw=0.5)
ax_d.set_ylim(-30, 10)   # the noisy segments above ~270 ppm fall outside
ax_d.set_xlim(np.max(ppm_centers), np.min(ppm_centers))
ax_d.set_xlabel("ppm")
ax_d.set_ylabel("T1 change [%]")
ax_d.grid(alpha=.3)
fig_T1.suptitle(f"expn {expn}")
fig_T1.tight_layout()
fig_T1.savefig(os.path.join(savepath, "baseline_T1.png"), dpi=150)

plt.show()
# %%
