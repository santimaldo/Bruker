# -*- coding: utf-8 -*-
"""
Baseline correction of a T2 (Hahn echo) pseudo-2D.

Starts from TopSpin's processed spectra (2rr) and subtracts a polynomial
baseline from every row with ``kpopt_baseline.baseline_correct_rows``. Choose
``baseline_regions`` and ``poly_order``, run, and look at the figures.

All rows are recorded at the same field, so there is no BSMS shift: it is
passed as zero and the regions are plain ppm. Only the real part is corrected.

Figures (saved in ``savepath``)
-------------------------------
- ``baseline_rows.png``: example rows with the fitted baseline and the fit
  regions shaded.
- ``baseline_maps.png``: spectra vs row index before and after, with a
  saturated color scale, and the residual rms of each row.
- ``baseline_integrals.png``: integrals vs echo time before and after.

The corrected spectra stay in memory as ``spec_bc`` (whole ppm axis, same
shape as the TopSpin data), for use in the interactive window.

@author: Santi
"""

import os

from paths import NMRDATA, HOME
import matplotlib.pyplot as plt
import numpy as np
from scipy.integrate import simpson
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

################## end Functions #######################


# Data paths
expn = 20999
path = rf"{NMRDATA}\400dnp\2026-08-26_1.3mm_Gabriel_gf410_46\{expn}/"
savepath = rf"{HOME}\Gabriel\Analysis\2026-08_staticDNP\cell46_5.2W\T2\baseline_nexp{expn}"
plotRange = [280, -30]
# integration ranges
ppmRanges = [[280, 150],
             [150, 45],
             [45, 3],
             [3, -30],
            ]
#- - - - baseline - - - - -
# signal-free regions in ppm; limits past the ends of the spectrum are fine
baseline_regions = [[600, 400],
                    [-100, -250],
                   ]
poly_order = 3
rows_to_plot = None   # list of indices, or None: first, middle, last, max and min signal
map_clip = 0.03       # map color limits: +- this fraction of the maximum


os.makedirs(savepath, exist_ok=True)

#---------IMPORT DATA--------------------
# DatosProcesadosT1 only reads the spectra and the vdlist here. The vdlist is
# the total echo time (both delays of the Hahn echo).
datos = DatosProcesadosT1(path)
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
#----------------------------------------

#---------BASELINE-----------------------
# bsms = 0: every row is at the same field
spec_bc, baseline, masks, rms_resid = baseline_correct_rows(
    ppmAxis, spec, np.zeros(n_rows), baseline_regions, poly_order)

integrals = np.array([integrate_rows(ppmAxis, spec, r) for r in ppmRanges]).T
integrals_bc = np.array([integrate_rows(ppmAxis, spec_bc, r) for r in ppmRanges]).T
print(f"expn {expn}: baseline order {poly_order}, regions {baseline_regions} ppm")
print(f"residual rms in the fit regions: {rms_resid.min():.3g} to {rms_resid.max():.3g}")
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
    # y range of each row: zero and all the original data inside the fit regions
    y_fit = spec[kk, masks[kk]]
    y_low, y_high = min(0, y_fit.min()), max(0, y_fit.max())
    margin = 0.1 * (y_high - y_low)
    ax.set_ylim(y_low - margin, y_high + margin)
    ax.set_title(f"index {kk}: echo time = {1000 * tau[kk]:.3g} ms, "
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
                        (ax_a, spec_bc, f"baseline corrected (order {poly_order})")):
    im = ax.imshow(data, aspect="auto", origin="lower", interpolation="nearest",
                   cmap="RdBu_r", vmin=-vlim, vmax=vlim, extent=extent)
    ax.set_xlabel("ppm")
    ax.set_title(label)
    for r in baseline_regions:
        for edge in r:
            if ppmAxis[-1] < edge < ppmAxis[0]:
                ax.axvline(edge, color="k", ls=":", lw=0.8)
ax_b.set_ylabel("Row index (increasing echo time)")
fig_maps.colorbar(im, ax=[ax_b, ax_a], pad=0.01,
                  label=rf"signal (clipped at $\pm${map_clip:g} max)")
ax_r.plot(rms_resid, index, "o-", ms=3, color="k")
ax_r.set_xlabel("residual rms\nin fit regions")
ax_r.locator_params(axis="x", nbins=3)
ax_r.ticklabel_format(axis="x", style="sci", scilimits=(0, 0))
ax_r.grid(alpha=.3)
fig_maps.suptitle(f"expn {expn}")
fig_maps.savefig(os.path.join(savepath, "baseline_maps.png"), dpi=150,
                 bbox_inches="tight")


#%%==================================================================
# Integrals vs echo time, before/after
#====================================================================
fig_int, axs_int = plt.subplots(2, 2, sharex=True, figsize=(11, 7))
for ii, (ax, r) in enumerate(zip(axs_int.flat, ppmRanges)):
    ax.semilogx(1000 * tau, integrals[:, ii], "o-", ms=4, color="C0", label="TopSpin (2rr)")
    ax.semilogx(1000 * tau, integrals_bc[:, ii], "s-", ms=4, color="k", mfc="none",
                label=f"baseline corrected (order {poly_order})")
    ax.axhline(0, color="grey", lw=0.5)
    ax.set_title(f"{r[0]} to {r[1]} ppm", fontsize=10)
    ax.grid(alpha=.3)
axs_int[0, 0].legend(fontsize=8)
for ax in axs_int[:, 0]:
    ax.set_ylabel("Integral [a.u.]")
for ax in axs_int[-1]:
    ax.set_xlabel("echo time [ms]")
fig_int.suptitle(f"expn {expn}")
fig_int.tight_layout()
fig_int.savefig(os.path.join(savepath, "baseline_integrals.png"), dpi=150)

plt.show()
# %%
