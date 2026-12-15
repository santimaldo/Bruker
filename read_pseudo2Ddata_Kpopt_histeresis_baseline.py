# -*- coding: utf-8 -*-
"""
Baseline correction of Kpopt pseudo-2D spectra (auxiliary to the hysteresis
script ``read_pseudo2Ddata_Kpopt_histeresis.py``).

Starts from TopSpin's processed spectra (2rr/2ii) and subtracts a polynomial
baseline from every row (``kpopt_baseline.baseline_correct_rows``, the same
correction the hysteresis script applies with ``use_baseline = True``), then
checks what the correction does to the integrals used in the hysteresis
analysis. Use the same ``baseline_regions`` and ``poly_order`` in both
scripts.

Each ``infos`` entry may carry its own baseline settings as 5th and 6th
items (``[..., baseline_regions, poly_order]``); otherwise the global
``baseline_regions`` and ``poly_order`` are used. The per-experiment form is
what ``read_pseudo2Ddata_Kpopt_p1compare.py`` reads.

Workflow
--------
1. Read the 2D and reference the ppm axis: ``ppmAxis -= ppmzero_at_central_bsms``.
2. The baseline regions (signal-free) are given in *corrected* ppm, where the
   peaks do not move. Each row is shifted later by its BSMS value, so for
   each row the regions are converted back to raw ppm with that row's shift.
3. Fit a polynomial to the real and imaginary parts inside those regions and
   subtract it from the unshifted row.
4. Shift every row by its BSMS value (``shift_spectrum_by_bsms``) and compare
   integrals before and after the correction.

Figures (saved in ``<savepath_base>/nexp<expn>_<muestra>/baseline``)
-------------------------------------------------------------------
- ``baseline_rows.png``: example rows with the fitted baseline and the fit
  regions shaded.
- ``baseline_maps.png``: spectra vs index before and after the correction,
  with a saturated color scale so baseline offsets are visible.
- ``baseline_integrals.png``: integrals vs index before and after, one panel
  per integration range.

The corrected spectra stay in memory as ``spec_bc`` and ``speci_bc`` (raw
ppm, unshifted, same shape as the TopSpin data), for use in the interactive
window.

@author: Santi
"""

from paths import NMRDATA, HOME
import matplotlib.pyplot as plt
import numpy as np
import os
from Datos import *
from kpopt_utils import read_bsms_field, shift_spectrum_by_bsms
from kpopt_baseline import baseline_correct_rows
from scipy.integrate import simpson


################## Functions ###########################
# conversion factors:
mT_per_bsms = (-1.1665e-2*1e-6*9.42)*1e3


def integrate_range(ppmAxis, spec1d, ppmRange):
    """
    Integrate a 1D spectrum over a ppm range.

    Same as in ``read_pseudo2Ddata_Kpopt_histeresis.py``.

    Parameters
    ----------
    ppmAxis : np.ndarray
        ppm axis of the spectrum (any order).
    spec1d : np.ndarray
        Real spectrum, same length as ``ppmAxis``.
    ppmRange : sequence of two floats
        Limits of the range, in any order.

    Returns
    -------
    float
        Integral of ``spec1d`` over the range (Simpson's rule, on an
        increasing ppm axis so the sign is positive for positive signal).
    """
    r1, r2 = np.min(ppmRange), np.max(ppmRange)
    condition = (ppmAxis >= r1) & (ppmAxis <= r2)
    x = ppmAxis[condition]
    y = spec1d[condition]
    order = np.argsort(x)
    return simpson(y[order], x=x[order])

################## end Functions #######################


#=======================================================================
# #--- hysteresis, expn 145 ---
# path  =rf"{NMRDATA}\400dnp\2026-12-06_3.2mm_Li-KBr_DNP1/"
# # directorio de guardado
# savepath_base= rf"{HOME}\LiMetal\DNP\analysis\2026-12_20deg-flip\7Li_0kHz_histeresis/"
# # sample label, expn, "0 ppm"@bsms=0 (para calibrar), bsms@"0 mT"
# infos = []
# infos.append(["kpopt_p1-1.15us", 145, -82.77, -4500])
# # - - - - - -
# plotRange = [300,-50]
# # rango de integracion (same as the hysteresis script)
# ppmRanges = [[300, 250],
#              [200, 75 ],
#              [25, -25],
#             ]

#--- p1 comparison, expn 43 and 41 (read_pseudo2Ddata_Kpopt_p1compare.py) ---
path  =rf"{NMRDATA}\400dnp\2026-12-06_3.2mm_Li-KBr_DNP1/"
# directorio de guardado
savepath_base= rf"{HOME}\LiMetal\DNP\analysis\2026-12_20deg-flip\7Li_0kHz_p1-comparison/"
# sample label, expn, "0 ppm"@bsms=0 (para calibrar), bsms@"0 mT" (None: max),
# and optionally this experiment's baseline_regions and poly_order (else the
# global ones below). Copy the tuned entries into the p1 comparison script.
infos = []
# infos.append(["p1-1.15us", 43, -73.41, None, [[600, 450], [-200, -600]], 3])
infos.append(["p1-5.25us", 41, -115.44, None, [[600, 400], [-120, -250]], 4])
# - - - - - -
plotRange = [300,-50]
# rango de integracion (same as the comparison script)
ppmRanges = [[300, 250],
             [250, 150],
             [150, 50],
             [50, -50],
            ]
#- - - - baseline - - - - -
# Defaults, used when an infos entry has no baseline settings of its own.
# signal-free regions, in corrected ppm (after the BSMS shift); limits past
# the end of the spectrum are fine, so these reach both edges in every row
baseline_regions = [[600, 450],
                    [-200, -400],
                   ]
# The baseline under the signal is interpolated across the 450 to -150 ppm
# gap. With expn 145 (first 64 rows), orders 1-5 change the 25 to -25 ppm
# integral by at most ~5% at the 0 mT maximum, orders 6-9 by up to +-25%.
poly_order = 3
rows_to_plot = None   # list of indices, or None: first, last, max and min signal
fullRange = [1150, -750]   # corrected ppm shown in the maps
map_clip = 0.03   # map color limits: +- this fraction of the maximum


for info in infos:

    muestra, expn, ppmzero_at_central_bsms, set0mT_tothis_bsms = info[:4]
    # optional per-experiment baseline settings (5th and 6th entries)
    regions_i = info[4] if len(info) > 4 else baseline_regions
    order_i = info[5] if len(info) > 5 else poly_order
    print(f"expn {expn}: baseline order {order_i}, regions {regions_i} ppm")
    savepath = os.path.join(savepath_base, f"nexp{expn}_{muestra}", "baseline")
    os.makedirs(savepath, exist_ok=True)

    #---------IMPORT DATA--------------------
    path_2D = f"{path}/{expn}/"
    datos = DatosProcesados2D(path_2D, read_pp = False)
    datos.espectro.ppmAxis -= ppmzero_at_central_bsms
    ppmAxis = datos.espectro.ppmAxis
    spec = datos.espectro.real
    speci = datos.espectro.imag

    # TD1 may be zero-filled: keep only the rows that have a bsms value
    bsms_field = read_bsms_field(path_2D)
    n_rows = min(len(bsms_field), spec.shape[0])
    if len(bsms_field) != spec.shape[0]:
        print(f"WARNING: {len(bsms_field)} bsms values and {spec.shape[0]} "
              f"spectra (SI in F1); using the first {n_rows}.")
    bsms_field = bsms_field[:n_rows]
    spec = spec[:n_rows]
    speci = speci[:n_rows]
    index = np.arange(n_rows)
    if set0mT_tothis_bsms is None:
        central_bsms = bsms_field[np.argmax(np.max(spec, axis=1))]
    else:
        central_bsms = set0mT_tothis_bsms
    DeltaB_mT = (bsms_field - central_bsms) * mT_per_bsms
    #----------------------------------------

    #---------BASELINE-----------------------
    # fitted on the raw (unshifted) rows; regions mapped with each row's shift
    spec_bc, baseline, masks, rms_resid = baseline_correct_rows(
        ppmAxis, spec, bsms_field, regions_i, order_i)
    speci_bc, baseline_i, _, _ = baseline_correct_rows(
        ppmAxis, speci, bsms_field, regions_i, order_i)
    #----------------------------------------

    #---------BSMS shift + integrals---------
    def shifted(rows):
        """BSMS-shift every row of a (n_rows, N_ppm) array."""
        return np.array([shift_spectrum_by_bsms(rows[kk], ppmAxis, bsms_field[kk])
                         for kk in range(n_rows)])

    spec_sh = shifted(spec)
    spec_bc_sh = shifted(spec_bc)
    integrals = np.array([[integrate_range(ppmAxis, row, r) for r in ppmRanges]
                          for row in spec_sh])
    integrals_bc = np.array([[integrate_range(ppmAxis, row, r) for r in ppmRanges]
                             for row in spec_bc_sh])
    #----------------------------------------

    #==================================================================
    # Example rows: raw spectrum, fitted baseline, fit regions
    #==================================================================
    if rows_to_plot is None:
        height = np.max(spec_sh, axis=1)
        rows = sorted({0, n_rows - 1, int(np.argmax(height)), int(np.argmin(height))})
    else:
        rows = list(rows_to_plot)
    ylim = (-map_clip * np.max(spec), 2 * map_clip * np.max(spec))

    fig_rows, axs = plt.subplots(len(rows), 1, sharex=True,
                                 figsize=(10, 2.2 * len(rows)), squeeze=False)
    axs = axs[:, 0]
    for ax, kk in zip(axs, rows):
        # shade the fit regions (contiguous runs of the row's mask)
        edges = np.flatnonzero(np.diff(masks[kk].astype(int)))
        bounds = np.r_[0, edges + 1, len(ppmAxis)]
        for a, b in zip(bounds[:-1], bounds[1:]):
            if masks[kk, a]:
                ax.axvspan(ppmAxis[a], ppmAxis[b - 1], color="grey",
                           alpha=0.15, lw=0)
        ax.plot(ppmAxis, spec[kk], color="C0", lw=0.8, label="TopSpin (2rr)")
        ax.plot(ppmAxis, baseline[kk], color="r", lw=1.5,
                label=f"baseline (order {order_i})")
        ax.plot(ppmAxis, spec_bc[kk], color="k", lw=0.5, alpha=0.6,
                label="corrected")
        ax.axhline(0, color="grey", lw=0.5)
        # extend the lower limit so the uncorrected row's minimum is visible
        ax.set_ylim(min(ylim[0], 1.1 * np.min(spec[kk])), ylim[1])
        ax.set_title(f"index {kk}: bsms={bsms_field[kk]:.0f}, "
                     rf"$\Delta B$={DeltaB_mT[kk]:+.3f} mT, "
                     f"residual rms={rms_resid[kk]:.3g}", fontsize=9)
        ax.grid(alpha=.3)
    axs[0].legend(fontsize=8, loc="upper right", ncol=3)
    axs[-1].set_xlim(ppmAxis[0], ppmAxis[-1])
    axs[-1].set_xlabel(r"raw $\delta$ (ppm, before the BSMS shift)")
    fig_rows.suptitle(f"cell: {muestra}; expn {expn}: grey = fit regions")
    fig_rows.tight_layout()
    fig_rows.savefig(os.path.join(savepath, "baseline_rows.png"))

    #==================================================================
    # Maps before/after (saturated color scale shows the baseline)
    #==================================================================
    vlim = map_clip * np.max(spec_sh)
    half = 0.5 * (ppmAxis[1] - ppmAxis[0])
    extent = [ppmAxis[0] - half, ppmAxis[-1] + half, -0.5, n_rows - 0.5]

    fig_maps, (ax_b, ax_a, ax_r) = plt.subplots(
        1, 3, sharey=True, figsize=(14, 5), gridspec_kw={"width_ratios": [3, 3, 1]})
    for ax, data, label in ((ax_b, spec_sh, "TopSpin (2rr)"),
                            (ax_a, spec_bc_sh, "baseline corrected")):
        im = ax.imshow(data, aspect="auto", origin="lower",
                       interpolation="nearest", cmap="RdBu_r",
                       vmin=-vlim, vmax=vlim, extent=extent)
        ax.set_xlim(max(fullRange), min(fullRange))
        ax.set_xlabel(r"$\delta$ (ppm)")
        ax.set_title(label)
        for r in regions_i:
            for edge in r:
                ax.axvline(edge, color="k", ls=":", lw=0.6)
    ax_b.set_ylabel("Index")
    fig_maps.colorbar(im, ax=[ax_b, ax_a], label=rf"signal (clipped at $\pm${map_clip:g} max)",
                      pad=0.01)
    ax_r.plot(rms_resid, index, "o-", ms=3, color="k")
    ax_r.set_xlabel("residual rms\nin fit regions")
    ax_r.grid(alpha=.3)
    fig_maps.suptitle(f"cell: {muestra}; expn {expn}")
    fig_maps.savefig(os.path.join(savepath, "baseline_maps.png"), bbox_inches="tight")

    # #================================================================
    # # Integrals vs index, before/after
    # #==================================================================
    # fig_int, axs_int = plt.subplots(len(ppmRanges), 1, sharex=True,
    #                                 figsize=(8, 2.5 * len(ppmRanges)),
    #                                 squeeze=False)
    # axs_int = axs_int[:, 0]
    # for ii, (ax, ppmRange) in enumerate(zip(axs_int, ppmRanges)):
    #     ax.plot(index, integrals[:, ii], "o-", ms=3, color=f"C{ii}", alpha=0.4,
    #             label="TopSpin (2rr)")
    #     ax.plot(index, integrals_bc[:, ii], "o-", ms=3, color=f"C{ii}",
    #             label="baseline corrected")
    #     ax.set_ylabel("Integral [a.u.]")
    #     change = np.max(np.abs(integrals_bc[:, ii] - integrals[:, ii]))
    #     change /= np.max(np.abs(integrals_bc[:, ii]))
    #     ax.set_title(f"{ppmRange[0]} to {ppmRange[1]} ppm: largest change "
    #                  f"{100*change:.1f}% of the max integral", fontsize=9)
    #     ax.grid(alpha=.3)
    #     ax.legend(fontsize=8)
    # axs_int[-1].set_xlabel("Index")
    # fig_int.suptitle(f"cell: {muestra}; expn {expn}")
    # fig_int.tight_layout()
    # fig_int.savefig(os.path.join(savepath, "baseline_integrals.png"))

plt.show()
# %%
