# -*- coding: utf-8 -*-
"""
Baseline correction of several T2 (Hahn echo) pseudo-2D, one after the other.

Companion of ``read_T2data-DNP-LiMetal-Gabriel_ILT-whole.py``: every
experiment in ``experiments`` gets the same correction as there (its own
regions and order, with ``kpopt_baseline.baseline_correct_rows_snr``), and
the figures to check it. Copy the ``experiments`` dict between the two scripts.

All rows are recorded at the same field, so there is no BSMS shift: it is
passed as zero and the regions are plain ppm. Only the real part is corrected.

Figures (in ``baseline_nexp<expn>``, one folder per experiment)
---------------------------------------------------------------
- ``baseline_rows.png``: example rows with the fitted baseline and the fit
  regions shaded.
- ``baseline_maps.png``: spectra vs row index before and after, with a
  saturated color scale, and the residual rms of each row.
- ``baseline_integrals.png``: integrals vs echo time before and after, for each
  range in ``ppmRanges``.
- ``all_rows`` (if ``save_all_rows``): one figure per row, over the whole ppm
  axis, with the original spectrum, the fitted baseline, the fit regions and
  the corrected spectrum.

The results stay in memory in ``data`` (one dict per experiment), for use in
the interactive window.

@author: Santi
"""

import os

from paths import NMRDATA, HOME
import matplotlib.pyplot as plt
import numpy as np
from scipy.integrate import simpson
from Datos import *
from kpopt_baseline import baseline_correct_rows_snr

#%%============================================================================
# Settings
#=============================================================================

data_folder = rf"{NMRDATA}\400dnp\2026-08-26_1.3mm_Gabriel_gf410_46"
save_folder = rf"{HOME}\Gabriel\Analysis\2026-08_staticDNP\cell46_5.2W\T2"
# integration ranges
ppmRanges = [[280, 150],
             [150, 45],
             [45, 3],
             [3, -30],
            ]
rows_to_plot = None   # list of indices, or None: first, middle, last, max and min signal
map_clip = 0.03       # map color limits: +- this fraction of the maximum
save_all_rows = True  # every row in its own figure, in baseline_nexp<expn>/all_rows (slower)
#- - - - baseline - - - - -
# One entry per experiment, with its own baseline (as in _ILT-whole.py):
#   baseline_regions: signal-free regions in ppm; limits past the ends are fine
#   poly_order: polynomial order
#   min_snr, low_snr_order (optional): rows with SNR < min_snr use low_snr_order
#   (as in read_T1data-DNP-LiMetal-bistable_baseline.py). Default 0: no threshold.
#   title (optional): shown next to the experiment number in the plots
experiments = {
    #  20999: dict(baseline_regions=[[500, 350], [-100, -250]], poly_order=3, title="bsms = -3300"),
     26999: dict(baseline_regions=[[1100, 500], [-200, -800]], poly_order=7, title="bsms = -2250"),
    #  30999: dict(baseline_regions=[[600, 350], [-100, -250]], poly_order=2, title="bsms = 9999"),
}


#%%============================================================================
# Functions
#=============================================================================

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


def load_experiment(expn, regions, order, min_snr=0, low_snr_order=1):
    """
    Load one experiment and correct its baseline.

    The delay list is the one in the experiment's ``acqus`` (``VDLIST``): the
    total echo time.

    Parameters
    ----------
    expn : int
        Experiment number in ``data_folder``.
    regions : list of [float, float]
        Signal-free regions in ppm for the baseline.
    order : int
        Polynomial order of the baseline.
    min_snr : float, optional
        Rows whose baseline SNR is below this use ``low_snr_order``
        (see ``kpopt_baseline.baseline_correct_rows_snr``). 0: never.
    low_snr_order : int, optional
        Order of the rows below ``min_snr``.

    Returns
    -------
    dict
        ``ppmAxis``; ``spec`` and ``spec_bc`` (real part before and after,
        one row per delay); ``baseline``, ``masks``, ``rms_resid``, ``snr``
        and ``orders`` from ``baseline_correct_rows_snr``; ``tau`` (ms);
        ``regions`` and ``label`` (description of the baseline).
    """
    datos = DatosProcesadosT1(rf"{data_folder}\{expn}/")
    ppmAxis = datos.espectro.ppmAxis
    tau = datos.tau   # ms
    n_rows = min(len(tau), datos.espectro.real.shape[0])
    if len(tau) != datos.espectro.real.shape[0]:
        print(f"WARNING: expn {expn}: {len(tau)} delays and "
              f"{datos.espectro.real.shape[0]} spectra (SI in F1); using the first {n_rows}.")
    tau = tau[:n_rows]
    spec = datos.espectro.real[:n_rows]
    # bsms = 0: every row is at the same field
    spec_bc, baseline, masks, rms_resid, snr, orders = baseline_correct_rows_snr(
        ppmAxis, spec, np.zeros(n_rows), regions, order,
        min_snr=min_snr, low_snr_order=low_snr_order)
    label = f"baseline: order {order}"
    if np.any(orders != order):
        label += f", {low_snr_order} if SNR < {min_snr:g}"
    label += f", regions {regions} ppm"
    print(f"expn {expn}: {label}; residual rms "
          f"{rms_resid.min():.3g} to {rms_resid.max():.3g}")
    if np.any(orders != order):
        low_rows = np.flatnonzero(orders != order)
        print(f"  order {low_snr_order} in {len(low_rows)} of {n_rows} rows: "
              f"{[int(kk) for kk in low_rows]}")
    return dict(ppmAxis=ppmAxis, spec=spec, spec_bc=spec_bc, baseline=baseline,
                masks=masks, rms_resid=rms_resid, snr=snr, orders=orders,
                tau=tau, regions=regions, label=label)


def experiment_name(expn):
    """
    Name of an experiment in the plots: its number and its ``title``, if any.

    Parameters
    ----------
    expn : int
        Experiment number, a key of ``experiments``.

    Returns
    -------
    str
    """
    title = experiments[expn].get("title")
    return f"expn {expn}" + (f", {title}" if title else "")


def plot_rows(expn, d):
    """
    Example rows: original spectrum, fitted baseline and corrected spectrum.

    The y range of each row shows zero, all the original data inside the fit
    regions and the fitted baseline between them.

    Parameters
    ----------
    expn : int
        Experiment number. Its ``title`` in ``experiments`` is added.
    d : dict
        Output of :func:`load_experiment`.

    Returns
    -------
    matplotlib.figure.Figure
    """
    ppmAxis, spec, n_rows = d["ppmAxis"], d["spec"], len(d["spec"])
    name = experiment_name(expn)
    if rows_to_plot is None:
        height = integrate_rows(ppmAxis, spec, [ppmAxis.min(), ppmAxis.max()])
        rows = sorted({0, n_rows // 2, n_rows - 1,
                       int(np.argmax(height)), int(np.argmin(height))})
    else:
        rows = list(rows_to_plot)

    fig, axs = plt.subplots(len(rows), 1, sharex=True,
                            figsize=(10, 2.4 * len(rows)), squeeze=False)
    axs = axs[:, 0]
    for ax, kk in zip(axs, rows):
        for r in d["regions"]:
            ax.axvspan(min(r), max(r), color="grey", alpha=0.15, lw=0)
        ax.plot(ppmAxis, spec[kk], color="C0", lw=0.6, label="TopSpin (2rr)")
        ax.plot(ppmAxis, d["spec_bc"][kk], color="k", lw=0.4, alpha=0.6,
                label="corrected")
        ax.plot(ppmAxis, d["baseline"][kk], color="r", lw=1.5, label="baseline")
        ax.axhline(0, color="grey", lw=0.5)
        # y range: zero, the original data inside the fit regions, and the
        # fitted baseline from the first fit region to the last one
        edges = np.concatenate(d["regions"])
        between = (ppmAxis >= edges.min()) & (ppmAxis <= edges.max())
        y_fit = np.concatenate([spec[kk, d["masks"][kk]], d["baseline"][kk, between]])
        y_low, y_high = min(0, y_fit.min()), max(0, y_fit.max())
        margin = 0.1 * (y_high - y_low)
        ax.set_ylim(y_low - margin, y_high + margin)
        ax.set_title(f"index {kk}: echo time = {d['tau'][kk]:.3g} ms, order {d['orders'][kk]}, "
                     f"residual rms = {d['rms_resid'][kk]:.3g}", fontsize=9)
        ax.grid(alpha=.3)
    axs[0].legend(fontsize=8, loc="upper right", ncol=3)
    axs[-1].set_xlim(ppmAxis[0], ppmAxis[-1])
    axs[-1].set_xlabel("ppm")
    fig.suptitle(f"{name}: grey = fit regions\n{d['label']}", fontsize=10)
    fig.tight_layout()
    return fig


def plot_row_full(expn, d, kk):
    """
    One row over the whole ppm axis: original, baseline, regions, corrected.

    The y range shows all of the original and corrected spectra, and the
    fitted baseline between the fit regions.

    Parameters
    ----------
    expn : int
        Experiment number, for the title.
    d : dict
        Output of :func:`load_experiment`.
    kk : int
        Row index.

    Returns
    -------
    matplotlib.figure.Figure
    """
    ppmAxis = d["ppmAxis"]
    fig, ax = plt.subplots(figsize=(11, 4.5))
    for r in d["regions"]:
        ax.axvspan(min(r), max(r), color="grey", alpha=0.15, lw=0)
    ax.plot(ppmAxis, d["spec"][kk], color="C0", lw=0.6, label="TopSpin (2rr)")
    ax.plot(ppmAxis, d["spec_bc"][kk], color="k", lw=0.4, alpha=0.6, label="corrected")
    ax.plot(ppmAxis, d["baseline"][kk], color="r", lw=1.5, label="baseline")
    ax.axhline(0, color="grey", lw=0.5)
    edges = np.concatenate(d["regions"])
    between = (ppmAxis >= edges.min()) & (ppmAxis <= edges.max())
    y_all = np.concatenate([d["spec"][kk], d["spec_bc"][kk], d["baseline"][kk, between]])
    margin = 0.05 * (y_all.max() - y_all.min())
    ax.set_ylim(y_all.min() - margin, y_all.max() + margin)
    ax.set_xlim(ppmAxis[0], ppmAxis[-1])
    ax.set_xlabel("ppm")
    ax.grid(alpha=.3)
    ax.legend(fontsize=8, loc="upper right", ncol=3)
    ax.set_title(f"{experiment_name(expn)}, index {kk}: " + f"echo time = {d['tau'][kk]:.3g} ms"
                 + f", order {d['orders'][kk]}, residual rms = {d['rms_resid'][kk]:.3g}"
                 + "\ngrey = fit regions", fontsize=10)
    fig.tight_layout()
    return fig


def plot_maps(expn, d):
    """
    Spectra vs row index before and after, and residual rms of each row.

    Parameters
    ----------
    expn : int
        Experiment number. Its ``title`` in ``experiments`` is added.
    d : dict
        Output of :func:`load_experiment`.

    Returns
    -------
    matplotlib.figure.Figure
    """
    ppmAxis, n_rows = d["ppmAxis"], len(d["spec"])
    name = experiment_name(expn)
    vlim = map_clip * np.max(d["spec"])
    half = 0.5 * (ppmAxis[1] - ppmAxis[0])
    extent = [ppmAxis[0] - half, ppmAxis[-1] + half, -0.5, n_rows - 0.5]

    fig, (ax_b, ax_a, ax_r) = plt.subplots(
        1, 3, sharey=True, figsize=(14, 5), gridspec_kw={"width_ratios": [3, 3, 1]})
    for ax, rows, label in ((ax_b, d["spec"], "TopSpin (2rr)"),
                            (ax_a, d["spec_bc"], "baseline corrected")):
        im = ax.imshow(rows, aspect="auto", origin="lower", interpolation="nearest",
                       cmap="RdBu_r", vmin=-vlim, vmax=vlim, extent=extent)
        ax.set_xlabel("ppm")
        ax.set_title(label)
        for r in d["regions"]:
            for edge in r:
                if ppmAxis[-1] < edge < ppmAxis[0]:
                    ax.axvline(edge, color="k", ls=":", lw=0.8)
    ax_b.set_ylabel("Row index (increasing echo time)")
    fig.colorbar(im, ax=[ax_b, ax_a], pad=0.01,
                 label=rf"signal (clipped at $\pm${map_clip:g} max)")
    ax_r.plot(d["rms_resid"], np.arange(n_rows), "o-", ms=3, color="k")
    ax_r.set_xlabel("residual rms\nin fit regions")
    ax_r.locator_params(axis="x", nbins=3)
    ax_r.ticklabel_format(axis="x", style="sci", scilimits=(0, 0))
    ax_r.grid(alpha=.3)
    fig.suptitle(f"{name}; {d['label']}", fontsize=10)
    return fig


def plot_integrals(expn, d):
    """
    Integrals vs echo time before and after, one panel per range in ``ppmRanges``.

    Parameters
    ----------
    expn : int
        Experiment number. Its ``title`` in ``experiments`` is added.
    d : dict
        Output of :func:`load_experiment`.

    Returns
    -------
    matplotlib.figure.Figure
    """
    name = experiment_name(expn)
    n_cols = 2
    n_panels = len(ppmRanges)
    n_lines = int(np.ceil(n_panels / n_cols))
    fig, axs = plt.subplots(n_lines, n_cols, sharex=True,
                            figsize=(11, 3.5 * n_lines), squeeze=False)
    for ax, r in zip(axs.flat, ppmRanges):
        ax.semilogx(d["tau"], integrate_rows(d["ppmAxis"], d["spec"], r), "o-",
                    ms=4, color="C0", label="TopSpin (2rr)")
        ax.semilogx(d["tau"], integrate_rows(d["ppmAxis"], d["spec_bc"], r), "s-",
                    ms=4, color="k", mfc="none", label="baseline corrected")
        ax.axhline(0, color="grey", lw=0.5)
        ax.set_title(f"{r[0]} to {r[1]} ppm", fontsize=10)
        ax.grid(alpha=.3)
    for ax in axs.flat[n_panels:]:   # empty panels
        ax.set_visible(False)
    axs[0, 0].legend(fontsize=8)
    for ax in axs[:, 0]:
        ax.set_ylabel("Integral [a.u.]")
    for ax in axs[-1]:
        ax.set_xlabel("echo time [ms]")
    fig.suptitle(f"{name}; {d['label']}", fontsize=10)
    fig.tight_layout()
    return fig


#%%============================================================================
# Every experiment: correct, plot and save
#=============================================================================

data = {}
for expn, settings in experiments.items():
    d = load_experiment(expn, settings["baseline_regions"], settings["poly_order"],
                        settings.get("min_snr", 0), settings.get("low_snr_order", 1))
    data[expn] = d
    savepath = os.path.join(save_folder, f"baseline_nexp{expn}")
    os.makedirs(savepath, exist_ok=True)
    for name, plot in (("baseline_rows", plot_rows),
                       ("baseline_maps", plot_maps),
                       ("baseline_integrals", plot_integrals)):
        fig = plot(expn, d)
        fig.savefig(os.path.join(savepath, f"{name}.png"), dpi=150,
                    bbox_inches="tight")
    if save_all_rows:
        savepath_rows = os.path.join(savepath, "all_rows")
        os.makedirs(savepath_rows, exist_ok=True)
        for kk in range(len(d["spec"])):
            fig = plot_row_full(expn, d, kk)
            fig.savefig(os.path.join(savepath_rows, f"row_{kk:03d}.png"), dpi=120)
            plt.close(fig)
    print(f"  saved in {savepath}")

plt.show()
# %%
