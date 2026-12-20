# -*- coding: utf-8 -*-
"""
ILT (T1 distribution) vs ppm, for several T1 pseudo-2D.

The ppm-segment ILT of ``read_T1data-DNP-LiMetal-Gabriel_ILT.py``, for every
experiment in ``experiments`` (each with its own baseline correction and delay
list, as in ``read_T1data-DNP-LiMetal-Gabriel_ILT-whole.py``). ``plotRange``
is divided in ``Nsegments`` ppm segments, every spectrum is integrated over
each segment, and each segment gets its own ILT.

The integrals are described as a non-negative distribution of T1,
``signal(tau) = sum_j S_j (1 - exp(-tau/T1_j))``, with Tikhonov
regularisation ``alpha``. The kernel has no offset, so the signal must go to
zero at short tau: correct the baseline first, with
``read_T1data-DNP-LiMetal-Gabriel-whole_baseline.py``.

Output (if ``save_ilt``), all in ``ILT-map[_baseline]``
--------------------------------------------------------
- ``ILT_map_nexp<expn>.png``: ppm-T1 map of each experiment, with its
  projections.
- ``ILT_map_compare_<expns>.png``: the projections of all the experiments
  together.
- ``nexp<expn>``, one folder per experiment, for every segment:
  a figure with the data, the residuals and the distribution (if
  ``save_segment_figures``), and two .dat files with the distribution and the
  fit (if ``save_segment_data``).

@author: Santi
"""
import contextlib
import io
import os

from paths import NMRDATA, HOME
import matplotlib.pyplot as plt
from matplotlib.gridspec import GridSpec
import numpy as np
from scipy.integrate import simpson
from Datos import *
from Laplace import ILT
from kpopt_baseline import baseline_correct_rows_snr

#%%============================================================================
# Settings
#=============================================================================

data_folder = rf"{NMRDATA}\400dnp\2026-08-26_1.3mm_Gabriel_gf410_46"
save_folder = rf"{HOME}\Gabriel\Analysis\2026-08_staticDNP\cell46_5.2W\T1"
save_ilt = True        # maps and comparison
save_segment_figures = True   # one figure per segment (slower)
save_segment_data = False     # two .dat files per segment: distribution and fit
plotRange = [280, -30]   # divided in segments
Nsegments = 100
#- - - - ILT - - - - -
# Regularisation. Too small splits one broad peak into false narrow ones; too
# large broadens and merges real ones, and the residuals grow above the noise.
alpha = 1e-2
Nilt = 100               # points of the T1 distribution
T1_range = (1e-2, 10)    # s. T1 above the longest delay is poorly defined
#- - - - maps - - - - -
map_vmax = 1        # top of the color scale, as a fraction of the maximum
T1_plot_max = 2     # s. Top of the T1 axis of the maps. None: the whole T1_range
slice_ppm = 10      # initial position of the interactive slice
#- - - - baseline - - - - -
# Subtract a polynomial baseline from every row before anything else. Check the
# regions and order of each experiment with
# read_T1data-DNP-LiMetal-Gabriel-whole_baseline.py first.
use_baseline = True
# One entry per experiment, with its own baseline (as in _ILT-whole.py):
#   baseline_regions: signal-free regions in ppm
#   poly_order: polynomial order
#   min_snr, low_snr_order (optional): rows with SNR < min_snr use low_snr_order
#   (as in read_T1data-DNP-LiMetal-bistable_baseline.py). Default 0: no threshold.
#   title (optional): shown next to the experiment number in the plots
experiments = {
     19887: dict(baseline_regions=[[800, 500], [-250, -500]], poly_order=3, title="bsms = -3300"),
     27887: dict(baseline_regions=[[800, 500], [-250, -500]], poly_order=2, title="bsms = -2250"),
     29888: dict(baseline_regions=[[700, 400], [-200, -500]], poly_order=0, title="bsms = 9999"),
}
suffix = "_baseline" if use_baseline else ""   # keep the results without correction


#%%============================================================================
# Functions
#=============================================================================

def load_experiment(expn, regions, order, min_snr=0, low_snr_order=1):
    """
    Load one experiment and correct its baseline.

    The delay list is the one in the experiment's ``acqus`` (``VDLIST``).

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
        ``ppmAxis``, ``spec`` (real part on the whole ppm axis, one row per
        delay), ``tau`` (s) and ``baseline_label``.
    """
    datos = DatosProcesadosT1(rf"{data_folder}\{expn}/")
    ppmAxis = datos.espectro.ppmAxis
    tau = datos.tau / 1000   # s
    # SI(F1) can be larger than the number of delays: drop the empty rows
    spec = datos.espectro.real[:len(tau)]
    if use_baseline:
        # On the whole spectrum. Real part only: the imaginary part is not
        # used for T1. bsms = 0: every row is at the same field.
        spec, _, _, rms_resid, snr, orders = baseline_correct_rows_snr(
            ppmAxis, spec, np.zeros(len(spec)), regions, order,
            min_snr=min_snr, low_snr_order=low_snr_order)
        label = f"baseline: order {order}"
        if np.any(orders != order):
            label += f", {low_snr_order} if SNR < {min_snr:g}"
        label += f", regions {regions} ppm"
        print(f"expn {expn}: {label}; residual rms "
              f"{rms_resid.min():.3g} to {rms_resid.max():.3g}")
    else:
        label = "baseline: none (TopSpin 2rr)"
        print(f"expn {expn}: {label}")
    return dict(ppmAxis=ppmAxis, spec=spec, tau=tau, baseline_label=label)


def segment_integrals(ppmAxis, spec):
    """
    Divide ``plotRange`` in ``Nsegments`` and integrate every row over each one.

    If the points cannot be shared out equally, some segments have one point
    more than the others.

    Parameters
    ----------
    ppmAxis : numpy.ndarray
        ppm axis, shape (N_ppm,), in decreasing order.
    spec : numpy.ndarray
        Spectra, shape (N_rows, N_ppm).

    Returns
    -------
    ppm_centers : numpy.ndarray
        Mean ppm of each segment, shape (Nsegments,).
    ppm_limits : numpy.ndarray
        First and last ppm of each segment, shape (Nsegments, 2).
    integrals : numpy.ndarray
        Integral of each row over each segment (Simpson's rule), positive for
        positive signal, shape (N_rows, Nsegments).
    """
    inside = np.flatnonzero((ppmAxis >= min(plotRange)) & (ppmAxis <= max(plotRange)))
    segments = np.array_split(inside, Nsegments)
    ppm_centers = np.array([ppmAxis[seg].mean() for seg in segments])
    ppm_limits = np.array([[ppmAxis[seg[0]], ppmAxis[seg[-1]]] for seg in segments])
    integrals = np.column_stack(
        [simpson(spec[:, seg[::-1]], x=ppmAxis[seg[::-1]], axis=1) for seg in segments])
    return ppm_centers, ppm_limits, integrals


def T1_kernel(t, T1):
    """
    Saturation-recovery kernel.

    Parameters
    ----------
    t : float
        Recovery delay in s.
    T1 : float or numpy.ndarray
        Relaxation time in s.

    Returns
    -------
    float or numpy.ndarray
        Recovered fraction of the signal.
    """
    return 1 - np.exp(-t/T1)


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


def add_T1_slice(ax_map, ax_right, ppm_axis, T1_axis, iltft, ppm):
    """
    Show the T1 distribution at one ppm on top of the projection.

    A red line marks the slice on the map, and its distribution is drawn in
    red on the right panel, scaled to the height of the projection. With an
    interactive backend, clicking or dragging on the map moves the slice.

    Parameters
    ----------
    ax_map : matplotlib.axes.Axes
        Axes of the ppm-T1 map.
    ax_right : matplotlib.axes.Axes
        Axes of the projection over ppm, with T1 as the vertical axis.
    ppm_axis : numpy.ndarray
        ppm of each column of ``iltft``.
    T1_axis : numpy.ndarray
        T1 of each row of ``iltft``, in s.
    iltft : numpy.ndarray
        ILT map, shape (N_T1, N_ppm).
    ppm : float
        Initial position. The nearest column is used.
    """
    fig = ax_map.figure
    height = np.max(np.sum(iltft, axis=1))
    line_map = ax_map.axvline(ppm, color='r', lw=1)
    line_slice, = ax_right.plot([], [], 'r-')

    def update(ppm):
        """Move the slice to the column nearest to ``ppm``."""
        jj = np.argmin(np.abs(ppm_axis - ppm))
        distribution = iltft[:, jj]
        line_map.set_xdata([ppm_axis[jj]] * 2)
        # an empty column has no maximum to scale with
        scale = height / distribution.max() if distribution.max() > 0 else 1
        line_slice.set_data(distribution * scale, T1_axis)
        line_slice.set_label(f"{ppm_axis[jj]:.1f} ppm (scaled)")
        # above the right panel, where the grid is empty
        ax_right.legend(loc="lower left", bbox_to_anchor=(0, 1.02),
                        borderaxespad=0, fontsize=9)
        fig.canvas.draw_idle()

    def on_mouse(event):
        """Follow the left button, unless zoom or pan is active."""
        toolbar = fig.canvas.toolbar
        if (event.inaxes is ax_map and event.button == 1
                and not (toolbar is not None and toolbar.mode)):
            update(event.xdata)

    update(ppm)
    fig.canvas.mpl_connect("button_press_event", on_mouse)
    fig.canvas.mpl_connect("motion_notify_event", on_mouse)


def plot_map(expn, d):
    """
    ppm-T1 map of one experiment with its projections.

    Top: sum over T1 (spectrum at full recovery). Right: sum over ppm (T1
    distribution of the whole range). Dashed: longest delay.

    Parameters
    ----------
    expn : int
        Experiment number.
    d : dict
        Results of the experiment: ``ppm_centers``, ``T1_axis``, ``iltft``,
        ``tau`` and ``baseline_label``.

    Returns
    -------
    fig : matplotlib.figure.Figure
    ax_map, ax_right : matplotlib.axes.Axes
        Map and right projection, for :func:`add_T1_slice`.
    """
    name = f"ILT map nexp{expn}"
    plt.close(name)   # the one from a previous run
    fig = plt.figure(name, figsize=(10, 7))
    gs = GridSpec(2, 2, width_ratios=[4, 1], height_ratios=[1, 4],
                  hspace=0.05, wspace=0.05)
    ax_top = fig.add_subplot(gs[0, 0])
    ax_map = fig.add_subplot(gs[1, 0], sharex=ax_top)
    ax_right = fig.add_subplot(gs[1, 1], sharey=ax_map)
    ppm, T1_axis, iltft, tau = d["ppm_centers"], d["T1_axis"], d["iltft"], d["tau"]

    ax_map.pcolormesh(ppm, T1_axis, iltft, vmax=map_vmax * iltft.max())
    ax_map.axhline(tau.max(), color='w', ls='--', lw=0.8)
    ax_map.set_yscale('log')
    ax_map.set_xlim(np.max(plotRange), np.min(plotRange))
    if T1_plot_max is not None:
        ax_map.set_ylim(top=T1_plot_max)
    ax_map.set_xlabel("ppm")
    ax_map.set_ylabel("T1 [s]")

    ax_top.plot(ppm, np.sum(iltft, axis=0))
    ax_top.set_ylabel("Projection")
    ax_top.set_ylim(bottom=0)
    ax_top.tick_params(axis="x", labelbottom=False)

    ax_right.plot(np.sum(iltft, axis=1), T1_axis, label="projection")
    ax_right.axhline(tau.max(), color='grey', ls='--', lw=0.8)
    ax_right.set_xlabel("Projection")
    ax_right.set_xlim(left=0)
    ax_right.tick_params(axis="y", labelleft=False, labelright=True)

    fig.suptitle(f"{experiment_name(expn)}; ILT alpha = {alpha:g}; {d['baseline_label']}\n"
                 f"dashed: longest delay ({tau.max():g} s)", fontsize=10)
    return fig, ax_map, ax_right


expns_name = "_".join(str(expn) for expn in experiments)
# maps and comparison here, the segments of each experiment in nexp<expn>
savepath_map = os.path.join(save_folder, f"ILT-map{suffix}")


#%%============================================================================
# Every experiment: load, integrate the segments, ILT of each segment
#=============================================================================

data = {}
for expn, settings in experiments.items():
    d = load_experiment(expn, settings["baseline_regions"], settings["poly_order"],
                        settings.get("min_snr", 0), settings.get("low_snr_order", 1))
    d["ppm_centers"], d["ppm_limits"], d["integrals"] = segment_integrals(d["ppmAxis"], d["spec"])
    data[expn] = d

    save_figures = save_ilt and save_segment_figures
    save_data = save_ilt and save_segment_data
    savepath_segments = None
    if save_figures or save_data:
        # ILT joins path and name directly, so the path must end with a separator
        savepath_segments = os.path.join(savepath_map, f"nexp{expn}", "")
        os.makedirs(savepath_segments, exist_ok=True)

    d["iltft"] = np.zeros((Nilt, Nsegments))
    d["R2"] = np.zeros(Nsegments)
    for ii in range(Nsegments):
        print(f"expn {expn}: segment {ii+1} of {Nsegments}", end="\r")
        top, bottom = d["ppm_limits"][ii]
        labels = {'xdata': 'tau [s]', 'ydata': 'Integral', 'xilt': 'T1 [s]',
                  'yres': 'Residuals',
                  'titulo': f"{experiment_name(expn)}, segment {ii+1}/{Nsegments}: "
                            f"{top:.1f} to {bottom:.1f} ppm, alpha = {alpha:g}"}
        # ILT changes the global font size and prints every 1000 iterations
        with plt.rc_context(), contextlib.redirect_stdout(io.StringIO()):
            # savepath=None: ILT would save the figure and the data together
            ilt = ILT(alpha=alpha, rango=T1_range, kernel=T1_kernel, Nilt=Nilt,
                      figure="ILT segment" if save_figures else None,
                      labels=labels, savepath=None)
            ilt.DoTheStuff(d["integrals"][:, ii], d["tau"],
                           muestra=f"ILT_{ii+1:03d}_{d['ppm_centers'][ii]:.1f}ppm")
        if save_data:
            ilt.savepath = savepath_segments
            ilt.save()   # the .dat files, and the figure if there is one
        elif save_figures:
            ilt.fig.savefig(f"{savepath_segments}{ilt.muestra}.png")
        if save_figures:
            plt.close(ilt.fig)
        d["iltft"][:, ii] = ilt.yilt
        d["R2"][ii] = ilt.r_squared
    d["T1_axis"] = ilt.xilt
    print(f"expn {expn}: ILT of {Nsegments} segments, R² from "
          f"{d['R2'].min():.4f} to {d['R2'].max():.4f}")
    if savepath_segments:
        print(f"  saved the segments in {savepath_segments}")


#%%============================================================================
# ppm-T1 map of each experiment, with projections
#=============================================================================
# Uncomment to open the maps in their own windows, where clicking or dragging
# on a map moves the slice ("inline" instead of "qt" goes back to static figures):
# get_ipython().run_line_magic("matplotlib", "qt")

for expn, d in data.items():
    fig_map, ax_map, ax_right = plot_map(expn, d)
    if save_ilt:
        os.makedirs(savepath_map, exist_ok=True)
        fig_map.savefig(os.path.join(savepath_map, f"ILT_map_nexp{expn}.png"),
                        dpi=150, bbox_inches="tight")
        print(f"Saved ILT_map_nexp{expn}.png in {savepath_map}")
    # After saving, so that the .png does not include the slice
    add_T1_slice(ax_map, ax_right, d["ppm_centers"], d["T1_axis"], d["iltft"], slice_ppm)

plt.show()


#%%============================================================================
# All the experiments: projections of the maps
#=============================================================================

plt.close("ILT map compare")   # the one from a previous run of this block
fig_cmp, (ax_ppm, ax_T1) = plt.subplots(1, 2, figsize=(13, 5), num="ILT map compare",
                                        gridspec_kw={"width_ratios": [3, 2]})
for ii, (expn, d) in enumerate(data.items()):
    color = f"C{ii}"
    ax_ppm.plot(d["ppm_centers"], np.sum(d["iltft"], axis=0), '-', color=color,
                label=experiment_name(expn))
    ax_T1.plot(d["T1_axis"], np.sum(d["iltft"], axis=1), '-', color=color,
               label=experiment_name(expn))
    ax_T1.axvline(d["tau"].max(), color=color, ls='--', lw=0.8)
ax_ppm.set_xlim(np.max(plotRange), np.min(plotRange))
ax_ppm.set_ylim(bottom=0)
ax_ppm.set_xlabel("ppm")
ax_ppm.set_ylabel("Sum over T1")
ax_ppm.legend(fontsize=8)
ax_T1.set_xscale('log')
ax_T1.set_xlim(right=T1_plot_max)
ax_T1.set_ylim(bottom=0)
ax_T1.set_xlabel("T1 [s]")
ax_T1.set_ylabel("Sum over ppm")
ax_T1.legend(fontsize=8)
for ax in (ax_ppm, ax_T1):
    ax.grid(alpha=.3)
fig_cmp.suptitle(f"ILT alpha = {alpha:g}, {Nsegments} segments; dashed: longest delay\n"
                 + "\n".join(f"{experiment_name(expn)}: {d['baseline_label']}"
                             for expn, d in data.items()), fontsize=9)
fig_cmp.tight_layout()
if save_ilt:
    os.makedirs(savepath_map, exist_ok=True)
    fig_cmp.savefig(os.path.join(savepath_map, f"ILT_map_compare_{expns_name}.png"),
                    dpi=150, bbox_inches="tight")
    print(f"Saved ILT_map_compare_{expns_name}.png in {savepath_map}")

plt.show()
# %%
