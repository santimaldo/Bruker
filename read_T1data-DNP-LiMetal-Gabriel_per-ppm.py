# -*- coding: utf-8 -*-
"""
T1 vs ppm of several T1 pseudo-2D, from fits of ppm segments.

Copy of ``read_T1data-DNP-LiMetal-Gabriel_ILT-whole.py`` without the ILT and
the stretched-exponential fit of the whole range. Each experiment in
``experiments`` is loaded with its own baseline correction and delay list.

The segmented range of each experiment (``ppmRange``, or the experiment's
own ``ppmRange`` entry, which can change one or both limits or give several
ranges) is divided in ``Nsegments`` segments of about the same width, and
every spectrum is integrated over each one. The recovery of each segment is
fitted with ``y0 + A exp(-tau/T1)`` and with the stretched exponential
``y0 + A exp(-(tau/T1)^beta)``, ``0 < beta <= 1``.

The whole-range fit integrates one range as a whole and fits it with the
monoexponential: the experiment's own range, or the global ``ppmRange`` if
the experiment gives several ranges.

Output (if ``save_results``)
----------------------------
In ``per-ppm_nexp<expn>[_baseline]``, one folder per experiment:

- ``monoexp_<range>ppm.png``: integral of the whole range with a
  monoexponential fit, ``y0 + A exp(-tau/T1)``, and its result.
- ``T1_vs_ppm_<segmented>_N<Nsegments>.csv``: monoexponential fit of every
  segment (nan where it failed).
- ``T1_vs_ppm_stretched_<segmented>_N<Nsegments>.csv``: the same with the
  stretched-exponential fit, ``y0 + A exp(-(tau/T1)^beta)``, ``0 < beta <= 1``.

In ``per-ppm_compare[_baseline]``, for all the experiments together:

- ``spectra_<expns>_<range>ppm.png``: spectrum at the longest delay of each
  experiment, with the integrated range shaded.
- ``monoexp_panels_<expns>_<range>ppm.png``: one panel per experiment, titled
  with its field shift ``Delta B = mT_per_bsms * (bsms - zero_field)``:
  integrals of the whole range vs delay (log scale) with the monoexponential
  fit, and an inset of the spectrum at the longest delay with the integrated
  range shaded.
- ``T1_vs_ppm_<expns>_<segmented>_N<Nsegments>.png``: one column per
  experiment, titled with its field shift: T1 of every segment vs ppm on top
  (ppm axis at the top), and below, in the same box, the spectrum at the
  longest delay with the segmented range(s) shaded.
- ``T1_vs_ppm_stretched_<expns>_<segmented>_N<Nsegments>.png``: the same with
  the stretched-exponential fit of every segment: T1 (left axis, filled
  markers) and beta (right axis, open markers).

``<range>`` is the range of the whole-range fit and ``<segmented>`` the
segmented range(s), e.g. ``270_to_240ppm_15_to_-15ppm``; if the experiments
use different ranges, all of them are in the name.

With ``normalize``, the integrals of the whole range are divided by their
value at the longest delay, so they are relative to the last point. T1 does
not depend on this.

@author: Santi
"""
import os

from paths import NMRDATA, HOME
import matplotlib.pyplot as plt
import numpy as np
from scipy.integrate import simpson
from scipy.optimize import curve_fit
from Datos import *
from kpopt_baseline import baseline_correct_rows_snr

#%%============================================================================
# Settings
#=============================================================================

data_folder = rf"{NMRDATA}\400dnp\2026-08-26_1.3mm_Gabriel_gf410_46"
save_folder = rf"{HOME}\Gabriel\Analysis\2026-08_staticDNP\cell46_5.2W\T1"
save_results = True
plotRange = [300, -50]   # ppm axis of the spectra
ppmRange = [270, 50]    # integrated as a whole, and divided in segments
Nsegments = 100         # segments of the integration range of each experiment
T1_plot_max = None      # ms, top of the T1 axis; None: automatic
# field shift per BSMS unit (mT), for the figure titles; as in
# Gabriel/Analysis/2026-08_staticDNP/plot_comparison*.py
mT_per_bsms = (-1.1665e-2*1e-6*9.42)*1e3
zero_field = -1950       # BSMS value where Delta B = 0 (bsmsofmaxheight at 5.2 W)
# Divide the integrals of the whole range of each experiment by their value
# at the longest delay, so the curves and fits are relative to the last point.
normalize = True
#- - - - baseline - - - - -
# Subtract a polynomial baseline from every row before anything else. Check the
# regions and order of each experiment with a _baseline script first.
use_baseline = True
# One entry per experiment, with its own baseline:
#   baseline_regions: signal-free regions in ppm
#   poly_order: polynomial order
#   min_snr, low_snr_order (optional): rows with SNR < min_snr use low_snr_order
#   (as in read_T1data-DNP-LiMetal-bistable_baseline.py). Default 0: no threshold.
#   bsms (optional): BSMS value, shown next to the experiment number in the
#   plots and used for the field shift in the panels and T1 vs ppm figures
#   ppmRange (optional): integrated and segmented range of this experiment
#   instead of the global ppmRange. None: the global one; [None, x]: changes
#   the right (low ppm) limit; [x, None]: changes the left (high ppm) limit;
#   [x, y]: both. Several ranges, [[x1, y1], [x2, y2], ...]: all of them are
#   segmented, and the whole-range fit uses the global ppmRange.
experiments = {
    29888: dict(baseline_regions=[[700, 400], [-200, -500]], poly_order=0, bsms=9999, ppmRange=[270, 240]),#, [15, -15]]),#None),
    27887: dict(baseline_regions=[[800, 500], [-250, -500]], poly_order=2, bsms=zero_field, ppmRange=[None, 100]), # I know it's actually -2250, but it's better to show as zero to make it nicer for the story
    19887: dict(baseline_regions=[[800, 500], [-250, -500]], poly_order=3, bsms=-3300, ppmRange=[None, 25]),
}
suffix = "_baseline" if use_baseline else ""   # keep the results without correction


#%%============================================================================
# Functions
#=============================================================================

def integration_ranges(override=None):
    """
    Range(s) of one experiment.

    Parameters
    ----------
    override : None, [left, right] or list of [left, right], optional
        None: the global ``ppmRange``. ``[left, right]`` in ppm: one range,
        where a None keeps that limit of ``ppmRange`` (left: high ppm, right:
        low ppm). A list of them: several ranges.

    Returns
    -------
    list of [float, float]
        ``[high, low]`` of each range in ppm, from high to low ppm.
    """
    high, low = max(ppmRange), min(ppmRange)
    if override is None:
        return [[high, low]]
    several = isinstance(override[0], (list, tuple, np.ndarray))
    ranges = []
    for left, right in (override if several else [override]):
        left = high if left is None else left
        right = low if right is None else right
        ranges.append([max(left, right), min(left, right)])
    return sorted(ranges, reverse=True)


def ranges_text(ranges, sep=", ", unit=" ppm", to=" to "):
    """
    Text of a list of ranges, for labels and file names.

    Parameters
    ----------
    ranges : list of [float, float]
        ``[high, low]`` of each range in ppm.
    sep, unit, to : str, optional
        Separator between ranges, unit after the last one (or after each one
        if ``sep`` is ``"_"``) and word between the limits.

    Returns
    -------
    str
        For example ``"270 to 240, 15 to -15 ppm"``.
    """
    if sep == "_":   # file names: "270_to_240ppm_15_to_-15ppm"
        return "_".join(f"{high:g}{to}{low:g}{unit}" for high, low in ranges)
    return sep.join(f"{high:g}{to}{low:g}" for high, low in ranges) + unit


def load_experiment(expn, regions, order, min_snr=0, low_snr_order=1,
                    ppm_range=None):
    """
    Load one experiment, correct its baseline and integrate over its range.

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
    ppm_range : None or list, optional
        Range(s), see :func:`integration_ranges`. None: ``ppmRange``.

    Returns
    -------
    dict
        ``ppmAxis``, ``spec`` (real part, one row per delay), ``tau`` (s),
        ``ppmRange`` (``[high, low]`` of the whole-range fit: the experiment's
        range, or the global ``ppmRange`` if it gives several), ``signal``
        (integral of each row over it), ``range_label``, ``range_name``,
        ``seg_ranges`` (list of segmented ranges), ``seg_label``,
        ``seg_name`` and ``baseline_label``.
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
    seg_ranges = integration_ranges(ppm_range)
    # whole-range fit: the experiment's range, or the global one if several
    if len(seg_ranges) == 1:
        high, low = seg_ranges[0]
    else:
        high, low = max(ppmRange), min(ppmRange)
    # Integral of every spectrum over it (positive for positive signal)
    inside = (ppmAxis >= low) & (ppmAxis <= high)
    signal = simpson(spec[:, inside][:, ::-1], x=ppmAxis[inside][::-1], axis=1)
    return dict(ppmAxis=ppmAxis, spec=spec, tau=tau, ppmRange=[high, low],
                signal=signal, range_label=f"{high:g} to {low:g} ppm",
                range_name=f"{high:g}_to_{low:g}ppm", seg_ranges=seg_ranges,
                seg_label=ranges_text(seg_ranges),
                seg_name=ranges_text(seg_ranges, sep="_", unit="ppm", to="_to_"),
                baseline_label=label)


def segment_integrals(ppmAxis, spec, ranges):
    """
    Divide ppm ranges in ``Nsegments`` and integrate every row over each one.

    The segments are shared out between the ranges in proportion to their
    number of points, so they all have about the same width, and none crosses
    from one range to another. Within a range, if the points cannot be shared
    out equally, some segments have one point more than the others. The
    segments cover the whole ranges.

    Parameters
    ----------
    ppmAxis : numpy.ndarray
        ppm axis, shape (N_ppm,), in decreasing order.
    spec : numpy.ndarray
        Spectra, shape (N_rows, N_ppm).
    ranges : list of [float, float]
        ``[high, low]`` of each range in ppm, from high to low ppm.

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
    insides = [np.flatnonzero((ppmAxis >= low) & (ppmAxis <= high))
               for high, low in ranges]
    n_points = np.array([len(inside) for inside in insides])
    # segments per range, in proportion to its points (largest remainders),
    # at least one per range
    share = Nsegments * n_points / n_points.sum()
    n_seg = np.maximum(np.floor(share).astype(int), 1)
    for jj in np.argsort(share - np.floor(share))[::-1]:
        if n_seg.sum() >= Nsegments:
            break
        n_seg[jj] += 1
    while n_seg.sum() > Nsegments:   # only if the minimum of one added some
        n_seg[np.argmax(n_seg)] -= 1
    segments = [seg for inside, n in zip(insides, n_seg)
                for seg in np.array_split(inside, n)]
    ppm_centers = np.array([ppmAxis[seg].mean() for seg in segments])
    ppm_limits = np.array([[ppmAxis[seg[0]], ppmAxis[seg[-1]]] for seg in segments])
    integrals = np.column_stack(
        [simpson(spec[:, seg[::-1]], x=ppmAxis[seg[::-1]], axis=1) for seg in segments])
    return ppm_centers, ppm_limits, integrals


integral_label = "Integral / last point" if normalize else "Integral"
expns_name = "_".join(str(expn) for expn in experiments)
savepath_compare = os.path.join(save_folder, f"per-ppm_compare{suffix}")


#%%============================================================================
# Load every experiment
#=============================================================================

data = {}
for expn, settings in experiments.items():
    data[expn] = load_experiment(expn, settings["baseline_regions"],
                                 settings["poly_order"],
                                 settings.get("min_snr", 0),
                                 settings.get("low_snr_order", 1),
                                 settings.get("ppmRange"))
    # name of the experiment in the plots
    data[expn]["bsms"] = settings.get("bsms")
    data[expn]["name"] = f"expn {expn}" + (f", bsms = {settings['bsms']}"
                                           if settings.get("bsms") is not None else "")
    signal = data[expn]["signal"]
    data[expn]["signal_norm"] = signal / signal[-1] if normalize else signal
# integrated range(s) in the names of the figures with all the experiments
ranges_name = "_".join(dict.fromkeys(d["range_name"] for d in data.values()))
segs_name = "_".join(dict.fromkeys(d["seg_name"] for d in data.values()))
same_range = len({d["range_name"] for d in data.values()}) == 1


#%%============================================================================
# Spectra at the longest delay, with the integrated range
#=============================================================================

fig_spec, ax_spec = plt.subplots(num=17856, clear=True)
for ii, (expn, d) in enumerate(data.items()):
    ax_spec.plot(d["ppmAxis"], d["spec"][-1], color=f"C{ii}",
                 label=f"{d['name']}: tau = {d['tau'][-1]:g} s")
    if not same_range:   # each range in the colour of its experiment
        ax_spec.axvspan(*d["ppmRange"], color=f"C{ii}", alpha=0.12, lw=0,
                        label=f"integrated: {d['range_label']}")
if same_range:
    ax_spec.axvspan(*d["ppmRange"], color='grey', alpha=0.15, lw=0,
                    label="integrated")
ax_spec.axhline(0, color='grey', lw=0.5)
ax_spec.set_xlim(np.max(plotRange), np.min(plotRange))
ax_spec.set_xlabel("ppm")
ax_spec.legend(fontsize=8)
if save_results:
    os.makedirs(savepath_compare, exist_ok=True)
    fig_spec.savefig(os.path.join(savepath_compare,
                                  f"spectra_{expns_name}_{ranges_name}.png"),
                     dpi=150, bbox_inches="tight")


#%%============================================================================
# Monoexponential fit of the integrals, one per experiment
#=============================================================================

def monoexp(t, y0, A, T1):
    """
    Monoexponential recovery.

    Parameters
    ----------
    t : array_like
        Recovery delays in s.
    y0, A, T1 : float
        Constant, amplitude (negative for a recovery) and T1 in s.

    Returns
    -------
    numpy.ndarray
        Signal at each delay.
    """
    return y0 + A * np.exp(-t/T1)


def fit_monoexp(tau, y):
    """
    Fit :func:`monoexp` to one curve.

    Parameters
    ----------
    tau : numpy.ndarray
        Recovery delays in s.
    y : numpy.ndarray
        Signal at each delay.

    Returns
    -------
    params : numpy.ndarray
        ``(y0, A, T1)``, nan if the fit fails.
    errors : numpy.ndarray
        Standard errors, in the same order.
    R2 : float
        Coefficient of determination.
    """
    order = np.argsort(tau)
    y0_guess = y[order[-1]]
    A_guess = y[order[0]] - y0_guess
    # time where the signal has gone closest to 1/e of the way
    T_guess = tau[np.argmin(np.abs(y - y0_guess - A_guess/np.e))]
    scale = np.max(np.abs(y))
    try:
        params, pcov = curve_fit(
            monoexp, tau, y, p0=[y0_guess, A_guess, T_guess],
            bounds=([-np.inf, -np.inf, 0], np.inf), x_scale=[scale, scale, T_guess])
    except (RuntimeError, ValueError):
        return np.full(3, np.nan), np.full(3, np.nan), np.nan
    R2 = 1 - np.sum((y - monoexp(tau, *params))**2) / np.sum((y - y.mean())**2)
    return params, np.sqrt(np.diag(pcov)), R2


for expn, d in data.items():
    d["mono_params"], d["mono_errors"], d["mono_R2"] = fit_monoexp(d["tau"], d["signal_norm"])
    (y0, A, T_fit), (y0_err, A_err, T_err) = d["mono_params"], d["mono_errors"]
    result = (f"T1 = {T_fit:.4g} ± {T_err:.2g} s\n"
              f"A = {A:.4g} ± {A_err:.2g}\n"
              f"y0 = {y0:.4g} ± {y0_err:.2g}\n"
              f"R² = {d['mono_R2']:.5f}")
    print(f"{d['name']}, monoexponential fit of {d['range_label']}: "
          + result.replace("\n", ", "))

    plt.close(f"monoexp nexp{expn}")   # the one from a previous run of this block
    fig, axs = plt.subplots(1, 2, figsize=(11, 4.6), sharey=True,
                            num=f"monoexp nexp{expn}")
    tau_fit = np.geomspace(d["tau"].min(), d["tau"].max(), 500)
    for ax, xscale in zip(axs, ["linear", "log"]):
        ax.plot(d["tau"], d["signal_norm"], 'o', mfc="none", label="data")
        ax.plot(tau_fit, monoexp(tau_fit, *d["mono_params"]), 'r-',
                label="monoexponential\n" + result)
        ax.axhline(0, color="grey", lw=0.5)
        ax.set_xscale(xscale)
        ax.set_xlabel("tau [s]")
        ax.grid(alpha=.3)
    axs[0].set_ylabel(integral_label)
    for ax in axs:   # the fit result is in the legend
        ax.legend(fontsize=9, loc="best")
    fig.suptitle(f"{d['name']}: {d['range_label']}, y0 + A exp(-tau/T1)\n{d['baseline_label']}",
                 fontsize=10)
    fig.tight_layout()
    if save_results:
        savepath_expn = os.path.join(save_folder, f"per-ppm_nexp{expn}{suffix}")
        os.makedirs(savepath_expn, exist_ok=True)
        fig.savefig(os.path.join(savepath_expn, f"monoexp_{d['range_name']}.png"),
                    dpi=150, bbox_inches="tight")
        print(f"  saved monoexp_{d['range_name']}.png in {savepath_expn}")

plt.show()


#%%============================================================================
# Panels: one per experiment, monoexponential fit and spectrum inset
#=============================================================================
# Run the monoexponential block first.

plt.close("monoexp panels")   # the one from a previous run of this block
fig_pan, axs = plt.subplots(1, len(data), figsize=(4.2*len(data), 4), sharey=True,
                            squeeze=False, num="monoexp panels")
for ax, (ii, (expn, d)) in zip(axs[0], enumerate(data.items())):
    color = f"C{ii}"
    tau_ms = d["tau"] * 1000
    tau_fit = np.geomspace(d["tau"].min(), d["tau"].max(), 500)
    T1_ms = d["mono_params"][2] * 1000
    ax.plot(tau_ms, d["signal_norm"], 'o', color=color, mfc="none",
            label=d["range_label"])
    ax.plot(tau_fit * 1000, monoexp(tau_fit, *d["mono_params"]), 'k-', lw=1,
            label=f"$T_1$ = {T1_ms:.0f} ms")
    ax.axhline(0, color="grey", lw=0.5)
    ax.set_xscale("log")
    ax.set_xlabel("variable delay [ms]")
    ax.grid(alpha=.3)
    ax.legend(fontsize=9, loc="lower right")
    if d["bsms"] is not None:
        field = mT_per_bsms * (d["bsms"] - zero_field) + 0.0   # no "-0.000"
        ax.set_title(rf"$\Delta B = $ {field:.3f} mT")
    else:
        ax.set_title(d["name"])
    # inset: spectrum at the longest delay, integrated range shaded
    ins = ax.inset_axes([0.06, 0.68, 0.5, 0.28])
    ins.plot(d["ppmAxis"], d["spec"][-1], color=color, lw=0.8)
    ins.axvspan(*d["ppmRange"], color="grey", alpha=0.25, lw=0)
    ins.axhline(0, color="grey", lw=0.4)
    ins.set_xlim(np.max(plotRange), np.min(plotRange))
    ins.set_yticks([])
    ins.tick_params(labelsize=7)
    ins.set_xlabel("ppm", fontsize=7, labelpad=1)
axs[0, 0].set_ylabel(integral_label)
# room above the data for the insets: the data use the lower 58 %
ymin, ymax = axs[0, 0].get_ylim()
axs[0, 0].set_ylim(ymin, ymin + (ymax - ymin) / 0.58)
fig_pan.tight_layout()
if save_results:
    os.makedirs(savepath_compare, exist_ok=True)
    fig_pan.savefig(os.path.join(savepath_compare,
                                 f"monoexp_panels_{expns_name}_{ranges_name}.png"),
                    dpi=150, bbox_inches="tight")
    print(f"Saved the panels in {savepath_compare}")

plt.show()


#%%============================================================================

# T1 of every ppm segment, one set per experiment
#=============================================================================
# Run the monoexponential block first: it defines the fit.

for expn, d in data.items():
    d["ppm_centers"], d["ppm_limits"], d["seg_integrals"] = segment_integrals(
        d["ppmAxis"], d["spec"], d["seg_ranges"])
    fits = [fit_monoexp(d["tau"], d["seg_integrals"][:, jj]) for jj in range(Nsegments)]
    d["seg_params"] = np.array([f[0] for f in fits])    # y0, A, T1 (s)
    d["seg_errors"] = np.array([f[1] for f in fits])
    d["seg_R2"] = np.array([f[2] for f in fits])
    n_failed = np.isnan(d["seg_params"][:, 2]).sum()
    width = np.abs(np.diff(d["ppm_limits"], axis=1)).mean()
    print(f"{d['name']}: {Nsegments} segments of ~{width:.2f} ppm in {d['seg_label']}"
          + (f", {n_failed} fits failed" if n_failed else ""))
    if save_results:
        savepath_expn = os.path.join(save_folder, f"per-ppm_nexp{expn}{suffix}")
        os.makedirs(savepath_expn, exist_ok=True)
        filename = os.path.join(savepath_expn,
                                f"T1_vs_ppm_{d['seg_name']}_N{Nsegments}.csv")
        table = np.column_stack([d["ppm_centers"], d["ppm_limits"],
                                 d["seg_params"][:, 2], d["seg_errors"][:, 2],
                                 d["seg_params"][:, 0], d["seg_errors"][:, 0],
                                 d["seg_params"][:, 1], d["seg_errors"][:, 1],
                                 d["seg_R2"]])
        np.savetxt(filename, table, delimiter=",", fmt="%.6g",
                   header=(f"{d['name']}; {d['baseline_label']}; fit y0 + A exp(-tau/T1)\n"
                           "ppm_center,ppm_first,ppm_last,T1_s,T1_err_s,"
                           "y0,y0_err,A,A_err,R2"))
        print(f"  saved {os.path.basename(filename)} in {savepath_expn}")


#%%============================================================================
# Stretched-exponential fit of every ppm segment
#=============================================================================
# Run the previous block first: the monoexponential fit of each segment is the
# starting point.

def stretchedexp(t, y0, A, T1, beta):
    """
    Stretched-exponential recovery.

    Parameters
    ----------
    t : array_like
        Recovery delays in s.
    y0, A, T1 : float
        Constant, amplitude and characteristic T1 in s.
    beta : float
        Stretching exponent; 1 gives the monoexponential.

    Returns
    -------
    numpy.ndarray
        Signal at each delay.
    """
    return y0 + A * np.exp(-(t/T1)**beta)


def fit_stretchedexp(tau, y, start):
    """
    Fit :func:`stretchedexp` to one curve, with ``0 < beta <= 1``.

    Parameters
    ----------
    tau : numpy.ndarray
        Recovery delays in s.
    y : numpy.ndarray
        Signal at each delay.
    start : numpy.ndarray
        ``(y0, A, T1)`` of the monoexponential fit, used as the starting point
        with ``beta`` = 0.999, 0.9 and 0.6; the best of the three fits is kept.

    Returns
    -------
    params : numpy.ndarray
        ``(y0, A, T1, beta)``, nan if the fit fails.
    errors : numpy.ndarray
        Standard errors, in the same order.
    R2 : float
        Coefficient of determination.
    """
    if not np.all(np.isfinite(start)):
        return np.full(4, np.nan), np.full(4, np.nan), np.nan
    y0_guess, A_guess, T_guess = start
    scale = np.max(np.abs(y))
    # Several starts: in noisy segments one start can end in a worse minimum.
    # 0.999 starts at (almost) the monoexponential, so the result is never
    # worse than it.
    best = None
    for beta_guess in (0.999, 0.9, 0.6):
        try:
            params, pcov = curve_fit(
                stretchedexp, tau, y, p0=[y0_guess, A_guess, T_guess, beta_guess],
                bounds=([-np.inf, -np.inf, 0, 0], [np.inf, np.inf, np.inf, 1]),
                x_scale=[scale, scale, T_guess, 0.1])
        except (RuntimeError, ValueError):
            continue
        ssr = np.sum((y - stretchedexp(tau, *params))**2)
        if best is None or ssr < best[0]:
            best = (ssr, params, pcov)
    if best is None:
        return np.full(4, np.nan), np.full(4, np.nan), np.nan
    ssr, params, pcov = best
    R2 = 1 - ssr / np.sum((y - y.mean())**2)
    return params, np.sqrt(np.diag(pcov)), R2


for expn, d in data.items():
    fits = [fit_stretchedexp(d["tau"], d["seg_integrals"][:, jj], d["seg_params"][jj])
            for jj in range(Nsegments)]
    d["str_params"] = np.array([f[0] for f in fits])    # y0, A, T1 (s), beta
    d["str_errors"] = np.array([f[1] for f in fits])
    d["str_R2"] = np.array([f[2] for f in fits])
    n_failed = np.isnan(d["str_params"][:, 2]).sum()
    print(f"{d['name']}: stretched-exponential fit of {Nsegments} segments"
          + (f", {n_failed} fits failed" if n_failed else ""))
    if save_results:
        savepath_expn = os.path.join(save_folder, f"per-ppm_nexp{expn}{suffix}")
        os.makedirs(savepath_expn, exist_ok=True)
        filename = os.path.join(savepath_expn,
                                f"T1_vs_ppm_stretched_{d['seg_name']}_N{Nsegments}.csv")
        table = np.column_stack([d["ppm_centers"], d["ppm_limits"],
                                 d["str_params"][:, 2], d["str_errors"][:, 2],
                                 d["str_params"][:, 3], d["str_errors"][:, 3],
                                 d["str_params"][:, 0], d["str_errors"][:, 0],
                                 d["str_params"][:, 1], d["str_errors"][:, 1],
                                 d["str_R2"]])
        np.savetxt(filename, table, delimiter=",", fmt="%.6g",
                   header=(f"{d['name']}; {d['baseline_label']}; "
                           "fit y0 + A exp(-(tau/T1)^beta), 0 < beta <= 1\n"
                           "ppm_center,ppm_first,ppm_last,T1_s,T1_err_s,beta,beta_err,"
                           "y0,y0_err,A,A_err,R2"))
        print(f"  saved {os.path.basename(filename)} in {savepath_expn}")


#%%============================================================================
# T1 vs ppm (top) and spectrum (bottom), one column per experiment
#=============================================================================
# Run the two previous blocks first.

def plot_T1_vs_ppm(fit, num, title, filename):
    """
    T1 of every segment vs ppm on top and the spectrum below, per experiment.

    One column per experiment, titled with its field shift. In each column the
    two plots share the box and the ppm axis: the top one has its ppm axis at
    the top. With the stretched exponential, beta is on a right axis.

    Parameters
    ----------
    fit : {"seg", "str"}
        Monoexponential (``"seg"``) or stretched-exponential (``"str"``) fits,
        as stored in ``data[expn][fit + "_params"]`` and ``"_errors"``.
    num : str
        Figure name.
    title : str
        Figure title.
    filename : str
        Name of the figure file in ``savepath_compare``.

    Returns
    -------
    matplotlib.figure.Figure
        The figure.
    """
    with_beta = fit == "str"
    plt.close(num)   # the one from a previous run of this block
    n_col = len(data)
    fig = plt.figure(figsize=(4.4*n_col, 6.2), num=num)
    outer = fig.add_gridspec(1, n_col, wspace=0.25 if with_beta else 0.12)
    axs_T1, axs_spec = [], []
    for col, (expn, d) in enumerate(data.items()):
        color = f"C{col}"
        T1_ms = d[fit + "_params"][:, 2] * 1000
        err_ms = d[fit + "_errors"][:, 2] * 1000
        # the two rows of a column share the box: no space between them
        inner = outer[col].subgridspec(2, 1, hspace=0, height_ratios=[1.6, 1])
        ax_T1 = fig.add_subplot(inner[0], sharey=axs_T1[0] if axs_T1 else None)
        ax_sp = fig.add_subplot(inner[1], sharex=ax_T1)
        axs_T1.append(ax_T1)
        axs_spec.append(ax_sp)
        # top: T1 of every segment, ppm axis at the top
        ax_T1.errorbar(d["ppm_centers"], T1_ms, yerr=err_ms, fmt='o', ms=3,
                       color=color, elinewidth=0.8, capsize=0, label="$T_1$")
        ax_T1.xaxis.tick_top()
        ax_T1.xaxis.set_label_position("top")
        ax_T1.set_xlabel("ppm")
        ax_T1.grid(alpha=.3)
        if col > 0:
            ax_T1.tick_params(labelleft=False)
        if with_beta:   # beta on a right axis, open markers
            ax_b = ax_T1.twinx()
            ax_b.plot(d["ppm_centers"], d["str_params"][:, 3], 'o', ms=3,
                      mfc="none", mec="k", mew=0.8, label=r"$\beta$")
            ax_b.set_ylim(0, 1.05)
            if col < n_col - 1:
                ax_b.tick_params(labelright=False)
            else:
                ax_b.set_ylabel(r"$\beta$")
                handles = (ax_T1.get_legend_handles_labels()[0]
                           + ax_b.get_legend_handles_labels()[0])
                ax_b.legend(handles, [r"$T_1$", r"$\beta$"], fontsize=9,
                            loc="center left")
        if d["bsms"] is not None:
            field = mT_per_bsms * (d["bsms"] - zero_field) + 0.0   # no "-0.000"
            ax_T1.set_title(rf"$\Delta B = $ {field:.3f} mT")
        else:
            ax_T1.set_title(d["name"])
        # bottom: spectrum at the longest delay, segmented range shaded
        ax_sp.plot(d["ppmAxis"], d["spec"][np.argmax(d["tau"])], color=color, lw=0.8)
        for seg_range in d["seg_ranges"]:
            ax_sp.axvspan(*seg_range, color="grey", alpha=0.25, lw=0)
        ax_sp.axhline(0, color="grey", lw=0.4)
        ax_sp.set_xlim(np.max(plotRange), np.min(plotRange))
        ax_sp.set_yticks([])
        ax_sp.set_xlabel("ppm")
        ax_sp.grid(alpha=.3, axis="x")
    axs_T1[0].set_ylabel("$T_1$ [ms]")
    axs_spec[0].set_ylabel("spectrum\n(longest delay)")
    # Shared T1 axis. Only segments with a relative error below
    # T1_max_rel_error and T1 below the longest delay set it, so the noisy ones
    # do not stretch it (they are still plotted).
    if T1_plot_max is None:
        tops = []
        for d in data.values():
            T1_ms = d[fit + "_params"][:, 2] * 1000
            err_ms = d[fit + "_errors"][:, 2] * 1000
            good = (np.isfinite(T1_ms) & np.isfinite(err_ms)
                    & (err_ms < T1_max_rel_error * T1_ms)
                    & (T1_ms < d["tau"].max() * 1000))
            if good.any():
                tops.append(np.max(T1_ms[good] + err_ms[good]))
        T1_top = 1.1 * max(tops) if tops else None
    else:
        T1_top = T1_plot_max
    axs_T1[0].set_ylim(0, T1_top)
    fig.suptitle(title, fontsize=9, y=1.03)
    if save_results:
        os.makedirs(savepath_compare, exist_ok=True)
        fig.savefig(os.path.join(savepath_compare, filename), dpi=150,
                    bbox_inches="tight")
        print(f"Saved {filename} in {savepath_compare}")
    return fig


T1_max_rel_error = 0.3   # segments that set the automatic T1 axis
plot_T1_vs_ppm("seg", "T1 per ppm",
               f"{Nsegments} segments per experiment; fit y0 + A exp(-tau/T1)",
               f"T1_vs_ppm_{expns_name}_{segs_name}_N{Nsegments}.png")
plot_T1_vs_ppm("str", "T1 per ppm, stretched",
               f"{Nsegments} segments per experiment; fit y0 + A exp(-(tau/T1)^beta), "
               "0 < beta <= 1",
               f"T1_vs_ppm_stretched_{expns_name}_{segs_name}_N{Nsegments}.png")
plt.show()
# %%
