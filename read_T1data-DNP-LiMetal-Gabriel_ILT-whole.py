# -*- coding: utf-8 -*-
"""
ILT (T1 distribution) of one whole ppm range, for several T1 pseudo-2D.

Copy of ``read_T1data-DNP-LiMetal-Gabriel_ILT.py`` that, instead of one ILT
per ppm segment, integrates every spectrum over ``ppmRange`` and does a single
ILT of those integrals. Each experiment in ``experiments`` is loaded with its
own baseline correction and delay list, and gets its own ILT. An experiment
can change one or both limits of ``ppmRange`` with its own ``ppmRange`` entry.

The integrals are described as a non-negative distribution of T1,
``signal(tau) = sum_j S_j (1 - exp(-tau/T1_j))``, with Tikhonov
regularisation ``alpha``. The kernel has no offset, so the signal must go to
zero at short tau: correct the baseline first.

Output (if ``save_ilt``)
------------------------
In ``ILT-whole_nexp<expn>[_baseline]``, one folder per experiment:

- ``ILT_<range>ppm.png``: data and fit, residuals and T1 distribution, with
  two .dat files (distribution and fit).
- ``monoexp_<range>ppm.png``: the same integrals with a monoexponential fit,
  ``y0 + A exp(-tau/T1)``, and its result.
- ``stretchedexp_<range>ppm.png``: the same with a stretched-exponential fit,
  ``y0 + A exp(-(tau/T1)^beta)`` with ``0 < beta <= 1``, and its result.

In ``ILT-whole_compare[_baseline]``, for all the experiments together:

- ``spectra_<expns>_<range>ppm.png``: spectrum at the longest delay of each
  experiment, with the integrated range shaded.
- ``ILT_<expns>_<range>ppm.png``: integrals vs tau and T1 distributions.
- ``monoexp_panels_<expns>_<range>ppm.png``: one panel per experiment, titled
  with its field shift ``Delta B = mT_per_bsms * (bsms - zero_field)``: integrals vs delay
  (log scale) with the monoexponential fit, and an inset of the spectrum at
  the longest delay with the integrated range shaded.

``<range>`` is the integrated range; if the experiments use different ranges,
all of them are in the name.

With ``normalize``, the integrals are divided by their value at the longest
delay, so everything is relative to the last point.

@author: Santi
"""
import contextlib
import io
import os

from paths import NMRDATA, HOME
import matplotlib.pyplot as plt
import numpy as np
from scipy.integrate import simpson
from scipy.optimize import curve_fit
from Datos import *
from Laplace import ILT
from kpopt_baseline import baseline_correct_rows_snr

#%%============================================================================
# Settings
#=============================================================================

data_folder = rf"{NMRDATA}\400dnp\2026-08-26_1.3mm_Gabriel_gf410_46"
save_folder = rf"{HOME}\Gabriel\Analysis\2026-08_staticDNP\cell46_5.2W\T1"
save_ilt = True
plotRange = [300, -100]   # spectrum figure only
ppmRange = [300, 50]    # integrated as a whole for the ILT
# field shift per BSMS unit (mT), for the panels figure; as in
# Gabriel/Analysis/2026-08_staticDNP/plot_comparison*.py
mT_per_bsms = (-1.1665e-2*1e-6*9.42)*1e3
zero_field = -1950       # BSMS value where Delta B = 0 (bsmsofmaxheight at 5.2 W)
#- - - - ILT - - - - -
# Regularisation. Too small splits one broad peak into false narrow ones; too
# large broadens and merges real ones, and the residuals grow above the noise.
alpha = 1e-2
Nilt = 256               # points of the T1 distribution
T1_range = (1e-2, 10)    # s. T1 above the longest delay is poorly defined
# Divide the integrals of each experiment by their value at the longest delay
# before the ILT, so the curves, fits and distributions (and the .dat files)
# are relative to the last point. The ILT does not depend on this scale.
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
#   plots and used for the field shift in the panels figure
#   ppmRange (optional): integration range of this experiment instead of the
#   global ppmRange. None: the global one; [None, x]: changes the right (low
#   ppm) limit; [x, None]: changes the left (high ppm) limit; [x, y]: both.
experiments = {
    29888: dict(baseline_regions=[[700, 400], [-200, -500]], poly_order=0, bsms=9999, ppmRange=[None, 200]),#None),
    27887: dict(baseline_regions=[[800, 500], [-250, -500]], poly_order=2, bsms=zero_field, ppmRange=None), # I know it's actually -2250, but it's better to show as zero to make it nicer for the story
    19887: dict(baseline_regions=[[800, 500], [-250, -500]], poly_order=3, bsms=-3300, ppmRange=None),
}
suffix = "_baseline" if use_baseline else ""   # keep the results without correction


#%%============================================================================
# Functions
#=============================================================================

def integration_range(override=None):
    """
    Integration range of one experiment.

    Parameters
    ----------
    override : None or [float or None, float or None], optional
        None: the global ``ppmRange``. Otherwise ``[left, right]`` in ppm,
        where a None keeps that limit of ``ppmRange`` (left: high ppm, right:
        low ppm).

    Returns
    -------
    list of float
        ``[high, low]`` in ppm.
    """
    high, low = max(ppmRange), min(ppmRange)
    if override is None:
        return [high, low]
    left, right = override
    left = high if left is None else left
    right = low if right is None else right
    return [max(left, right), min(left, right)]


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
        Integration range, see :func:`integration_range`. None: ``ppmRange``.

    Returns
    -------
    dict
        ``ppmAxis``, ``spec`` (real part, one row per delay), ``tau`` (s),
        ``ppmRange`` (``[high, low]``), ``signal`` (integral of each row over
        it), ``range_label``, ``range_name`` and ``baseline_label``.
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
    # Integral of every spectrum over its range (positive for positive signal)
    high, low = integration_range(ppm_range)
    inside = (ppmAxis >= low) & (ppmAxis <= high)
    signal = simpson(spec[:, inside][:, ::-1], x=ppmAxis[inside][::-1], axis=1)
    return dict(ppmAxis=ppmAxis, spec=spec, tau=tau, ppmRange=[high, low],
                signal=signal, range_label=f"{high:g} to {low:g} ppm",
                range_name=f"{high:g}_to_{low:g}ppm", baseline_label=label)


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


integral_label = "Integral / last point" if normalize else "Integral"
expns_name = "_".join(str(expn) for expn in experiments)
savepath_compare = os.path.join(save_folder, f"ILT-whole_compare{suffix}")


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
# integrated range(s) in the names of the figures with all the experiments
ranges_name = "_".join(dict.fromkeys(d["range_name"] for d in data.values()))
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
if save_ilt:
    os.makedirs(savepath_compare, exist_ok=True)
    fig_spec.savefig(os.path.join(savepath_compare,
                                  f"spectra_{expns_name}_{ranges_name}.png"),
                     dpi=150, bbox_inches="tight")


#%%============================================================================
# ILT of the whole range, one per experiment
#=============================================================================

for expn, d in data.items():
    d["signal_ilt"] = d["signal"] / d["signal"][-1] if normalize else d["signal"]
    savepath_ilt = os.path.join(save_folder, f"ILT-whole_nexp{expn}{suffix}")
    # ILT joins path and name directly, so the path must end with a separator
    savepath_files = None
    if save_ilt:
        os.makedirs(savepath_ilt, exist_ok=True)
        savepath_files = os.path.join(savepath_ilt, "")
    labels = {'xdata': 'tau [s]', 'ydata': integral_label, 'xilt': 'T1 [s]',
              'yres': 'Residuals',
              'titulo': f"{d['name']}: {d['range_label']}, alpha = {alpha:g}"}
    plt.close(f"ILT nexp{expn}")   # the one from a previous run of this block
    # ILT changes the global font size and prints every 1000 iterations
    with plt.rc_context(), contextlib.redirect_stdout(io.StringIO()):
        ilt = ILT(alpha=alpha, rango=T1_range, kernel=T1_kernel, Nilt=Nilt,
                  figure=f"ILT nexp{expn}", labels=labels, savepath=savepath_files)
        ilt.DoTheStuff(d["signal_ilt"], d["tau"], muestra=f"ILT_{d['range_name']}")
    d["T1_axis"], d["T1_distribution"] = ilt.xilt, ilt.yilt
    d["signal_fit"], d["R2"] = ilt.yfit, ilt.r_squared
    print(f"expn {expn}, ILT of {d['range_label']}: R² = {ilt.r_squared:.5f}")
    if save_ilt:
        print(f"  saved ILT_{d['range_name']}.png and .dat files in {savepath_ilt}")

plt.show()


#%%============================================================================
# All the experiments: integrals and T1 distributions
#=============================================================================

plt.close("ILT compare")   # the one from a previous run of this block
fig_cmp, (ax_sig, ax_dist) = plt.subplots(1, 2, figsize=(12, 5), num="ILT compare")
for ii, (expn, d) in enumerate(data.items()):
    color = f"C{ii}"
    ax_sig.plot(d["tau"], d["signal_ilt"], 'o', color=color, mfc="none",
                label=d["name"])
    ax_sig.plot(d["tau"], d["signal_fit"], '-', color=color, lw=1)
    ax_dist.plot(d["T1_axis"], d["T1_distribution"], '-', color=color, lw=2,
                 label=f"{d['name']}: R² = {d['R2']:.4f}")
    ax_dist.axvline(d["tau"].max(), color=color, ls='--', lw=0.8)
ax_sig.set_xscale('log')
ax_sig.set_xlabel("tau [s]")
ax_sig.set_ylabel(integral_label)
ax_sig.legend(fontsize=8)
ax_dist.set_xscale('log')
ax_dist.set_xlabel("T1 [s]")
ax_dist.set_ylabel("Distribution" + (" (integral / last point)" if normalize else ""))
ax_dist.legend(fontsize=8)
for ax in (ax_sig, ax_dist):
    ax.grid(alpha=.3)
fig_cmp.suptitle(f"ILT alpha = {alpha:g}; lines: fits; dashed: longest delay\n"
                 + "\n".join(f"{d['name']}: {d['range_label']}, {d['baseline_label']}"
                             for expn, d in data.items()), fontsize=9)
fig_cmp.tight_layout()
if save_ilt:
    fig_cmp.savefig(os.path.join(savepath_compare,
                                 f"ILT_{expns_name}_{ranges_name}.png"),
                    dpi=150, bbox_inches="tight")
    print(f"Saved the comparison in {savepath_compare}")

plt.show()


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
    d["mono_params"], d["mono_errors"], d["mono_R2"] = fit_monoexp(d["tau"], d["signal_ilt"])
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
        ax.plot(d["tau"], d["signal_ilt"], 'o', mfc="none", label="data")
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
    if save_ilt:
        savepath_ilt = os.path.join(save_folder, f"ILT-whole_nexp{expn}{suffix}")
        os.makedirs(savepath_ilt, exist_ok=True)
        fig.savefig(os.path.join(savepath_ilt, f"monoexp_{d['range_name']}.png"),
                    dpi=150, bbox_inches="tight")
        print(f"  saved monoexp_{d['range_name']}.png in {savepath_ilt}")

plt.show()


#%%============================================================================
# Stretched-exponential fit of the integrals, one per experiment
#=============================================================================
# Run the monoexponential block first: its result is the starting point.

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
        with ``beta = 0.9``.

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
    try:
        params, pcov = curve_fit(
            stretchedexp, tau, y, p0=[y0_guess, A_guess, T_guess, 0.9],
            bounds=([-np.inf, -np.inf, 0, 0], [np.inf, np.inf, np.inf, 1]),
            x_scale=[scale, scale, T_guess, 0.1])
    except (RuntimeError, ValueError):
        return np.full(4, np.nan), np.full(4, np.nan), np.nan
    R2 = 1 - np.sum((y - stretchedexp(tau, *params))**2) / np.sum((y - y.mean())**2)
    return params, np.sqrt(np.diag(pcov)), R2


for expn, d in data.items():
    d["stretched_params"], d["stretched_errors"], d["stretched_R2"] = fit_stretchedexp(
        d["tau"], d["signal_ilt"], d["mono_params"])
    (y0, A, T_fit, beta), (y0_err, A_err, T_err, beta_err) = (d["stretched_params"],
                                                              d["stretched_errors"])
    result = (f"T1 = {T_fit:.4g} ± {T_err:.2g} s\n"
              f"beta = {beta:.3g} ± {beta_err:.2g}\n"
              f"A = {A:.4g} ± {A_err:.2g}\n"
              f"y0 = {y0:.4g} ± {y0_err:.2g}\n"
              f"R² = {d['stretched_R2']:.5f}")
    print(f"{d['name']}, stretched-exponential fit of {d['range_label']}: "
          + result.replace("\n", ", "))

    plt.close(f"stretchedexp nexp{expn}")   # the one from a previous run of this block
    fig, axs = plt.subplots(1, 2, figsize=(11, 4.6), sharey=True,
                            num=f"stretchedexp nexp{expn}")
    tau_fit = np.geomspace(d["tau"].min(), d["tau"].max(), 500)
    for ax, xscale in zip(axs, ["linear", "log"]):
        ax.plot(d["tau"], d["signal_ilt"], 'o', mfc="none", label="data")
        ax.plot(tau_fit, stretchedexp(tau_fit, *d["stretched_params"]), 'r-',
                label="stretched exponential\n" + result)
        ax.axhline(0, color="grey", lw=0.5)
        ax.set_xscale(xscale)
        ax.set_xlabel("tau [s]")
        ax.grid(alpha=.3)
    axs[0].set_ylabel(integral_label)
    for ax in axs:   # the fit result is in the legend
        ax.legend(fontsize=9, loc="best")
    fig.suptitle(f"{d['name']}: {d['range_label']}, y0 + A exp(-(tau/T1)^beta), 0 < beta <= 1\n"
                 f"{d['baseline_label']}", fontsize=10)
    fig.tight_layout()
    if save_ilt:
        savepath_ilt = os.path.join(save_folder, f"ILT-whole_nexp{expn}{suffix}")
        os.makedirs(savepath_ilt, exist_ok=True)
        fig.savefig(os.path.join(savepath_ilt, f"stretchedexp_{d['range_name']}.png"),
                    dpi=150, bbox_inches="tight")
        print(f"  saved stretchedexp_{d['range_name']}.png in {savepath_ilt}")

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
    ax.plot(tau_ms, d["signal_ilt"], 'o', color=color, mfc="none",
            label=d["range_label"])
    ax.plot(tau_fit * 1000, monoexp(tau_fit, *d["mono_params"]), 'k-', lw=1,
            label=f"$T_1$ = {T1_ms:.0f} ms")
    ax.axhline(0, color="grey", lw=0.5)
    ax.set_xscale("log")
    ax.set_xlabel("variable delay [ms]")
    ax.grid(alpha=.3)
    ax.legend(fontsize=9, loc="lower right")
    if d["bsms"] is not None:
        field = mT_per_bsms * (d["bsms"] - zero_field)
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
if save_ilt:
    os.makedirs(savepath_compare, exist_ok=True)
    fig_pan.savefig(os.path.join(savepath_compare,
                                 f"monoexp_panels_{expns_name}_{ranges_name}.png"),
                    dpi=150, bbox_inches="tight")
    print(f"Saved the panels in {savepath_compare}")

plt.show()
# %%
