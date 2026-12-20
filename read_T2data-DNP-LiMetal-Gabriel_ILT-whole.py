# -*- coding: utf-8 -*-
"""
ILT (T2 distribution) of one whole ppm range, for several T2 (Hahn echo) pseudo-2D.

T2 version of ``read_T1data-DNP-LiMetal-Gabriel_ILT-whole.py``: every spectrum
is integrated over ``ppmRange`` and a single ILT is done of those integrals.
Each experiment in ``experiments`` is loaded with its own baseline correction
and delay list (the total echo time), and gets its own ILT. Times are in ms.

The integrals are described as a non-negative distribution of T2,
``signal(tau) = sum_j S_j exp(-tau/T2_j)``, with Tikhonov regularisation
``alpha``. The kernel has no offset, so the signal must go to zero at long
echo times: correct the baseline first, with
``read_T2data-DNP-LiMetal-Gabriel-whole_baseline.py``.

Output (if ``save_ilt``)
------------------------
In ``ILT-whole_nexp<expn>[_baseline]``, one folder per experiment:

- ``ILT_<range>ppm.png``: data and fit, residuals and T2 distribution, with
  two .dat files (distribution and fit).
- ``monoexp_<range>ppm.png``: the same integrals with a monoexponential fit,
  ``y0 + A exp(-tau/T2)``, and its result.
- ``stretchedexp_<range>ppm.png``: the same with a stretched-exponential fit,
  ``y0 + A exp(-(tau/T2)^beta)`` with ``0 < beta <= 1``, and its result.

In ``ILT-whole_compare[_baseline]``, for all the experiments together:

- ``spectra_<expns>_<range>ppm.png``: spectrum at the shortest echo time of
  each experiment, with the integrated range shaded.
- ``ILT_<expns>_<range>ppm.png``: integrals vs echo time and T2 distributions.

With ``normalize``, the integrals are divided by their value at the shortest
echo time, so everything is relative to the first point.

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
save_folder = rf"{HOME}\Gabriel\Analysis\2026-08_staticDNP\cell46_5.2W\T2"
save_ilt = True
plotRange = [300, -100]   # spectrum figure only
ppmRange = [260, 100]    # integrated as a whole for the ILT
#- - - - ILT - - - - -
# Regularisation. Too small splits one broad peak into false narrow ones; too
# large broadens and merges real ones, and the residuals grow above the noise.
alpha = 1e-3
Nilt = 256               # points of the T2 distribution
T2_range = (1e-2, 10)    # ms. T2 above the longest echo time is poorly defined
# Divide the integrals of each experiment by their value at the shortest echo
# time before the ILT, so the curves, fits and distributions (and the .dat files)
# are relative to the first point. The ILT does not depend on this scale.
normalize = True
#- - - - baseline - - - - -
# Subtract a polynomial baseline from every row before anything else. Check the
# regions and order of each experiment with
# read_T2data-DNP-LiMetal-Gabriel-whole_baseline.py first.
use_baseline = True
# One entry per experiment, with its own baseline:
#   baseline_regions: signal-free regions in ppm
#   poly_order: polynomial order
#   min_snr, low_snr_order (optional): rows with SNR < min_snr use low_snr_order
#   (as in read_T1data-DNP-LiMetal-bistable_baseline.py). Default 0: no threshold.
#   title (optional): shown next to the experiment number in the plots
experiments = {
     20999: dict(baseline_regions=[[500, 350], [-100, -250]], poly_order=3, title="bsms = -3300"),
     26999: dict(baseline_regions=[[1100, 500], [-200, -800]], poly_order=7, title="bsms = -2250"),
     30999: dict(baseline_regions=[[600, 350], [-100, -250]], poly_order=2, title="bsms = 9999"),
}
suffix = "_baseline" if use_baseline else ""   # keep the results without correction


#%%============================================================================
# Functions
#=============================================================================

def load_experiment(expn, regions, order, min_snr=0, low_snr_order=1):
    """
    Load one experiment, correct its baseline and integrate over ``ppmRange``.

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
        ``ppmAxis``, ``spec`` (real part, one row per delay), ``tau`` (ms),
        ``signal`` (integral of each row over ``ppmRange``) and
        ``baseline_label``.
    """
    datos = DatosProcesadosT1(rf"{data_folder}\{expn}/")
    ppmAxis = datos.espectro.ppmAxis
    tau = datos.tau   # ms
    # SI(F1) can be larger than the number of delays: drop the empty rows
    spec = datos.espectro.real[:len(tau)]
    if use_baseline:
        # On the whole spectrum. Real part only: the imaginary part is not
        # used for T2. bsms = 0: every row is at the same field.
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
    # Integral of every spectrum over ppmRange (positive for positive signal)
    inside = (ppmAxis >= min(ppmRange)) & (ppmAxis <= max(ppmRange))
    signal = simpson(spec[:, inside][:, ::-1], x=ppmAxis[inside][::-1], axis=1)
    return dict(ppmAxis=ppmAxis, spec=spec, tau=tau, signal=signal,
                baseline_label=label)


def T2_kernel(t, T2):
    """
    Echo-decay kernel.

    Parameters
    ----------
    t : float
        Echo time in ms.
    T2 : float or numpy.ndarray
        Relaxation time in ms.

    Returns
    -------
    float or numpy.ndarray
        Remaining fraction of the signal.
    """
    return np.exp(-t/T2)


integral_label = "Integral / first point" if normalize else "Integral"
range_name = f"{max(ppmRange):g}_to_{min(ppmRange):g}ppm"
range_label = f"{max(ppmRange):g} to {min(ppmRange):g} ppm"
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
                                 settings.get("low_snr_order", 1))
    # name of the experiment in the plots
    data[expn]["name"] = f"expn {expn}" + (f", {settings['title']}" if settings.get("title") else "")


#%%============================================================================
# Spectra at the shortest echo time, with the integrated range
#=============================================================================

fig_spec, ax_spec = plt.subplots(num=17856, clear=True)
for expn, d in data.items():
    ax_spec.plot(d["ppmAxis"], d["spec"][0],
                 label=f"{d['name']}: echo time = {d['tau'][0]:g} ms")
ax_spec.axvspan(min(ppmRange), max(ppmRange), color='grey', alpha=0.15, lw=0,
                label="integrated")
ax_spec.axhline(0, color='grey', lw=0.5)
ax_spec.set_xlim(np.max(plotRange), np.min(plotRange))
ax_spec.set_xlabel("ppm")
ax_spec.legend(fontsize=8)
if save_ilt:
    os.makedirs(savepath_compare, exist_ok=True)
    fig_spec.savefig(os.path.join(savepath_compare,
                                  f"spectra_{expns_name}_{range_name}.png"),
                     dpi=150, bbox_inches="tight")


#%%============================================================================
# ILT of the whole range, one per experiment
#=============================================================================

for expn, d in data.items():
    d["signal_ilt"] = d["signal"] / d["signal"][0] if normalize else d["signal"]
    savepath_ilt = os.path.join(save_folder, f"ILT-whole_nexp{expn}{suffix}")
    # ILT joins path and name directly, so the path must end with a separator
    savepath_files = None
    if save_ilt:
        os.makedirs(savepath_ilt, exist_ok=True)
        savepath_files = os.path.join(savepath_ilt, "")
    labels = {'xdata': 'echo time [ms]', 'ydata': integral_label, 'xilt': 'T2 [ms]',
              'yres': 'Residuals',
              'titulo': f"{d['name']}: {range_label}, alpha = {alpha:g}"}
    plt.close(f"ILT nexp{expn}")   # the one from a previous run of this block
    # ILT changes the global font size and prints every 1000 iterations
    with plt.rc_context(), contextlib.redirect_stdout(io.StringIO()):
        ilt = ILT(alpha=alpha, rango=T2_range, kernel=T2_kernel, Nilt=Nilt,
                  figure=f"ILT nexp{expn}", labels=labels, savepath=savepath_files)
        ilt.DoTheStuff(d["signal_ilt"], d["tau"], muestra=f"ILT_{range_name}")
    d["T2_axis"], d["T2_distribution"] = ilt.xilt, ilt.yilt
    d["signal_fit"], d["R2"] = ilt.yfit, ilt.r_squared
    print(f"expn {expn}, ILT of {range_label}: R² = {ilt.r_squared:.5f}")
    if save_ilt:
        print(f"  saved ILT_{range_name}.png and .dat files in {savepath_ilt}")

plt.show()


#%%============================================================================
# All the experiments: integrals and T2 distributions
#=============================================================================

plt.close("ILT compare")   # the one from a previous run of this block
fig_cmp, (ax_sig, ax_dist) = plt.subplots(1, 2, figsize=(12, 5), num="ILT compare")
for ii, (expn, d) in enumerate(data.items()):
    color = f"C{ii}"
    ax_sig.plot(d["tau"], d["signal_ilt"], 'o', color=color, mfc="none",
                label=d["name"])
    ax_sig.plot(d["tau"], d["signal_fit"], '-', color=color, lw=1)
    ax_dist.plot(d["T2_axis"], d["T2_distribution"], '-', color=color, lw=2,
                 label=f"{d['name']}: R² = {d['R2']:.4f}")
    ax_dist.axvline(d["tau"].max(), color=color, ls='--', lw=0.8)
ax_sig.set_xscale('log')
ax_sig.set_xlabel("echo time [ms]")
ax_sig.set_ylabel(integral_label)
ax_sig.legend(fontsize=8)
ax_dist.set_xscale('log')
ax_dist.set_xlabel("T2 [ms]")
ax_dist.set_ylabel("Distribution" + (" (integral / first point)" if normalize else ""))
ax_dist.legend(fontsize=8)
for ax in (ax_sig, ax_dist):
    ax.grid(alpha=.3)
fig_cmp.suptitle(f"{range_label}, ILT alpha = {alpha:g}; lines: fits; "
                 f"dashed: longest echo time\n"
                 + "\n".join(f"{d['name']}: {d['baseline_label']}"
                             for expn, d in data.items()), fontsize=9)
fig_cmp.tight_layout()
if save_ilt:
    fig_cmp.savefig(os.path.join(savepath_compare,
                                 f"ILT_{expns_name}_{range_name}.png"),
                    dpi=150, bbox_inches="tight")
    print(f"Saved the comparison in {savepath_compare}")

plt.show()


#%%============================================================================
# Monoexponential fit of the integrals, one per experiment
#=============================================================================

def monoexp(t, y0, A, T2):
    """
    Monoexponential decay.

    Parameters
    ----------
    t : array_like
        Echo times in ms.
    y0, A, T2 : float
        Constant, amplitude (positive for a decay) and T2 in ms.

    Returns
    -------
    numpy.ndarray
        Signal at each echo time.
    """
    return y0 + A * np.exp(-t/T2)


def fit_monoexp(tau, y):
    """
    Fit :func:`monoexp` to one curve.

    Parameters
    ----------
    tau : numpy.ndarray
        Echo times in ms.
    y : numpy.ndarray
        Signal at each echo time.

    Returns
    -------
    params : numpy.ndarray
        ``(y0, A, T2)``, nan if the fit fails.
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
    result = (f"T2 = {T_fit:.4g} ± {T_err:.2g} ms\n"
              f"A = {A:.4g} ± {A_err:.2g}\n"
              f"y0 = {y0:.4g} ± {y0_err:.2g}\n"
              f"R² = {d['mono_R2']:.5f}")
    print(f"{d['name']}, monoexponential fit of {range_label}: "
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
        ax.set_xlabel("echo time [ms]")
        ax.grid(alpha=.3)
    axs[0].set_ylabel(integral_label)
    for ax in axs:   # the fit result is in the legend
        ax.legend(fontsize=9, loc="best")
    fig.suptitle(f"{d['name']}: {range_label}, y0 + A exp(-tau/T2)\n{d['baseline_label']}",
                 fontsize=10)
    fig.tight_layout()
    if save_ilt:
        savepath_ilt = os.path.join(save_folder, f"ILT-whole_nexp{expn}{suffix}")
        os.makedirs(savepath_ilt, exist_ok=True)
        fig.savefig(os.path.join(savepath_ilt, f"monoexp_{range_name}.png"),
                    dpi=150, bbox_inches="tight")
        print(f"  saved monoexp_{range_name}.png in {savepath_ilt}")

plt.show()


#%%============================================================================
# Stretched-exponential fit of the integrals, one per experiment
#=============================================================================
# Run the monoexponential block first: its result is the starting point.

def stretchedexp(t, y0, A, T2, beta):
    """
    Stretched-exponential decay.

    Parameters
    ----------
    t : array_like
        Echo times in ms.
    y0, A, T2 : float
        Constant, amplitude and characteristic T2 in ms.
    beta : float
        Stretching exponent; 1 gives the monoexponential.

    Returns
    -------
    numpy.ndarray
        Signal at each echo time.
    """
    return y0 + A * np.exp(-(t/T2)**beta)


def fit_stretchedexp(tau, y, start):
    """
    Fit :func:`stretchedexp` to one curve, with ``0 < beta <= 1``.

    Parameters
    ----------
    tau : numpy.ndarray
        Echo times in ms.
    y : numpy.ndarray
        Signal at each echo time.
    start : numpy.ndarray
        ``(y0, A, T2)`` of the monoexponential fit, used as the starting point
        with ``beta = 0.9``.

    Returns
    -------
    params : numpy.ndarray
        ``(y0, A, T2, beta)``, nan if the fit fails.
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
    result = (f"T2 = {T_fit:.4g} ± {T_err:.2g} ms\n"
              f"beta = {beta:.3g} ± {beta_err:.2g}\n"
              f"A = {A:.4g} ± {A_err:.2g}\n"
              f"y0 = {y0:.4g} ± {y0_err:.2g}\n"
              f"R² = {d['stretched_R2']:.5f}")
    print(f"{d['name']}, stretched-exponential fit of {range_label}: "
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
        ax.set_xlabel("echo time [ms]")
        ax.grid(alpha=.3)
    axs[0].set_ylabel(integral_label)
    for ax in axs:   # the fit result is in the legend
        ax.legend(fontsize=9, loc="best")
    fig.suptitle(f"{d['name']}: {range_label}, y0 + A exp(-(tau/T2)^beta), 0 < beta <= 1\n"
                 f"{d['baseline_label']}", fontsize=10)
    fig.tight_layout()
    if save_ilt:
        savepath_ilt = os.path.join(save_folder, f"ILT-whole_nexp{expn}{suffix}")
        os.makedirs(savepath_ilt, exist_ok=True)
        fig.savefig(os.path.join(savepath_ilt, f"stretchedexp_{range_name}.png"),
                    dpi=150, bbox_inches="tight")
        print(f"  saved stretchedexp_{range_name}.png in {savepath_ilt}")

plt.show()
# %%
