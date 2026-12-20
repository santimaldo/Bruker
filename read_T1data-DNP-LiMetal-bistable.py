# -*- coding: utf-8 -*-
"""
T1 vs ppm from a saturation-recovery pseudo-2D: bistable sample.

The spectra are divided in ppm segments, and the recovery of each one is
fitted with one and two exponentials.

To change dataset, set ``dataset`` in the first block and run the whole file.
To add one, add an entry to ``datasets`` with only the settings that differ
from ``defaults``.

Same processing as ``read_T1data-DNP-LiMetal-Gabriel.py``.

@author: Santi
"""
import os

from paths import NMRDATA, HOME
import matplotlib.pyplot as plt
from matplotlib.gridspec import GridSpec
import numpy as np
from scipy.optimize import curve_fit
from Datos import *
from kpopt_baseline import baseline_correct_rows_snr

#%%============================================================================
# Settings
#=============================================================================

dataset = 252999    # which dataset to process: a key of datasets, or any expn

save_figs = True   # summary figures
save_fits = True   # one figure per ppm segment with its T1 fit (slower)

# Used by every dataset, unless its entry in datasets says otherwise
defaults = dict(
    #- - - - paths - - - - -
    data_folder=rf"{NMRDATA}\400dnp\2026-09-10_3.2mm_LiMetal_LiF_RC1",
    # the figures go to a subfolder of this one, nexp<expn>
    save_folder=rf"{HOME}\LiMetal\DNP\analysis\2026-09_Limetal_LiF\0kHz\T1",
    #- - - - ppm segments - - - - -
    plotRange=[270, -10],
    Nsegments=50,
    #- - - - baseline - - - - -
    # Subtract a polynomial baseline from every row before anything else. Check the
    # regions and order with read_T1data-DNP-LiMetal-bistable_baseline.py first.
    use_baseline=True,
    baseline_regions=[[1000, 650], [-300, -550]],   # signal-free regions in ppm
    poly_order=4,
    # The order is chosen for each row: if the SNR in the fit regions (rms of the
    # fitted baseline / rms of the residuals) is below min_snr, use low_snr_order
    min_snr=1,          # 0: poly_order in every row
    low_snr_order=1,
    #- - - - mono or biexponential - - - - -
    # The biexponential fit replaces the monoexponential one in a segment only if
    # all of these hold (see choose_model)
    min_dAICc=10,       # AICc(mono) - AICc(bi): how much better the biexponential is
    min_fraction=0.1,   # smallest amplitude fraction of either component
    min_T1_ratio=3,     # T1 long / T1 short
    max_T1_long=None,   # s. None: the longest delay
    #- - - - Korringa - - - - -
    minppm=50,          # lowest ppm in the temperature plot
)

# One entry per dataset, with only what differs from defaults. The key is the
# expn. If two samples share an expn, use a name as key and give expn inside.
datasets = {
    253: dict(),
    # Examples:
    # 12345: dict(plotRange=[300, -50], poly_order=3),
    # "other_sample": dict(
    #     expn=12345,
    #     data_folder=rf"{NMRDATA}\400dnp\<sample folder>",
    #     save_folder=rf"{HOME}\LiMetal\DNP\analysis\<analysis folder>\T1",
    # ),
}


#%%============================================================================
# Functions
#=============================================================================

def get_settings(dataset):
    """
    Settings of one dataset: ``defaults`` updated with its ``datasets`` entry.

    Parameters
    ----------
    dataset : int or str
        Key of ``datasets``. An expn that is not there uses only ``defaults``.

    Returns
    -------
    dict
        Every key of ``defaults``, plus ``expn``.

    Raises
    ------
    KeyError
        If a name is not in ``datasets``, or if an entry has a setting that
        does not exist in ``defaults`` (for example, a typo).
    """
    if dataset not in datasets and isinstance(dataset, str):
        raise KeyError(f"{dataset!r} is not in datasets: {list(datasets)}")
    changes = datasets.get(dataset, {})
    unknown = set(changes) - set(defaults) - {"expn"}
    if unknown:
        raise KeyError(f"unknown settings in dataset {dataset!r}: {sorted(unknown)}")
    settings = {**defaults, "expn": dataset, **changes}
    if isinstance(settings["expn"], str):
        raise KeyError(f"dataset {dataset!r} needs its expn")

    print(f"Dataset {dataset!r}, expn {settings['expn']}"
          + ("" if dataset in datasets else " (not in datasets: using defaults)"))
    for name, value in changes.items():
        print(f"  {name} = {value}")
    return settings


def save_figure(fig, name):
    """
    Save a figure as ``<savepath>/<name><save_suffix>.png`` if ``save_figs``.

    Parameters
    ----------
    fig : matplotlib.figure.Figure
        Figure to save.
    name : str
        File name, without suffix or extension.
    """
    if save_figs:
        os.makedirs(savepath, exist_ok=True)
        fig.savefig(os.path.join(savepath, f"{name}{save_suffix}.png"),
                    dpi=150, bbox_inches="tight")


# funcion de decaimiento
def T1fit(t, y0, A, T1):
    return y0 + A * np.exp(-t/T1)


def T1fit_bi(t, y0, A_short, T1_short, A_long, T1_long):
    """
    Biexponential recovery.

    Parameters
    ----------
    t : array_like
        Recovery delays in s.
    y0 : float
        Signal at full recovery.
    A_short, A_long : float
        Amplitudes of the two components (negative for a recovery).
    T1_short, T1_long : float
        Relaxation times in s.

    Returns
    -------
    numpy.ndarray
        Signal at each delay.
    """
    return y0 + A_short * np.exp(-t/T1_short) + A_long * np.exp(-t/T1_long)


def fit_biexponential(tau, ydata):
    """
    Fit :func:`T1fit_bi` from several starting T1 pairs and keep the best fit.

    Parameters
    ----------
    tau : numpy.ndarray
        Recovery delays in s.
    ydata : numpy.ndarray
        Signal at each delay.

    Returns
    -------
    params : numpy.ndarray
        ``(y0, A_short, T1_short, A_long, T1_long)``, nan if every start fails.
    errors : numpy.ndarray
        Standard errors, in the same order.
    """
    params, errors = np.full(5, np.nan), np.full(5, np.nan)
    scale = np.max(np.abs(ydata))
    y = ydata / scale
    T1_min, T1_max = tau.min() / 2, 25 * tau.max()
    bounds = ([-np.inf, -np.inf, T1_min, -np.inf, T1_min],
              [np.inf, np.inf, T1_max, np.inf, T1_max])
    best = np.inf

    for T1_a in tau.max() * np.array([0.0125, 0.04, 0.08]):
        for T1_b in tau.max() * np.array([0.125, 0.4, 1]):
            # For fixed T1s the amplitudes are a linear problem
            basis = np.column_stack(
                [np.ones_like(tau), np.exp(-tau/T1_a), np.exp(-tau/T1_b)])
            y0, A_a, A_b = np.linalg.lstsq(basis, y, rcond=None)[0]
            try:
                popt, pcov = curve_fit(
                    T1fit_bi, tau, y, p0=[y0, A_a, T1_a, A_b, T1_b],
                    bounds=bounds, x_scale=[1, 1, T1_a, 1, T1_b], max_nfev=2000)
            except (RuntimeError, ValueError):
                continue
            ss_res = np.sum((y - T1fit_bi(tau, *popt))**2)
            if ss_res < best:
                best = ss_res
                params, errors = popt, np.sqrt(np.diag(pcov))

    if params[2] > params[4]:  # short component first
        order = [0, 3, 4, 1, 2]
        params, errors = params[order], errors[order]
    units = np.array([scale, scale, 1, scale, 1])
    return params * units, errors * units


def AICc(ydata, yfit, n_params):
    """
    Corrected Akaike information criterion of a least-squares fit.

    Parameters
    ----------
    ydata, yfit : numpy.ndarray
        Data and fitted values.
    n_params : int
        Number of fitted parameters, without the noise variance.

    Returns
    -------
    float
        AICc. Lower is better; only differences between models fitted to the
        same data are meaningful.
    """
    n = ydata.size
    k = n_params + 1  # the noise variance is also estimated
    return (n * np.log(np.sum((ydata - yfit)**2) / n)
            + 2*k + 2*k*(k + 1) / (n - k - 1))


def choose_model(params_bi, dAICc, T1_long_limit):
    """
    Decide whether a segment needs the biexponential fit.

    Parameters
    ----------
    params_bi : numpy.ndarray
        Output of :func:`fit_biexponential`.
    dAICc : float
        AICc(mono) - AICc(bi).
    T1_long_limit : float
        Largest acceptable long T1 in s.

    Returns
    -------
    use_bi : bool
        True if every condition holds.
    reason : str
        Conditions that failed, empty if ``use_bi``.

    Notes
    -----
    The thresholds are ``min_dAICc``, ``min_fraction`` and ``min_T1_ratio``,
    set for each dataset at the top of the script. Amplitudes of opposite sign give a fraction
    below 0 or above 1, so ``min_fraction`` also rejects them.
    """
    if not np.all(np.isfinite(params_bi)):
        return False, "biexponential fit failed"
    _, A_short, T1_short, A_long, T1_long = params_bi
    fraction = A_long / (A_short + A_long)

    failed = []
    if not dAICc > min_dAICc:
        failed.append(f"ΔAICc = {dAICc:.1f}")
    if not min_fraction <= fraction <= 1 - min_fraction:
        failed.append(f"long fraction = {fraction:.2f}")
    if not T1_long / T1_short >= min_T1_ratio:
        failed.append(f"T1 ratio = {T1_long / T1_short:.1f}")
    if not T1_long < T1_long_limit:
        failed.append(f"T1 long = {T1_long:.2g} s")
    return not failed, ", ".join(failed)


def plot_T1_fit(ii):
    """
    Plot the data and both fits of one segment, on linear and log time axes.

    The chosen fit is a solid line and the other one is dashed. The title
    gives the chosen T1 values and, for a monoexponential, why the
    biexponential was rejected.

    Parameters
    ----------
    ii : int
        Segment index, from 0.

    Returns
    -------
    matplotlib.figure.Figure
        The figure. The caller saves and closes it.
    """
    fig, axs = plt.subplots(ncols=2, figsize=(10, 4.6), sharey=True)
    tau_fit = np.geomspace(tau.min(), tau.max(), 500)
    curves = [("mono", T1fit(tau_fit, *fit_params[ii]), 'r', not use_bi[ii]),
              ("bi", T1fit_bi(tau_fit, *bi_params[ii]), 'k', use_bi[ii])]

    for ax, xscale in zip(axs, ["linear", "log"]):
        ax.plot(tau, ydata2d_reduced[:, ii], 'o', label="data")
        for name, curve, color, chosen in curves:
            ax.plot(tau_fit, curve, color=color, ls='-' if chosen else '--',
                    lw=1.5 if chosen else 1,
                    label=f"{name} (chosen)" if chosen else name)
        ax.set_xscale(xscale)
        ax.set_xlabel("tau [s]")
    axs[0].set_ylabel("Signal")
    axs[0].legend()

    if use_bi[ii]:
        p, e = bi_params[ii], bi_errors[ii]
        result = (f"BI: T1 = {p[2]:.3g} ± {e[2]:.1g} s ({1 - bi_fraction[ii]:.0%}) and "
                  f"{p[4]:.3g} ± {e[4]:.1g} s ({bi_fraction[ii]:.0%}),  "
                  f"ΔAICc = {dAICc_values[ii]:.0f}")
    elif np.all(np.isfinite(fit_params[ii])):
        result = (f"MONO: T1 = {T1_values[ii]:.3g} ± {T1_errors[ii]:.1g} s,  "
                  f"R² = {R2_values[ii]:.4f}\nbi rejected: {bi_rejected[ii]}")
    else:
        result = "fit failed"
    fig.suptitle(
        f"expn {expn}, segment {ii+1}/{Nsegments}: {ppm_centers[ii]:.1f} ppm "
        f"({ppm_segments[ii, 0]:.1f} to {ppm_segments[ii, -1]:.1f})\n{result}\n"
        f"{baseline_label}",
        fontsize=10)
    fig.tight_layout()
    return fig


#%%============================================================================
# Load the dataset and correct the baseline
#=============================================================================

settings = get_settings(dataset)
expn = settings["expn"]
plotRange = settings["plotRange"]
Nsegments = settings["Nsegments"]
use_baseline = settings["use_baseline"]
baseline_regions = settings["baseline_regions"]
poly_order = settings["poly_order"]
min_snr = settings["min_snr"]
low_snr_order = settings["low_snr_order"]
min_dAICc = settings["min_dAICc"]
min_fraction = settings["min_fraction"]
min_T1_ratio = settings["min_T1_ratio"]
max_T1_long = settings["max_T1_long"]
minppm = settings["minppm"]

path = rf"{settings['data_folder']}\{expn}/"
# All the figures go to one folder per experiment
savepath = rf"{settings['save_folder']}\nexp{expn}"
# added to the names, to keep the figures with and without correction
save_suffix = "_baseline" if use_baseline else ""

datos = DatosProcesadosT1(path)
if use_baseline:
    # On the whole spectrum, before cutting plotRange. Real part only: the
    # imaginary part is not used for T1. bsms = 0: every row is at the same field.
    datos.espectro.real, _, _, rms_resid, snr, orders = baseline_correct_rows_snr(
        datos.espectro.ppmAxis, datos.espectro.real,
        np.zeros(len(datos.espectro.real)), baseline_regions, poly_order,
        min_snr=min_snr, low_snr_order=low_snr_order)
    order_label = f"order {poly_order}"
    if np.any(orders != poly_order):
        order_label += f", {low_snr_order} if SNR < {min_snr:g}"
    baseline_label = f"baseline: {order_label}, regions {baseline_regions} ppm"
    print(f"{baseline_label}; residual rms {rms_resid.min():.3g} to {rms_resid.max():.3g}")
    print(f"order {low_snr_order} used in {np.sum(snr < min_snr)} of {len(snr)} rows "
          f"(SNR < {min_snr:g}): {[int(kk) for kk in np.flatnonzero(snr < min_snr)]}")
else:
    baseline_label = "baseline: none (TopSpin 2rr)"
    print(baseline_label)
datos.espectro.ppmSelect(plotRange)
ppmAxis = datos.espectro.ppmAxis
spec = datos.espectro.real

# obtengo el espectro para el ultimo variable delay:
re = datos.espectro.real[-1]
im = datos.espectro.imag[-1]

fig_spec, ax_spec = plt.subplots(num=17856, clear=True)
ax_spec.plot(ppmAxis, re)
ax_spec.set_xlim(np.max(plotRange), np.min(plotRange))
save_figure(fig_spec, "last_spectrum")


tau, signal = datos.get_T1data(plotRange)
tau = tau/1000


#%%============================================================================
# Lets try the pseudo 2d exponential fitting
#=============================================================================

Nind, Ndir = spec.shape
ydata2d = spec

# Compute the number of columns per segment
columns_per_segment = Ndir // Nsegments  # Integer division
# Trim extra columns if needed
trimmed_columns = columns_per_segment * Nsegments
ydata2d_trimmed = ydata2d[:, :trimmed_columns]  # Remove excess columns
# Reshape and compute the mean over the last dimension
ydata2d_reduced = ydata2d_trimmed.reshape(Nind, Nsegments, columns_per_segment).mean(axis=2)
# Mean ppm of the points averaged in each segment (the trimmed columns are left out)
ppmAxis_reduced = ppmAxis[:trimmed_columns].reshape(Nsegments, columns_per_segment).mean(axis=1)


T1_values = np.zeros(Nsegments)
T1_errors = np.zeros(Nsegments)
R2_values = np.zeros(Nsegments)
fit_params = np.full((Nsegments, 3), np.nan)  # y0, A, T1 (nan if the fit fails)


for ii in range(Nsegments):
    print(f"Segment {ii+1} of {Nsegments}")

    ydata = ydata2d_reduced[:, ii]

    # Initial guess
    y0_guess = ydata[-1]
    A_guess = ydata[0] - y0_guess
    T1_guess = (tau[-1] - tau[0]) / 2

    try:
        popt, pcov = curve_fit(
            T1fit, tau, ydata,
            p0=[y0_guess, A_guess, T1_guess],
            bounds=([-np.inf, -np.inf, 0], [np.inf, np.inf, np.inf])
        )

        y0, A, T1 = popt
        fit_params[ii] = popt

        T1_values[ii] = T1
        T1_errors[ii] = np.sqrt(np.diag(pcov))[2]

        # R2 del ajuste
        residuals = ydata - T1fit(tau, *popt)
        ss_res = np.sum(residuals**2)
        ss_tot = np.sum((ydata - np.mean(ydata))**2)

        if ss_tot > 0:
            R2_values[ii] = 1 - ss_res/ss_tot
        else:
            R2_values[ii] = np.nan

    except (RuntimeError, ValueError):
        T1_values[ii] = np.nan
        T1_errors[ii] = np.nan
        R2_values[ii] = np.nan


#%% Biexponential fits and choice of model for each segment
#########################################################
#########################################################

# True ppm of the points averaged in each segment
ppm_segments = ppmAxis[:trimmed_columns].reshape(Nsegments, columns_per_segment)
ppm_centers = ppmAxis_reduced

T1_long_limit = tau.max() if max_T1_long is None else max_T1_long
bi_params = np.full((Nsegments, 5), np.nan)  # y0, A_short, T1_short, A_long, T1_long
bi_errors = np.full((Nsegments, 5), np.nan)
dAICc_values = np.full(Nsegments, np.nan)
use_bi = np.zeros(Nsegments, dtype=bool)
bi_rejected = [""] * Nsegments  # why the biexponential was not used

for ii in range(Nsegments):
    ydata = ydata2d_reduced[:, ii]
    bi_params[ii], bi_errors[ii] = fit_biexponential(tau, ydata)
    dAICc_values[ii] = (AICc(ydata, T1fit(tau, *fit_params[ii]), 3)
                        - AICc(ydata, T1fit_bi(tau, *bi_params[ii]), 5))
    use_bi[ii], bi_rejected[ii] = choose_model(
        bi_params[ii], dAICc_values[ii], T1_long_limit)

# Amplitude fraction of the long component
bi_fraction = bi_params[:, 3] / (bi_params[:, 1] + bi_params[:, 3])

print(f"Biexponential used in {use_bi.sum()} of {Nsegments} segments:")
for ii in np.flatnonzero(use_bi):
    print(f"  {ii+1:3d}  {ppm_centers[ii]:6.1f} ppm  "
          f"T1 = {bi_params[ii, 2]:.3g} ± {bi_errors[ii, 2]:.1g} s and "
          f"{bi_params[ii, 4]:.3g} ± {bi_errors[ii, 4]:.1g} s, "
          f"long fraction {bi_fraction[ii]:.2f}")


#%% Individual T1 fits: one figure per ppm segment
#########################################################
#########################################################

if save_fits:
    savepath_fits = os.path.join(savepath, f"individual_fits{save_suffix}")
    os.makedirs(savepath_fits, exist_ok=True)
    for ii in range(Nsegments):
        fig = plot_T1_fit(ii)
        fig.savefig(os.path.join(
            savepath_fits, f"T1fit_{ii+1:03d}_{ppm_centers[ii]:.1f}ppm.png"), dpi=120)
        plt.close(fig)
    print(f"Saved {Nsegments} fit figures in {savepath_fits}")


#%% T1 vs ppm with the chosen model (true ppm, marker area = amplitude fraction)
#########################################################
#########################################################

fig_T1, ax = plt.subplots(figsize=(10, 5))

mono = ~use_bi
ax.errorbar(ppm_centers[mono], T1_values[mono], yerr=T1_errors[mono],
            fmt='none', ecolor='0.6', zorder=1)
ax.scatter(ppm_centers[mono], T1_values[mono], s=60, marker='o', color='C0', label="mono")

for jj, fraction, marker, color, label in [
        (2, 1 - bi_fraction, 'v', 'C1', "bi, short T1"),
        (4, bi_fraction, '^', 'C3', "bi, long T1")]:
    ax.errorbar(ppm_centers[use_bi], bi_params[use_bi, jj],
                yerr=bi_errors[use_bi, jj], fmt='none', ecolor='0.6', zorder=1)
    ax.scatter(ppm_centers[use_bi], bi_params[use_bi, jj],
               s=60 * fraction[use_bi], marker=marker, color=color, label=label)

ax.set_yscale('log')
ax.set_title(f"expn {expn}; {baseline_label}", fontsize=10)
ax.set_xlim(np.max(ppm_centers), np.min(ppm_centers))
ax.set_xlabel("ppm")
ax.set_ylabel("T1 [s]")
ax.legend()
save_figure(fig_T1, "T1_vs_ppm_log_fractions")

plt.show()


#%%

fig, ax = plt.subplots()

ax.pcolormesh(
    ppmAxis_reduced,
    tau,
    ydata2d_reduced
)

ax.set_xlim(np.max(ppmAxis_reduced), np.min(ppmAxis_reduced))
ax.set_xlabel("ppm")
ax.set_ylabel("tau [s]")
save_figure(fig, "data_map")


#%%

fig, axs = plt.subplots(ncols=2, figsize=(10, 5))

ax = axs[0]
ax.plot(ydata2d_reduced.T, 'o-')
ax.set_xlabel("ppm axis")
ax.set_ylabel("Signal")

ax = axs[1]
ax.plot(tau, ydata2d_reduced, 'o-')
ax.set_xlabel("tau axis")
ax.set_ylabel("Signal")
save_figure(fig, "data_curves")


#%% PPM-T1 map with projections
#########################################################
#########################################################
#########################################################
#########################################################

fig = plt.figure(figsize=(10, 7))

gs = GridSpec(
    2, 2,
    width_ratios=[4, 1],
    height_ratios=[1, 4],
    hspace=0.05,
    wspace=0.05
)

# -------------------------------------------------------------------------
# Axes
# -------------------------------------------------------------------------
ax_top = fig.add_subplot(gs[0, 0])
ax_map = fig.add_subplot(gs[1, 0], sharex=ax_top)
ax_right = fig.add_subplot(gs[1, 1], sharey=ax_map)

# -------------------------------------------------------------------------
# Main signal map
# -------------------------------------------------------------------------
pcm = ax_map.pcolormesh(
    ppmAxis_reduced,
    tau,
    ydata2d_reduced
)

ax_map.set_xlim(np.max(ppmAxis_reduced), np.min(ppmAxis_reduced))

ax_map.set_xlabel("ppm")
ax_map.set_ylabel("tau [s]")

# -------------------------------------------------------------------------
# Vertical projection -> TOP
# Integrate/sum over tau
# -------------------------------------------------------------------------
projection_ppm = np.sum(ydata2d_reduced, axis=0)

ax_top.plot(
    ppmAxis_reduced,
    projection_ppm
)

ax_top.set_xlim(
    np.max(ppmAxis_reduced),
    np.min(ppmAxis_reduced)
)

ax_top.set_ylabel("Projection")

# Hide x tick labels because they are shown on the main map
ax_top.tick_params(axis="x", labelbottom=False)

# -------------------------------------------------------------------------
# Horizontal projection -> RIGHT
# Integrate/sum over ppm
# -------------------------------------------------------------------------
projection_tau = np.sum(ydata2d_reduced, axis=1)

ax_right.plot(
    projection_tau,
    tau
)

# Hide y tick labels because they are shown on the main map
ax_right.tick_params(axis="y", labelleft=False)

ax_right.set_xlabel("Projection")

# -------------------------------------------------------------------------
# Optional: make projection axes start at zero
# -------------------------------------------------------------------------
ax_top.set_ylim(bottom=0)
ax_right.set_xlim(left=0)
save_figure(fig, "data_map_projections")


#%% T1 vs ppm
#########################################################
#########################################################
#########################################################

fig, ax = plt.subplots(figsize=(10, 5))

# nan hides the points of the model that was not chosen and breaks the line there
for values, errors, shown, fmt, color, label in [
        (T1_values, T1_errors, ~use_bi, 'o-', 'C0', "mono"),
        (bi_params[:, 2], bi_errors[:, 2], use_bi, 'v-', 'C1', "bi, short T1"),
        (bi_params[:, 4], bi_errors[:, 4], use_bi, '^-', 'C3', "bi, long T1")]:
    ax.errorbar(
        ppmAxis_reduced,
        np.where(shown, values, np.nan),
        yerr=np.where(shown, errors, np.nan),
        fmt=fmt,
        color=color,
        label=label
    )

ax.set_xlim(np.max(ppmAxis_reduced), np.min(ppmAxis_reduced))
ax.set_xlabel("ppm")
ax.set_ylabel("T1 [s]")
ax.legend(loc='upper left')
ax.set_title(f"expn {expn}; {baseline_label}", fontsize=10)
save_figure(fig, "T1_vs_ppm")

plt.show()


#%% T1 vs ppm without error bars
#########################################################
#########################################################

fig, ax = plt.subplots(figsize=(10, 5))

ax.plot(
    ppmAxis_reduced,
    T1_values,
    'o-'
)

ax.set_xlim(np.max(ppmAxis_reduced), np.min(ppmAxis_reduced))
ax.set_xlabel("ppm")
ax.set_ylabel("T1 [s]")
# ax.set_ylim(0, 1)
save_figure(fig, "T1_vs_ppm_mono")

plt.show()

#%% T vs ppm without error bars: kprringa
#########################################################
#########################################################

fig, ax = plt.subplots(figsize=(10, 5))
cnst = 43.4 # Korringa constant for 7Li in s*K
ax.plot(
    ppmAxis_reduced,
    cnst/T1_values - 273.15,
    'o-'
)

ax.set_xlim(np.max(ppmAxis_reduced), np.min(ppmAxis_reduced))
ax.set_xlabel("ppm")
ax.set_ylabel("T [degC]")
# ax.set_ylim(0, 1)
save_figure(fig, "T_vs_ppm")

plt.show()


#%% R2 vs ppm
#########################################################
#########################################################

fig, ax = plt.subplots(figsize=(10, 5))

ax.plot(
    ppmAxis_reduced,
    R2_values,
    'o-'
)

ax.set_xlim(np.max(ppmAxis_reduced), np.min(ppmAxis_reduced))
ax.set_xlabel("ppm")
ax.set_ylabel("R²")
ax.set_ylim(0, 1)
save_figure(fig, "R2_vs_ppm")

plt.show()


#%%

# # guardo data:
# if save:
#     for ii, fig in enumerate(figures):
#         filename = f'{savepath}/{muestra}_T1_range{ii}.png'
#         fig.savefig(filename)   # save the figure to file

#     Signals = np.array(Signals).T
#     tau = tau.reshape(tau.size, 1)
#     T1data = np.hstack((tau, Signals))
#     header = "tau [s]\t"
#     for ii, ppmRange in enumerate(ppmRanges):
#         header += f"{ppmRange} ppm\t"
#     np.savetxt(f"{savepath}/{muestra}_T1.dat", T1data, header=header)

#     data = np.array([ppmAxis, re, im]).T
#     np.savetxt(f"{savepath}/{muestra}_lastSpectrum.dat", data)
#     fig_spec.savefig(f"{savepath}/{muestra}_lastSpectrum_withRanges.png")


#%% T1*K^2 vs ppm : Korringa
#########################################################
#########################################################

fig, ax = plt.subplots(figsize=(10, 5))


# nan hides the points of the model that was not chosen and breaks the line there
for values, errors, shown, fmt, color, label in [
        (T1_values, T1_errors, ~use_bi, 'o-', 'C0', "mono"),
        (bi_params[:, 2], bi_errors[:, 2], use_bi, 'v-', 'C1', "bi, short T1"),
        #(bi_params[:, 4], bi_errors[:, 4], use_bi, '^-', 'C3', "bi, long T1")
        ]:
    ax.plot(
        ppmAxis_reduced,
        np.where(shown, values, np.nan)*(ppmAxis_reduced)**2,
        fmt,
        color=color,
        label=label
    )

# ax.plot(
#     ppmAxis_reduced,
#     T1_values*(ppmAxis_reduced)**2,
#     'o-'
# )

ax.set_xlim(np.max(ppmAxis_reduced), np.min(ppmAxis_reduced))
ax.set_xlabel("ppm")
ax.set_ylabel(r"$T_1 K^2$ [a.u]")
# ax.set_ylim(0, 1)
save_figure(fig, "T1K2_vs_ppm")

plt.show()
# %%