# -*- coding: utf-8 -*-
"""
T2 vs ppm from a Hahn-echo pseudo-2D.

T2 version of ``read_T1data-DNP-LiMetal-Gabriel.py``: the spectra are divided
in ppm segments, and the decay of each one is fitted with one and two
exponentials (plus a constant). Times are in ms; ``tau`` is the total echo time.

Check the baseline first with ``read_T2data-DNP-LiMetal-Gabriel_baseline.py``.

@author: Santi
"""
import os

from paths import NMRDATA, HOME
import matplotlib.pyplot as plt
import numpy as np
from scipy.optimize import curve_fit
from Datos import *
from kpopt_baseline import baseline_correct_rows

# Data paths
expn = 20999
path = rf"{NMRDATA}\400dnp\2026-08-26_1.3mm_Gabriel_gf410_46\{expn}/"
# All the figures go to one folder per experiment
savepath = rf"{HOME}\Gabriel\Analysis\2026-08_staticDNP\cell46_5.2W\T2\nexp{expn}"
save_figs = True   # summary figures
save_fits = True   # one figure per ppm segment with its T2 fit (slower)
plotRange = [260, -10]
Nsegments = 100
# The biexponential fit replaces the monoexponential one in a segment only if
# all of these hold (see choose_model)
min_dAICc = 10       # AICc(mono) - AICc(bi): how much better the biexponential is
min_fraction = 0.1   # smallest amplitude fraction of either component
min_T2_ratio = 3     # T2 long / T2 short
max_T2_long = None   # ms. None: the longest echo time
#- - - - baseline - - - - -
# Subtract a polynomial baseline from every row before anything else. Check the
# regions and order with read_T2data-DNP-LiMetal-Gabriel_baseline.py first.
use_baseline = True
# signal-free regions in ppm
baseline_regions = [[600, 400],
                    [-100, -250],
                   ]
poly_order = 3
# added to the names, to keep the figures with and without correction
save_suffix = "_baseline" if use_baseline else ""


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


datos = DatosProcesadosT1(path)   # only reads the spectra and the vdlist here
if use_baseline:
    # On the whole spectrum, before cutting plotRange. Real part only: the
    # imaginary part is not used for T2. bsms = 0: every row is at the same field.
    datos.espectro.real, _, _, rms_resid = baseline_correct_rows(
        datos.espectro.ppmAxis, datos.espectro.real,
        np.zeros(len(datos.espectro.real)), baseline_regions, poly_order)
    baseline_label = f"baseline: order {poly_order}, regions {baseline_regions} ppm"
    print(f"{baseline_label}; residual rms {rms_resid.min():.3g} to {rms_resid.max():.3g}")
else:
    baseline_label = "baseline: none (TopSpin 2rr)"
    print(baseline_label)
datos.espectro.ppmSelect(plotRange)
ppmAxis = datos.espectro.ppmAxis
spec = datos.espectro.real

# spectrum at the shortest echo time
re = datos.espectro.real[0]

fig_spec, ax_spec = plt.subplots(num=17856)
ax_spec.plot(ppmAxis, re)
ax_spec.set_xlim(np.max(plotRange), np.min(plotRange))
save_figure(fig_spec, "first_spectrum")


tau, signal = datos.get_T1data(plotRange)
# tau in ms. SI(F1) can be larger than the number of delays: drop the empty rows
spec = spec[:len(tau)]


#%%============================================================================
# Monoexponential fit of every ppm segment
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


def T2fit(t, y0, A, T2):
    """
    Monoexponential decay.

    Parameters
    ----------
    t : array_like
        Echo times in ms.
    y0, A, T2 : float
        Constant, amplitude and T2 in ms.

    Returns
    -------
    numpy.ndarray
        Signal at each echo time.
    """
    return y0 + A * np.exp(-t/T2)


T2_values = np.zeros(Nsegments)
T2_errors = np.zeros(Nsegments)
R2_values = np.zeros(Nsegments)
fit_params = np.full((Nsegments, 3), np.nan)  # y0, A, T2 (nan if the fit fails)


for ii in range(Nsegments):
    print(f"Segment {ii+1} of {Nsegments}")

    ydata = ydata2d_reduced[:, ii]

    # Initial guess
    y0_guess = ydata[-1]
    A_guess = ydata[0] - y0_guess
    # echo time where the signal has decayed closest to 1/e
    T2_guess = tau[np.argmin(np.abs(ydata - y0_guess - A_guess/np.e))]

    try:
        popt, pcov = curve_fit(
            T2fit, tau, ydata,
            p0=[y0_guess, A_guess, T2_guess],
            bounds=([-np.inf, -np.inf, 0], [np.inf, np.inf, np.inf]),
            x_scale=[np.max(np.abs(ydata)), np.max(np.abs(ydata)), T2_guess]
        )

        y0, A, T2 = popt
        fit_params[ii] = popt

        T2_values[ii] = T2
        T2_errors[ii] = np.sqrt(np.diag(pcov))[2]

        # R2 of the fit
        residuals = ydata - T2fit(tau, *popt)
        ss_res = np.sum(residuals**2)
        ss_tot = np.sum((ydata - np.mean(ydata))**2)

        if ss_tot > 0:
            R2_values[ii] = 1 - ss_res/ss_tot
        else:
            R2_values[ii] = np.nan

    except (RuntimeError, ValueError):
        T2_values[ii] = np.nan
        T2_errors[ii] = np.nan
        R2_values[ii] = np.nan


#%% Biexponential fits and choice of model for each segment
#########################################################
#########################################################

def T2fit_bi(t, y0, A_short, T2_short, A_long, T2_long):
    """
    Biexponential decay.

    Parameters
    ----------
    t : array_like
        Echo times in ms.
    y0 : float
        Constant.
    A_short, A_long : float
        Amplitudes of the two components (positive for a decay).
    T2_short, T2_long : float
        Relaxation times in ms.

    Returns
    -------
    numpy.ndarray
        Signal at each echo time.
    """
    return y0 + A_short * np.exp(-t/T2_short) + A_long * np.exp(-t/T2_long)


def fit_biexponential(tau, ydata):
    """
    Fit :func:`T2fit_bi` from several starting T2 pairs and keep the best fit.

    Parameters
    ----------
    tau : numpy.ndarray
        Echo times in ms.
    ydata : numpy.ndarray
        Signal at each echo time.

    Returns
    -------
    params : numpy.ndarray
        ``(y0, A_short, T2_short, A_long, T2_long)``, nan if every start fails.
    errors : numpy.ndarray
        Standard errors, in the same order.
    """
    params, errors = np.full(5, np.nan), np.full(5, np.nan)
    scale = np.max(np.abs(ydata))
    y = ydata / scale
    T2_min, T2_max = tau.min() / 2, 25 * tau.max()
    bounds = ([-np.inf, -np.inf, T2_min, -np.inf, T2_min],
              [np.inf, np.inf, T2_max, np.inf, T2_max])
    best = np.inf

    for T2_a in tau.max() * np.array([0.0125, 0.04, 0.08]):
        for T2_b in tau.max() * np.array([0.125, 0.4, 1]):
            # For fixed T2s the amplitudes are a linear problem
            basis = np.column_stack(
                [np.ones_like(tau), np.exp(-tau/T2_a), np.exp(-tau/T2_b)])
            y0, A_a, A_b = np.linalg.lstsq(basis, y, rcond=None)[0]
            try:
                popt, pcov = curve_fit(
                    T2fit_bi, tau, y, p0=[y0, A_a, T2_a, A_b, T2_b],
                    bounds=bounds, x_scale=[1, 1, T2_a, 1, T2_b], max_nfev=2000)
            except (RuntimeError, ValueError):
                continue
            ss_res = np.sum((y - T2fit_bi(tau, *popt))**2)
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


def choose_model(params_bi, dAICc, T2_long_limit):
    """
    Decide whether a segment needs the biexponential fit.

    Parameters
    ----------
    params_bi : numpy.ndarray
        Output of :func:`fit_biexponential`.
    dAICc : float
        AICc(mono) - AICc(bi).
    T2_long_limit : float
        Largest acceptable long T2 in ms.

    Returns
    -------
    use_bi : bool
        True if every condition holds.
    reason : str
        Conditions that failed, empty if ``use_bi``.

    Notes
    -----
    The thresholds are ``min_dAICc``, ``min_fraction`` and ``min_T2_ratio``,
    set at the top of the script. Amplitudes of opposite sign give a fraction
    below 0 or above 1, so ``min_fraction`` also rejects them.
    """
    if not np.all(np.isfinite(params_bi)):
        return False, "biexponential fit failed"
    _, A_short, T2_short, A_long, T2_long = params_bi
    fraction = A_long / (A_short + A_long)

    failed = []
    if not dAICc > min_dAICc:
        failed.append(f"ΔAICc = {dAICc:.1f}")
    if not min_fraction <= fraction <= 1 - min_fraction:
        failed.append(f"long fraction = {fraction:.2f}")
    if not T2_long / T2_short >= min_T2_ratio:
        failed.append(f"T2 ratio = {T2_long / T2_short:.1f}")
    if not T2_long < T2_long_limit:
        failed.append(f"T2 long = {T2_long:.2g} ms")
    return not failed, ", ".join(failed)


# True ppm of the points averaged in each segment
ppm_segments = ppmAxis[:trimmed_columns].reshape(Nsegments, columns_per_segment)
ppm_centers = ppmAxis_reduced

T2_long_limit = tau.max() if max_T2_long is None else max_T2_long
bi_params = np.full((Nsegments, 5), np.nan)  # y0, A_short, T2_short, A_long, T2_long
bi_errors = np.full((Nsegments, 5), np.nan)
dAICc_values = np.full(Nsegments, np.nan)
use_bi = np.zeros(Nsegments, dtype=bool)
bi_rejected = [""] * Nsegments  # why the biexponential was not used

for ii in range(Nsegments):
    ydata = ydata2d_reduced[:, ii]
    bi_params[ii], bi_errors[ii] = fit_biexponential(tau, ydata)
    dAICc_values[ii] = (AICc(ydata, T2fit(tau, *fit_params[ii]), 3)
                        - AICc(ydata, T2fit_bi(tau, *bi_params[ii]), 5))
    use_bi[ii], bi_rejected[ii] = choose_model(
        bi_params[ii], dAICc_values[ii], T2_long_limit)

# Amplitude fraction of the long component
bi_fraction = bi_params[:, 3] / (bi_params[:, 1] + bi_params[:, 3])

print(f"Biexponential used in {use_bi.sum()} of {Nsegments} segments:")
for ii in np.flatnonzero(use_bi):
    print(f"  {ii+1:3d}  {ppm_centers[ii]:6.1f} ppm  "
          f"T2 = {bi_params[ii, 2]:.3g} ± {bi_errors[ii, 2]:.1g} ms and "
          f"{bi_params[ii, 4]:.3g} ± {bi_errors[ii, 4]:.1g} ms, "
          f"long fraction {bi_fraction[ii]:.2f}")


#%% Individual T2 fits: one figure per ppm segment
#########################################################
#########################################################

def plot_T2_fit(ii):
    """
    Plot the data and both fits of one segment, on linear and log time axes.

    The chosen fit is a solid line and the other one is dashed. The title
    gives the chosen T2 values and, for a monoexponential, why the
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
    curves = [("mono", T2fit(tau_fit, *fit_params[ii]), 'r', not use_bi[ii]),
              ("bi", T2fit_bi(tau_fit, *bi_params[ii]), 'k', use_bi[ii])]

    for ax, xscale in zip(axs, ["linear", "log"]):
        ax.plot(tau, ydata2d_reduced[:, ii], 'o', label="data")
        for name, curve, color, chosen in curves:
            ax.plot(tau_fit, curve, color=color, ls='-' if chosen else '--',
                    lw=1.5 if chosen else 1,
                    label=f"{name} (chosen)" if chosen else name)
        ax.set_xscale(xscale)
        ax.set_xlabel("echo time [ms]")
    axs[0].set_ylabel("Signal")
    axs[0].legend()

    if use_bi[ii]:
        p, e = bi_params[ii], bi_errors[ii]
        result = (f"BI: T2 = {p[2]:.3g} ± {e[2]:.1g} ms ({1 - bi_fraction[ii]:.0%}) and "
                  f"{p[4]:.3g} ± {e[4]:.1g} ms ({bi_fraction[ii]:.0%}),  "
                  f"ΔAICc = {dAICc_values[ii]:.0f}")
    elif np.all(np.isfinite(fit_params[ii])):
        result = (f"MONO: T2 = {T2_values[ii]:.3g} ± {T2_errors[ii]:.1g} ms,  "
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


if save_fits:
    savepath_fits = os.path.join(savepath, f"individual_fits{save_suffix}")
    os.makedirs(savepath_fits, exist_ok=True)
    for ii in range(Nsegments):
        fig = plot_T2_fit(ii)
        fig.savefig(os.path.join(
            savepath_fits, f"T2fit_{ii+1:03d}_{ppm_centers[ii]:.1f}ppm.png"), dpi=120)
        plt.close(fig)
    print(f"Saved {Nsegments} fit figures in {savepath_fits}")


#%% T2 vs ppm with the chosen model (true ppm, marker area = amplitude fraction)
#########################################################
#########################################################

fig_T2, ax = plt.subplots(figsize=(10, 5))

mono = ~use_bi
ax.errorbar(ppm_centers[mono], T2_values[mono], yerr=T2_errors[mono],
            fmt='none', ecolor='0.6', zorder=1)
ax.scatter(ppm_centers[mono], T2_values[mono], s=60, marker='o', color='C0', label="mono")

for jj, fraction, marker, color, label in [
        (2, 1 - bi_fraction, 'v', 'C1', "bi, short T2"),
        (4, bi_fraction, '^', 'C3', "bi, long T2")]:
    ax.errorbar(ppm_centers[use_bi], bi_params[use_bi, jj],
                yerr=bi_errors[use_bi, jj], fmt='none', ecolor='0.6', zorder=1)
    ax.scatter(ppm_centers[use_bi], bi_params[use_bi, jj],
               s=60 * fraction[use_bi], marker=marker, color=color, label=label)

ax.set_yscale('log')
ax.set_title(f"expn {expn}; {baseline_label}", fontsize=10)
ax.set_xlim(np.max(ppm_centers), np.min(ppm_centers))
ax.set_xlabel("ppm")
ax.set_ylabel("T2 [ms]")
ax.legend()
save_figure(fig_T2, "T2_vs_ppm_log_fractions")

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
ax.set_ylabel("echo time [ms]")
save_figure(fig, "data_map")


#%%

fig, axs = plt.subplots(ncols=2, figsize=(10, 5))

ax = axs[0]
ax.plot(ydata2d_reduced.T, 'o-')
ax.set_xlabel("ppm axis")
ax.set_ylabel("Signal")

ax = axs[1]
ax.plot(tau, ydata2d_reduced, 'o-')
ax.set_xlabel("echo time [ms]")
ax.set_ylabel("Signal")
save_figure(fig, "data_curves")


#%% PPM-T2 map with projections
#########################################################
#########################################################
#########################################################
#########################################################

from matplotlib.gridspec import GridSpec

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
ax_map.set_ylabel("echo time [ms]")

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


#%% T2 vs ppm
#########################################################
#########################################################
#########################################################

fig, ax = plt.subplots(figsize=(10, 5))

# nan hides the points of the model that was not chosen and breaks the line there
for values, errors, shown, fmt, color, label in [
        (T2_values, T2_errors, ~use_bi, 'o-', 'C0', "mono"),
        (bi_params[:, 2], bi_errors[:, 2], use_bi, 'v-', 'C1', "bi, short T2"),
        (bi_params[:, 4], bi_errors[:, 4], use_bi, '^-', 'C3', "bi, long T2")]:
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
ax.set_ylabel("T2 [ms]")
ax.legend(loc='upper left')
ax.set_title(f"expn {expn}; {baseline_label}", fontsize=10)
save_figure(fig, "T2_vs_ppm")

plt.show()


#%% T2 vs ppm without error bars
#########################################################
#########################################################

fig, ax = plt.subplots(figsize=(10, 5))

ax.plot(
    ppmAxis_reduced,
    T2_values,
    'o-'
)

ax.set_xlim(np.max(ppmAxis_reduced), np.min(ppmAxis_reduced))
ax.set_xlabel("ppm")
ax.set_ylabel("T2 [ms]")
ax.set_ylim(bottom=0)
save_figure(fig, "T2_vs_ppm_mono")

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
# %%
