# -*- coding: utf-8 -*-
"""
Created on Wed 12/3/2025

@author: Santi
"""
# raise Warning("NO FINCIONa!!!!!!!!!! CORREGIR")
from paths import NMRDATA, HOME
import matplotlib.pyplot as plt
import numpy as np
from scipy.optimize import curve_fit
from Datos import *

# # Data paths
# expn =  71
# path = rf"{NMRDATA}\400dnp\2026-11-09_static_CuMesh\{expn}/"
# savepath = rf"{HOME}\LiMetal\DNP\analysis\2026-11_Li-Cu-mesh/T1"
# muestra = "Li on Cu mesh"
# save = True
# plotRange = [280, 80]
# Nsegments = 40

# Data paths
expn =  252
path = rf"{NMRDATA}\400dnp\2026-09-10_3.2mm_LiMetal_LiF_RC1\{expn}/"
savepath = rf"{HOME}\LiMetal\DNP\analysis\2026-09_Limetal_LiF\T1"
muestra = "Li+KBr on rotor"
save = True
plotRange = [280, 80]
Nsegments = 100
tmax_fit = None  # s; only delays <= tmax_fit are fitted. None -> fit all






datos = DatosProcesadosT1(path)
datos.espectro.ppmSelect(plotRange)
ppmAxis = datos.espectro.ppmAxis
spec = datos.espectro.real

# obtengo el espectro para el ultimo variable delay:
re = datos.espectro.real[-1]
im = datos.espectro.imag[-1]

fig_spec, ax_spec = plt.subplots(num=17856)
ax_spec.plot(ppmAxis, re)
ax_spec.set_xlim(np.max(plotRange), np.min(plotRange))


tau, signal = datos.get_T1data(plotRange)
tau = tau/1000


#%%============================================================================
# Lets try the pseudo 2d exponential fitting
#=============================================================================

Nind, Ndir = spec.shape
ydata2d = spec

# Split ALL columns into Nsegments bins (sizes differ by at most 1 point),
# so no points are dropped at the end of plotRange
if Nsegments > Ndir:
    raise ValueError(f"Nsegments ({Nsegments}) > points in plotRange ({Ndir})")
bins = np.array_split(np.arange(Ndir), Nsegments)
ydata2d_reduced = np.column_stack([ydata2d[:, b].mean(axis=1) for b in bins])
# ppm at the center of each bin (mean of the ppm values averaged in it)
ppmAxis_reduced = np.array([ppmAxis[b].mean() for b in bins])
print(f"{Ndir} points in plotRange -> {Nsegments} bins of "
      f"{len(bins[-1])}-{len(bins[0])} points (~{abs(ppmAxis[1]-ppmAxis[0]):.2f} ppm/point)")


# funcion de decaimiento
def T1fit(t, y0, A, T1):
    return y0 + A * np.exp(-t/T1)


T1_values = np.zeros(Nsegments)
T1_errors = np.zeros(Nsegments)
R2_values = np.zeros(Nsegments)
popt_values = np.full((Nsegments, 3), np.nan)  # y0, A, T1 per segment

# delays used in the fit
if tmax_fit is None:
    fit_mask = np.ones(tau.size, dtype=bool)
else:
    fit_mask = tau <= tmax_fit
tau_fitted = tau[fit_mask]
print(f"Fitting {fit_mask.sum()} of {tau.size} delays "
      f"(tau <= {tau_fitted.max():.3g} s)")
if fit_mask.sum() < 4:
    raise ValueError(f"Only {fit_mask.sum()} delays <= tmax_fit = {tmax_fit} s; "
                     "need at least 4 for a 3-parameter fit.")


for ii in range(Nsegments):
    print(f"Segment {ii+1} of {Nsegments}")

    ydata = ydata2d_reduced[fit_mask, ii]

    # Initial guess
    y0_guess = ydata[-1]
    A_guess = ydata[0] - y0_guess
    T1_guess = (tau_fitted[-1] - tau_fitted[0]) / 2

    try:
        popt, pcov = curve_fit(
            T1fit, tau_fitted, ydata,
            p0=[y0_guess, A_guess, T1_guess],
            bounds=([-np.inf, -np.inf, 0], [np.inf, np.inf, np.inf])
        )

        y0, A, T1 = popt
        popt_values[ii] = popt

        T1_values[ii] = T1
        T1_errors[ii] = np.sqrt(np.diag(pcov))[2]

        # R2 del ajuste
        residuals = ydata - T1fit(tau_fitted, *popt)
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


#%% PPM-T1 map with projections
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


#%% T1 vs ppm
#########################################################
#########################################################
#########################################################

fig_T1err, ax = plt.subplots(figsize=(10, 5))

ax.errorbar(
    ppmAxis_reduced,
    T1_values,
    yerr=T1_errors,
    fmt='o-'
)

ax.set_xlim(np.max(ppmAxis_reduced), np.min(ppmAxis_reduced))
ax.set_xlabel("ppm")
ax.set_ylabel("T1 [s]")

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
ax.set_ylim(0, 1)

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

plt.show()


#%% T1 K^2 vs ppm
#########################################################
#########################################################

fig, ax = plt.subplots(figsize=(10, 5))

ax.plot(
    ppmAxis_reduced,
    T1_values*(ppmAxis_reduced)**2,
    'o-'
)

ax.set_xlim(np.max(ppmAxis_reduced), np.min(ppmAxis_reduced))
ax.set_xlabel("ppm")
ax.set_ylabel(r"$T_1 K^2$ [a.u]")
# ax.set_ylim(0, 1)

plt.show()


#%% Save data and figures
#########################################################
#########################################################

if save:
    import os
    fits_path = f"{savepath}/{muestra}_fits"
    os.makedirs(fits_path, exist_ok=True)  # also creates savepath

    # --- Last spectrum (last variable delay) ---
    data = np.array([ppmAxis, re, im]).T
    np.savetxt(f"{savepath}/{muestra}_lastSpectrum.dat", data,
               header="ppm\treal\timag")
    fig_spec.savefig(f"{savepath}/{muestra}_lastSpectrum.png")

    # --- Signal map, tau in log scale ---
    fig_map, ax_m = plt.subplots(figsize=(8, 6))
    pcm = ax_m.contourf(ppmAxis_reduced, tau, ydata2d_reduced, levels=50)
    fig_map.colorbar(pcm, ax=ax_m, label="Signal")
    ax_m.set_yscale("log")
    ax_m.set_xlim(np.max(ppmAxis_reduced), np.min(ppmAxis_reduced))
    ax_m.set_xlabel("ppm")
    ax_m.set_ylabel("tau [s]")
    ax_m.set_title(muestra)
    fig_map.savefig(f"{savepath}/{muestra}_T1map.png")

    # --- T1 vs ppm with error bars ---
    fig_T1err.savefig(f"{savepath}/{muestra}_T1_vs_ppm.png")
    # map data: first row = ppm (bin centers), first column = tau [s]
    map_data = np.vstack((np.hstack(([np.nan], ppmAxis_reduced)),
                          np.column_stack((tau, ydata2d_reduced))))
    np.savetxt(f"{savepath}/{muestra}_T1map.dat", map_data,
               header="first row: ppm (bin centers); first column: tau [s]")

    # --- Fit results per bin ---
    results = np.column_stack((ppmAxis_reduced, T1_values, T1_errors,
                               R2_values, popt_values[:, 0], popt_values[:, 1]))
    np.savetxt(f"{savepath}/{muestra}_T1_vs_ppm.dat", results,
               header=f"fit with tau <= {tau_fitted.max():.4g} s "
                      f"(tmax_fit = {tmax_fit})\n"
                      "ppm\tT1 [s]\tT1_err [s]\tR2\ty0\tA")

    # --- One figure per ppm bin: fit + residuals ---
    # clear previous fit figures (only .png files in the fits folder)
    old_pngs = [f for f in os.listdir(fits_path) if f.lower().endswith(".png")]
    for f in old_pngs:
        os.remove(os.path.join(fits_path, f))
    print(f"Removed {len(old_pngs)} old fit figures from {fits_path}")
    tau_fine = np.geomspace(tau_fitted.min(), tau_fitted.max(), 300)
    for ii in range(Nsegments):
        ppm_ii = ppmAxis_reduced[ii]
        ydata = ydata2d_reduced[:, ii]
        fig_fit, (ax_f, ax_r) = plt.subplots(
            2, 1, sharex=True, figsize=(6, 6),
            gridspec_kw={"height_ratios": [3, 1], "hspace": 0.05})
        ax_f.plot(tau[fit_mask], ydata[fit_mask], "o", color="C0", label="data (fitted)")
        if (~fit_mask).any():
            ax_f.plot(tau[~fit_mask], ydata[~fit_mask], "o", mfc="none",
                      color="gray", label="data (not fitted)")
            for ax_ in (ax_f, ax_r):
                ax_.axvline(tmax_fit, color="gray", ls="--", lw=0.8)
        if np.all(np.isfinite(popt_values[ii])):
            ax_f.plot(tau_fine, T1fit(tau_fine, *popt_values[ii]), "-", color="C1",
                      label=f"T1 = {T1_values[ii]:.3g} ± {T1_errors[ii]:.2g} s\n"
                            f"R² = {R2_values[ii]:.3f}")
            ax_r.plot(tau_fitted, ydata[fit_mask] - T1fit(tau_fitted, *popt_values[ii]), "o")
        else:
            ax_f.set_title("fit failed")
        ax_r.axhline(0, color="k", lw=0.8)
        ax_f.set_xscale("log")
        ax_f.set_ylabel("Signal")
        ax_f.legend()
        ax_f.set_title(f"{muestra} - {ppm_ii:.1f} ppm", loc="left")
        ax_r.set_xlabel("tau [s]")
        ax_r.set_ylabel("Residuals")
        fig_fit.savefig(f"{fits_path}/{ii:03d}_{ppm_ii:.1f}ppm.png")
        plt.close(fig_fit)  # avoid keeping Nsegments figures open

    print(f"Saved to {savepath}")
# %%
