# -*- coding: utf-8 -*-
"""
ILT (T1 distribution) of every ppm segment of a T1 pseudo-2D.

Copy of ``read_T1data-DNP-LiMetal-Gabriel.py`` with an inverse Laplace
transform (``Laplace.ILT``) instead of the exponential fits. The data, the
baseline correction and the ppm segments are the same as in that script.

Each segment is described as a non-negative distribution of T1,
``signal(tau) = sum_j S_j (1 - exp(-tau/T1_j))``, with Tikhonov
regularisation ``alpha``. The kernel has no offset, so the signal must go to
zero at short tau: correct the baseline first.

Output (in ``savepath_ilt``, if ``save_ilt``)
---------------------------------------------
- ``ILT_map.png``: ppm-T1 map with its projections.
- ``individual_ILT``: for every segment, a figure with the data, the
  residuals and the distribution, and two .dat files (distribution and fit).

@author: Santi
"""
import contextlib
import io
import os

from paths import NMRDATA, HOME
import matplotlib.pyplot as plt
from matplotlib.gridspec import GridSpec
import numpy as np
from Datos import *
from Laplace import ILT
from kpopt_baseline import baseline_correct_rows

# Data paths
expn = 19887
path = rf"{NMRDATA}\400dnp\2026-08-26_1.3mm_Gabriel_gf410_46\{expn}/"
# Map, and one figure + .dat files per ppm segment
save_ilt = True
savepath_ilt = rf"{HOME}\Gabriel\Analysis\2026-08_staticDNP\cell46_5.2W\T1\ILT_nexp{expn}"
plotRange = [280, -30]
Nsegments = 100
#- - - - ILT - - - - -
# Regularisation. Too small splits one broad peak into false narrow ones; too
# large broadens and merges real ones, and the residuals grow above the noise.
# For expn 19888, 1e-2 is the largest value tried that still fits to about the noise.
alpha = 1e-2
Nilt = 100               # points of the T1 distribution
T1_range = (1e-2, 10)    # s. T1 above the longest delay is poorly defined
#- - - - baseline - - - - -
# Subtract a polynomial baseline from every row before anything else. Check the
# regions and order with read_T1data-DNP-LiMetal-Gabriel_baseline.py first.
use_baseline = True
# signal-free regions in ppm
baseline_regions = [[800, 500],
                    [-250, -500],
                   ]
poly_order = 2
if use_baseline:   # keep the results without correction
    savepath_ilt += "_baseline"


datos = DatosProcesadosT1(path, vdlist_path="lists/vd/sm2974")
if use_baseline:
    # On the whole spectrum, before cutting plotRange. Real part only: the
    # imaginary part is not used for T1. bsms = 0: every row is at the same field.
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

# obtengo el espectro para el ultimo variable delay:
re = datos.espectro.real[-1]
im = datos.espectro.imag[-1]

fig_spec, ax_spec = plt.subplots(num=17856)
ax_spec.plot(ppmAxis, re)
ax_spec.set_xlim(np.max(plotRange), np.min(plotRange))


tau, signal = datos.get_T1data(plotRange)
tau = tau/1000


#%%============================================================================
# ILT of every ppm segment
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


savepath_segments = None   # ILT saves nothing
if save_ilt:
    # ILT joins path and name directly, so the path must end with a separator
    savepath_segments = os.path.join(savepath_ilt, "individual_ILT", "")
    os.makedirs(savepath_segments, exist_ok=True)

iltft = np.zeros((Nilt, Nsegments))
R2_values = np.zeros(Nsegments)
for ii in range(Nsegments):
    print(f"Segment {ii+1} of {Nsegments}")
    name = f"ILT_{ii+1:03d}_{ppmAxis_reduced[ii]:.1f}ppm"
    labels = {'xdata': 'tau [s]', 'ydata': 'Signal', 'xilt': 'T1 [s]',
              'yres': 'Residuals',
              'titulo': f"expn {expn}, segment {ii+1}/{Nsegments}: "
                        f"{ppmAxis_reduced[ii]:.1f} ppm, alpha = {alpha:g}"}
    # ILT changes the global font size and prints every 1000 iterations
    with plt.rc_context(), contextlib.redirect_stdout(io.StringIO()):
        ilt = ILT(alpha=alpha, rango=T1_range, kernel=T1_kernel, Nilt=Nilt,
                  figure="ILT segment" if save_ilt else None,
                  labels=labels, savepath=savepath_segments)
        ilt.DoTheStuff(ydata2d_reduced[:, ii], tau, muestra=name)
    if save_ilt:
        plt.close(ilt.fig)
    iltft[:, ii] = ilt.yilt
    R2_values[ii] = ilt.r_squared
T1_axis = ilt.xilt
if save_ilt:
    print(f"Saved {Nsegments} segments in {savepath_segments}")


#%% ILT map (ppm-T1) with projections, and the T1 distribution at one ppm
#########################################################
#########################################################
# This block can be run alone once the ILT block has been run.

# Uncomment to open the map in its own window, where clicking or dragging on it
# moves the slice ("inline" instead of "qt" goes back to static figures):
# get_ipython().run_line_magic("matplotlib", "qt")

slice_ppm = 10    # (initial) position of the slice
map_vmax = 1# 0.8    # top of the color scale, as a fraction of the maximum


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


plt.close("ILT map")   # the one from a previous run of this block
fig_map = plt.figure("ILT map", figsize=(10, 7))

gs = GridSpec(
    2, 2,
    width_ratios=[4, 1],
    height_ratios=[1, 4],
    hspace=0.05,
    wspace=0.05
)

ax_top = fig_map.add_subplot(gs[0, 0])
ax_map = fig_map.add_subplot(gs[1, 0], sharex=ax_top)
ax_right = fig_map.add_subplot(gs[1, 1], sharey=ax_map)

# -------------------------------------------------------------------------
# Main ILT map
# -------------------------------------------------------------------------


ax_map.pcolormesh(
    ppmAxis_reduced,
    T1_axis,
    iltft,
    vmax=map_vmax * iltft.max()
)
ax_map.axhline(tau.max(), color='w', ls='--', lw=0.8)  # longest delay

ax_map.set_yscale('log')
ax_map.set_xlim(np.max(ppmAxis_reduced), np.min(ppmAxis_reduced))
ax_map.set_ylim(top=2)
ax_map.set_xlabel("ppm")
ax_map.set_ylabel("T1 [s]")

# -------------------------------------------------------------------------
# Sum over T1 -> TOP (spectrum at full recovery)
# -------------------------------------------------------------------------
ax_top.plot(ppmAxis_reduced, np.sum(iltft, axis=0))
ax_top.set_ylabel("Projection")
ax_top.set_ylim(bottom=0)
# Hide x tick labels because they are shown on the main map
ax_top.tick_params(axis="x", labelbottom=False)

# -------------------------------------------------------------------------
# Sum over ppm -> RIGHT (T1 distribution of the whole spectrum)
# -------------------------------------------------------------------------
ax_right.plot(np.sum(iltft, axis=1), T1_axis, label="projection")
ax_right.axhline(tau.max(), color='grey', ls='--', lw=0.8)
ax_right.set_xlabel("Projection")
ax_right.set_xlim(left=0)
# Hide y tick labels because they are shown on the main map
ax_right.tick_params(axis="y", labelleft=False, labelright=True)
ax_right.set_ylim(top=2)

fig_map.suptitle(f"expn {expn}; ILT alpha = {alpha:g}; {baseline_label}\n"
                 f"dashed: longest delay ({tau.max():g} s)", fontsize=10)
if save_ilt:
    fig_map.savefig(os.path.join(savepath_ilt, "ILT_map.png"), dpi=150,
                    bbox_inches="tight")
    print(f"Saved ILT_map.png in {savepath_ilt}")

# After saving, so that the .png does not include the slice
add_T1_slice(ax_map, ax_right, ppmAxis_reduced, T1_axis, iltft, slice_ppm)

plt.show()


#%% R2 of the ILT vs ppm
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


#%% Data: signal vs ppm and tau
#########################################################
#########################################################

fig, axs = plt.subplots(ncols=2, figsize=(10, 5))

ax = axs[0]
ax.plot(ppmAxis_reduced, ydata2d_reduced.T, 'o-')
ax.set_xlim(np.max(ppmAxis_reduced), np.min(ppmAxis_reduced))
ax.set_xlabel("ppm")
ax.set_ylabel("Signal")

ax = axs[1]
ax.plot(tau, ydata2d_reduced, 'o-')
ax.set_xlabel("tau [s]")
ax.set_ylabel("Signal")


#%% Data: ppm-tau map with projections
#########################################################
#########################################################

fig = plt.figure(figsize=(10, 7))
ax_top = fig.add_subplot(gs[0, 0])
ax_map = fig.add_subplot(gs[1, 0], sharex=ax_top)
ax_right = fig.add_subplot(gs[1, 1], sharey=ax_map)

ax_map.pcolormesh(
    ppmAxis_reduced,
    tau,
    ydata2d_reduced
)
ax_map.set_xlim(np.max(ppmAxis_reduced), np.min(ppmAxis_reduced))
ax_map.set_xlabel("ppm")
ax_map.set_ylabel("tau [s]")

ax_top.plot(ppmAxis_reduced, np.sum(ydata2d_reduced, axis=0))
ax_top.set_ylabel("Projection")
ax_top.set_ylim(bottom=0)
ax_top.tick_params(axis="x", labelbottom=False)

ax_right.plot(np.sum(ydata2d_reduced, axis=1), tau)
ax_right.set_xlabel("Projection")
ax_right.set_xlim(left=0)
ax_right.tick_params(axis="y", labelleft=False)

plt.show()
# %%
