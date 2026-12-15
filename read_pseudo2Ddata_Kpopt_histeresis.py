# -*- coding: utf-8 -*-
"""
Hysteresis analysis of Kpopt pseudo-2D data (field swept up and down).

Reads a Kpopt pseudo-2D experiment, recalibrates the field of every row from
its BSMS value (same workflow as ``read_pseudo2Ddata_Kpopt_Gabriel.py``) and
shows the spectra as a function of the acquisition *index* rather than of the
field. When the field is swept forward and back, the same field occurs at
several indices, so index is the only axis that keeps the history.

Workflow
--------
1. Reference the ppm axis: ``ppmAxis -= ppmzero_at_central_bsms``.
2. Shift every row by its BSMS value with ``shift_spectrum_by_bsms`` (moves
   the spectrum by a whole number of points, so all rows share one ppm axis).
3. Convert BSMS to field: ``DeltaB = (bsms - central_bsms) * mT_per_bsms``,
   where ``central_bsms`` is ``set0mT_tothis_bsms`` (or the BSMS value of the
   tallest spectrum if that is None).
4. Integrate each row over every range in ``ppmRanges``.

Optional baseline correction (``use_baseline = True``): before step 2, a
polynomial baseline is subtracted from every row with
``kpopt_baseline.baseline_correct_rows``. Check the regions and order with
``read_pseudo2Ddata_Kpopt_histeresis_baseline.py`` first. The outputs keep
their names; the baseline settings are written in the CSV header and the
figure title.

Figure
------
Map (ppm vs index), DeltaB vs index, integrals vs index, the 1D slice at
0 mT, and the hysteresis loop (integral vs DeltaB) with that point marked.
With ``make_video = True`` the same figure is also saved as a video stepping
through the indices in acquisition order (MP4 if ffmpeg is found, otherwise
GIF).

@author: Santi
"""

from paths import NMRDATA, HOME
import matplotlib as mpl
import matplotlib.pyplot as plt
from matplotlib import animation
import numpy as np
import pandas as pd
import os
import shutil
import sys
import tempfile
from Datos import *
from kpopt_utils import read_bsms_field, shift_spectrum_by_bsms
from kpopt_baseline import baseline_correct_rows
from scipy.integrate import simpson


################## Functions ###########################
# conversion factor:
mT_per_bsms = (-1.1665e-2*1e-6*9.42)*1e3


def integrate_range(ppmAxis, spec1d, ppmRange):
    """
    Integrate a 1D spectrum over a ppm range.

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


def find_ffmpeg():
    """
    Make ffmpeg available to matplotlib, if it can be found.

    Looks on the PATH first, then in the running conda environment
    (``<sys.prefix>/Library/bin`` on Windows, ``<sys.prefix>/bin`` elsewhere),
    which is where conda installs it even when the environment is not
    activated. If found there, sets ``animation.ffmpeg_path``.

    Returns
    -------
    bool
        True if matplotlib can write MP4 with ffmpeg.
    """
    if animation.writers.is_available("ffmpeg"):
        return True
    exe = "ffmpeg.exe" if os.name == "nt" else "ffmpeg"
    for folder in (os.path.join(sys.prefix, "Library", "bin"),
                   os.path.join(sys.prefix, "bin")):
        candidate = os.path.join(folder, exe)
        if os.path.isfile(candidate):
            mpl.rcParams["animation.ffmpeg_path"] = candidate
            return True
    return shutil.which("ffmpeg") is not None


def index_map_figure(ppmAxis, spec_2D, bsms_field, DeltaB_mT, integrals,
                     ppmRanges, plotRange, title="", vmax=1.0):
    """
    Figure of spectra vs acquisition index, with slice and hysteresis loop.

    Layout: map (ppm vs index), DeltaB vs index, normalized integrals vs
    index (top row); 1D slice at the current index and hysteresis loop
    (normalized integral vs DeltaB) with the current point circled in red
    (bottom row). Red horizontal cursors mark the current index on the top
    panels.

    Parameters
    ----------
    ppmAxis : np.ndarray
        Common ppm axis of all rows, shape (N_ppm,).
    spec_2D : np.ndarray
        Real spectra, shape (N_rows, N_ppm), already BSMS-corrected.
    bsms_field : np.ndarray
        BSMS value of each row, shape (N_rows,).
    DeltaB_mT : np.ndarray
        Field offset of each row in mT, shape (N_rows,).
    integrals : np.ndarray
        Integral of each row over each range, shape (N_rows, len(ppmRanges)).
    ppmRanges : list of [float, float]
        Integration ranges: dotted edges on the map, shaded on the slice in
        the color of their integral curve.
    plotRange : [float, float]
        ppm limits of the map and slice; data outside are not drawn.
    title : str, optional
        Title of the map.
    vmax : float, optional
        Top of the color scale as a fraction of the global maximum.

    Returns
    -------
    fig : matplotlib.figure.Figure
        The figure, showing index 0.
    show_index : callable
        ``show_index(i)`` moves every cursor and the slice to index ``i``
        (clipped to the valid range) and returns the artists that changed.
        Use it as the update function of a ``FuncAnimation``.
    """
    n_rows = spec_2D.shape[0]
    index = np.arange(n_rows)
    # sweep direction of each point: +1 field going up, -1 going down
    sweep_dir = np.sign(np.gradient(DeltaB_mT))
    integ_norm = integrals / np.max(np.abs(integrals), axis=0)
    range_labels = [f"{r[0]} to {r[1]} ppm" for r in ppmRanges]
    # crop to plotRange: every video frame redraws the whole figure, so
    # drawing only the visible points makes rendering much faster
    in_plotRange = (ppmAxis <= max(plotRange)) & (ppmAxis >= min(plotRange))
    ppmAxis = ppmAxis[in_plotRange]
    spec_2D = spec_2D[:, in_plotRange]

    fig = plt.figure(figsize=(13, 8))
    gs = fig.add_gridspec(2, 3, width_ratios=[3, 1, 1], height_ratios=[3, 2])
    ax_map = fig.add_subplot(gs[0, 0])
    ax_B = fig.add_subplot(gs[0, 1], sharey=ax_map)
    ax_int = fig.add_subplot(gs[0, 2], sharey=ax_map)
    ax_slice = fig.add_subplot(gs[1, 0], sharex=ax_map)
    ax_loop = fig.add_subplot(gs[1, 1:])

    # map; colorbar inside the axes so the map keeps the slice's width
    # imshow (one image) instead of pcolormesh (one quad per point): the ppm
    # axis is uniform, and the extent puts pixel edges half a step outside
    # the first/last ppm values
    half = 0.5 * (ppmAxis[1] - ppmAxis[0])
    pcm = ax_map.imshow(spec_2D, aspect="auto", origin="lower",
                        interpolation="nearest", cmap="inferno",
                        vmax=np.max(spec_2D)*vmax,
                        extent=[ppmAxis[0] - half, ppmAxis[-1] + half,
                                index[0] - 0.5, index[-1] + 0.5])
    ax_map.set_xlim(max(plotRange), min(plotRange))   # NMR convention
    ax_map.set_ylim(index[0] - 0.5, index[-1] + 0.5)
    ax_map.set_ylabel("Index")
    ax_map.set_title(title)
    ax_map.tick_params(labelbottom=False)
    for ppmRange in ppmRanges:
        for edge in ppmRange:
            ax_map.axvline(edge, color="w", ls=":", lw=0.6)
    cax = ax_map.inset_axes([0.97, 0.05, 0.015, 0.9])
    cbar = fig.colorbar(pcm, cax=cax)
    cbar.ax.tick_params(colors="w", labelsize=7)
    cbar.ax.yaxis.get_offset_text().set_color("w")

    # DeltaB vs index (shows the sweep path)
    ax_B.plot(DeltaB_mT, index, "o-", color="k", ms=3)
    ax_B.axvline(0, color="grey", ls="--", lw=0.5)
    ax_B.set_xlabel(r"$\Delta B$ (mT)")
    ax_B.set_title("Field sweep")
    ax_B.grid(alpha=.3)
    ax_B.tick_params(labelleft=False)

    # normalized integrals vs index
    for ii in range(len(ppmRanges)):
        ax_int.plot(integ_norm[:, ii], index, "o-", ms=3, color=f"C{ii}",
                    label=range_labels[ii])
    ax_int.set_xlabel("Normalized integral")
    ax_int.set_title("Integrals")
    ax_int.legend(fontsize=7)
    ax_int.grid(alpha=.3)
    ax_int.tick_params(labelleft=False)

    # slice: fixed y-range (global extremes) so intensities are comparable
    # integration ranges shaded with the colors of the integral curves
    for ii, ppmRange in enumerate(ppmRanges):
        ax_slice.axvspan(min(ppmRange), max(ppmRange), color=f"C{ii}",
                         alpha=0.15, lw=0)
    (slice_line,) = ax_slice.plot(ppmAxis, spec_2D[0], color="k")
    ax_slice.set_ylim(np.min(spec_2D), 1.05 * np.max(spec_2D))
    ax_slice.set_xlabel(r"$\delta$ (ppm)")
    ax_slice.set_ylabel("NMR signal [a.u.]")
    ax_slice.grid(alpha=.3)

    # hysteresis loop: normalized integral vs DeltaB; square marks the start
    loop_markers = []
    for ii in range(len(ppmRanges)):
        ax_loop.plot(DeltaB_mT, integ_norm[:, ii], "o-", ms=3, lw=1,
                     color=f"C{ii}", label=range_labels[ii])
        ax_loop.plot(DeltaB_mT[0], integ_norm[0, ii], "s", ms=7,
                     color=f"C{ii}", markerfacecolor="white")
        (mk,) = ax_loop.plot(DeltaB_mT[0], integ_norm[0, ii], "o", ms=9,
                             markerfacecolor="none", markeredgecolor="r",
                             markeredgewidth=2)
        loop_markers.append(mk)
    ax_loop.set_xlabel(r"$\Delta B$ (mT)")
    ax_loop.set_ylabel("Normalized integral")
    ax_loop.set_title("Hysteresis loop (square = first point)", fontsize=9)
    ax_loop.grid(alpha=.3)

    cursors = [ax.axhline(0, color="r", lw=1)
               for ax in (ax_map, ax_B, ax_int)]

    def show_index(i):
        """
        Show the spectrum at index ``i`` and move every cursor to it.

        Parameters
        ----------
        i : int
            Row index; clipped to the valid range.

        Returns
        -------
        list of matplotlib.artist.Artist
            The artists that changed.
        """
        i = int(np.clip(i, 0, n_rows - 1))
        slice_line.set_ydata(spec_2D[i])
        for c in cursors:
            c.set_ydata([i, i])
        for ii, mk in enumerate(loop_markers):
            mk.set_data([DeltaB_mT[i]], [integ_norm[i, ii]])
        arrow = {1: "up", -1: "down"}.get(int(sweep_dir[i]), "-")
        ax_slice.set_title(f"Index {i}:  bsms={bsms_field[i]:.0f},  "
                           rf"$\Delta B$={DeltaB_mT[i]:+.3f} mT  "
                           f"(sweep {arrow})", fontsize=9)
        return [slice_line, *cursors, *loop_markers, ax_slice.title]

    show_index(0)
    fig.tight_layout()
    return fig, show_index

################## end Functions #######################


#=======================================================================
path  =rf"{NMRDATA}\400dnp\2026-12-06_3.2mm_Li-KBr_DNP1/"
# directorio de guardado
savepath_base= rf"{HOME}\LiMetal\DNP\analysis\2026-12_20deg-flip\7Li_0kHz_histeresis/"
# sample label, expn, "0 ppm"@bsms=0 (para calibrar), bsms@"0 mT"
infos = []
infos.append(["kpopt_p1-1.15us", 145, -82.77, -4500])
# - - - - - -
plotRange = [300,-50]
# rango de integracion
ppmRanges = [[300, 250],
             [240, 75 ],
             [25, -25],
            ]
vmax = 1  # color vmax, as a fraction of the global maximum [0-1]
#- - - - baseline - - - - -
# Polynomial baseline (kpopt_baseline.py). Check the settings first with
# read_pseudo2Ddata_Kpopt_histeresis_baseline.py and use the same values here.
use_baseline = True
# signal-free regions, in corrected ppm (after the BSMS shift)
baseline_regions = [[600, 450],
                    [-200, -600],
                   ]
poly_order = 3
#- - - - video - - - - - -
make_video = True
fps = 10          # frames per second
frame_step = 1    # use every n-th index (2 halves the length of the video)
dpi = 100


for info in infos:

    muestra, expn, ppmzero_at_central_bsms, set0mT_tothis_bsms = info
    savepath = os.path.join(savepath_base, f"nexp{expn}_{muestra}")
    os.makedirs(savepath, exist_ok=True)

    #---------IMPORT DATA--------------------
    path_2D = f"{path}/{expn}/"
    datos = DatosProcesados2D(path_2D, read_pp = False)
    datos.espectro.ppmAxis -= ppmzero_at_central_bsms
    ppmAxis = datos.espectro.ppmAxis
    spec = datos.espectro.real

    # TD1 may be zero-filled: keep only the rows that have a bsms value
    bsms_field = read_bsms_field(path_2D)
    n_rows = min(len(bsms_field), spec.shape[0])
    if len(bsms_field) > spec.shape[0]:
        print(f"WARNING: {len(bsms_field)} bsms values but only "
              f"{spec.shape[0]} spectra; using the first {n_rows}.")
    bsms_field = bsms_field[:n_rows]
    spec = spec[:n_rows]
    #----------------------------------------

    #---------BASELINE (optional)------------
    # on the unshifted rows; the regions are mapped with each row's shift
    if use_baseline:
        spec, _, _, rms_resid = baseline_correct_rows(
            ppmAxis, spec, bsms_field, baseline_regions, poly_order)
        baseline_label = (f"baseline: order {poly_order}, "
                          f"regions {baseline_regions} ppm")
    else:
        baseline_label = "baseline: none (TopSpin 2rr)"
    print(baseline_label)
    #----------------------------------------

    #---------BSMS correction + integrals----
    # all rows share ppmAxis after the integer-point shift
    spec_2D = np.zeros((n_rows, len(ppmAxis)))
    integrals = np.zeros((n_rows, len(ppmRanges)))
    in_plotRange = (ppmAxis <= max(plotRange)) & (ppmAxis >= min(plotRange))
    height = np.zeros(n_rows)
    for kk in range(n_rows):
        spec1d = shift_spectrum_by_bsms(spec[kk,:], ppmAxis, bsms_field[kk])
        spec_2D[kk] = spec1d
        height[kk] = np.max(spec1d[in_plotRange])
        for ii, ppmRange in enumerate(ppmRanges):
            integrals[kk, ii] = integrate_range(ppmAxis, spec1d, ppmRange)

    if set0mT_tothis_bsms is None:
        central_bsms = bsms_field[np.argmax(height)]
    else:
        central_bsms = set0mT_tothis_bsms
    DeltaB_mT = (bsms_field - central_bsms) * mT_per_bsms
    #----------------------------------------

    #-----------------------SAVE-------------------------------------
    df = pd.DataFrame({"index": np.arange(n_rows),
                       "bsms": bsms_field,
                       "bsms_centred": bsms_field - central_bsms,
                       "DeltaB_mT": DeltaB_mT,
                       "sweep_dir": np.sign(np.gradient(DeltaB_mT)),
                       "height": height})
    for ii, ppmRange in enumerate(ppmRanges):
        df[f"integral_{ppmRange[0]}_{ppmRange[1]}"] = integrals[:, ii]
    # first line: baseline settings (read back with pd.read_csv(..., comment="#"))
    with open(os.path.join(savepath, "integrals_vs_index.csv"), "w",
              newline="") as f:
        f.write(f"# {baseline_label}\n")
        df.to_csv(f, index=False)
    #----------------------------------------------------------------

    #%%================================================================
    # Figure: map (ppm vs index) + side panels + slice + loop
    #==================================================================
    fig, show_index = index_map_figure(ppmAxis, spec_2D, bsms_field,
                                       DeltaB_mT, integrals, ppmRanges,
                                       plotRange,
                                       title=(f"cell: {muestra}; expn {expn}\n"
                                              f"{baseline_label}"),
                                       vmax=vmax)
    # still image at 0 mT
    show_index(np.argmin(np.abs(DeltaB_mT)))
    fig.savefig(os.path.join(savepath, "2dMap_vs_index.png"))
    if not make_video:
        continue

    #================================================================
    # Video (make_video = True): same figure, one frame per index
    #==================================================================
    frames = np.arange(0, n_rows, frame_step)
    # blit=False: the slice title is outside the axes and must be redrawn
    anim = animation.FuncAnimation(fig, show_index, frames=frames,
                                   interval=1000 / fps, blit=False)
    # Write to the local temp folder, then move: OneDrive can sync the file
    # while ffmpeg is still writing it, which corrupts the MP4.
    if find_ffmpeg():
        name = "hysteresis_vs_index.mp4"
        writer = animation.FFMpegWriter(fps=fps)
    else:
        name = "hysteresis_vs_index.gif"
        writer = animation.PillowWriter(fps=fps)
    tmpfile = os.path.join(tempfile.gettempdir(), f"{muestra}_{expn}_{name}")
    anim.save(tmpfile, writer=writer, dpi=dpi)
    filename = os.path.join(savepath, name)
    try:
        if os.path.exists(filename):
            os.remove(filename)
        shutil.move(tmpfile, filename)
        print(f"Saved: {filename}")
    except PermissionError:
        print(f"Could not write {filename} (open in another program?).\n"
              f"The video is in {tmpfile}")
    plt.close(fig)

plt.show()
# %%
