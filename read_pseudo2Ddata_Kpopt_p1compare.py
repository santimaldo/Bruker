# -*- coding: utf-8 -*-
"""
Kpopt field sweeps recorded with different pulse lengths (p1), on a shared
field axis.

Same processing and figure style as ``read_pseudo2Ddata_Kpopt_histeresis_avg.py``
but for single, one-way field sweeps: no cycles, so no averaging and no
hysteresis. Each experiment gets its own figure (and, optionally, video);
they all share the same DeltaB axis, so the figures can be compared
directly.

Workflow (per experiment)
-------------------------
1. Reference the ppm axis: ``ppmAxis -= ppmzero_at_central_bsms`` (one value
   per experiment, in ``infos``).
2. Optional baseline correction (``use_baseline``) with the experiment's own
   ``baseline_regions`` and ``poly_order`` (``kpopt_baseline``). Tune them
   first with ``read_pseudo2Ddata_Kpopt_histeresis_baseline.py``, which reads
   the same ``infos`` entries.
3. Shift every row by its BSMS value and integrate over ``ppmRanges``.

Field axis
----------
DeltaB = 0 is the BSMS value where the highest-ppm integration range reaches
its maximum integral in the reference experiment (``reference_expn``). The
same BSMS value is used for every experiment:
``DeltaB = (bsms - central_bsms) * mT_per_bsms``.

Figure (one per experiment)
---------------------------
Left: map of the spectra (ppm vs acquisition index, DeltaB on the right
axis) and, below it, the 1D slice at the current index. Right, full height:
the field profile (integral vs DeltaB) of every integration range, each
normalized to its own maximum and stacked with ``loop_offset`` (highest ppm
at the top), with the current point circled in red. The still image shows
``slice_dB_mT``; ``export_indices`` adds stills at chosen indices, and
``make_video = True`` saves a video stepping through the indices.

Outputs (in ``<savepath_base>/nexp<expn>_<muestra>``): ``integrals_vs_field.csv``
(settings in its first line, read back with ``pd.read_csv(..., comment="#")``;
integrals per scan, as the data are divided by NS*RG), ``2dMap.png``,
``2dMap_indexNNN.png`` and, optionally, ``field_sweep.mp4`` (or ``.gif``).
In ``savepath_base``: ``max_integrals.csv``, the maximum integral of every
range in every experiment and its ratio to the reference experiment.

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

    Same as in ``read_pseudo2Ddata_Kpopt_histeresis.py``.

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

    Same as in ``read_pseudo2Ddata_Kpopt_histeresis.py``: looks on the PATH,
    then in the running conda environment, and sets
    ``animation.ffmpeg_path`` if found there.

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


def sweep_map_figure(ppmAxis, spec_2D, bsms, DeltaB, integrals, ppmRanges,
                     plotRange, title="", vmax=1.0, map_cmap="Blues",
                     loop_offset=1.15, field_lim=None):
    """
    Figure of a one-way Kpopt field sweep: map, slice and stacked profiles.

    Layout as in ``read_pseudo2Ddata_Kpopt_histeresis_avg.py``: left column,
    map of the spectra (ppm vs acquisition index, with DeltaB on a right
    axis when the sweep is monotonic) and below it the 1D slice at the
    current index; right column, full height, the field profile (integral vs
    DeltaB) of every integration range, each normalized to its own maximum
    and stacked with a vertical offset, highest ppm at the top. The current
    point is marked by a red line on the map and red circles on the profiles.

    Parameters
    ----------
    ppmAxis : np.ndarray
        Common ppm axis, shape (N_ppm,).
    spec_2D : np.ndarray
        BSMS-shifted spectra, shape (N_rows, N_ppm).
    bsms : np.ndarray
        BSMS value of each row, shape (N_rows,).
    DeltaB : np.ndarray
        Field offset of each row in mT, shape (N_rows,).
    integrals : np.ndarray
        Integrals, shape (N_rows, N_ranges).
    ppmRanges : list of [float, float]
        Integration ranges: dotted edges on the map, shaded on the slice.
    plotRange : [float, float]
        ppm limits of the map and slice; data outside are not drawn.
    title : str, optional
        Title of the map.
    vmax : float, optional
        Top of the color scale as a fraction of the maximum spectrum.
    map_cmap : str, optional
        Colormap of the map (sequential).
    loop_offset : float, optional
        Vertical distance between consecutive profiles, in units of the
        normalized integral (above 1 keeps them apart).
    field_lim : [float, float], optional
        DeltaB range shown, in mT: the profiles' x axis and the map's index
        axis are limited to the rows inside it, and the profiles are
        normalized to their maximum inside it. None shows every row.

    Returns
    -------
    fig : matplotlib.figure.Figure
        The figure, showing index 0.
    show_index : callable
        ``show_index(j)`` moves the cursor, slice and profile markers to
        index ``j`` and returns the artists that changed. Use it as the
        update function of a ``FuncAnimation``.

    Notes
    -----
    Range colors come from viridis, bluest for the highest-ppm range and
    yellowest for the lowest. With more than 3 ranges the profiles show
    lines only, no markers.
    """
    n_rows = len(bsms)
    index = np.arange(n_rows)
    n_ranges = len(ppmRanges)
    # rows shown: those inside field_lim (all if None)
    if field_lim is None:
        shown = np.ones(n_rows, dtype=bool)
    else:
        shown = (DeltaB >= min(field_lim)) & (DeltaB <= max(field_lim))
    shown_rows = np.flatnonzero(shown)
    I_norm = integrals / np.nanmax(np.abs(integrals[shown]), axis=0)
    range_labels = [f"{r[0]} to {r[1]} ppm" for r in ppmRanges]
    # range colors from viridis: bluest at the highest ppm, yellowest at the lowest
    centers = np.array([np.mean(r) for r in ppmRanges])
    rank = np.argsort(np.argsort(-centers))          # 0 = highest ppm
    cmap_ranges = plt.get_cmap("viridis")
    range_colors = [cmap_ranges(rank[ii] / max(n_ranges - 1, 1))
                    for ii in range(n_ranges)]
    # vertical offset of each profile: highest ppm at the top
    offsets = (n_ranges - 1 - rank) * loop_offset
    # with many ranges, lines only (no markers)
    marker = "o" if n_ranges <= 3 else "None"
    # crop to plotRange: faster drawing, especially for the video
    in_plotRange = (ppmAxis <= max(plotRange)) & (ppmAxis >= min(plotRange))
    ppmAxis = ppmAxis[in_plotRange]
    spec_2D = spec_2D[:, in_plotRange]

    fig = plt.figure(figsize=(13, 8))
    gs = fig.add_gridspec(2, 2, width_ratios=[3, 2], height_ratios=[3, 2])
    ax_map = fig.add_subplot(gs[0, 0])
    ax_slice = fig.add_subplot(gs[1, 0], sharex=ax_map)
    ax_prof = fig.add_subplot(gs[:, 1])

    # map of the spectra
    half = 0.5 * (ppmAxis[1] - ppmAxis[0])
    pcm = ax_map.imshow(spec_2D, aspect="auto", origin="lower",
                        interpolation="nearest", cmap=map_cmap,
                        vmax=np.max(spec_2D)*vmax,
                        extent=[ppmAxis[0] - half, ppmAxis[-1] + half,
                                -0.5, n_rows - 0.5])
    ax_map.set_xlim(max(plotRange), min(plotRange))   # NMR convention
    ax_map.set_ylim(shown_rows.min() - 0.5, shown_rows.max() + 0.5)
    ax_map.set_ylabel("Index")
    ax_map.set_title(title, fontsize=10)
    ax_map.tick_params(labelbottom=False)
    for ppmRange in ppmRanges:
        for edge in ppmRange:
            ax_map.axvline(edge, color="0.3", ls=":", lw=0.6)
    cax = ax_map.inset_axes([0.97, 0.05, 0.015, 0.9])
    cbar = fig.colorbar(pcm, cax=cax)
    cbar.ax.tick_params(labelsize=7)
    # DeltaB on the right axis (index <-> DeltaB is one-to-one if monotonic)
    dB_steps = np.diff(DeltaB)
    if np.all(dB_steps > 0) or np.all(dB_steps < 0):
        order = np.argsort(DeltaB)
        ax_dB = ax_map.secondary_yaxis(
            "right",
            functions=(lambda i: np.interp(i, index, DeltaB),
                       lambda b: np.interp(b, DeltaB[order], index[order])))
        ax_dB.set_ylabel(r"$\Delta B$ (mT)")

    # slice
    for ii, ppmRange in enumerate(ppmRanges):
        ax_slice.axvspan(min(ppmRange), max(ppmRange), color=range_colors[ii],
                         alpha=0.25, lw=0)
    (slice_line,) = ax_slice.plot(ppmAxis, spec_2D[0], color="k", lw=1.5)
    ax_slice.set_ylim(np.min(spec_2D), 1.05 * np.max(spec_2D))
    ax_slice.set_xlabel(r"$\delta$ (ppm)")
    ax_slice.set_ylabel("NMR signal [a.u.]")
    ax_slice.grid(alpha=.3)

    # field profiles, stacked
    prof_markers = []
    yticks, yticklabels = [], []
    for ii in range(n_ranges):
        off = offsets[ii]
        ax_prof.axhline(off, color="0.8", lw=0.6, zorder=0)
        ax_prof.plot(DeltaB[shown], off + I_norm[shown, ii], marker=marker,
                     ls="-", ms=3, lw=1, color=range_colors[ii])
        # range label next to its profile
        ax_prof.text(0.98, off + 0.6, range_labels[ii], color=range_colors[ii],
                     transform=ax_prof.get_yaxis_transform(), ha="right",
                     va="center", fontsize=9, fontweight="bold")
        (mk,) = ax_prof.plot(DeltaB[0], off + I_norm[0, ii], "o", ms=9,
                             markerfacecolor="none", markeredgecolor="r",
                             markeredgewidth=2)
        prof_markers.append(mk)
        yticks += [off, off + 1]
        yticklabels += ["0", "1"]
    ax_prof.set_yticks(yticks, yticklabels, fontsize=7)
    ax_prof.set_ylim(-0.15, offsets.max() + 1.15)
    if field_lim is not None:
        ax_prof.set_xlim(min(field_lim), max(field_lim))
    ax_prof.set_xlabel(r"$\Delta B$ (mT)")
    ax_prof.set_ylabel("Normalized integral (stacked)")
    ax_prof.set_title("Field profiles (each normalized to its maximum)",
                      fontsize=10)
    ax_prof.grid(axis="x", alpha=.3)

    cursor = ax_map.axhline(0, color="r", lw=1)

    def show_index(j):
        """
        Show the spectrum at index ``j`` and move the cursor and markers.

        Parameters
        ----------
        j : int
            Row index; clipped to the valid range.

        Returns
        -------
        list of matplotlib.artist.Artist
            The artists that changed.
        """
        j = int(np.clip(j, 0, n_rows - 1))
        slice_line.set_ydata(spec_2D[j])
        cursor.set_ydata([j, j])
        for ii, mk in enumerate(prof_markers):
            mk.set_data([DeltaB[j]], [offsets[ii] + I_norm[j, ii]])
        ax_slice.set_title(f"Index {j}:  bsms={bsms[j]:.0f},  "
                           rf"$\Delta B$={DeltaB[j]:+.3f} mT", fontsize=9)
        return [slice_line, cursor, *prof_markers, ax_slice.title]

    show_index(0)
    fig.tight_layout()
    return fig, show_index

################## end Functions #######################


#=======================================================================
path  =rf"{NMRDATA}\400dnp\2026-12-06_3.2mm_Li-KBr_DNP1/"
# directorio de guardado
savepath_base= rf"{HOME}\LiMetal\DNP\analysis\2026-12_20deg-flip\7Li_0kHz_p1-comparison/"
# sample label, expn, "0 ppm"@bsms=0 (para calibrar), (ignored here: DeltaB=0
# comes from reference_expn), baseline_regions, poly_order.
# Same entries as in read_pseudo2Ddata_Kpopt_histeresis_baseline.py: tune the
# baseline there and copy the entries here.
infos = []
infos.append(["p1-1.15us", 43, -73.41, None, [[600, 450], [-200, -600]], 3])
infos.append(["p1-5.25us", 41, -115.44, None, [[600, 400], [-120, -250]], 4])
reference_expn = 43   # DeltaB = 0 at its maximum integral of the highest-ppm range
# - - - - - -
plotRange = [300,-50]
# rango de integracion
ppmRanges = [[300, 250],
             [250, 150],
             [150, 50],
             [50, -50],
            ]
vmax = 0.5            # color vmax, as a fraction of each map's maximum [0-1]
map_cmap = "Blues_r"  # colormap of the 2D maps (sequential)
loop_offset = 1.15    # vertical distance between the stacked profiles
field_lim_mT = [-0.75, 0.75]   # DeltaB shown in the figures and video (None: all);
                               # the CSV files keep every row
slice_dB_mT = 0.0     # still image: slice closest to this field
export_indices = []   # extra stills at these indices (2dMap_index027.png, ...)
#- - - - baseline - - - - -
use_baseline = True   # per-experiment regions and order come from infos
#- - - - video - - - - - -
make_video = False
fps = 10          # frames per second
frame_step = 1    # use every n-th index
dpi = 100


#---------PROCESS EVERY EXPERIMENT-------
results = {}
for info in infos:
    muestra, expn, ppmzero_at_central_bsms, _, regions_i, order_i = info

    path_2D = f"{path}/{expn}/"
    datos = DatosProcesados2D(path_2D, read_pp = False)
    datos.espectro.ppmAxis -= ppmzero_at_central_bsms
    ppmAxis = datos.espectro.ppmAxis
    spec = datos.espectro.real

    # TD1 may be zero-filled: keep only the rows that have a bsms value
    bsms_field = read_bsms_field(path_2D)
    n_rows = min(len(bsms_field), spec.shape[0])
    if len(bsms_field) > spec.shape[0]:
        print(f"WARNING: expn {expn}: {len(bsms_field)} bsms values but only "
              f"{spec.shape[0]} spectra; using the first {n_rows}.")
    bsms_field = bsms_field[:n_rows]
    spec = spec[:n_rows]

    # baseline (optional), on the unshifted rows
    if use_baseline:
        spec, _, _, _ = baseline_correct_rows(
            ppmAxis, spec, bsms_field, regions_i, order_i)
        baseline_label = f"baseline: order {order_i}, regions {regions_i} ppm"
    else:
        baseline_label = "baseline: none (TopSpin 2rr)"

    # BSMS shift + integrals (all rows share ppmAxis after the shift)
    spec_2D = np.zeros((n_rows, len(ppmAxis)))
    integrals = np.zeros((n_rows, len(ppmRanges)))
    for kk in range(n_rows):
        spec1d = shift_spectrum_by_bsms(spec[kk,:], ppmAxis, bsms_field[kk])
        spec_2D[kk] = spec1d
        for ii, ppmRange in enumerate(ppmRanges):
            integrals[kk, ii] = integrate_range(ppmAxis, spec1d, ppmRange)

    results[expn] = {"muestra": muestra, "ppmAxis": ppmAxis, "spec_2D": spec_2D,
                     "bsms": bsms_field, "integrals": integrals,
                     "baseline_label": baseline_label}
    print(f"expn {expn} ({muestra}): {n_rows} rows, {baseline_label}")
#----------------------------------------

#---------SHARED FIELD AXIS--------------
# DeltaB = 0: maximum integral of the highest-ppm range in the reference
i_top = int(np.argmax([np.mean(r) for r in ppmRanges]))
ref = results[reference_expn]
central_bsms = ref["bsms"][np.argmax(ref["integrals"][:, i_top])]
field_label = (f"DeltaB = 0 at bsms {central_bsms:.0f} (max of "
               f"{ppmRanges[i_top][0]} to {ppmRanges[i_top][1]} ppm, expn {reference_expn})")
print(field_label)

# maximum integral per scan of every range, and ratio to the reference
max_rows = []
for expn, r in results.items():
    row = {"expn": expn, "muestra": r["muestra"]}
    for ii, ppmRange in enumerate(ppmRanges):
        name = f"{ppmRange[0]}_{ppmRange[1]}"
        row[f"max_integral_{name}"] = np.max(r["integrals"][:, ii])
        row[f"ratio_to_expn{reference_expn}_{name}"] = (
            np.max(r["integrals"][:, ii]) / np.max(ref["integrals"][:, ii]))
    max_rows.append(row)
df_max = pd.DataFrame(max_rows)
os.makedirs(savepath_base, exist_ok=True)
df_max.to_csv(os.path.join(savepath_base, "max_integrals.csv"), index=False)
print(df_max.filter(regex="expn|muestra|ratio").to_string(index=False))
#----------------------------------------

for expn, r in results.items():
    muestra = r["muestra"]
    savepath = os.path.join(savepath_base, f"nexp{expn}_{muestra}")
    os.makedirs(savepath, exist_ok=True)
    DeltaB_mT = (r["bsms"] - central_bsms) * mT_per_bsms

    #-----------------------SAVE-------------------------------------
    df = pd.DataFrame({"index": np.arange(len(r["bsms"])),
                       "bsms": r["bsms"],
                       "bsms_centred": r["bsms"] - central_bsms,
                       "DeltaB_mT": DeltaB_mT})
    for ii, ppmRange in enumerate(ppmRanges):
        df[f"integral_{ppmRange[0]}_{ppmRange[1]}"] = r["integrals"][:, ii]
    # first line: settings (read back with pd.read_csv(..., comment="#"))
    with open(os.path.join(savepath, "integrals_vs_field.csv"), "w",
              newline="") as f:
        f.write(f"# {r['baseline_label']}; {field_label}\n")
        df.to_csv(f, index=False)
    #----------------------------------------------------------------

    #%%================================================================
    # Figure: map + slice + stacked field profiles
    #==================================================================
    fig, show_index = sweep_map_figure(
        r["ppmAxis"], r["spec_2D"], r["bsms"], DeltaB_mT, r["integrals"],
        ppmRanges, plotRange,
        title=(f"{muestra}; expn {expn}; {field_label}\n{r['baseline_label']}"),
        vmax=vmax, map_cmap=map_cmap, loop_offset=loop_offset,
        field_lim=field_lim_mT)
    # still image: slice closest to slice_dB_mT
    show_index(np.argmin(np.abs(DeltaB_mT - slice_dB_mT)))
    fig.savefig(os.path.join(savepath, "2dMap.png"))
    # extra stills at chosen indices (same frames as in the video)
    for j in export_indices:
        if not 0 <= j < len(r["bsms"]):
            print(f"WARNING: export index {j} outside 0-{len(r['bsms']) - 1}; skipped.")
            continue
        show_index(j)
        fig.savefig(os.path.join(savepath, f"2dMap_index{j:03d}.png"))
    if not make_video:
        continue

    #%%================================================================
    # Video (make_video = True): same figure, one frame per index
    #==================================================================
    frames = np.arange(0, len(r["bsms"]), frame_step)
    if field_lim_mT is not None:   # only the rows inside the field window
        in_lim = ((DeltaB_mT[frames] >= min(field_lim_mT))
                  & (DeltaB_mT[frames] <= max(field_lim_mT)))
        frames = frames[in_lim]
    # blit=False: the slice title is outside the axes and must be redrawn
    anim = animation.FuncAnimation(fig, show_index, frames=frames,
                                   interval=1000 / fps, blit=False)
    # Write to the local temp folder, then move: OneDrive can sync the file
    # while ffmpeg is still writing it, which corrupts the MP4.
    if find_ffmpeg():
        name = "field_sweep.mp4"
        writer = animation.FFMpegWriter(fps=fps)
    else:
        name = "field_sweep.gif"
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
