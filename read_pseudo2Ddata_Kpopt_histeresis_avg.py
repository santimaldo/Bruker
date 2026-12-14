# -*- coding: utf-8 -*-
"""
Hysteresis analysis of Kpopt pseudo-2D data, averaged over sweep cycles.

Same processing as ``read_pseudo2Ddata_Kpopt_histeresis.py`` (ppm
referencing, optional baseline correction, BSMS shift, integrals), but
instead of showing every acquisition index it averages the repeated cycles
of the field sweep into one *effective cycle*.

Averaging
---------
- The sweep is split into branches by the sign of the BSMS step. Increasing
  BSMS is called **down**, because the field decreases (``mT_per_bsms < 0``);
  decreasing BSMS is **up**.
- A cycle is one pair of consecutive branches (cycle 0 = the first two). The
  first ``skip_cycles`` cycles can be left out.
- Turning points (where the direction reverses) belong to both branches, so
  each branch covers every BSMS value and the averaged loop closes.
- Rows with the same BSMS value and direction are averaged: mean spectrum,
  mean integral and its standard error, std(ddof=1) / sqrt(n).
- Effective index: the averaged points ordered as in the first cycle (the
  first branch with its BSMS values in acquisition order, then the second).

Figure
------
Map of the averaged spectra (ppm vs effective index), DeltaB vs effective
index, averaged integrals with the standard error as a band, the 1D slice (every
instance in dark grey, alpha 0.5, dotted for cycle 0 if it is included;
their mean in black), and the averaged hysteresis loop with the standard
error as a shaded band (alpha 0.5; markers darker for down, lighter for up). The still image shows ``slice_dB_mT`` on the
``slice_direction`` branch. With ``make_video = True`` the figure is also
saved as a video stepping through the effective indices.

Outputs (in ``<savepath_base>/<muestra>``): ``integrals_avg.csv`` (settings
in its first line, read back with ``pd.read_csv(..., comment="#")``),
``2dMap_avg.png``, one ``2dMap_avg_indexNNN.png`` per entry of
``export_indices`` and, optionally, ``hysteresis_avg.mp4`` (or ``.gif``).

@author: Santi
"""

from paths import NMRDATA, HOME
import matplotlib as mpl
import matplotlib.pyplot as plt
from matplotlib import animation
from matplotlib.lines import Line2D
import matplotlib.colors as mcolors
import colorsys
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


def sweep_instances(bsms):
    """
    Split a back-and-forth BSMS sweep into branches and cycles.

    Parameters
    ----------
    bsms : np.ndarray
        BSMS value of each row, in acquisition order.

    Returns
    -------
    pd.DataFrame
        One line per (row, branch) instance, with columns ``row``, ``bsms``,
        ``segment`` (branch number, 0, 1, 2, ...), ``direction`` ("down" for
        increasing BSMS, i.e. decreasing field; "up" otherwise) and
        ``cycle`` (``segment // 2``). Turning points appear twice, once in
        each branch they join; the first and last rows appear once.

    Raises
    ------
    ValueError
        If two consecutive rows have the same BSMS value (no direction).
    """
    step = np.sign(np.diff(bsms))
    if np.any(step == 0):
        raise ValueError("two consecutive rows have the same bsms value")
    # branch number of each step: increases when the direction reverses
    segment = np.concatenate([[0], np.cumsum(step[1:] != step[:-1])])
    seg_dir = {s: step[np.flatnonzero(segment == s)[0]] for s in np.unique(segment)}
    rows = []
    for i in range(len(bsms)):
        segs = set()
        if i > 0:
            segs.add(segment[i - 1])   # step arriving at row i
        if i < len(step):
            segs.add(segment[i])       # step leaving row i
        for s in sorted(segs):
            rows.append({"row": i, "bsms": bsms[i], "segment": int(s),
                         "direction": "down" if seg_dir[s] > 0 else "up"})
    inst = pd.DataFrame(rows)
    inst["cycle"] = inst["segment"] // 2
    return inst


def average_cycles(inst, spec_2D, integrals):
    """
    Average spectra and integrals over instances with the same BSMS and direction.

    Parameters
    ----------
    inst : pd.DataFrame
        Instances to average, from ``sweep_instances`` (possibly filtered,
        e.g. without the first cycles).
    spec_2D : np.ndarray
        BSMS-shifted spectra of every row, shape (N_rows, N_ppm).
    integrals : np.ndarray
        Integrals of every row, shape (N_rows, N_ranges).

    Returns
    -------
    eff : pd.DataFrame
        One line per averaged point (effective index), in the order of the
        first cycle: columns ``direction``, ``bsms``, ``n`` (number of
        instances), ``rows`` and ``cycles`` (lists, one entry per instance).
    spec_avg : np.ndarray
        Mean spectrum of each averaged point, shape (N_eff, N_ppm).
    I_mean : np.ndarray
        Mean integral, shape (N_eff, N_ranges).
    I_se : np.ndarray
        Standard error of the integral, std(ddof=1) / sqrt(n); NaN where
        ``n == 1``. Shape (N_eff, N_ranges).
    """
    records, spec_avg, I_mean, I_se = [], [], [], []
    # directions and bsms values in order of first appearance
    for direction in dict.fromkeys(inst["direction"]):
        sub = inst[inst["direction"] == direction]
        for b in dict.fromkeys(sub["bsms"]):
            grp = sub[sub["bsms"] == b]
            rows = grp["row"].to_numpy()
            n = len(rows)
            I = integrals[rows]
            records.append({"direction": direction, "bsms": b, "n": n,
                            "rows": rows.tolist(),
                            "cycles": grp["cycle"].tolist()})
            spec_avg.append(spec_2D[rows].mean(axis=0))
            I_mean.append(I.mean(axis=0))
            I_se.append(I.std(axis=0, ddof=1) / np.sqrt(n) if n > 1
                        else np.full(I.shape[1], np.nan))
    return (pd.DataFrame(records), np.array(spec_avg),
            np.array(I_mean), np.array(I_se))


def shade_color(color, amount):
    """
    Darker or lighter version of any matplotlib color, same hue.

    Works in HLS space and changes only the lightness, so the hue and
    saturation are kept.

    Parameters
    ----------
    color : matplotlib color
        Any color matplotlib understands ("C0", "tab:red", "#1f77b4", ...).
    amount : float
        From -1 to 1. Negative darkens: the lightness is scaled by
        ``1 + amount`` (-1 gives black). Positive lightens: the lightness
        moves ``amount`` of the way to white (1 gives white). 0 returns the
        color unchanged.

    Returns
    -------
    tuple of float
        The shaded color as (r, g, b), each from 0 to 1.
    """
    h, l, s = colorsys.rgb_to_hls(*mcolors.to_rgb(color))
    if amount < 0:
        l *= 1 + amount
    else:
        l += (1 - l) * amount
    return colorsys.hls_to_rgb(h, min(max(l, 0.0), 1.0), s)


def avg_map_figure(ppmAxis, spec_avg, spec_2D, eff, DeltaB_eff, I_mean, I_se,
                   ppmRanges, plotRange, title="", vmax=1.0, dotted_cycle=None,
                   shade_down=-0.35, shade_up=0.45, map_cmap="Blues"):
    """
    Figure of cycle-averaged spectra vs effective index, with slice and loop.

    Layout: map of the averaged spectra (ppm vs effective index), DeltaB vs
    effective index, normalized mean integrals with the standard error as a
    band (top row); 1D slice at the current effective index and averaged
    hysteresis loop with the standard error as a band, current point circled
    in red (bottom row); its markers and bands are darker for the down branch
    and lighter for the up branch. A dashed line separates the two branches on the top
    panels.

    Parameters
    ----------
    ppmAxis : np.ndarray
        Common ppm axis, shape (N_ppm,).
    spec_avg : np.ndarray
        Mean spectra, shape (N_eff, N_ppm).
    spec_2D : np.ndarray
        BSMS-shifted spectra of every row, shape (N_rows, N_ppm); the
        instances of each averaged point are drawn from here.
    eff : pd.DataFrame
        Averaged points, from ``average_cycles``.
    DeltaB_eff : np.ndarray
        Field offset of each averaged point in mT, shape (N_eff,).
    I_mean, I_se : np.ndarray
        Mean integrals and standard errors, shape (N_eff, N_ranges).
    ppmRanges : list of [float, float]
        Integration ranges: dotted edges on the map, shaded on the slice.
    plotRange : [float, float]
        ppm limits of the map and slice; data outside are not drawn.
    title : str, optional
        Title of the map.
    vmax : float, optional
        Top of the color scale as a fraction of the maximum mean spectrum.
    dotted_cycle : int or None, optional
        Instances from this cycle are drawn dotted (None: all solid).
    shade_down, shade_up : float, optional
        Shading of the loop's markers for the down and up branches, as
        ``amount`` in ``shade_color`` (negative darker, positive lighter).
        Applied to the loop's markers and bands, and to its lines when the
        markers are hidden.
    map_cmap : str, optional
        Colormap of the map (sequential).

    Notes
    -----
    Range colors come from viridis, bluest for the highest-ppm range and
    yellowest for the lowest. With more than 3 ranges the integral and loop
    panels show lines and bands only, no markers.

    Returns
    -------
    fig : matplotlib.figure.Figure
        The figure, showing effective index 0.
    show_index : callable
        ``show_index(j)`` moves the cursors, slice and loop markers to
        effective index ``j`` and returns the artists that changed. Use it
        as the update function of a ``FuncAnimation``.
    """
    n_eff = len(eff)
    index = np.arange(n_eff)
    scale = np.nanmax(np.abs(I_mean), axis=0)
    I_norm, SE_norm = I_mean / scale, I_se / scale
    range_labels = [f"{r[0]} to {r[1]} ppm" for r in ppmRanges]
    directions = eff["direction"].to_numpy()
    # range colors from viridis: bluest at the highest ppm, yellowest at the lowest
    centers = np.array([np.mean(r) for r in ppmRanges])
    rank = np.argsort(np.argsort(-centers))          # 0 = highest ppm
    cmap_ranges = plt.get_cmap("viridis")
    range_colors = [cmap_ranges(rank[ii] / max(len(ppmRanges) - 1, 1))
                    for ii in range(len(ppmRanges))]
    # with many ranges, lines and bands only (no markers)
    marker = "o" if len(ppmRanges) <= 3 else "None"
    # crop to plotRange: faster drawing, especially for the video
    in_plotRange = (ppmAxis <= max(plotRange)) & (ppmAxis >= min(plotRange))
    ppmAxis = ppmAxis[in_plotRange]
    spec_avg = spec_avg[:, in_plotRange]
    spec_2D = spec_2D[:, in_plotRange]

    fig = plt.figure(figsize=(13, 8))
    gs = fig.add_gridspec(2, 3, width_ratios=[3, 1, 1], height_ratios=[3, 2])
    ax_map = fig.add_subplot(gs[0, 0])
    ax_B = fig.add_subplot(gs[0, 1], sharey=ax_map)
    ax_int = fig.add_subplot(gs[0, 2], sharey=ax_map)
    ax_slice = fig.add_subplot(gs[1, 0], sharex=ax_map)
    ax_loop = fig.add_subplot(gs[1, 1:])

    # map of the averaged spectra
    half = 0.5 * (ppmAxis[1] - ppmAxis[0])
    pcm = ax_map.imshow(spec_avg, aspect="auto", origin="lower",
                        interpolation="nearest", cmap=map_cmap,
                        vmax=np.max(spec_avg)*vmax,
                        extent=[ppmAxis[0] - half, ppmAxis[-1] + half,
                                -0.5, n_eff - 0.5])
    ax_map.set_xlim(max(plotRange), min(plotRange))   # NMR convention
    ax_map.set_ylim(-0.5, n_eff - 0.5)
    ax_map.set_ylabel("Effective index")
    ax_map.set_title(title, fontsize=10)
    ax_map.tick_params(labelbottom=False)
    for ppmRange in ppmRanges:
        for edge in ppmRange:
            ax_map.axvline(edge, color="0.3", ls=":", lw=0.6)
    cax = ax_map.inset_axes([0.97, 0.05, 0.015, 0.9])
    cbar = fig.colorbar(pcm, cax=cax)
    cbar.ax.tick_params(labelsize=7)

    # boundary between the two branches
    j_turn = np.flatnonzero(directions != directions[0])
    if len(j_turn):
        for ax, color in ((ax_map, "0.3"), (ax_B, "grey"), (ax_int, "grey")):
            ax.axhline(j_turn[0] - 0.5, color=color, ls="--", lw=0.8)

    # DeltaB vs effective index, with branch labels
    ax_B.plot(DeltaB_eff, index, "o-", color="k", ms=3)
    ax_B.axvline(0, color="grey", ls="--", lw=0.5)
    for d in dict.fromkeys(directions):
        j_mid = np.mean(np.flatnonzero(directions == d))
        ax_B.text(0.97, j_mid, d, transform=ax_B.get_yaxis_transform(),
                  ha="right", va="center", fontsize=9, color="grey")
    ax_B.set_xlabel(r"$\Delta B$ (mT)")
    ax_B.set_title("Field sweep")
    ax_B.grid(alpha=.3)
    ax_B.tick_params(labelleft=False)

    # mean integrals with the standard error as a band (base colors)
    for ii in range(len(ppmRanges)):
        ax_int.fill_betweenx(index, I_norm[:, ii] - SE_norm[:, ii],
                             I_norm[:, ii] + SE_norm[:, ii],
                             color=range_colors[ii], alpha=0.5, lw=0)
        ax_int.plot(I_norm[:, ii], index, marker=marker, ls="-", ms=3, lw=1,
                    color=range_colors[ii], label=range_labels[ii])
    ax_int.set_xlabel("Normalized integral")
    ax_int.set_title("Integrals (mean ± SE)")
    ax_int.legend(fontsize=7)
    ax_int.grid(alpha=.3)
    ax_int.tick_params(labelleft=False)

    # slice: every instance (grey) + their mean (black)
    for ii, ppmRange in enumerate(ppmRanges):
        ax_slice.axvspan(min(ppmRange), max(ppmRange), color=range_colors[ii],
                         alpha=0.15, lw=0)
    n_max = int(eff["n"].max())
    inst_lines = [ax_slice.plot(ppmAxis, spec_avg[0], color="0.25", lw=0.8,
                                alpha=0.5)[0] for _ in range(n_max)]
    (mean_line,) = ax_slice.plot(ppmAxis, spec_avg[0], color="k", lw=1.5)
    all_rows = np.concatenate(eff["rows"].to_numpy())
    ax_slice.set_ylim(np.min(spec_2D[all_rows]),
                      1.05 * np.max(spec_2D[all_rows]))
    ax_slice.set_xlabel(r"$\delta$ (ppm)")
    ax_slice.set_ylabel("NMR signal [a.u.]")
    ax_slice.grid(alpha=.3)
    slice_handles = [Line2D([], [], color="0.25", alpha=0.5, label="instances"),
                     Line2D([], [], color="k", lw=1.5, label="mean")]
    if dotted_cycle is not None:
        slice_handles.insert(1, Line2D([], [], color="0.25", alpha=0.5, ls=":",
                                       label=f"cycle {dotted_cycle}"))
    ax_slice.legend(handles=slice_handles, fontsize=8, loc="upper right")

    # averaged hysteresis loop; mean +- SE as a band
    # (DeltaB is monotonic within a branch, so fill_between along x works)
    loop_markers = []
    for ii in range(len(ppmRanges)):
        for d in dict.fromkeys(directions):
            sel = directions == d
            # markers and band: darker for down, lighter for up, same hue
            # (without markers the line takes the shade, so the branches
            # stay distinguishable)
            shade = shade_color(range_colors[ii],
                                shade_down if d == "down" else shade_up)
            ax_loop.fill_between(DeltaB_eff[sel],
                                 I_norm[sel, ii] - SE_norm[sel, ii],
                                 I_norm[sel, ii] + SE_norm[sel, ii],
                                 color=shade, alpha=0.5, lw=0)
            ax_loop.plot(DeltaB_eff[sel], I_norm[sel, ii], marker=marker,
                         ls="-", ms=3, lw=1,
                         color=range_colors[ii] if marker != "None" else shade,
                         markerfacecolor=shade, markeredgecolor=shade)
        (mk,) = ax_loop.plot(DeltaB_eff[0], I_norm[0, ii], "o", ms=9,
                             markerfacecolor="none", markeredgecolor="r",
                             markeredgewidth=2)
        loop_markers.append(mk)
    # legend in grey, shaded the same way as the data
    loop_handles = [Line2D([], [], marker=marker, ms=5,
                           color="0.5" if marker != "None" else shade_color("0.5", amount),
                           markerfacecolor=shade_color("0.5", amount),
                           markeredgecolor=shade_color("0.5", amount),
                           label=label)
                    for amount, label in
                    ((shade_down, "down (bsms increasing)"),
                     (shade_up, "up (bsms decreasing)"))]
    ax_loop.legend(handles=loop_handles, fontsize=8)
    ax_loop.set_xlabel(r"$\Delta B$ (mT)")
    ax_loop.set_ylabel("Normalized integral")
    ax_loop.set_title("Averaged hysteresis loop (mean ± SE)", fontsize=9)
    ax_loop.grid(alpha=.3)

    cursors = [ax.axhline(0, color="r", lw=1) for ax in (ax_map, ax_B, ax_int)]

    def show_index(j):
        """
        Show the averaged point ``j``: its instances, mean and markers.

        Parameters
        ----------
        j : int
            Effective index; clipped to the valid range.

        Returns
        -------
        list of matplotlib.artist.Artist
            The artists that changed.
        """
        j = int(np.clip(j, 0, n_eff - 1))
        rows, cycles = eff["rows"].iloc[j], eff["cycles"].iloc[j]
        for k, line in enumerate(inst_lines):
            if k < len(rows):
                line.set_ydata(spec_2D[rows[k]])
                line.set_linestyle(":" if cycles[k] == dotted_cycle else "-")
                line.set_visible(True)
            else:
                line.set_visible(False)
        mean_line.set_ydata(spec_avg[j])
        for c in cursors:
            c.set_ydata([j, j])
        for ii, mk in enumerate(loop_markers):
            mk.set_data([DeltaB_eff[j]], [I_norm[j, ii]])
        ax_slice.set_title(f"Effective index {j}:  sweep {directions[j]},  "
                           f"bsms={eff['bsms'].iloc[j]:.0f},  "
                           rf"$\Delta B$={DeltaB_eff[j]:+.3f} mT,  "
                           f"n={len(rows)} (cycles {sorted(set(cycles))})",
                           fontsize=9)
        return [*inst_lines, mean_line, *cursors, *loop_markers, ax_slice.title]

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
plotRange = [325,-25]
# rango de integracion
# ppmRanges = [[300, 250],
#              [240, 75 ],
#              [25, -25],
#             ]
ppmRanges = [[325, 275],
             [275, 225 ],
             [225, 175],
             [175, 125],
             [125, 75],
             [75, 25],
             [25, -25]
            ]
vmax = 0.75  # color vmax, as a fraction of the global maximum [0-1]
map_cmap = "Blues_r"  # colormap of the 2D map (sequential)
#- - - - cycles - - - - - -
skip_cycles = 0          # leave out the first N cycles from the averages
slice_dB_mT = 0.0        # still image: slice closest to this field...
slice_direction = "down" # ...on this branch ("down" or "up")
export_indices = [19]    # extra stills at these effective indices (2dMap_avg_index019.png, ...)
# loop markers: shade of each range's color, -1 (black) to 1 (white)
shade_down = -0.35       # darker for the down sweep
shade_up = 0.45          # lighter for the up sweep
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
frame_step = 1    # use every n-th effective index
dpi = 100


for info in infos:

    muestra, expn, ppmzero_at_central_bsms, set0mT_tothis_bsms = info
    savepath = os.path.join(savepath_base, muestra)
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
    #----------------------------------------

    #---------CYCLE AVERAGING----------------
    inst = sweep_instances(bsms_field)
    n_cycles = inst["cycle"].max() + 1
    inst = inst[inst["cycle"] >= skip_cycles]
    if inst.empty:
        raise ValueError(f"skip_cycles={skip_cycles} but only {n_cycles} cycles")
    eff, spec_avg, I_mean, I_se = average_cycles(inst, spec_2D, integrals)
    DeltaB_eff = (eff["bsms"].to_numpy() - central_bsms) * mT_per_bsms
    cycles_label = (f"cycles {skip_cycles}-{n_cycles - 1} of 0-{n_cycles - 1} "
                    f"averaged")
    print(f"{n_rows} rows, {n_cycles} cycles (the last may be incomplete); "
          f"{cycles_label}; {len(eff)} averaged points, "
          f"n = {eff['n'].min()} to {eff['n'].max()} per point")
    print(baseline_label)
    #----------------------------------------

    #-----------------------SAVE-------------------------------------
    df = pd.DataFrame({"eff_index": np.arange(len(eff)),
                       "direction": eff["direction"],
                       "bsms": eff["bsms"],
                       "bsms_centred": eff["bsms"] - central_bsms,
                       "DeltaB_mT": DeltaB_eff,
                       "n": eff["n"],
                       "rows": [" ".join(map(str, r)) for r in eff["rows"]],
                       "cycles": [" ".join(map(str, c)) for c in eff["cycles"]]})
    for ii, ppmRange in enumerate(ppmRanges):
        df[f"integral_{ppmRange[0]}_{ppmRange[1]}_mean"] = I_mean[:, ii]
        df[f"integral_{ppmRange[0]}_{ppmRange[1]}_se"] = I_se[:, ii]
    # first line: settings (read back with pd.read_csv(..., comment="#"))
    with open(os.path.join(savepath, "integrals_avg.csv"), "w",
              newline="") as f:
        f.write(f"# {baseline_label}; {cycles_label}\n")
        df.to_csv(f, index=False)
    #----------------------------------------------------------------

    #%%================================================================
    # Figure: averaged map + side panels + slice + loop
    #==================================================================
    fig, show_index = avg_map_figure(
        ppmAxis, spec_avg, spec_2D, eff, DeltaB_eff, I_mean, I_se,
        ppmRanges, plotRange,
        title=(f"cell: {muestra}; expn {expn}; {cycles_label}\n"
               f"{baseline_label}"),
        vmax=vmax, dotted_cycle=0 if skip_cycles == 0 else None,
        shade_down=shade_down, shade_up=shade_up, map_cmap=map_cmap)
    # still image: slice closest to slice_dB_mT on the slice_direction branch
    on_branch = np.flatnonzero(eff["direction"].to_numpy() == slice_direction)
    j_still = on_branch[np.argmin(np.abs(DeltaB_eff[on_branch] - slice_dB_mT))]
    show_index(j_still)
    fig.savefig(os.path.join(savepath, "2dMap_avg.png"))
    # extra stills at chosen effective indices (same frames as in the video)
    for j in export_indices:
        if not 0 <= j < len(eff):
            print(f"WARNING: export index {j} outside 0-{len(eff) - 1}; skipped.")
            continue
        show_index(j)
        fig.savefig(os.path.join(savepath, f"2dMap_avg_index{j:03d}.png"))
    if not make_video:
        continue

    #================================================================
    # Video (make_video = True): same figure, one frame per effective index
    #==================================================================
    frames = np.arange(0, len(eff), frame_step)
    # blit=False: the slice title is outside the axes and must be redrawn
    anim = animation.FuncAnimation(fig, show_index, frames=frames,
                                   interval=1000 / fps, blit=False)
    # Write to the local temp folder, then move: OneDrive can sync the file
    # while ffmpeg is still writing it, which corrupts the MP4.
    if find_ffmpeg():
        name = "hysteresis_avg.mp4"
        writer = animation.FFMpegWriter(fps=fps)
    else:
        name = "hysteresis_avg.gif"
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
