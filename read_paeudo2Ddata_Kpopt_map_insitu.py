# -*- coding: utf-8 -*-
"""
Created on Thu Sep 15 12:10:32 2022

@author: Santi

DNP profiles of a series of Kpopt experiments (in situ), vs time.

For each Kpopt experiment the spectra are shifted back to a common ppm
scale (bsms correction) and integrated in each of ``ppmRanges``. This gives
one "DNP profile" (integral vs DeltaBz) per experiment. No 2D maps.

Each experiment is tagged with the "start time=..." line written by the
Kpopt macro in the title (pdata/1/title), so things can be plotted vs time.

Results in memory
-----------------
profiles : pandas.DataFrame
    One row per (expn, bsms). Columns: expn, row, bsms, dB_mT, time, t_h,
    and area_re_i, area_im_i for every range i of ppmRanges.
experiments : pandas.DataFrame
    One row per expn: expn, n_bsms, time, t_h, and for every range i the
    maximum real integral (max_area_i) and where it is (bsms_of_max_i,
    dB_of_max_i).
time is the start time from the title; t_h is hours from the first Kpopt
(t_h = 0 for the earliest one).
"""
import datetime
import re

from paths import NMRDATA, HOME
import matplotlib.pyplot as plt
import matplotlib as mpl
import numpy as np
import pandas as pd
import os
import nmrtools as nt
from kpopt_utils import read_bsms_field

################## Functions ###########################
def expand_expns(expns):
    """
    Flatten a mix of expnos and inclusive ``(ini, fin)`` ranges.

    Parameters
    ----------
    expns : list of int or tuple
        e.g. ``[(41, 44), 50]``.

    Returns
    -------
    list of int
        e.g. ``[41, 42, 43, 44, 50]``.
    """
    out = []
    for item in expns:
        if isinstance(item, (tuple, list)):
            out.extend(range(item[0], item[1] + 1))
        else:
            out.append(int(item))
    return out


def title_start_time(title):
    """
    Start time of a Kpopt run, from the line ``start time=YYYY-MM-DD hh:mm:ss``
    that the Kpopt macro writes in the title.

    Parameters
    ----------
    title : str
        Contents of ``pdata/<procno>/title`` (``Dataset.title``).

    Returns
    -------
    datetime.datetime

    Raises
    ------
    ValueError
        If the title has no ``start time=`` line.
    """
    m = re.search(r"start time\s*=\s*(\d{4}-\d{2}-\d{2} \d{2}:\d{2}:\d{2})", title)
    if m is None:
        raise ValueError("no 'start time=' line in the title")
    return datetime.datetime.strptime(m.group(1), "%Y-%m-%d %H:%M:%S")


def kpopt_profile(ds, bsms_field, ppmRanges):
    """
    bsms-correct a Kpopt series and integrate each ppm range.

    Parameters
    ----------
    ds : nmrtools.Dataset
        Pseudo-2D Kpopt dataset, one row per bsms value.
    bsms_field : numpy.ndarray
        bsms of each row (from ``Klog_opt``).
    ppmRanges : list of list
        Integration ranges, ``[high, low]`` in ppm.

    Returns
    -------
    pandas.DataFrame
        Columns ``row``, ``bsms`` and ``area_re_i``, ``area_im_i`` for every
        range ``i``. If the run was stopped early only acquired rows are kept.
    """
    n = min(bsms_field.size, ds.spec.shape[0])
    bsms = np.asarray(bsms_field[:n], dtype=float)
    spec = nt.shift_ppm(ds.ppm, ds.spec[:n], -ppm_per_bsms * bsms)
    table = pd.DataFrame({"row": np.arange(n), "bsms": bsms})
    for ii, ppmRange in enumerate(ppmRanges):
        area = nt.integrate(ds.ppm, spec, ppmRange, part="complex")
        table[f"area_re_{ii}"] = area.real
        table[f"area_im_{ii}"] = area.imag
    return table


def get_area(table, ii, part="re"):
    """
    Real ("re"), imaginary ("im") or modulus ("abs") integral of range ``ii``.

    Parameters
    ----------
    table : pandas.DataFrame
        Has columns ``area_re_ii`` and ``area_im_ii``.
    ii : int
        Index into ppmRanges.
    part : {"re", "im", "abs"}, optional

    Returns
    -------
    pandas.Series
    """
    if part == "abs":
        return np.hypot(table[f"area_re_{ii}"], table[f"area_im_{ii}"])
    return table[f"area_{part}_{ii}"]


def fwhm(x, y):
    """
    Full width at half maximum of a single-peaked profile.

    Starting at the maximum, walks outwards on each side to the first point
    below ``max/2`` and interpolates linearly between it and the previous
    point to find the half-maximum crossing.

    Parameters
    ----------
    x : array_like
        Abscissa (e.g. DeltaBz in mT), any order.
    y : array_like
        Profile, same length as ``x``.

    Returns
    -------
    width : float
        ``x_right - x_left`` (in units of ``x``); NaN if the profile does
        not drop below half maximum on both sides.
    x_left, x_right : float
        Half-maximum crossings (NaN when not found).
    """
    order = np.argsort(x)
    x = np.asarray(x, dtype=float)[order]
    y = np.asarray(y, dtype=float)[order]
    k = int(np.argmax(y))
    half = y[k] / 2

    def crossing(step):
        j = k
        while 0 <= j + step < len(y):
            if y[j + step] < half:
                x1, x2, y1, y2 = x[j], x[j + step], y[j], y[j + step]
                return x1 + (half - y1) * (x2 - x1) / (y2 - y1)
            j += step
        return np.nan

    x_left, x_right = crossing(-1), crossing(+1)
    return x_right - x_left, x_left, x_right
################## end Functions #######################


path  =rf"{NMRDATA}\400dnp\2026-09-16_InSitu_cellTest-DNP/"
# directorio de guradado
savepath= path
# single expn and/or (ini,fin) inclusive: [(ini,fin), expn, (ini,fin)]
expns = [(42,44), (51,76)] #
muestra = ""
save = False
# rango de integracion
ppmRanges = [[300, 200]
            ]
bsms0 = -1000 # bsms taken as DeltaBz = 0 (same for all expns)
part = "re" # part of the integral to plot: "re", "im", "abs"

# bsms -> ppm and mT
ppm_per_bsms = -1.1665e-2
B0 = 9.42 # T
factor = (ppm_per_bsms*1e-6*B0)*1e3 # mT per bsms unit


#=====================================================================
# Load every Kpopt: profile + times
#=====================================================================
blocks = []
rows = []
skipped = {}
if not os.path.isdir(path):
    raise FileNotFoundError(f"path does not exist: {path}")
for expn in expand_expns(expns):
    path_2D = os.path.join(path, str(expn))
    try:
        ds = nt.load(path_2D)
        bsms_field = read_bsms_field(path_2D)
    except (OSError, ValueError) as err:
        skipped[expn] = repr(err)
        print(f"expn {expn}: skipped ({err!r})")
        continue
    # start time written by the Kpopt macro in the title
    try:
        time = title_start_time(ds.title)
    except ValueError as err:
        skipped[expn] = repr(err)
        print(f"expn {expn}: skipped ({err!r})")
        continue
    table = kpopt_profile(ds, bsms_field, ppmRanges)
    table.insert(0, "expn", expn)
    table["time"] = time
    blocks.append(table)

    summary = dict(expn=expn, n_bsms=len(table), time=time)
    for ii in range(len(ppmRanges)):
        k = get_area(table, ii, part).idxmax()
        summary[f"max_area_{ii}"] = get_area(table, ii, part)[k]
        summary[f"bsms_of_max_{ii}"] = table.loc[k, "bsms"]
        summary[f"dB_of_max_{ii}"] = (table.loc[k, "bsms"]-bsms0) * factor
        # enhancement: max of the profile / signal at max bsms (minimum field)
        signal = get_area(table, ii, part)
        k_ref = table.bsms.idxmax()
        summary[f"ref_area_{ii}"] = signal[k_ref]
        summary[f"enhancement_{ii}"] = signal.max() / signal[k_ref]
        # FWHM of the profile (mT)
        summary[f"fwhm_{ii}"] = fwhm((table.bsms-bsms0) * factor, signal)[0]
    rows.append(summary)

if not blocks:
    raise RuntimeError("No experiment could be loaded:\n" +
                       "\n".join(f"  expn {e}: {msg}" for e, msg in skipped.items()))
profiles = pd.concat(blocks, ignore_index=True)
experiments = pd.DataFrame(rows)
profiles["dB_mT"] = (profiles.bsms - bsms0) * factor
t0 = experiments.time.min() # first Kpopt -> t = 0
for df in (profiles, experiments):
    df["t_h"] = (df.time - t0).dt.total_seconds() / 3600
experiments = experiments.sort_values("t_h", ignore_index=True)

print(experiments.to_string(index=False))

if save:
    profiles.to_csv(f"{savepath}/{muestra}_kpopt_profiles.csv", index=False)
    experiments.to_csv(f"{savepath}/{muestra}_kpopt_experiments.csv", index=False)

#%%=====================================================================
# DNP profiles: one panel per ppmRange, colour = time
#=======================================================================
cmap = plt.get_cmap("gnuplot")
norm_t = mpl.colors.Normalize(vmin=experiments.t_h.min(),
                              vmax=experiments.t_h.max())
fig, axs = plt.subplots(nrows=len(ppmRanges), figsize=(6, 4*len(ppmRanges)),
                        squeeze=False)
for ii, ppmRange in enumerate(ppmRanges):
    ax = axs[ii, 0]
    for expn, table in profiles.groupby("expn", sort=False):
        ax.plot(table.dB_mT, get_area(table, ii, part), 'o-', ms=3,
                color=cmap(norm_t(table.t_h.iloc[0])))
    ax.set_xlabel(r"$\Delta B_z$ (mT)")
    ax.set_ylabel(f"Integral ({part}) [a.u.]")
    ax.set_title(f"cell: {muestra}; {ppmRange[0]} to {ppmRange[1]} ppm")
    ax.grid(alpha=.3)
    sm = mpl.cm.ScalarMappable(cmap=cmap, norm=norm_t)
    sm.set_array([])
    fig.colorbar(sm, ax=ax, label="time (h)")
fig.tight_layout()


#%%=====================================================================
# Enhancement vs time: max of the profile / signal at max bsms (min field)
#=======================================================================
fig_enh, ax_enh = plt.subplots(figsize=(6, 4))
for ii, ppmRange in enumerate(ppmRanges):
    color = 'k' if len(ppmRanges) == 1 else cmap(ii / len(ppmRanges))
    ax_enh.plot(experiments.t_h, experiments[f"enhancement_{ii}"], 'o-',
                color=color, label=f"{ppmRange[0]} to {ppmRange[1]} ppm")
ax_enh.set_xlabel("time (h)")
ax_enh.set_ylabel(r"$\varepsilon$ = max / signal at max bsms")
ax_enh.set_title(f"cell: {muestra}")
ax_enh.grid(alpha=.3)
ax_enh.legend(fontsize=8)
fig_enh.tight_layout()


#%%=====================================================================
# FWHM of the profiles vs time
#=======================================================================
fig_w, ax_w = plt.subplots(figsize=(6, 4))
for ii, ppmRange in enumerate(ppmRanges):
    color = 'k' if len(ppmRanges) == 1 else cmap(ii / len(ppmRanges))
    ax_w.plot(experiments.t_h, experiments[f"fwhm_{ii}"], 'o-',
              color=color, label=f"{ppmRange[0]} to {ppmRange[1]} ppm")
ax_w.set_xlabel("time (h)")
ax_w.set_ylabel("FWHM (mT)")
ax_w.set_title(f"cell: {muestra}")
ax_w.grid(alpha=.3)
ax_w.legend(fontsize=8)
fig_w.tight_layout()

#%%=====================================================================
# Integral at the profile maximum vs time
#=======================================================================
fig_a, ax_a = plt.subplots(figsize=(6, 4))
for ii, ppmRange in enumerate(ppmRanges):
    color = 'k' if len(ppmRanges) == 1 else cmap(ii / len(ppmRanges))
    ax_a.plot(experiments.t_h, experiments[f"max_area_{ii}"], 'o-',
              color=color, label=f"{ppmRange[0]} to {ppmRange[1]} ppm")
ax_a.set_xlabel("time (h)")
ax_a.set_ylabel(f"Integral at max ({part}) [a.u.]")
ax_a.set_title(f"cell: {muestra}")
ax_a.grid(alpha=.3)
ax_a.legend(fontsize=8)
fig_a.tight_layout()

# %%
