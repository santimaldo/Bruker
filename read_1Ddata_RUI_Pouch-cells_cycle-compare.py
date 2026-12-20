# -*- coding: utf-8 -*-
"""
Compare the 7Li metal signal of two pouch cells between cycle N and N+1.

Data: ``300neo/2026-12-14_ccATMC_Rui_Pouch-RP1andRP2``. Each cell was measured
several times (repositioning/re-tuning between replicates) after cycle N and
after cycle N+1:

* cell 1, cycle N   : expnos 43-45
* cell 1, cycle N+1 : expnos 143-146
* cell 2, cycle N   : expnos 50-53
* cell 2, cycle N+1 : expnos 150, 151, 152998, 153-155 (152998 replaces 152)

The ``*999``/``*998`` variants (repeats with a different NS, or shim tests)
are left out on purpose.

Method
------
1. Read TopSpin's processed spectra (``pdata/1``) as they are, divided by
   NS·RG (``nmrtools.load`` default). Cell 1 used NS = 256 and cell 2
   NS = 128, so this normalisation is needed to compare the two cells.
2. Integrate the real part in 400 to 100 ppm with Simpson's rule
   (``scipy.integrate.simpson`` via ``nmrtools.integrate``).
3. For each group (cell, cycle) report the mean area and the 95 %
   confidence half-width ``u = t(0.975, n-1) · s / sqrt(n)`` (Student t,
   since n is only 3-6).
4. The ratio ``f = A(N+1) / A(N)`` per cell gets its error by first-order
   propagation of the two 95 % half-widths:
   ``u_f = sqrt((u_{N+1} / A(N))^2 + (A(N+1) / A(N)^2 · u_N)^2)``.

Outputs (in ``savepath``)
-------------------------
* ``spectra/cell{c}_cycle{N|Nplus1}_replicate{k}.csv``: each spectrum, 400 to
  -200 ppm, divided by NS·RG.
* ``cell{c}_cycle{N|Nplus1}_average.csv``: the averaged spectrum, same range.
* ``integrals_400to100ppm_per-expno.csv`` and
  ``integrals_400to100ppm_summary.csv``.
* ``cell{c}_spectra.png`` and ``integrals_barplot.png``.

Notes
-----
``pdata/1`` of every expno used was reprocessed in TopSpin on 2026-12-15 with
LB = 200 Hz and SI = 2048 (phase PHC0 per expno, PHC1 = 0, no baseline
correction).
"""
import os

import matplotlib.pyplot as plt
import numpy as np
from scipy import stats

import nmrtools as nt
from paths import NMRDATA, HOME

plt.rcParams['font.size'] = 12

# %% Settings
path = rf"{NMRDATA}\300neo\2026-12-14_ccATMC_Rui_Pouch-RP1andRP2"
savepath = rf"{HOME}\LiMetal\Rui\analysis\2026-12_PouchCells"
save = True

# expnos per cell and cycle; key names are used in the file names
groups = {
    1: {"N": [43, 44, 45],
        "Nplus1": [143, 144, 145, 146]},
    2: {"N": [50, 51, 52, 53],
        "Nplus1": [150, 151, 152998, 153, 154, 155]},
}
cycle_labels = {"N": "cycle N", "Nplus1": "cycle N+1"}

int_range = (400, 100)     # ppm, integration limits
export_range = (400, -200)  # ppm, exported and plotted range
confidence = 0.95

# colours for the bar plot (categorical slots 1 and 2: blue, orange)
cycle_colors = {"N": "#257de0", "Nplus1": "#f47230"}


# %% Functions
def t_interval(values, confidence=0.95):
    """
    Mean and Student-t confidence half-width of a few repeated measurements.

    Parameters
    ----------
    values : array_like
        Repeated measurements (at least two).
    confidence : float, optional
        Two-sided confidence level. Default 0.95.

    Returns
    -------
    mean : float
        Sample mean.
    sem : float
        Standard error of the mean, ``s / sqrt(n)`` with ``ddof=1``.
    half_width : float
        ``t(1 - (1 - confidence)/2, n - 1) * sem``.
    t_mult : float
        The Student-t multiplier used.
    """
    values = np.asarray(values, dtype=float)
    n = values.size
    if n < 2:
        raise ValueError("need at least two values for a t interval")
    sem = values.std(ddof=1) / np.sqrt(n)
    t_mult = stats.t.ppf(1 - (1 - confidence) / 2, n - 1)
    return values.mean(), sem, t_mult * sem, t_mult


def ratio_with_error(a, u_a, b, u_b):
    """
    Ratio ``f = a / b`` with first-order error propagation.

    ``u_f = sqrt((df/da · u_a)^2 + (df/db · u_b)^2)`` with ``df/da = 1/b``
    and ``df/db = -a/b^2``.

    Parameters
    ----------
    a, u_a : float
        Numerator and its uncertainty (here the 95 % CI half-width).
    b, u_b : float
        Denominator and its uncertainty.

    Returns
    -------
    f : float
        ``a / b``.
    u_f : float
        Propagated uncertainty of ``f``, in the same sense as ``u_a`` and
        ``u_b`` (a 95 % half-width if those are 95 % half-widths).
    """
    f = a / b
    u_f = np.sqrt((u_a / b) ** 2 + (a / b ** 2 * u_b) ** 2)
    return f, u_f


def round_to_error(value, error):
    """
    Format ``value ± error`` with one significant figure in the error.

    The value is rounded to the same decimal place as the error, e.g.
    ``(0.3225, 0.0579) -> "0.32 ± 0.06"`` and ``(0.397, 0.109) -> "0.4 ± 0.1"``.

    Parameters
    ----------
    value : float
        Central value.
    error : float
        Uncertainty (positive).

    Returns
    -------
    str
        The formatted pair.
    """
    exponent = int(np.floor(np.log10(abs(error))))
    error_r = round(error, -exponent)
    # rounding can carry into the next digit (0.096 -> 0.1)
    exponent = int(np.floor(np.log10(error_r)))
    decimals = max(-exponent, 0)
    return (f"{round(value, -exponent):.{decimals}f} ± "
            f"{round(error, -exponent):.{decimals}f}")


def save_spectrum(filename, ppm, spec, header):
    """
    Write a spectrum as CSV with columns ppm, real, imag.

    Parameters
    ----------
    filename : str
        Output file.
    ppm : numpy.ndarray
        ppm axis.
    spec : numpy.ndarray
        Complex spectrum, same length as ``ppm``.
    header : str
        Comment lines written above the column names.
    """
    data = np.column_stack([ppm, spec.real, spec.imag])
    np.savetxt(filename, data, delimiter=",", fmt="%.8g",
               header=f"{header}\nppm,real,imag")


# %% Load, integrate and export
spectra_path = os.path.join(savepath, "spectra")   # replicate spectra
if save:
    os.makedirs(spectra_path, exist_ok=True)

results = {}   # (cell, cycle) -> dict with spectra, integrals, statistics
per_expno_rows = []
for cell, cycles in groups.items():
    for cycle, expnos in cycles.items():
        ppm_ref = None
        specs, areas = [], []
        for k, expno in enumerate(expnos, start=1):
            ds = nt.load(os.path.join(path, str(expno)), procno=1)
            area = ds.integrate(int_range)
            cut = ds.crop(export_range)
            if ppm_ref is None:
                ppm_ref = cut.ppm
            elif cut.ppm.size != ppm_ref.size or not np.allclose(cut.ppm, ppm_ref):
                raise ValueError(f"expno {expno}: ppm axis differs from the "
                                 f"rest of cell {cell} {cycle}; cannot average")
            specs.append(cut.spec)
            areas.append(area)
            per_expno_rows.append((cell, cycle, k, expno, area))
            if save:
                header = (f"cell {cell}, {cycle_labels[cycle]}, replicate {k}, "
                          f"expno {expno}\n{path}\\{expno}\\pdata\\1, "
                          f"divided by NS*RG = {ds.norm:g}")
                save_spectrum(os.path.join(
                    spectra_path, f"cell{cell}_cycle{cycle}_replicate{k}.csv"),
                    cut.ppm, cut.spec, header)

        specs = np.array(specs)
        avg = specs.mean(axis=0)
        mean, sem, half, t_mult = t_interval(areas, confidence)
        results[(cell, cycle)] = dict(expnos=expnos, ppm=ppm_ref, specs=specs,
                                      avg=avg, areas=np.array(areas),
                                      mean=mean, sem=sem, half=half,
                                      t_mult=t_mult)
        if save:
            header = (f"cell {cell}, {cycle_labels[cycle]}, average of expnos "
                      f"{', '.join(map(str, expnos))}\n{path}, pdata 1, each "
                      f"divided by NS*RG")
            save_spectrum(os.path.join(
                savepath, f"cell{cell}_cycle{cycle}_average.csv"),
                ppm_ref, avg, header)

# %% Report and save the integrals
print(f"Integrals in {int_range[0]} to {int_range[1]} ppm (per NS*RG), "
      f"mean ± {confidence:.0%} CI (Student t)")
for (cell, cycle), r in results.items():
    n = r["areas"].size
    print(f"  cell {cell}, {cycle_labels[cycle]:9s} (n={n}, t={r['t_mult']:.3f}): "
          f"{r['mean']:.5g} ± {r['half']:.2g}  "
          f"({100 * r['half'] / r['mean']:.1f} %)")

ratios = {}
for cell in groups:
    a, b = results[(cell, "Nplus1")], results[(cell, "N")]
    ratios[cell] = ratio_with_error(a["mean"], a["half"], b["mean"], b["half"])
    rat, half = ratios[cell]
    print(f"  cell {cell}: N+1 / N = {rat:.4f} ± {half:.4f}  "
          f"-> {round_to_error(rat, half)}")

if save:
    tag = f"{int_range[0]}to{int_range[1]}ppm"
    np.savetxt(os.path.join(savepath, f"integrals_{tag}_per-expno.csv"),
               np.array(per_expno_rows, dtype=object), delimiter=",",
               fmt=["%d", "%s", "%d", "%d", "%.8g"],
               header=(f"Simpson integral of the real part in {int_range} ppm\n"
                       "cell,cycle,replicate,expno,integral"))
    summary = []
    for (cell, cycle), r in results.items():
        if cycle == "N":
            rat, rhalf = "1", "-"
        else:
            rat, rhalf = (f"{v:.6g}" for v in ratios[cell])
        summary.append((cell, cycle, r["areas"].size, r["mean"], r["sem"],
                        r["t_mult"], r["half"], rat, rhalf))
    np.savetxt(os.path.join(savepath, f"integrals_{tag}_summary.csv"),
               np.array(summary, dtype=object), delimiter=",",
               fmt=["%d", "%s", "%d", "%.8g", "%.8g", "%.6g", "%.8g",
                    "%s", "%s"],
               header=(f"Simpson integral of the real part in {int_range} ppm, "
                       f"spectra divided by NS*RG. ci95 = t * sem, "
                       f"t = Student t(0.975, n-1).\nratio_to_N = A(N+1)/A(N); "
                       f"ratio_ci95 propagated from the two ci95 values.\n"
                       "cell,cycle,n,mean,stderr of mean,student t coeff,ci95,"
                       "ratio_to_N,ratio_ci95"))

# %% Plot 1: spectra of each cell, cycle N (left) and N+1 (right)
for cell in groups:
    fig, axs = plt.subplots(1, 2, figsize=(10, 4), sharey=True,
                            num=f"cell {cell} spectra")
    for ax, cycle in zip(axs, ["N", "Nplus1"]):
        r = results[(cell, cycle)]
        for k, spec in enumerate(r["specs"]):
            ax.plot(r["ppm"], spec.real, 'k', alpha=0.5, lw=1.5,
                    label="replicates" if k == 0 else None)
        ax.plot(r["ppm"], r["avg"].real, 'k', lw=3, label="average")
        ax.set_xlim(max(export_range), min(export_range))
        ax.set_xlabel(r"$^7$Li chemical shift [ppm]")
        ax.set_title(f"cell {cell}, {cycle_labels[cycle]} "
                     f"(n = {len(r['expnos'])})")
        ax.legend(frameon=False)
    axs[0].set_ylabel("Intensity [a.u.]")
    fig.tight_layout()
    if save:
        fig.savefig(os.path.join(savepath, f"cell{cell}_spectra.png"), dpi=300)

# %% Plot 2: bar plot of the integrals, grouped by cell (N vs N+1)
fig, (ax_abs, ax_rel) = plt.subplots(1, 2, figsize=(10, 4.5),
                                     num="integrals bar plot")
cells = list(groups)
x = np.arange(len(cells))
width = 0.36
for i, cycle in enumerate(["N", "Nplus1"]):
    xs = x + (i - 0.5) * width
    # absolute integrals, with the individual replicates as dots
    means = [results[(c, cycle)]["mean"] for c in cells]
    halfs = [results[(c, cycle)]["half"] for c in cells]
    ax_abs.bar(xs, means, width * 0.95, yerr=halfs, capsize=5,
               color=cycle_colors[cycle], label=cycle_labels[cycle],
               error_kw=dict(lw=1.5))
    for xi, c in zip(xs, cells):
        areas = results[(c, cycle)]["areas"]
        ax_abs.plot(np.full(areas.size, xi), areas, 'o', ms=4, mfc='none',
                    mec='k', alpha=0.6)
    # relative to cycle N
    if cycle == "N":
        rel, rel_half = np.ones(len(cells)), [0.0] * len(cells)
    else:
        rel = [ratios[c][0] for c in cells]
        rel_half = [ratios[c][1] for c in cells]
    ax_rel.bar(xs, rel, width * 0.95,
               yerr=None if cycle == "N" else rel_half, capsize=5,
               color=cycle_colors[cycle], label=cycle_labels[cycle],
               error_kw=dict(lw=1.5))

for ax in (ax_abs, ax_rel):
    ax.set_xticks(x)
    ax.set_xticklabels([f"cell {c}" for c in cells])
ax_abs.set_ylabel(f"Area ({int_range[0]} to {int_range[1]} ppm) [a.u.]")
ax_abs.set_title(f"Mean area ± {confidence:.0%} CI")
ax_abs.legend(frameon=False)
ax_rel.axhline(1, color='0.5', lw=1, ls='--')
ax_rel.set_ylabel("Area(N+1) / Area(N)")
ax_rel.set_title("Area normalised to cycle N")
for xi, c in zip(x, cells):
    rat, half = ratios[c]
    ax_rel.annotate(round_to_error(rat, half), (xi + 0.5 * width, rat + half),
                    xytext=(0, 4), textcoords="offset points",
                    ha="center", va="bottom", fontsize=10)
ax_rel.set_ylim(0, ax_rel.get_ylim()[1] * 1.12)
fig.tight_layout()
if save:
    fig.savefig(os.path.join(savepath, "integrals_barplot.png"), dpi=300)

plt.show()
