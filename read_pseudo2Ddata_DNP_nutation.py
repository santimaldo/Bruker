# -*- coding: utf-8 -*-
"""
Created on Thu Sep 15 12:10:32 2022


@author: Santi

"""

import os
import re

from paths import NMRDATA, HOME
import nmrglue as ng
import matplotlib.pyplot as plt
import matplotlib as mpl
import numpy as np
from Datos import *
from scipy.integrate import simpson
from scipy.optimize import curve_fit
colors = ["tab:blue", "tab:orange"]
################## Functions ###########################

def sine(x, A, f, phi, C):
    return A*np.sin(2*np.pi*f*x + phi) + C


def fit_nutation(x, signal, n_slices):
    """
    Fit a nutation curve with a sine.

    Parameters
    ----------
    x : ndarray
        Pulse lengths (p1) in us.
    signal : ndarray
        Real-valued nutation curve (integrals vs p1).
    n_slices : int
        Number of slices, used for the initial frequency guess.

    Returns
    -------
    popt : ndarray
        Fitted [A, f, phi, C] (f in MHz), or NaNs if the fit fails.
    """
    A0 = (np.max(signal)-np.min(signal))/2
    C0 = np.mean(signal)
    f0 = 1/(2*n_slices)
    phi0 = 0
    try:
        popt, pcov = curve_fit(sine, x, signal, p0=[A0, f0, phi0, C0],
                               maxfev=100000)
    except RuntimeError:
        popt = np.full(4, np.nan)
    return popt


def read_popt_table(filename):
    """
    Read the p1 table of one popt protocol.

    Parameters
    ----------
    filename : str
        Path of the protocol, e.g. ``<path>/16/popt.protocol.999``.

    Returns
    -------
    numpy.ndarray
        p1 of each experiment in us; empty if the protocol has no table
        (e.g. the run was stopped with poptaustop).
    """
    with open(filename) as f:
        text = f.read()
    # table lines: experiment, P 1, maximum point, minimum point, integral
    values = re.findall(r"^\s*\d+\s+(\d+\.\d+)\s+-?\d+\s+-?\d+\s+-?[\d.]+\s*$",
                        text, re.M)
    return np.array(values, dtype=float)


def read_popt_p1(path, expn):
    """
    Read the p1 values of a popt pseudo-2D from its popt protocols.

    TopSpin's popt writes the pseudo-2D of experiment ``E`` and procno ``N``
    as expn ``E*1000 + N`` (e.g. 16999 from experiment 16, procno 999), and
    the protocol, with one line per p1 value, as
    ``<path>/<E>/popt.protocol.<N>``. A popt run with several groups writes
    all of them in the same pseudo-2D but each protocol in the next numbers
    down (N-1, N-2, ...). The protocols are read from N down, and joined
    while the total stays within the rows of the pseudo-2D (TD of F1); if the
    total equals the rows, the p1 list is complete.

    Parameters
    ----------
    path : str
        Dataset folder.
    expn : int
        Experiment number of the pseudo-2D, e.g. 16999.

    Returns
    -------
    numpy.ndarray
        p1 of each row in us, in the order of the rows. Shorter than the rows
        if the protocols do not cover all of them (a warning is printed).
    """
    source, procno = divmod(expn, 1000)
    with open(os.path.join(path, str(expn), "acqu2s")) as f:
        n_rows = int(re.search(r"^##\$TD=\s*(\d+)", f.read(), re.M).group(1))
    p1, used = np.array([]), []
    for number in range(procno, 0, -1):
        filename = os.path.join(path, str(source), f"popt.protocol.{number:03d}")
        if not os.path.exists(filename):
            break
        table = read_popt_table(filename)
        if table.size == 0 or p1.size + table.size > n_rows:
            if table.size == 0:
                print(f"WARNING: no p1 table in {filename} (popt stopped?)")
            break
        p1 = np.concatenate([p1, table])
        used.append(f"popt.protocol.{number:03d} ({table.size})")
        if p1.size == n_rows:
            break
    if p1.size == 0:
        raise ValueError(f"No p1 values found for expn {expn} in {path}/{source}")
    print(f"p1 read from {path}/{source}: " + " + ".join(used)
          + f" = {p1.size} values for {n_rows} rows, {p1[0]:g} to {p1[-1]:g} us")
    if p1.size != n_rows:
        print(f"WARNING: the protocols give {p1.size} p1 values for {n_rows} rows")
    return p1


################## end Functions #######################


absolute = False
autophase = False

# path = rf"{NMRDATA}\400dnp\2026-09-10_3.2mm_LiMetal_LiF_RC1/"
# savepath = rf"{HOME}\LiMetal\DNP\analysis\2026-09_Limetal_LiF\10kHz/"

# expn = 41999
# # BSMS del experimento particular.
# # Se usa UNICAMENTE para calibrar el eje ppm.
# bsms = -3750
# muestra = "10kHz_nutation"
# save = False
# p1 = np.arange(0.1, 7.91, 0.15)
# print("WARNING!!!!!!!!!! EL P1 ESTA HARDOCODEADO")
# plotRange = [300, -20]
# # Rango general usado para definir los bins de ppm
# ppmRange = [260, 0]
# # Ancho de cada intervalo de integracion
# ppm_bin_width = 50



# expn = 260999
# p1 = np.arange(0.25, 80.1, 0.25)
# # expn = 226999
# # p1 = np.arange(0.25, 5.1, 0.25)
# # BSMS del experimento particular.
# # Se usa UNICAMENTE para calibrar el eje ppm.
# bsms = -3500
# muestra = "0kHz_nutation"
# save = False
# print("WARNING!!!!!!!!!! EL P1 ESTA HARDOCODEADO")
# plotRange = [500, -200]
# # Rango general usado para definir los bins de ppm y Ancho de cada intervalo de integracion
# # ppmRange, ppm_bin_width = [301, 0], 50
# # ppm_bin_width, ppmRanges = None, [[275, 240], [180, 50]]
# ppm_bin_width, ppmRanges = None, [[300, 200], [200, 10]]
# # ppm_bin_width, ppmRanges = None, [[1200,-800]]#[[300,200],[200,0]]


######### Gabriel: DNP nutations
# p1 is read from the popt protocol(s) of the original experiment (16999 ->
# experiment 16, popt.protocol.999). bsms: "BSMS Field" in the title.
# The ppm ranges are placeholders.

# # ### cell 46 aged, 2026-09-02: MW ON 5.2 W, VT target 200 K
# path = rf"{NMRDATA}\400dnp\2026-09-02_1.3mm_Gabriel_gf410_46_aged/"
# savepath = rf"{HOME}\Gabriel\Analysis\nutations\2026-09-02_cell46_aged/"
# expn = 16999
# p1 = read_popt_p1(path, expn)   # 12 values, 0.125 to 1.5 us
# bsms = 1000
# muestra = "cell46_aged_16999"
# save = False
# plotRange = [500, -200]
# ppm_bin_width, ppmRanges = None, [[300, 220], [220, 50]]

# # ### cell 46, 2026-08-26: MW off, RT
# path = rf"{NMRDATA}\400dnp\2026-08-26_1.3mm_Gabriel_gf410_46/"
# savepath = rf"{HOME}\Gabriel\Analysis\nutations\2026-08-26_cell46/"
# expn = 1999
# p1 = read_popt_p1(path, expn)   # 32 values, 0.25 to 8 us
# bsms = 0
# muestra = "cell46_1999"
# save = False
# plotRange = [500, -200]
# ppm_bin_width, ppmRanges = None, [[300, 200], [200, 10]]

# # ### Gabriel_16_09_2025_gf410_cell: MW off, RT, 20 kHz
# path = rf"{NMRDATA}\400dnp\Gabriel\Gabriel_16_09_2025_gf410_cell/"
# savepath = rf"{HOME}\Gabriel\Analysis\nutations\2025-09-16_cell/"
# expn = 1998
# p1 = read_popt_p1(path, expn)   # 64 values, 0.25 to 16 us
# bsms = 0
# muestra = "cell_1998"
# save = False
# plotRange = [500, -200]
# ppm_bin_width, ppmRanges = None, [[300, 200], [200, 10]]

# # ### Gabriel_16_09_2025_gf410_cell: MW ON 5.2 W, RT, 20 kHz
# # 160 values, 0.05 to 8 us. Rows 161-187 come from a second popt group
# # (8.25 us on, popt.protocol.997) that was stopped and has no p1 table:
# # only the first 160 rows are used.
# path = rf"{NMRDATA}\400dnp\Gabriel\Gabriel_16_09_2025_gf410_cell/"
# savepath = rf"{HOME}\Gabriel\Analysis\nutations\2025-09-16_cell/"
# expn = 19998
# p1 = read_popt_p1(path, expn)
# bsms = -2000
# muestra = "cell_19998"
# save = False
# plotRange = [500, -200]
# ppm_bin_width, ppmRanges = None, [[300, 240], [240, 50], [30,-30]]



# ######### 6Li vs 7Li
# path = rf"{NMRDATA}\400dnp\2026-10-22_3.2mm_LiMetal_LiF_RC3/"
# savepath = rf""
# # #### 6Li
# # expn = 308998
# # p1 = np.arange(1, 64.1, 1)
# # bsms = 4250
# # ### 7Li
# # expn = 137998
# # p1 = np.arange(1, 64.1, 1)
# # bsms = -6465
# ### 7Li
# expn = 141999
# p1 = np.arange(0.1, 6.405, 0.1)
# bsms = -6000
# muestra = "0kHz_nutation"
# save = False
# print("WARNING!!!!!!!!!! EL P1 ESTA HARDOCODEADO")
# plotRange = [400, -200]
# # Rango general usado para definir los bins de ppm y Ancho de cada intervalo de integracion
# # ppmRange, ppm_bin_width = [301, 0], 50
# #ppm_bin_width, ppmRanges = None, [[275, 240], [180, 50]]
# ppm_bin_width, ppmRanges = None, [[300,200],[200,50]]



# expn = 300999
# p1 = np.arange(2, 32.1, 2)
# bsms = 0
# ppm_bin_width, ppmRanges = None, [[280,240]]




#=====================================================================
# Leer experimento 2D
#=====================================================================

path_2D = f"{path}/{expn}/"

datos = DatosProcesados2D(f'{path}/{expn}/', read_pp=False)

spec = datos.espectro.real
speci = datos.espectro.imag

# Cada fila del experimento 2D corresponde a un indice de p1.
# NO se lee nada relacionado con BSMS.
n_slices = datos.acqu2s.TD
# Only the rows with a p1 value (19998 has more rows than p1 values)
if len(p1) != n_slices:
    print(f"WARNING: {len(p1)} p1 values but TD(F1) = {n_slices}; "
          f"using the first {min(len(p1), n_slices)} rows")
    n_slices = min(len(p1), n_slices)
    p1 = p1[:n_slices]
    spec = spec[:n_slices]
    speci = speci[:n_slices]


#=====================================================================
# Calibrar el eje ppm
#=====================================================================

# La calibracion del eje ppm se mantiene igual que en el codigo original,
# pero ahora usando el BSMS ingresado manualmente para este experimento.
ppmAxis = datos.espectro.ppmAxis - (-1.1665e-2) * bsms


#=====================================================================
# Definir los intervalos de ppm
#=====================================================================
if ppm_bin_width is not None:
    ppm_bins = np.arange(ppmRange[0], ppmRange[1], -ppm_bin_width)
    ppmRanges = [[ppm+ppm_bin_width/2, ppm-ppm_bin_width/2] for ppm in ppm_bins]


#=====================================================================
# Integracion para cada ppm y cada indice de p1
#=====================================================================

# Parte real: integral del espectro real; parte imaginaria: integral del
# espectro imaginario
integrals = np.zeros((n_slices, len(ppmRanges))).astype("complex")


for kk in range(n_slices):

    spec1d = spec[kk, :]
    speci1d = speci[kk, :]

    if absolute:
        spec1d = np.abs(spec1d + 1j*speci1d)
        speci1d = np.zeros_like(speci1d)  # Im: cero en modo absoluto

    elif autophase:
        spec_phased = ng.proc_autophase.autops(spec1d+1j*speci1d, "acme")
        spec1d = spec_phased.real
        speci1d = spec_phased.imag  # Im: espectro imaginario fasado

    # Integracion en cada intervalo de ppm
    for ii, ppmRange_i in enumerate(ppmRanges):

        r1, r2 = [np.min(ppmRange_i), np.max(ppmRange_i)]

        condition = np.abs(ppmAxis-np.mean(ppmRange_i)) < np.abs(r1-r2)/2

        spec_to_integrate = (spec1d+1j*speci1d)[condition]  # Re + i*Im
        ppm_to_integrate = ppmAxis[condition]

        # Los doy vuelta porque el eje ppm esta descendiendo
        ppm_to_integrate = ppm_to_integrate[::-1]
        spec_to_integrate = spec_to_integrate[::-1]

        # Integral
        integrals[kk, ii] = simpson(spec_to_integrate, x=ppm_to_integrate)  # Re: integral real; Im: integral imaginaria


#=====================================================================
# Ajuste de las curvas de nutacion
#=====================================================================

frequencies = np.zeros(len(ppmRanges))
fit_params = np.zeros((len(ppmRanges), 4))
frequencies_imag = np.zeros(len(ppmRanges))  # Im: frecuencias del ajuste
fit_params_imag = np.zeros((len(ppmRanges), 4))  # Im: parametros del ajuste

for ii, ppmRange_i in enumerate(ppmRanges):

    fit_params[ii, :] = fit_nutation(p1, np.real(integrals[:, ii]), n_slices)
    frequencies[ii] = abs(fit_params[ii, 1])

    fit_params_imag[ii, :] = fit_nutation(p1, np.imag(integrals[:, ii]), n_slices)  # Im: ajuste
    frequencies_imag[ii] = abs(fit_params_imag[ii, 1])  # Im: frecuencia


#=====================================================================
# Graficar las curvas de nutacion y sus ajustes
#=====================================================================

cmap = plt.get_cmap("gnuplot")
norm_ppmRange = mpl.colors.Normalize(vmin=0, vmax=len(ppmRanges)-1)

fig, ax = plt.subplots(figsize=(6, 8))

for ii, ppmRange_i in enumerate(ppmRanges):

    color = colors[ii % len(colors)]
    signal = np.real(integrals[:, ii])
    signal_imag = np.imag(integrals[:, ii])  # Im: curva de nutacion
    ppm_center = np.mean(ppmRange_i)

    ax.plot(p1, signal, 'o', color=color, label=f"Re: {ppm_center:.0f} ppm")
    #ax.plot(p1, signal_imag, 'o', color=color, markerfacecolor="white",  # Im: datos
    #        label=f"Im: {ppm_center:.0f} ppm")

    # if not np.isnan(frequencies[ii]):
    #     ax.plot(p1, sine(p1, *fit_params[ii, :]), '-', color=color)
    # if not np.isnan(frequencies_imag[ii]):  # Im: ajuste
    #     ax.plot(p1, sine(p1, *fit_params_imag[ii, :]), ':', color=color)  # Im: ajuste

ax.set_xlabel("p1 [us]")
ax.set_ylabel("Integral [a.u.]")
ax.set_title(f"Curvas de nutación - expn {expn}")
ax.legend(title="ppm")
ax.grid(alpha=0.2)


#=====================================================================
# Grafico individual para cada intervalo de ppm
#=====================================================================

fig_ranges, axs_ranges = plt.subplots(nrows=len(ppmRanges), figsize=(6, 2*len(ppmRanges)), squeeze=False)

for ii, ppmRange_i in enumerate(ppmRanges):
    color = colors[ii % len(colors)]
    ax_i = axs_ranges[ii, 0]
    ppm_center = np.mean(ppmRange_i)

    ax_i.plot(p1, np.real(integrals[:, ii]), 'o', color=color, label="Re")
    # ax_i.plot(p1, np.imag(integrals[:, ii]), 'o', color="tab:red",  # Im: datos
    #           markerfacecolor="white", label="Im")

    # if not np.isnan(frequencies[ii]):
    #     ax_i.plot(p1, sine(p1, *fit_params[ii, :]), '-', color=color)
    # if not np.isnan(frequencies_imag[ii]):  # Im: ajuste
    #     ax_i.plot(p1, sine(p1, *fit_params_imag[ii, :]), '-', color="tab:red")  # Im: ajuste
    ax_i.legend(fontsize=8)

    ax_i.set_ylabel("Integral")
    ax_i.set_title(f"{ppmRange_i[0]:.0f} - {ppmRange_i[1]:.0f} ppm")
    ax_i.grid(alpha=0.2)

axs_ranges[-1, 0].set_xlabel(r"P1 $\mu$s")
fig_ranges.tight_layout()


#=====================================================================
# Frecuencia de nutacion vs ppm
#=====================================================================

ppm_centers = np.array([np.mean(ppmRange_i) for ppmRange_i in ppmRanges])

fig_freq, ax_freq = plt.subplots()

ax_freq.plot(ppm_centers, frequencies*1e3, 'o-', label="Re")
# ax_freq.plot(ppm_centers, frequencies_imag*1e3, 'o--', markerfacecolor="white",  # Im: frecuencia
#              label="Im")
ax_freq.legend()

ax_freq.set_xlabel(r"$\delta$ (ppm)")
ax_freq.set_ylabel("Nutation frequency [kHz]")
ax_freq.set_title(f"Nutation frequency - expn {expn}")
ax_freq.set_xlim(max(ppmRange_i), min(ppmRange_i))
ax_freq.grid(alpha=0.2)


#%%=====================================================================
# Espectro de referencia
#=====================================================================


fig_spec, ax_spec = plt.subplots(figsize=(8, 5))
ax_spec.axhline(0, color="k")
ax_spec.plot(ppmAxis, spec[3, :], 'k',label="slice 4 (Re)")
# ax_spec.plot(ppmAxis, speci[4, :], label="slice 4 (Im)")  # Im: espectro
ax_spec.legend()

ax_spec.set_xlim(max(plotRange), min(plotRange))
ax_spec.set_xlabel(r"$\delta$ (ppm)")
ax_spec.set_ylabel("Signal [a.u.]")
# ax_spec.set_title(f"Espectro - expn {expn}")


for i, ppmRange_i in enumerate(ppmRanges):
    r1, r2 = [np.min(ppmRange_i), np.max(ppmRange_i)]
    ax_spec.axvspan(r1, r2, alpha=0.25, color=colors[i % len(colors)])




#%%#####################################################################
######################################################################
######################################################################
######################################################################
# #%%=====================================================================
# # Transformada de Fourier de las curvas de nutacion
# #=====================================================================

# fft_spectra = np.zeros((len(ppmRanges), len(p1)//2+1))
# fft_freqs = np.fft.rfftfreq(len(p1), d=p1[1]-p1[0])


# for ii, ppmRange_i in enumerate(ppmRanges):

#     signal = np.real(integrals[:, ii])

#     # Restar el valor medio para eliminar la componente DC
#     signal = signal - np.mean(signal)

#     # Transformada de Fourier
#     fft_spectra[ii, :] = np.abs(np.fft.rfft(signal))

# #=====================================================================
# # Grafico waterfall de las transformadas de Fourier
# #=====================================================================

# fig_fft, ax_fft = plt.subplots(figsize=(8, 8))

# offset = 0

# for ii, ppmRange_i in enumerate(ppmRanges):

#     ppm_center = np.mean(ppmRange_i)

#     ax_fft.plot(fft_freqs, fft_spectra[ii, :]/max(fft_spectra[ii, :]),
#                 label=f"{ppm_center:.0f} ppm")

# # ax_fft.set_xscale("log")
# ax_fft.set_xlabel("Frequency [MHz]")
# ax_fft.set_ylabel("FFT intensity + offset [a.u.]")
# ax_fft.set_title(f"FFT de las curvas de nutacion - expn {expn}")
# ax_fft.grid(alpha=0.2)


#%%=====================================================================
# Transformada de Fourier de las curvas de nutacion
#=====================================================================

# p1 en us -> rfftfreq da MHz -> *1e3 para kHz
zero_fill = 4  # factor de zero-filling (1 = sin zero-filling)
n_fft = zero_fill*len(p1)
nut_freqs_kHz = np.fft.rfftfreq(n_fft, d=p1[1]-p1[0]) * 1e3

nut_fft = np.zeros((len(ppmRanges), len(nut_freqs_kHz)))
nut_fft_imag = np.zeros((len(ppmRanges), len(nut_freqs_kHz)))  # Im: FFT
for ii, ppmRange_i in enumerate(ppmRanges):
    signal = np.real(integrals[:, ii])
    signal_imag = np.imag(integrals[:, ii])  # Im: curva de nutacion
    # Restar el valor medio para eliminar la componente DC
    signal = signal - np.mean(signal)
    signal_imag = signal_imag - np.mean(signal_imag)  # Im: sin componente DC
    nut_fft[ii, :] = np.abs(np.fft.rfft(signal, n=n_fft))
    nut_fft_imag[ii, :] = np.abs(np.fft.rfft(signal_imag, n=n_fft))  # Im: FFT

fig_fft, ax_fft = plt.subplots(figsize=(6, 4))
for ii, ppmRange_i in enumerate(ppmRanges):
    color = colors[ii % len(colors)]
    # ambas normalizadas al maximo de la parte real, para comparar amplitudes
    norm_fft = np.max(nut_fft[ii, :])
    ax_fft.plot(nut_freqs_kHz, nut_fft[ii, :]/norm_fft, '-',
                color=color,
                label=f"Re: {ppmRange_i[0]:.0f} - {ppmRange_i[1]:.0f} ppm")
    # ax_fft.plot(nut_freqs_kHz, nut_fft_imag[ii, :]/norm_fft, ':',  # Im: FFT
    #             color=color,
    #             label=f"Im: {ppmRange_i[0]:.0f} - {ppmRange_i[1]:.0f} ppm")
    # frecuencias del ajuste, para comparar
    if not np.isnan(frequencies[ii]):
        ax_fft.axvline(frequencies[ii]*1e3, color=color, ls="--", lw=1)
    # if not np.isnan(frequencies_imag[ii]):  # Im: frecuencia del ajuste
    #     ax_fft.axvline(frequencies_imag[ii]*1e3, color=color, ls="-.", lw=1)  # Im: frecuencia del ajuste

ax_fft.set_xlabel("Nutation frequency [kHz]")
ax_fft.set_ylabel("|FFT| (normalized)")
ax_fft.set_title(f"FFT of the nutation curves")
ax_fft.legend(fontsize=8)
ax_fft.grid(alpha=0.2)
ax_fft.set_xlim(0,400)
fig_fft.tight_layout()


# %%
