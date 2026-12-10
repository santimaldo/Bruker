# -*- coding: utf-8 -*-
"""
Animated field sweep of a Kpopt pseudo-2D experiment.

Top panel: 2D map (ppm vs Delta B) with a horizontal line sliding over it.
Bottom panel: the 1D spectrum (slice) at the field marked by the line.
The animation is saved as MP4 if ffmpeg is available, otherwise as GIF.

@author: Santi
"""

from paths import NMRDATA, HOME
import matplotlib.pyplot as plt
from matplotlib import animation
import numpy as np
import os
from Datos import DatosProcesados2D
from kpopt_utils import read_bsms_field, shift_spectrum_by_bsms


# conversion factor bsms -> mT
mT_per_bsms = (-1.1665e-2*1e-6*9.42)*1e3

#=======================================================================
# Dataset
#=======================================================================
# path  =rf"{NMRDATA}\400dnp\2026-08-18_1.3mm_Gabriel_gf410_38/"
# savepath_base= rf"{HOME}\Gabriel\Analysis\2026-08_staticDNP/"
# # sample label, expn, "0 ppm"@bsms=0 (para calibrar), bsms@"0 mT"
# infos = []
# infos.append(["cell38_5.2W", 16, 0, -300])
# bsms_off = 9900

# path  =rf"{NMRDATA}\400dnp\2026-08-26_1.3mm_Gabriel_gf410_46/"
# savepath_base= rf"{HOME}\Gabriel\Analysis\2026-08_staticDNP/"
# infos = []
# infos.append(["cell46_5.2W", 17, 105.15, -2400])
# bsms_off = 9900

path  =rf"{NMRDATA}\400dnp\2026-09-10_3.2mm_LiMetal_LiF_RC1/"
savepath_base= rf"{HOME}\LiMetal\DNP\analysis\2026-09_Limetal_LiF\0kHz/"
# sample label, expn, "0 ppm"@bsms=0 (para calibrar), bsms@"0 mT"
infos = []
infos.append(["kpopt_p1-1us", 262, -98, -4750])
# infos.append(["kpopt_p1-4.35us_p90", 265, 0, -4750])
bsms_off = 9000


# path  =rf"{NMRDATA}\400dnp\2026-10-22_3.2mm_LiMetal_LiF_RC3/"
# ### 7Li
# # savepath_base= rf"{HOME}\LiMetal\DNP\analysis\2026-10_Limetal_LiF\7Li_0kHz/"
# # infos = []
# # infos.append(["kpopt_p1-4.35us_5.2W", 139, -70.83, -6900]) # 5.2 W
# # bsms_off = 9900
# ### 6Li
# savepath_base= rf"{HOME}\LiMetal\DNP\analysis\2026-10_Limetal_LiF\6Li_0kHz/"
# infos = []
# infos.append(["kpopt_p1-6us", 310, 0, 3500])
# bsms_off = -9900



# path  =rf"{NMRDATA}\400dnp\2026-11-09_static_CuMesh/"
# savepath_base= rf"{HOME}\LiMetal\Bruker\analysis\2026-11/"
# # sample label, expn, "0 ppm"@bsms=0 (para calibrar), bsms@"0 mT"
# infos = []
# infos.append(["kpopt_p1-1.4us", 58, 185, -1750])
# infos.append(["kpopt_p1-6.25us_p90", 60 , 185, -1750])
# bsms_off = 9750

#=======================================================================
# Plot / animation settings
#=======================================================================
plotRange = [300, -50]      # ppm
Blims = (0.5, -1.05)         # Delta B (mT) shown on the map (bottom, top)
vmax = 1                    # map colour vmax, as fraction of the max signal
show_offOE = True           # grey off-OE reference spectrum in the slice
fps = 8                     # frames per second
bounce = False              # sweep down and back up (loops nicely)
dpi = 150


for info in infos:

    muestra, expn, ppmzero_at_central_bsms, set0mT_tothis_bsms = info
    savepath = os.path.join(savepath_base, muestra)
    os.makedirs(savepath, exist_ok=True)

    #---------IMPORT DATA--------------------
    path_2D = f"{path}/{expn}/"
    datos = DatosProcesados2D(path_2D, read_pp=False)
    datos.espectro.ppmAxis -= ppmzero_at_central_bsms
    ppmAxis = datos.espectro.ppmAxis
    bsms_field = read_bsms_field(path_2D)

    # field-corrected spectra, one row per bsms
    spec_2D = np.array([shift_spectrum_by_bsms(datos.espectro.real[kk, :],
                                               ppmAxis, bsms_field[kk])
                        for kk in range(len(bsms_field))])

    in_plotRange = (ppmAxis <= max(plotRange)) & (ppmAxis >= min(plotRange))
    if set0mT_tothis_bsms is None:
        # 0 mT at the spectrum with the highest peak
        height = np.max(spec_2D[:, in_plotRange], axis=1)
        central_bsms = bsms_field[np.argmax(height)]
    else:
        central_bsms = set0mT_tothis_bsms
    dB_mT = (bsms_field - central_bsms) * mT_per_bsms
    #----------------------------------------

    # frames: spectra inside Blims, swept from the top of the map down
    in_Blims = (dB_mT >= min(Blims)) & (dB_mT <= max(Blims))
    frames = np.where(in_Blims)[0]
    frames = frames[np.argsort(dB_mT[frames])]
    if Blims[1] > Blims[0]:
        frames = frames[::-1]
    if bounce:
        frames = np.concatenate([frames, frames[-2:0:-1]])

    # off-OE reference, used to normalise the slices
    idx_off = np.argmin(np.abs(bsms_field - bsms_off))
    spec_off = spec_2D[idx_off]
    norm = np.max(spec_off[in_plotRange])
    ylim_slice = (np.min(spec_2D[in_Blims][:, in_plotRange]) / norm,
                  1.05 * np.max(spec_2D[in_Blims][:, in_plotRange]) / norm)

    #=====================================================================
    # Figure
    #=====================================================================
    fig = plt.figure(figsize=(8, 8))
    gs = fig.add_gridspec(2, 2, height_ratios=[3, 2], width_ratios=[40, 1],
                          hspace=0.08, wspace=0.03)
    ax_map = fig.add_subplot(gs[0, 0])
    ax_slice = fig.add_subplot(gs[1, 0], sharex=ax_map)
    ax_cbar = fig.add_subplot(gs[0, 1])

    # map
    order = np.argsort(dB_mT)
    pcm = ax_map.pcolormesh(ppmAxis, dB_mT[order], spec_2D[order] / norm,
                            shading='auto', cmap='inferno',
                            vmax=np.max(spec_2D) / norm * vmax)
    fig.colorbar(pcm, cax=ax_cbar, label="Intensity / off-OE max")
    ax_map.set(xlim=(max(plotRange), min(plotRange)), ylim=Blims,
               ylabel=r"$\Delta B$ (mT)")
    ax_map.set_title(f'cell: {muestra}; expn {expn}')
    ax_map.tick_params(labelbottom=False)
    hline = ax_map.axhline(dB_mT[frames[0]], color="cyan", lw=1.5)

    # slice
    if show_offOE:
        ax_slice.plot(ppmAxis, spec_off / norm, color="grey", lw=1.5,
                      label="off-OE")
    line_slice, = ax_slice.plot(ppmAxis, spec_2D[frames[0]] / norm,
                                color="tab:blue", lw=2)
    label = ax_slice.text(0.02, 0.92, "", transform=ax_slice.transAxes,
                          ha="left", va="top", fontsize=12)
    ax_slice.set(ylim=ylim_slice, xlabel=r"$\delta$ (ppm)",
                 ylabel="Intensity / off-OE max")
    ax_slice.grid(alpha=.3)
    if show_offOE:
        ax_slice.legend(loc="upper right")

    def update(frame):
        """
        Move the line on the map and redraw the slice for one frame.

        Parameters
        ----------
        frame : int
            Row index of the spectrum (into `bsms_field`) to show.

        Returns
        -------
        tuple of matplotlib.artist.Artist
            The artists that changed.
        """
        hline.set_ydata([dB_mT[frame]] * 2)
        line_slice.set_ydata(spec_2D[frame] / norm)
        label.set_text(rf"$\Delta B$ = {np.round(dB_mT[frame], 3) + 0:+.3f} mT")
        return hline, line_slice, label

    update(frames[0])
    anim = animation.FuncAnimation(fig, update, frames=frames,
                                   interval=1000 / fps, blit=True)

    #-----------------------SAVE-------------------------------------
    if animation.writers.is_available("ffmpeg"):
        filename = os.path.join(savepath, "field_sweep.mp4")
        anim.save(filename, writer=animation.FFMpegWriter(fps=fps), dpi=dpi)
    else:
        filename = os.path.join(savepath, "field_sweep.gif")
        anim.save(filename, writer=animation.PillowWriter(fps=fps), dpi=dpi)
    print(f"Saved: {filename}")
    #----------------------------------------------------------------

plt.show()
