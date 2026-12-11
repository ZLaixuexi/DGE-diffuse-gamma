#!/usr/bin/env python3
"""Proton spectrum: GSF curve vs LHAASO proton spectrum.

The LHAASO points were digitized from the supplied figure
(dN/dE E^2.75 vs E, units m^-2 sr^-1 s^-1 PeV^1.75) and converted to
E^2 dN/dE in GeV m^-2 s^-1 sr^-1 via

    E^2 dN/dE [GeV units] = q * 1e6 * (E/PeV)^-0.75

where q = dN/dE * E^2.75.
"""
import numpy as np
import matplotlib as mpl
mpl.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.ticker import LogLocator, LogFormatterMathtext

import os
import sys
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from plot_gsf_spectrum import proton

# digitized LHAASO proton spectrum (E in GeV, E^2 dN/dE in GeV m^-2 s^-1 sr^-1)
E_LHA = np.array([1.777e5, 2.240e5, 2.812e5, 3.546e5, 4.445e5, 5.626e5,
                  7.088e5, 8.889e5, 1.118e6, 1.409e6, 1.778e6, 2.235e6,
                  2.816e6, 3.533e6, 4.458e6, 5.617e6, 7.075e6, 8.897e6,
                  1.121e7])
F_LHA = np.array([2.555, 2.166, 1.847, 1.586, 1.404, 1.242, 1.084, 0.9774,
                  0.8797, 0.7583, 0.6677, 0.5701, 0.4818, 0.3786, 0.2916,
                  0.2156, 0.1427, 0.1064, 0.07962])
F_HI = np.array([2.622, 2.226, 1.896, 1.633, 1.441, 1.275, 1.116, 1.004,
                 0.9016, 0.7809, 0.6858, 0.5863, 0.4931, 0.3899, 0.3026,
                 0.2259, 0.1528, 0.1148, 0.08746])
F_LO = np.array([2.483, 2.097, 1.795, 1.547, 1.365, 1.208, 1.057, 0.951,
                 0.8538, 0.7395, 0.6463, 0.5552, 0.4669, 0.3674, 0.2810,
                 0.2057, 0.1350, 0.09802, 0.07175])


def main():
    ink = "#191919"
    ink2 = "#666666"
    grid = "#e7e7e7"
    axis_c = "#c2c2c2"

    mpl.rcParams.update({
        "font.family": "DejaVu Sans",
        "font.size": 11,
        "axes.linewidth": 1.0,
        "axes.edgecolor": axis_c,
        "axes.labelcolor": ink,
        "text.color": ink,
        "xtick.color": ink2,
        "ytick.color": ink2,
        "xtick.labelcolor": ink2,
        "ytick.labelcolor": ink2,
        "figure.facecolor": "white",
        "axes.facecolor": "white",
        "savefig.facecolor": "white",
    })

    E_gev = np.logspace(4, 8, 800)
    E = E_gev / 1e3                          # TeV
    y = proton(E_gev) / 1e3                  # TeV units

    fig, ax = plt.subplots(figsize=(8.4, 5.6), dpi=200)
    ax.set_xscale("log")
    ax.set_yscale("log")

    ax.plot(E, y, color="#257de0", lw=2.2, solid_capstyle="round",
            label="Xing-Jian Lv et al.", zorder=4)

    # LHAASO points; vertical bars only where they extend beyond the marker
    e_l = E_LHA / 1e3
    f_l = F_LHA / 1e3
    f_lo = F_LO / 1e3
    f_hi = F_HI / 1e3
    ax.plot(e_l, f_l, "o", ms=5.0, mfc="none", mec="#ec4647",
            mew=1.2, label="LHAASO", zorder=5)
    vis = np.arange(len(e_l)) >= 14
    ax.errorbar(e_l[vis], f_l[vis],
                yerr=[f_l[vis] - f_lo[vis], f_hi[vis] - f_l[vis]],
                fmt="none", ecolor="#ec4647", elinewidth=1.0,
                capsize=3.0, zorder=5)

    ax.set_xlim(10, 1e5)
    ax.set_ylim(1e-5, 1e-1)
    ax.set_xlabel(r"Energy  $E$  [TeV]")
    ax.set_ylabel(r"$E^2\,\mathrm{d}N/\mathrm{d}E$  "
                  r"[TeV m$^{-2}$ s$^{-1}$ sr$^{-1}$]")

    ax.xaxis.set_major_locator(LogLocator(base=10, numticks=12))
    ax.xaxis.set_minor_locator(LogLocator(base=10,
                                          subs=np.arange(2, 10) * 0.1,
                                          numticks=100))
    ax.xaxis.set_major_formatter(LogFormatterMathtext(base=10))
    ax.yaxis.set_major_locator(LogLocator(base=10, numticks=12))
    ax.yaxis.set_minor_locator(LogLocator(base=10,
                                          subs=np.arange(2, 10) * 0.1,
                                          numticks=100))
    ax.yaxis.set_major_formatter(LogFormatterMathtext(base=10))

    ax.grid(which="major", color=grid, lw=0.7)
    ax.tick_params(which="both", direction="out", length=3.5, width=0.8,
                   top=True, right=True)
    ax.tick_params(which="minor", length=2, width=0.6)
    ax.spines["top"].set_visible(True)
    ax.spines["right"].set_visible(True)

    leg = ax.legend(loc="upper right", frameon=True, framealpha=1.0,
                    edgecolor="#d0d0d0", fontsize=9.5, borderpad=0.6,
                    labelspacing=0.35)
    leg.get_frame().set_linewidth(0.8)

    ax.set_title("proton spectrum", fontsize=13, color=ink, pad=10)

    fig.tight_layout()
    fig.savefig("proton_spectrum_lhaaso.png", dpi=200)
    fig.savefig("proton_spectrum_lhaaso.pdf")
    print("wrote proton_spectrum_lhaaso.png / .pdf")

    np.savetxt("proton_spectrum_lhaaso.csv",
               np.column_stack([e_l, f_l, f_lo, f_hi]),
               delimiter=",",
               header="E_TeV,E2dNdE_TeV,E2dNdE_lo,E2dNdE_hi",
               comments="", fmt="%.6e")
    print("wrote proton_spectrum_lhaaso.csv")


if __name__ == "__main__":
    main()
