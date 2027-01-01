#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""Compare the Lv et al. (2025) proton/helium parameterisation with the newer
LHAASO (2025) and DAMPE (2026) measurements, and show the updated
proton/helium spectrum used by `cr_spectra_2025.lhaaso2025_f0`.

Left panel : E^2 dN/dE [GeV m^-2 s^-1 sr^-1] vs E [GeV]
Right panel: ratio to Lv et al. (2025)
"""
from pathlib import Path

import numpy as np
import matplotlib as mpl
mpl.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.ticker import LogLocator, LogFormatterMathtext

from calc_diffuse_gamma_gsf_ism import gsf_spectrum
from cr_spectra_2025 import lhaaso2025_f0, _read_csv

ROOT = Path(__file__).resolve().parents[1]
DATA = ROOT / "data"
FIG = ROOT / "figures"

BLUE = "#257de0"
ORANGE = "#f47230"
INK = "#191919"
MUTED = "#666666"
AXIS = "#c2c2c2"


def read_lhaaso(name):
    d = _read_csv(DATA / name)
    E = d["E_center_GeV"].astype(float)
    f = d["E2dNdE_EPOS_GeV_m2_s_sr"].astype(float)
    st = d["E2dNdE_stat_EPOS"].astype(float)
    sy = d["E2dNdE_syst_EPOS"].astype(float)
    return E, f, np.sqrt(st**2 + sy**2)


def read_dampe(species):
    d = _read_csv(DATA / "dampe_elemental_spectra_2026.csv")
    m = d["species"] == species
    E = d["E_total_GeV"][m].astype(float)
    f = d["E2dNdE_GeV_m2_s_sr"][m].astype(float)
    err = np.sqrt(d["E2dNdE_stat"][m].astype(float)**2
                  + d["E2dNdE_syst_ana"][m].astype(float)**2
                  + d["E2dNdE_syst_had"][m].astype(float)**2)
    return E, f, err


def setup_log(ax):
    ax.set_xscale("log")
    ax.set_yscale("log")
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
    ax.grid(which="major", color="#e7e7e7", lw=0.7)
    ax.tick_params(which="both", direction="out", length=3.5, width=0.8,
                   top=True, right=True)
    ax.tick_params(which="minor", length=2, width=0.6)
    for s in ("top", "right"):
        ax.spines[s].set_visible(True)


def main():
    mpl.rcParams.update({
        "font.family": "DejaVu Sans",
        "font.size": 11,
        "axes.linewidth": 1.0,
        "axes.edgecolor": AXIS,
        "axes.labelcolor": INK,
        "text.color": INK,
        "xtick.color": MUTED,
        "ytick.color": MUTED,
        "xtick.labelcolor": MUTED,
        "ytick.labelcolor": MUTED,
        "figure.facecolor": "white",
        "axes.facecolor": "white",
        "savefig.facecolor": "white",
    })

    E = np.logspace(2, np.log10(3e7), 1200)

    fig, (ax, axr) = plt.subplots(1, 2, figsize=(12.2, 5.0), dpi=200,
                                  gridspec_kw={"width_ratios": [1.55, 1.0]},
                                  layout="constrained")

    colors = {"proton": BLUE, "helium": ORANGE}
    labels = {"proton": "proton", "helium": "helium"}
    lha_files = {"proton": "lhaaso_proton_spectrum_2025.csv",
                 "helium": "lhaaso_helium_spectrum_2025.csv"}
    dam_names = {"proton": "p", "helium": "He"}

    for sp in ("proton", "helium"):
        c = colors[sp]
        lv = gsf_spectrum(sp, E)
        up = lhaaso2025_f0(sp, E)
        ax.plot(E, lv, color=c, lw=2.1, solid_capstyle="round",
                label=f"Lv et al. (2025), {labels[sp]}")
        ax.plot(E, up, color=c, lw=1.4, ls="--", alpha=0.9,
                label=f"updated, {labels[sp]}")
        axr.plot(E, np.where(lv > 0, up / lv, np.nan), color=c, lw=1.4,
                 ls="--", alpha=0.9)

        # DAMPE points below ~0.3 PeV (rest is shown by LHAASO)
        Ed, Fd, errd = read_dampe(dam_names[sp])
        sel = Ed <= 3e5
        ax.errorbar(Ed[sel], Fd[sel], yerr=errd[sel], fmt="s", ms=4.2,
                    mfc="white", mec=c, mew=1.0, ecolor=c, elinewidth=0.7,
                    capsize=2.0, alpha=0.75,
                    label=f"DAMPE (2026), {labels[sp]}")
        lv_d = gsf_spectrum(sp, Ed[sel])
        axr.errorbar(Ed[sel], Fd[sel] / lv_d, yerr=errd[sel] / lv_d,
                     fmt="s", ms=4.2, mfc="white", mec=c, mew=1.0,
                     ecolor=c, elinewidth=0.7, capsize=2.0, alpha=0.75)

        # LHAASO points
        El, Fl, errl = read_lhaaso(lha_files[sp])
        ax.errorbar(El, Fl, yerr=errl, fmt="o", ms=5.2, mfc="white",
                    mec=c, mew=1.3, ecolor=c, elinewidth=0.9, capsize=2.5,
                    zorder=6, label=f"LHAASO (2025), {labels[sp]}")
        lv_l = gsf_spectrum(sp, El)
        axr.errorbar(El, Fl / lv_l, yerr=errl / lv_l, fmt="o", ms=5.2,
                     mfc="white", mec=c, mew=1.3, ecolor=c, elinewidth=0.9,
                     capsize=2.5, zorder=6)

    # region above the last LHAASO energy bin (12.6 PeV) is extrapolation
    for a in (ax,):
        a.axvspan(1.259e7, 3e7, color="#f0f0f0", zorder=0)
        a.axvline(1.259e7, color=MUTED, lw=0.8, ls=":", zorder=1)
        a.text(1.5e7, 400, "extrapolation", fontsize=7.5, color=MUTED,
               rotation=90, va="top", ha="left")
    setup_log(ax)
    ax.set_xlim(1e2, 3e7)
    ax.set_ylim(1e-2, 1e3)
    ax.set_xlabel(r"Energy  $E$  [GeV]")
    ax.set_ylabel(r"$E^2\,\mathrm{d}N/\mathrm{d}E$  "
                  r"[GeV m$^{-2}$ s$^{-1}$ sr$^{-1}$]")
    ax.set_title("proton and helium spectra", fontsize=11.5, pad=8)
    leg = ax.legend(loc="lower left", frameon=True, framealpha=1.0,
                    edgecolor="#d0d0d0", fontsize=7.0, ncol=2,
                    borderpad=0.4, labelspacing=0.30, columnspacing=0.7)
    leg.get_frame().set_linewidth(0.8)

    # ratio panel: linear y, log x
    axr.set_xscale("log")
    axr.xaxis.set_major_locator(LogLocator(base=10, numticks=12))
    axr.xaxis.set_minor_locator(LogLocator(base=10,
                                           subs=np.arange(2, 10) * 0.1,
                                           numticks=100))
    axr.xaxis.set_major_formatter(LogFormatterMathtext(base=10))
    axr.axvspan(1.259e7, 3e7, color="#f0f0f0", zorder=0)
    axr.axvline(1.259e7, color=MUTED, lw=0.8, ls=":", zorder=1)
    axr.text(1.5e7, 1.9, "extrapolation", fontsize=7.5, color=MUTED,
             rotation=90, va="top", ha="left")
    axr.axhline(1.0, color=INK, lw=1.0, ls="-", alpha=0.6, zorder=2)
    axr.set_xlim(1e2, 3e7)
    axr.set_ylim(0.4, 2.0)
    axr.set_yticks([0.5, 0.75, 1.0, 1.25, 1.5, 2.0])
    axr.set_yticklabels(["0.5", "0.75", "1.0", "1.25", "1.5", "2.0"])
    axr.grid(which="major", color="#e7e7e7", lw=0.7)
    axr.tick_params(which="both", direction="out", length=3.5, width=0.8,
                    top=True, right=True)
    axr.tick_params(which="minor", length=2, width=0.6)
    for s in ("top", "right"):
        axr.spines[s].set_visible(True)
    axr.set_xlabel(r"Energy  $E$  [GeV]")
    axr.set_ylabel("ratio to Lv et al. (2025)")
    axr.set_title("data and updated model / Lv 2025", fontsize=11.5, pad=8)

    fig.suptitle("Cosmic-ray proton & helium spectra: Lv et al. (2025) vs "
                 "DAMPE (2026) and LHAASO (2025)", fontsize=13, color=INK)
    fig.savefig(FIG / "cr_spectra_lv_vs_lhaaso.png", dpi=200,
                bbox_inches="tight")
    fig.savefig(FIG / "cr_spectra_lv_vs_lhaaso.pdf", bbox_inches="tight")
    print("wrote figures/cr_spectra_lv_vs_lhaaso.png / .pdf")

    # print a compact comparison table
    print("\nratio updated/data to Lv 2025:")
    for e in (1e3, 1e5, 1e6, 1e7):
        row = [f"E={e:.0e} GeV"]
        for sp in ("proton", "helium"):
            lv = gsf_spectrum(sp, np.array([e]))[0]
            up = lhaaso2025_f0(sp, np.array([e]))[0]
            row.append(f"{sp}: {up/lv:.3f}")
        print("  " + "  ".join(row))


if __name__ == "__main__":
    main()
