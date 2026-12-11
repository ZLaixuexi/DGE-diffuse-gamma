#!/usr/bin/env python3
"""Total gamma-ray emission rate per target H atom, summed over all five
cosmic-ray species, from their spectra and the AAfrag (aafragpy 2.0.4)
pp cross sections.  No gamma-ray absorption is involved at this stage:
absorption is applied later, when multiplying by the gas column density.

    xi_tot(E_gamma) = sum_i integral J_i(E_p) dsigma_i/dE_gamma dE_p
"""
import numpy as np
import matplotlib as mpl
mpl.use("Agg")
import matplotlib.pyplot as plt
import aafragpy
from matplotlib.ticker import LogLocator, LogFormatterMathtext

from calc_diffuse_gamma_gsf_ism import gsf_j, GSF_TARGET

SPECIES = ["proton", "helium", "cno", "mgalsi", "iron"]
EP = np.logspace(0, 11, 320)                 # GeV
EG_TEV = np.logspace(-1, 7, 241)              # TeV
EG_GEV = EG_TEV * 1e3


def compute():
    comps = {}
    total = np.zeros(len(EG_GEV))
    for sp in SPECIES:
        cs, _, _ = aafragpy.get_cross_section(
            "gam", GSF_TARGET[sp], EP, EG_GEV, outside_bounds="zeros")
        cs = np.nan_to_num(cs) * 1e-27       # mb/GeV -> cm^2/GeV
        j = gsf_j(sp, EP)
        c = np.trapezoid(j[:, None] * cs, EP, axis=0)
        comps[sp] = c
        total += c
    xi_tev = total * 1e3                     # per TeV instead of per GeV
    e2 = EG_TEV**2 * xi_tev
    return comps, xi_tev, e2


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
    comps, xi_tev, e2 = compute()

    ink = "#191919"
    ink2 = "#666666"
    axis_c = "#c2c2c2"
    series = "#257de0"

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

    fig, (axl, axr) = plt.subplots(
        1, 2, figsize=(11.2, 4.8), dpi=200, layout="constrained")

    axl.plot(EG_TEV, xi_tev, color=series, lw=2.2, solid_capstyle="round")
    axr.plot(EG_TEV, e2, color=series, lw=2.2, solid_capstyle="round")

    for ax in (axl, axr):
        setup_log(ax)
        ax.set_xlim(0.1, 1e7)
        ax.set_xlabel(r"Gamma-ray energy  $E_\gamma$  [TeV]")

    axl.set_ylim(1e-62, 1e-28)
    axl.set_ylabel(r"$\mathrm{d}N/\mathrm{d}E_\gamma$ per H atom"
                   "\n" r"[s$^{-1}$ sr$^{-1}$ TeV$^{-1}$]")
    axl.set_title("differential rate", fontsize=11.5, color=ink, pad=8)

    axr.set_ylim(1e-47, 1e-28)
    axr.set_ylabel(r"$E_\gamma^2\,\mathrm{d}N/\mathrm{d}E_\gamma$ per H atom"
                   "\n" r"[TeV s$^{-1}$ sr$^{-1}$]")
    axr.set_title("energy-weighted rate", fontsize=11.5, color=ink, pad=8)

    fig.suptitle("total $\\gamma$-ray emission rate (all species, "
                 "no absorption)", fontsize=13, color=ink)

    fig.savefig("gamma_emission_rate_total.png", dpi=200,
                bbox_inches="tight")
    fig.savefig("gamma_emission_rate_total.pdf", bbox_inches="tight")
    print("wrote gamma_emission_rate_total.png / .pdf")

    cols = [EG_TEV]
    header = ["E_TeV"]
    for sp in SPECIES:
        cols.append(comps[sp] * 1e3)
        header.append(f"xi_{sp}_per_TeV")
    cols += [xi_tev, e2]
    header += ["xi_total_per_TeV", "E2_total"]
    np.savetxt("gamma_emission_rate_total.csv",
               np.column_stack(cols), delimiter=",",
               header=",".join(header), comments="", fmt="%.6e")
    print("wrote gamma_emission_rate_total.csv")

    for et in (0.1, 1, 10, 1e2, 1e3, 1e4, 1e5, 1e6, 1e7):
        i = int(np.argmin(np.abs(EG_TEV - et)))
        print(f"E_gamma={EG_TEV[i]:.3g} TeV: xi_tot={xi_tev[i]:.3e} "
              f"[s^-1 sr^-1 TeV^-1 per H], E^2 xi={e2[i]:.3e} "
              f"[TeV s^-1 sr^-1 per H]")


if __name__ == "__main__":
    main()
