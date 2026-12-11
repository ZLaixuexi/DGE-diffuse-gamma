#!/usr/bin/env python3
"""Gamma-ray energy probability density, TeV units, shown for
E_gamma = 10 TeV - 100 PeV.

    P(E_gamma) = (1/sigma_int) dsigma_pp/dE_gamma   [TeV^-1]
"""
import numpy as np
import matplotlib as mpl
mpl.use("Agg")
import matplotlib.pyplot as plt
import aafragpy
from matplotlib.ticker import LogLocator, LogFormatterMathtext

EPS = [(1e5, "100 TeV"), (1e6, "1 PeV"), (1e7, "10 PeV"),
       (1e8, "100 PeV"), (1e9, "1 EeV")]
COLORS = ["#338ced", "#257de0", "#1b64be", "#0f4a96", "#0e3d7e"]


def main():
    ink = "#191919"
    ink2 = "#666666"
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

    fig, ax = plt.subplots(figsize=(8.4, 5.6), dpi=200)
    ax.set_xscale("log")
    ax.set_yscale("log")

    for (ep, label), color in zip(EPS, COLORS):
        eg = np.logspace(-3, np.log10(ep * 1.05), 1600)      # GeV, full range
        cs, _, _ = aafragpy.get_cross_section(
            "gam", "p-p", np.array([ep]), eg, outside_bounds="zeros")
        cs = np.nan_to_num(cs).reshape(-1) * 1e-27
        sigma_int = np.trapezoid(cs, eg)
        pdf = cs / sigma_int                                   # GeV^-1

        eg_tev = eg / 1e3
        pdf_tev = pdf * 1e3                                    # TeV^-1
        sel = (eg_tev >= 10.0) & (eg_tev <= 1e5)
        ax.plot(eg_tev[sel], pdf_tev[sel], color=color, lw=2.0,
                solid_capstyle="round", label=label)
        print(f"E_p={ep:g} GeV: sigma_int={sigma_int * 1e27:.0f} mb")

    ax.set_xlim(10, 1e5)
    ax.set_ylim(1e-12, 2e-2)
    ax.set_xlabel(r"Gamma-ray energy  $E_\gamma$  [TeV]")
    ax.set_ylabel(r"Probability density  "
                  r"$\sigma_{\rm int}^{-1}\,\mathrm{d}\sigma/\mathrm{d}E_\gamma$"
                  r"  [TeV$^{-1}$]")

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
    ax.spines["top"].set_visible(True)
    ax.spines["right"].set_visible(True)

    leg = ax.legend(loc="upper right", title=r"$E_p$ (total)",
                    frameon=True, framealpha=1.0, edgecolor="#d0d0d0",
                    fontsize=8.8, title_fontsize=9.2, borderpad=0.55,
                    labelspacing=0.32)
    leg.get_frame().set_linewidth(0.8)

    ax.set_title(r"$pp \rightarrow \gamma$ energy probability density",
                 fontsize=12.5, color=ink, pad=10)

    ax.text(0.03, 0.045,
            "normalized over the full $E_\\gamma$ range\n"
            r"$\int P(E_\gamma)\,dE_\gamma = 1$",
            transform=ax.transAxes, fontsize=9, color=ink2,
            ha="left", va="bottom")

    fig.tight_layout()
    fig.savefig("gamma_probability_density_tev.png", dpi=200)
    fig.savefig("gamma_probability_density_tev.pdf")
    print("wrote gamma_probability_density_tev.png / .pdf")


if __name__ == "__main__":
    main()
