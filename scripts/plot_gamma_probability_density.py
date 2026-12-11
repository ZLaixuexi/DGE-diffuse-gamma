#!/usr/bin/env python3
"""Probability density of the gamma-ray energy from p-p interactions.

For a fixed proton total energy E_p, the normalized differential cross
section

    P(E_gamma) = (1/sigma_int) * dsigma_pp/dE_gamma      [GeV^-1]

is a genuine probability density: it gives the distribution of the
secondary gamma energy per interaction and integrates to unity.
"""
import numpy as np
import matplotlib as mpl
mpl.use("Agg")
import matplotlib.pyplot as plt
import aafragpy
from matplotlib.ticker import LogLocator, LogFormatterMathtext

EPS = [(10.0, "10 GeV"), (100.0, "100 GeV"), (1e3, "1 TeV"),
       (1e4, "10 TeV"), (1e5, "100 TeV"), (1e6, "1 PeV"),
       (1e7, "10 PeV")]

# sequential blue ramp (ordered by E_p), all steps clear 3:1 on white
COLORS = ["#338ced", "#257de0", "#2370cd", "#1b64be",
          "#1757ac", "#0f4a96", "#0e3d7e"]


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
        eg = np.logspace(-1, np.log10(ep * 1.05), 800)
        cs, _, _ = aafragpy.get_cross_section(
            "gam", "p-p", np.array([ep]), eg, outside_bounds="zeros")
        cs = np.nan_to_num(cs).reshape(-1) * 1e-27
        sigma_int = np.trapezoid(cs, eg)
        pdf = cs / sigma_int
        ax.plot(eg, pdf, color=color, lw=2.0, solid_capstyle="round",
                label=label)
        print(f"E_p={ep:g} GeV: sigma_int={sigma_int * 1e27:.0f} mb, "
              f"integral(PDF)={np.trapezoid(pdf, eg):.3f}, "
              f"<E_gamma>={np.trapezoid(eg * pdf, eg):.3g} GeV")

    ax.set_xlim(0.1, 1e7)
    ax.set_ylim(1e-11, 1e1)
    ax.set_xlabel(r"Gamma-ray energy  $E_\gamma$  [GeV]")
    ax.set_ylabel(r"Probability density  "
                  r"$\sigma_{\rm int}^{-1}\,\mathrm{d}\sigma/\mathrm{d}E_\gamma$"
                  r"  [GeV$^{-1}$]")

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
                    fontsize=8.6, title_fontsize=9.0, borderpad=0.55,
                    labelspacing=0.32)
    leg.get_frame().set_linewidth(0.8)

    ax.set_title(r"$pp \rightarrow \gamma$ energy probability density",
                 fontsize=12.5, color=ink, pad=10)

    ax.text(0.03, 0.035, r"$\int P(E_\gamma)\,dE_\gamma = 1$",
            transform=ax.transAxes, fontsize=9.5, color=ink2,
            ha="left", va="bottom")

    fig.tight_layout()
    fig.savefig("gamma_probability_density.png", dpi=200)
    fig.savefig("gamma_probability_density.pdf")
    print("wrote gamma_probability_density.png / .pdf")


if __name__ == "__main__":
    main()
