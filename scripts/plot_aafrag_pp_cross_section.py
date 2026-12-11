#!/usr/bin/env python3
"""AAfrag (aafragpy 2.0.4) pp -> gamma differential cross section.

dσ/dEγ [mb/GeV] vs Eγ [GeV] for several proton total energies, exactly as
returned by aafragpy.get_cross_section("gam", "p-p", ...) in
calc_diffuse_gamma_gsf_ism.py.
"""
import numpy as np
import matplotlib as mpl
mpl.use("Agg")
import matplotlib.pyplot as plt
import matplotlib.patheffects as pe
from matplotlib.ticker import LogLocator, LogFormatterMathtext

import aafragpy

EPS = [(10.0, "10 GeV"), (100.0, "100 GeV"), (1e3, "1 TeV"),
       (1e4, "10 TeV"), (1e5, "100 TeV"), (1e6, "1 PeV"),
       (1e7, "10 PeV")]

# validated categorical slots 1-7 (light surface)
COLORS = ["#257de0", "#f47230", "#00b894", "#f2a600",
          "#ee7fac", "#008a17", "#6a4ce2"]

EG = np.logspace(-1, 7, 1400)


def load():
    out = []
    for (ep, label), color in zip(EPS, COLORS):
        cs, _, _ = aafragpy.get_cross_section(
            "gam", "p-p", np.array([ep]), EG, outside_bounds="zeros")
        cs = cs[0, 0]
        ok = cs > 0
        out.append((ep, label, color, EG[ok], cs[ok]))
    return out


def main():
    curves = load()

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

    fig, ax = plt.subplots(figsize=(8.2, 5.5), dpi=200)
    ax.set_xscale("log")
    ax.set_yscale("log")

    for ep, label, color, x, y in curves:
        ax.plot(x, y, color=color, lw=2.0, solid_capstyle="round",
                zorder=3, label=label)

    # direct label on each curve, placed one decade below its kinematic limit
    for ep, label, color, x, y in curves:
        xl = ep / 10.0
        if xl < 0.15:
            xl = 0.15
        yl = np.interp(np.log10(xl), np.log10(x), np.log10(y))
        ax.annotate(label, xy=(xl, 10 ** yl), xytext=(5, 5),
                    textcoords="offset points", fontsize=8.8, color=ink,
                    va="bottom", ha="left",
                    path_effects=[pe.withStroke(linewidth=2.2,
                                                foreground="white")],
                    zorder=5)

    ax.set_xlim(0.1, 1e7)
    ax.set_ylim(1e-5, 1e3)
    ax.set_xlabel(r"Gamma-ray energy  $E_\gamma$  [GeV]")
    ax.set_ylabel(r"$\mathrm{d}\sigma/\mathrm{d}E_\gamma$  [mb GeV$^{-1}$]")

    ax.xaxis.set_major_locator(LogLocator(base=10, numticks=12))
    ax.xaxis.set_minor_locator(LogLocator(base=10, subs=np.arange(2, 10) * 0.1,
                                          numticks=100))
    ax.xaxis.set_major_formatter(LogFormatterMathtext(base=10))
    ax.yaxis.set_major_locator(LogLocator(base=10, numticks=12))
    ax.yaxis.set_minor_locator(LogLocator(base=10, subs=np.arange(2, 10) * 0.1,
                                          numticks=100))
    ax.yaxis.set_major_formatter(LogFormatterMathtext(base=10))

    ax.grid(which="major", color=grid, lw=0.7)
    ax.tick_params(which="both", direction="out", length=3.5, width=0.8,
                   top=True, right=True)
    ax.tick_params(which="minor", length=2, width=0.6)
    ax.spines["top"].set_visible(True)
    ax.spines["right"].set_visible(True)

    leg = ax.legend(loc="upper right", title=r"$E_{p}$ (total)",
                    frameon=True, framealpha=1.0, edgecolor="#d0d0d0",
                    fontsize=8.6, title_fontsize=9.0, borderpad=0.55,
                    labelspacing=0.32)
    leg.get_frame().set_linewidth(0.8)

    ax.set_title(r"AAfrag  $pp \rightarrow \gamma$  cross section",
                 fontsize=13, color=ink, pad=10)

    fig.tight_layout()
    fig.savefig("aafrag_pp_cross_section.png", dpi=200)
    fig.savefig("aafrag_pp_cross_section.pdf")
    print("wrote aafrag_pp_cross_section.png / .pdf")
    for ep, label, color, x, y in curves:
        print(f"E_p={ep:g} GeV: E_gamma {x.min():.3g}-{x.max():.3g} GeV, "
              f"dσ/dEγ {y.min():.3g}-{y.max():.3g} mb/GeV")


if __name__ == "__main__":
    main()
