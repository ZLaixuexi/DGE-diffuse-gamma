#!/usr/bin/env python3
"""Plot the Global Spline Fit (GSF) cosmic-ray spectra.

Transcription of plot_spectrum.c (Proton, Helium, CNO, MgAlSi, Iron),
f0 = E^2 dN/dE in [GeV m^-2 s^-1 sr^-1] as a function of E [GeV].
"""
import numpy as np
import matplotlib as mpl
mpl.use("Agg")
import matplotlib.pyplot as plt
import matplotlib.patheffects as pe
from matplotlib.ticker import LogLocator, LogFormatterMathtext


def inv_cosh(arg):
    """1/cosh(arg), clipped so cosh does not overflow at small energy."""
    return 1.0 / np.cosh(np.minimum(arg, 350.0))


def proton(x):
    return x * x * (
        4.5e-5 * (x / 1000.) ** -2.90 * np.exp(-x / 3e4)
        + 2.8e-5 * (x / 1000.) ** -2.45 * np.exp(-x / 4.8e6)
        + 2.3e-4 * (x / 1000.) ** -2.77 * np.exp(-x / 3.6e4)
          * np.exp(-18.4 / (np.sqrt(x * x - 1 * 0.938 ** 2) / 4) ** 0.33)
        + 8.0e-19 * (x / 100e6) ** -2.67 * np.exp(-x / 1e9) * inv_cosh(1 * 19e6 / x)
    )


def helium(x):
    return x * x * (
        4.4e-5 * (x / 1000.) ** -2.81 * np.exp(-x / (2 * 3e4))
        + 2.1e-5 * (x / 1000.) ** -2.45 * np.exp(-x / (2 * 4.8e6))
        + 1.5e-4 * (x / 1000.) ** -2.45 * np.exp(-x / (2 * 3.6e4))
          * np.exp(-18.4 / (np.sqrt(x * x - 4 * 0.938 ** 2) / (2 * 4)) ** 0.33)
        + 8.5e-19 * (x / 100e6) ** -2.67 * np.exp(-x / (2 * 1e9)) * inv_cosh(2 * 19e6 / x)
    )


def cno(x):
    return x * x * (
        1.1e-5 * (x / 1000.) ** -2.77 * np.exp(-x / (6 * 3e4))
        + 2.1e-5 * (x / 1000.) ** -2.77 * np.exp(-x / (8 * 3e4))
        + 2.4e-6 * (x / 1000.) ** -2.45 * np.exp(-x / (6 * 4.8e6))
        + 3.1e-6 * (x / 1000.) ** -2.45 * np.exp(-x / (8 * 4.8e6))
        + 3.2e-5 * (x / 1000.) ** -2.45 * np.exp(-x / (6 * 3.6e4))
          * np.exp(-18.4 / (np.sqrt(x * x - 12 * 0.938 ** 2) / (6 * 4)) ** 0.33)
        + 4.5e-5 * (x / 1000.) ** -2.45 * np.exp(-x / (8 * 3.6e4))
          * np.exp(-18.4 / (np.sqrt(x * x - 16 * 0.938 ** 2) / (8 * 4)) ** 0.33)
    )


def mgalsi(x):
    return x * x * (
        5.0e-6 * (x / 1000.) ** -2.75 * np.exp(-x / (10 * 3e4))
        + 8.3e-6 * (x / 1000.) ** -2.75 * np.exp(-x / (12 * 3e4))
        + 9.4e-6 * (x / 1000.) ** -2.75 * np.exp(-x / (14 * 3e4))
        + 6.0e-7 * (x / 1000.) ** -2.45 * np.exp(-x / (10 * 4.8e6))
        + 7.8e-7 * (x / 1000.) ** -2.45 * np.exp(-x / (12 * 4.8e6))
        + 8.3e-7 * (x / 1000.) ** -2.45 * np.exp(-x / (14 * 4.8e6))
        + 1.5e-5 * (x / 1000.) ** -2.45 * np.exp(-x / (10 * 3.6e4))
          * np.exp(-18.4 / (np.sqrt(x * x - 20 * 0.938 ** 2) / (10 * 4)) ** 0.33)
        + 1.7e-5 * (x / 1000.) ** -2.45 * np.exp(-x / (12 * 3.6e4))
          * np.exp(-18.4 / (np.sqrt(x * x - 24 * 0.938 ** 2) / (12 * 4)) ** 0.33)
        + 2.0e-5 * (x / 1000.) ** -2.45 * np.exp(-x / (14 * 3.6e4))
          * np.exp(-18.4 / (np.sqrt(x * x - 28 * 0.938 ** 2) / (14 * 4)) ** 0.33)
    )


def iron(x):
    return x * x * (
        2.9e-5 * (x / 1000.) ** -2.75 * np.exp(-x / (26 * 3e4))
        + 1.6e-6 * (x / 1000.) ** -2.38 * np.exp(-x / (26 * 4.8e6))
        + 1.8e-5 * (x / 1000.) ** -2.45 * np.exp(-x / (26 * 3.6e4))
          * np.exp(-18.4 / (np.sqrt(x * x - 56 * 0.938 ** 2) / (26 * 4)) ** 0.33)
    )


SERIES = [
    ("Proton", proton, "#257de0"),
    ("Helium", helium, "#f47230"),
    ("CNO", cno, "#00b894"),
    ("MgAlSi", mgalsi, "#f2a600"),
    ("Iron", iron, "#ee7fac"),
]


def main():
    E = np.logspace(2, 10, 4001)
    curves = [(name, fn(E), color) for name, fn, color in SERIES]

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

    fig, ax = plt.subplots(figsize=(8.0, 5.6), dpi=200)
    ax.set_xscale("log")
    ax.set_yscale("log")

    # Total (derived aggregate) underneath, neutral dashed
    total = sum(c[1] for c in curves)
    ax.plot(E, total, color="#9a9a9a", lw=1.6, ls=(0, (4, 3)), zorder=1,
            label="All particles")

    for name, y, color in curves:
        ax.plot(E, y, color=color, lw=2.0, solid_capstyle="round",
                zorder=3, label=name)

    # Direct labels: low-energy region, where the curves are well separated.
    label_x = {"Proton": 2.2e3, "Helium": 7.5e3, "CNO": 2.2e3,
               "MgAlSi": 7.0e3, "Iron": 2.0e4}
    offsets = {"Proton": (4, 6), "Helium": (4, 6), "CNO": (4, -12),
               "MgAlSi": (4, 6), "Iron": (4, 6)}
    for name, y, color in curves:
        lx = label_x[name]
        ly = np.interp(np.log10(lx), np.log10(E), np.log10(y))
        ax.annotate(name, xy=(lx, 10 ** ly),
                    xytext=offsets[name], textcoords="offset points",
                    fontsize=9.5, color=ink, fontweight="bold",
                    va="bottom", ha="left",
                    path_effects=[pe.withStroke(
                        linewidth=2.5, foreground="white")],
                    zorder=5)

    ax.set_xlim(1e3, 1e8)
    ax.set_ylim(3e-4, 3e2)
    ax.set_xlabel(r"Energy  $E$  [GeV]")
    ax.set_ylabel(r"$E^{2}\,\mathrm{d}N/\mathrm{d}E$  "
                  r"[GeV m$^{-2}$ s$^{-1}$ sr$^{-1}$]")

    ax.xaxis.set_major_locator(LogLocator(base=10, numticks=12))
    ax.xaxis.set_minor_locator(LogLocator(base=10, subs=np.arange(2, 10) * 0.1,
                                          numticks=100))
    ax.xaxis.set_major_formatter(LogFormatterMathtext(base=10))
    ax.yaxis.set_major_locator(LogLocator(base=10, numticks=12))
    ax.yaxis.set_minor_locator(LogLocator(base=10, subs=np.arange(2, 10) * 0.1,
                                          numticks=100))
    ax.yaxis.set_major_formatter(LogFormatterMathtext(base=10))

    ax.grid(which="major", color=grid, lw=0.7)
    ax.grid(which="minor", color=grid, lw=0.0)
    ax.tick_params(which="both", direction="out", length=3.5, width=0.8,
                   top=True, right=True)
    ax.tick_params(which="minor", length=2, width=0.6)
    ax.spines["top"].set_visible(True)
    ax.spines["right"].set_visible(True)

    leg = ax.legend(loc="upper right", frameon=True, framealpha=1.0,
                    edgecolor="#d0d0d0", fontsize=9.5, ncol=1,
                    borderpad=0.6, labelspacing=0.35)
    leg.get_frame().set_linewidth(0.8)

    ax.set_title("Global Spline Fit (GSF) cosmic-ray spectra", fontsize=13,
                 color=ink, pad=10)

    fig.tight_layout()
    fig.savefig("gsf_spectrum.png", dpi=200)
    fig.savefig("gsf_spectrum.pdf")
    print("wrote gsf_spectrum.png / gsf_spectrum.pdf")

    # sample values for reference
    for e in (1e3, 1e4, 1e6, 1e8):
        row = ", ".join(f"{name}={fn(e):.3g}" for name, fn, _ in SERIES)
        print(f"E={e:g} GeV: {row}")


if __name__ == "__main__":
    main()
