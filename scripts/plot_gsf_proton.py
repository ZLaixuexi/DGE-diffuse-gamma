#!/usr/bin/env python3
"""Plot only the GSF proton spectrum (E^2 dN/dE vs E, log-log)."""
import os
import sys

import numpy as np
import matplotlib as mpl
mpl.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.ticker import LogLocator, LogFormatterMathtext

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from plot_gsf_spectrum import proton  # noqa: E402

E = np.logspace(2, 10, 4001)
y = proton(E)

ink = "#191919"
ink2 = "#666666"
grid = "#e7e7e7"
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

fig, ax = plt.subplots(figsize=(7.2, 5.2), dpi=200)
ax.set_xscale("log")
ax.set_yscale("log")

ax.plot(E, y, color=series, lw=2.2, solid_capstyle="round", zorder=3)

ax.set_xlim(1e3, 1e8)
ax.set_ylim(3e-3, 3e2)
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
ax.tick_params(which="both", direction="out", length=3.5, width=0.8,
               top=True, right=True)
ax.tick_params(which="minor", length=2, width=0.6)
ax.spines["top"].set_visible(True)
ax.spines["right"].set_visible(True)

ax.set_title("proton spectrum", fontsize=13, color=ink, pad=10)

fig.tight_layout()
fig.savefig("gsf_proton_spectrum.png", dpi=200)
fig.savefig("gsf_proton_spectrum.pdf")
print("wrote gsf_proton_spectrum.png / gsf_proton_spectrum.pdf")
for e in (1e3, 1e4, 1e5, 1e6, 1e7, 1e8):
    print(f"E={e:g} GeV: {proton(e):.4g}")
