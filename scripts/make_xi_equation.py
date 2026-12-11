#!/usr/bin/env python3
"""Render the gamma-ray yield equation as a standalone image."""
import matplotlib as mpl
mpl.use("Agg")
import matplotlib.pyplot as plt

mpl.rcParams["mathtext.fontset"] = "cm"   # Computer-Modern / LaTeX look

EQ = (r"$\xi(E_\gamma) = \sum_i \int_{E_{p,\min}}^{E_{p,\max}}"
      r" J_i(E_p)\,\frac{\mathrm{d}\sigma_i}{\mathrm{d}E_\gamma}"
      r"(E_p, E_\gamma)\,\mathrm{d}E_p$")

fig = plt.figure(figsize=(11.0, 1.8))
fig.text(0.5, 0.5, EQ, fontsize=34, ha="center", va="center",
         color="black")

for fname, transparent in [("xi_equation.png", True),
                           ("xi_equation_white.png", False)]:
    fc = "none" if transparent else "white"
    fig.savefig(fname, dpi=400, bbox_inches="tight", pad_inches=0.10,
                transparent=transparent, facecolor=fc)
    fig.savefig(fname.replace(".png", ".pdf"), bbox_inches="tight",
                pad_inches=0.10, transparent=transparent, facecolor=fc)
print("wrote xi_equation.png / xi_equation_white.png (+ pdf)")
