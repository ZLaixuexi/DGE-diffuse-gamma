#!/usr/bin/env python3
"""HI and H2 line-of-sight integrated column densities in one figure.

Both panels use the same integration as calc_diffuse_gamma_gsf_ism.py:
    N_X(l, b) = integral n_X(r(l,b,d), z(l,b,d)) dd
for the Söding et al. (2023) analytic prior profile (g = 0).
"""
import numpy as np
import matplotlib as mpl
mpl.use("Agg")
import matplotlib.pyplot as plt
import matplotlib.patheffects as pe
from matplotlib.colors import LogNorm

from plot_gas_skymap import n_HI, n_H2, column_skymap

INK = "#191919"
INK2 = "#666666"


def draw_panel(ax, l_vec, b_vec, col, spec):
    LL, BB = np.meshgrid(np.deg2rad(l_vec), np.deg2rad(b_vec))
    pcm = ax.pcolormesh(LL, BB, col,
                        norm=LogNorm(vmin=spec["vmin"], vmax=spec["vmax"]),
                        cmap="viridis", shading="auto", rasterized=True)

    ax.grid(color="white", ls=":", lw=0.5, alpha=0.45)
    xt = np.arange(-150, 180, 30)
    ax.set_xticks(np.deg2rad(xt))
    ax.set_xticklabels([f"{int(lon % 360)}°" for lon in xt])
    ax.set_yticks(np.deg2rad([-60, -30, 0, 30, 60]))
    ax.set_yticklabels(["-60°", "-30°", "0°", "30°", "60°"])
    ax.tick_params(colors=INK2, labelsize=9)
    for lbl in ax.get_xticklabels():
        lbl.set_color("white")
        lbl.set_path_effects([pe.withStroke(linewidth=2.0,
                                            foreground="#191919")])
    ax.set_xlabel(r"Galactic longitude  $l$", color=INK, fontsize=10.5)
    ax.set_ylabel(r"Galactic latitude  $b$", color=INK, fontsize=10.5)
    ax.set_title(spec["title"], fontsize=12.5, color=INK, pad=10)

    cbar = plt.colorbar(pcm, ax=ax, orientation="horizontal", shrink=0.70,
                        pad=0.09, aspect=30)
    cbar.set_label(spec["cbar_label"], color=INK, fontsize=10)
    cbar.ax.tick_params(colors=INK2, labelsize=8.5)
    cbar.outline.set_edgecolor("#c2c2c2")


def main():
    mpl.rcParams.update({
        "font.family": "DejaVu Sans",
        "font.size": 10.5,
        "figure.facecolor": "white",
        "axes.facecolor": "white",
        "savefig.facecolor": "white",
    })

    specs = [
        dict(density=n_HI, title="HI column density",
             cbar_label=r"$N_{\mathrm{HI}}$  [cm$^{-2}$]",
             vmin=2e20, vmax=5e22),
        dict(density=n_H2, title=r"H$_2$ column density",
             cbar_label=r"$N_{\mathrm{H_2}}$  [cm$^{-2}$]",
             vmin=3e19, vmax=3e22),
    ]

    fig, axes = plt.subplots(
        1, 2, figsize=(13.0, 5.6), dpi=200, layout="constrained",
        subplot_kw=dict(projection="mollweide"))

    for spec, ax in zip(specs, axes):
        l_vec, b_vec, col = column_skymap(spec["density"], 0.5)
        print(f"{spec['title']}: {col.min():.3g} .. {col.max():.3g} cm^-2")
        draw_panel(ax, l_vec, b_vec, col, spec)

    fig.suptitle("line-of-sight column density", fontsize=13.5, color=INK)
    fig.savefig("gas_column_density_maps.png", dpi=200,
                bbox_inches="tight")
    fig.savefig("gas_column_density_maps.pdf", bbox_inches="tight")
    print("wrote gas_column_density_maps.png / .pdf")


if __name__ == "__main__":
    main()
