#!/usr/bin/env python3
"""LOS-integrated HI and H2 column densities in the Galactic plane,
|b| <= 5 deg, shown as (l, b) maps in one figure.

N_X(l, b) = integral n_X(r(l,b,d), z(l,b,d)) dd, same setup as
calc_diffuse_gamma_gsf_ism.py (Söding et al. 2023 prior profile, g = 0).
"""
import numpy as np
import matplotlib as mpl
mpl.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.colors import LogNorm
from matplotlib.ticker import MultipleLocator, LogLocator, LogFormatterMathtext

from plot_gas_skymap import n_HI, n_H2, PC_CM, KPC_CM, R_SUN_KPC, Z_SUN_KPC, D_MAX_KPC

INK = "#191919"
INK2 = "#666666"


def column_strip(density, l_deg, b_deg):
    """Line-of-sight column density on an (l, b) grid (degrees)."""
    ll, bb = np.meshgrid(l_deg, b_deg)
    l_rad = np.deg2rad(ll)
    b_rad = np.deg2rad(bb)
    cos_b = np.cos(b_rad)
    sin_b = np.sin(b_rad)
    cos_l = np.cos(l_rad)
    r_sun = R_SUN_KPC * KPC_CM

    n_near = len(np.arange(2.5, 1000.0, 5.0))
    d_pc = np.concatenate([np.arange(2.5, 1000.0, 5.0),
                           np.arange(1025.0, D_MAX_KPC * 1e3, 50.0)])
    step_pc = np.concatenate([np.full(n_near, 5.0),
                              np.full(len(d_pc) - n_near, 50.0)])

    col = np.zeros_like(ll, dtype=float)
    for d, step in zip(d_pc, step_pc):
        d_cm = d * PC_CM
        r_xy_cm = d_cm * cos_b
        r_kpc = np.sqrt(r_sun**2 + r_xy_cm**2
                        - 2.0 * r_sun * r_xy_cm * cos_l) / KPC_CM
        z_cm = Z_SUN_KPC * KPC_CM + d_cm * sin_b
        col += density(r_kpc, z_cm / KPC_CM) * step * PC_CM
    return col


def draw(ax, l_deg, b_deg, col, spec):
    pcm = ax.pcolormesh(l_deg, b_deg, col,
                        norm=LogNorm(vmin=spec["vmin"], vmax=spec["vmax"]),
                        cmap="viridis", shading="auto", rasterized=True)
    ax.set_xlim(0, 360)
    ax.set_ylim(-5, 5)
    ax.set_xlabel(r"Galactic longitude  $l$  [deg]", color=INK, fontsize=10.5)
    ax.set_ylabel(r"Galactic latitude  $b$  [deg]", color=INK, fontsize=10.5)
    ax.xaxis.set_major_locator(MultipleLocator(60))
    ax.xaxis.set_minor_locator(MultipleLocator(15))
    ax.yaxis.set_major_locator(MultipleLocator(2.5))
    ax.yaxis.set_minor_locator(MultipleLocator(0.5))
    ax.tick_params(colors=INK2, labelsize=9, direction="out")
    ax.set_title(spec["title"], fontsize=12, color=INK, pad=8)

    cbar = plt.colorbar(pcm, ax=ax, orientation="horizontal", shrink=0.55,
                        pad=0.16, aspect=28)
    cbar.set_label(spec["cbar_label"], color=INK, fontsize=10)
    cbar.ax.xaxis.set_major_locator(LogLocator(base=10, numticks=10))
    cbar.ax.xaxis.set_minor_locator(LogLocator(base=10,
                                               subs=np.arange(2, 10) * 0.1,
                                               numticks=100))
    cbar.ax.xaxis.set_major_formatter(LogFormatterMathtext(base=10))
    cbar.ax.tick_params(colors=INK2, labelsize=8.5, which="both")
    cbar.outline.set_edgecolor("#c2c2c2")


def main():
    l_deg = np.arange(0.0, 360.0 + 0.25, 0.5)
    b_deg = np.arange(-5.0, 5.0 + 0.125, 0.25)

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
             vmin=1e21, vmax=5e22),
        dict(density=n_H2, title=r"H$_2$ column density",
             cbar_label=r"$N_{\mathrm{H_2}}$  [cm$^{-2}$]",
             vmin=2e20, vmax=3e22),
    ]

    fig, axes = plt.subplots(2, 1, figsize=(12.5, 6.6), dpi=200,
                             layout="constrained")

    for spec, ax in zip(specs, axes):
        col = column_strip(spec["density"], l_deg, b_deg)
        print(f"{spec['title']}: {col.min():.3g} .. {col.max():.3g} cm^-2")
        draw(ax, l_deg, b_deg, col, spec)

    fig.suptitle(r"line-of-sight column density, $|b| \leq 5^\circ$",
                 fontsize=13, color=INK)
    fig.savefig("gas_column_density_plane.png", dpi=200,
                bbox_inches="tight")
    fig.savefig("gas_column_density_plane.pdf", bbox_inches="tight")
    print("wrote gas_column_density_plane.png / .pdf")


if __name__ == "__main__":
    main()
