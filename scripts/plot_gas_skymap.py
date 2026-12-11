#!/usr/bin/env python3
"""All-sky column-density maps from the Söding et al. (2023) analytic gas
model (prior profile, g = 0), in the style of Figures 1 and 2 of
ism气体模型.pdf.

    N_X(l, b) = integral of n_X(r, z) along the line of sight

Usage:
    python plot_gas_skymap.py --gas hi       # Figure 1 analogue
    python plot_gas_skymap.py --gas h2       # Figure 2 analogue
    python plot_gas_skymap.py --gas both
"""
import argparse
import time

import numpy as np
import matplotlib as mpl
mpl.use("Agg")
import matplotlib.pyplot as plt
import matplotlib.patheffects as pe
from matplotlib.colors import LogNorm

# --- model parameters (ism气体模型.pdf, Eq. 2-4 with g = 0) ---------------
PC_CM = 3.08567758e18
KPC_CM = PC_CM * 1e3

R_SUN_KPC = 8.15
Z_SUN_KPC = 0.0
D_MAX_KPC = 30.0

# HI (Fig. 1): flaring disk
A_HI = 0.778                      # cm^-3
ZH_HI0_PC = 150.0
ZH_HI_R_BREAK_KPC = 5.0
ZH_HI_R_SCALE_KPC = 9.8
RAD_SCALE_HI_KPC = 3.15
RAD_CUT_HI_KPC = 7.0

# H2 (Fig. 2): thin disk
A_H2 = 0.376                      # cm^-3 (H2 molecules)
ZH_H2_PC = 50.0
RAD_SCALE_H2_KPC = 1.0
RAD_CUT_H2_KPC = 8.0


def n_HI(r_kpc, z_kpc):
    r = np.asarray(r_kpc, dtype=float)
    z = np.abs(np.asarray(z_kpc, dtype=float))
    growth = np.where(r > ZH_HI_R_BREAK_KPC,
                      np.exp((r - R_SUN_KPC) / ZH_HI_R_SCALE_KPC), 1.0)
    zh = ZH_HI0_PC * growth * 1e-3                    # kpc
    p_rad = np.where(r > RAD_CUT_HI_KPC,
                     np.exp((RAD_CUT_HI_KPC - r) / RAD_SCALE_HI_KPC), 1.0)
    return A_HI * np.exp(-z / zh) * p_rad


def n_H2(r_kpc, z_kpc):
    r = np.asarray(r_kpc, dtype=float)
    z = np.abs(np.asarray(z_kpc, dtype=float))
    p_rad = np.where(r > RAD_CUT_H2_KPC,
                     np.exp((RAD_CUT_H2_KPC - r) / RAD_SCALE_H2_KPC), 1.0)
    return A_H2 * np.exp(-z / (ZH_H2_PC * 1e-3)) * p_rad


def column_skymap(density, res_deg=0.5):
    """Line-of-sight integral of density over the full sky, (nb, nl)."""
    l_vec = np.arange(-180.0, 180.0 + res_deg, res_deg)
    b_vec = np.arange(-90.0, 90.0 + res_deg, res_deg)
    ll, bb = np.meshgrid(l_vec, b_vec)

    l_rad = np.deg2rad(np.where(ll < 0, ll + 360.0, ll))
    b_rad = np.deg2rad(bb)
    cos_b = np.cos(b_rad)
    sin_b = np.sin(b_rad)
    cos_l = np.cos(l_rad)
    r_sun = R_SUN_KPC * KPC_CM

    # same distance steps as calc_diffuse_gamma_gsf_ism.py:
    # 5 pc near the Sun (resolves the thin H2 disk), 50 pc farther out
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
    return l_vec, b_vec, col


# --- plotting ---------------------------------------------------------------
INK = "#191919"
INK2 = "#666666"

SPECIES = {
    "hi": dict(
        density=n_HI,
        title="HI column density",
        cbar_label=r"$N_{\mathrm{HI}}$  [cm$^{-2}$]",
        vmin=2e20, vmax=5e22,
        fname="hi_column_density_skymap",
    ),
    "h2": dict(
        density=n_H2,
        title=r"H$_2$ column density",
        cbar_label=r"$N_{\mathrm{H_2}}$  [cm$^{-2}$]",
        vmin=3e19, vmax=3e22,
        fname="h2_column_density_skymap",
    ),
}


def nice_limits(lo, hi):
    """Round the log range outward to 'nice' values."""
    lo = 10 ** np.floor(np.log10(lo))
    hi = 10 ** np.ceil(np.log10(hi))
    return lo, hi


def plot_map(l_vec, b_vec, col, spec):
    fig = plt.figure(figsize=(11.0, 6.4), dpi=200)
    ax = fig.add_subplot(111, projection="mollweide")

    LL, BB = np.meshgrid(np.deg2rad(l_vec), np.deg2rad(b_vec))
    vmin, vmax = spec["vmin"], spec["vmax"]
    if vmin is None:
        vmin, vmax = nice_limits(col.min(), col.max())
    norm = LogNorm(vmin=vmin, vmax=vmax)
    pcm = ax.pcolormesh(LL, BB, col, norm=norm, cmap="viridis",
                        shading="auto", rasterized=True)

    ax.grid(color="white", ls=":", lw=0.5, alpha=0.45)
    xt = np.arange(-150, 180, 30)
    ax.set_xticks(np.deg2rad(xt))
    ax.set_xticklabels([f"{int(lon % 360)}°" for lon in xt])
    ax.set_yticks(np.deg2rad([-60, -30, 0, 30, 60]))
    ax.set_yticklabels(["-60°", "-30°", "0°", "30°", "60°"])
    ax.tick_params(colors=INK2, labelsize=9.5)
    for lbl in ax.get_xticklabels():
        lbl.set_color("white")
        lbl.set_path_effects([pe.withStroke(linewidth=2.0,
                                            foreground="#191919")])
    ax.set_xlabel(r"Galactic longitude  $l$", color=INK)
    ax.set_ylabel(r"Galactic latitude  $b$", color=INK)

    cbar = fig.colorbar(pcm, orientation="horizontal", shrink=0.72,
                        pad=0.10, aspect=32)
    cbar.set_label(spec["cbar_label"], color=INK, fontsize=11)
    cbar.ax.tick_params(colors=INK2, labelsize=9.5)
    cbar.outline.set_edgecolor("#c2c2c2")

    ax.set_title(spec["title"], fontsize=13.5, color=INK, pad=14)

    fig.savefig(spec["fname"] + ".png", dpi=200, bbox_inches="tight")
    fig.savefig(spec["fname"] + ".pdf", bbox_inches="tight")
    plt.close(fig)
    print(f"wrote {spec['fname']}.png / .pdf  "
          f"(LogNorm {vmin:.2g}-{vmax:.2g} cm^-2)")


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--gas", choices=["hi", "h2", "both"], default="both")
    args = parser.parse_args()

    keys = ["hi", "h2"] if args.gas == "both" else [args.gas]
    for key in keys:
        spec = SPECIES[key]
        t0 = time.time()
        print(f"integrating {key} column density over the sky ...")
        l_vec, b_vec, col = column_skymap(spec["density"], 0.5)
        print(f"done in {time.time() - t0:.1f}s;  "
              f"N range {col.min():.3g} .. {col.max():.3g} cm^-2")
        plot_map(l_vec, b_vec, col, spec)

        def at(l, b):
            ib = int(np.argmin(np.abs(b_vec - b)))
            il = int(np.argmin(np.abs(l_vec - l)))
            return col[ib, il]
        for l, b, name in [(0, 0, "GC dir"), (180, 0, "anticenter"),
                           (90, 0, "l=90"), (0, 30, "b=30"), (0, 60, "b=60"),
                           (0, 90, "pole")]:
            print(f"  {name:12s} l={l:4.0f} b={b:3.0f}: "
                  f"{at(l, b):.3g} cm^-2")


if __name__ == "__main__":
    main()
