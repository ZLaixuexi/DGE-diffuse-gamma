#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""Plot the spatial distribution stored in the GALPROP-format ISRF cube

    MilkyWay_DR0.5_DZ0.1_DPHI10_RMAX20_ZMAX5_galprop_format.fits.gz

Note: despite the grid naming (DR0.5/DZ0.1/...), this file is the interstellar
radiation field (ISRF), not the gas density.  Its axes are
(R, z, log10(wavelength/micron), component), with components:
    0 = optical, 1 = infrared, 2 = CMB.
The stored quantity is lambda * u_lambda (energy density per ln wavelength);
integrating over d ln(lambda) gives the radiation energy density
U(R, z) [eV cm^-3].

Usage:
    python scripts/plot_galprop_isrf.py --fits /path/to/file.fits.gz
"""
import argparse
from pathlib import Path

import numpy as np
import matplotlib as mpl
mpl.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.colors import LogNorm
from matplotlib.ticker import LogLocator, LogFormatterMathtext
from astropy.io import fits

ROOT = Path(__file__).resolve().parents[1]
FIG = ROOT / "figures"

COMP_NAMES = ["optical", "infrared", "CMB"]


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--fits", required=True)
    args = ap.parse_args()

    with fits.open(args.fits) as hdul:
        h = hdul[0].header
        data = hdul[0].data.astype(float)          # (comp, lam, z, R)
    ncomp, nlam, nz, nR = data.shape
    R = h["CRVAL1"] + np.arange(nR) * h["CDELT1"]
    z = h["CRVAL2"] + np.arange(nz) * h["CDELT2"]
    loglam = h["CRVAL3"] + np.arange(nlam) * h["CDELT3"]
    lam_um = 10.0 ** loglam

    # integrated energy density U(R,z) = int (lambda u_lambda) d ln lambda
    U = np.trapezoid(data, loglam, axis=1) * np.log(10.0)   # (comp, z, R)
    U_tot = U.sum(axis=0)

    print(f"R: {R.min():.2f}-{R.max():.2f} kpc ({nR}), "
          f"z: {z.min():.2f}-{z.max():.2f} kpc ({nz}), "
          f"lambda: {lam_um.min():.3g}-{lam_um.max():.3g} micron ({nlam})")
    for ic, name in enumerate(COMP_NAMES):
        iz = np.argmin(np.abs(z))
        iR = np.argmin(np.abs(R - 8.25))
        print(f"  U_{name}(R=8.25, z=0) = {U[ic, iz, iR]:.4f} eV/cm^3")
    iz = np.argmin(np.abs(z))
    iR = np.argmin(np.abs(R - 8.25))
    print(f"  U_total(R=8.25, z=0) = {U_tot[iz, iR]:.4f} eV/cm^3")

    mpl.rcParams.update({
        "font.family": "DejaVu Sans",
        "font.size": 10.5,
        "axes.linewidth": 1.0,
        "axes.edgecolor": "#c2c2c2",
        "axes.labelcolor": "#191919",
        "text.color": "#191919",
        "xtick.color": "#666666",
        "ytick.color": "#666666",
        "xtick.labelcolor": "#666666",
        "ytick.labelcolor": "#666666",
        "figure.facecolor": "white",
        "axes.facecolor": "white",
        "savefig.facecolor": "white",
    })

    fig, axes = plt.subplots(2, 2, figsize=(12.4, 8.2), dpi=200,
                             layout="constrained")
    ax_tot, ax_opt, ax_ir, ax_spec = axes.ravel()

    def draw_map(ax, Z, title, vmin, vmax):
        im = ax.pcolormesh(R, z, Z, cmap="magma", shading="auto",
                           norm=LogNorm(vmin=vmin, vmax=vmax))
        cb = fig.colorbar(im, ax=ax, pad=0.02, fraction=0.046)
        cb.set_label(r"$U$ [eV cm$^{-3}$]", fontsize=9.5)
        cb.ax.tick_params(labelsize=8.5)
        ax.set_xlabel("Galactocentric radius  $R$  [kpc]")
        ax.set_ylabel("height  $z$  [kpc]")
        ax.set_xlim(R.min(), R.max())
        ax.set_ylim(z.min(), z.max())
        ax.set_title(title, fontsize=11.5)
        # Sun position (GALPROP R_sun = 8.5 kpc, z = 0)
        ax.plot(8.5, 0.0, marker="*", ms=11, color="#7fe3ff",
                mec="white", mew=0.8, zorder=5)
        ax.annotate("Sun", xy=(8.5, 0.0), xytext=(9.6, 1.0),
                    color="white", fontsize=9,
                    arrowprops=dict(arrowstyle="-", color="white", lw=0.8))

    draw_map(ax_tot, U_tot, "total ISRF energy density", 0.05, 30.0)
    draw_map(ax_opt, U[0], "optical component", 0.01, 30.0)
    draw_map(ax_ir, U[1], "infrared component", 0.01, 3.0)

    # spectrum at the solar circle
    iz = np.argmin(np.abs(z))
    iR = np.argmin(np.abs(R - 8.25))
    colors = ["#257de0", "#f47230", "#00b894", "#191919"]
    for ic, name in enumerate(COMP_NAMES):
        y = data[ic, :, iz, iR]
        m = y > 0
        ax_spec.plot(lam_um[m], y[m], color=colors[ic], lw=2.0,
                     label=name)
    ytot = data[:, :, iz, iR].sum(axis=0)
    m = ytot > 0
    ax_spec.plot(lam_um[m], ytot[m], color=colors[3], lw=1.4, ls="--",
                 label="total")
    ax_spec.set_xscale("log")
    ax_spec.set_yscale("log")
    ax_spec.set_xlim(0.05, 1e5)
    ax_spec.set_ylim(1e-5, 0.6)
    ax_spec.set_xlabel(r"Wavelength  $\lambda$  [$\mu$m]")
    ax_spec.set_ylabel(r"$\lambda u_\lambda$  [eV cm$^{-3}$]")
    ax_spec.xaxis.set_major_locator(LogLocator(base=10, numticks=12))
    ax_spec.xaxis.set_minor_locator(LogLocator(
        base=10, subs=np.arange(2, 10) * 0.1, numticks=100))
    ax_spec.xaxis.set_major_formatter(LogFormatterMathtext(base=10))
    ax_spec.yaxis.set_major_locator(LogLocator(base=10, numticks=12))
    ax_spec.yaxis.set_minor_locator(LogLocator(
        base=10, subs=np.arange(2, 10) * 0.1, numticks=100))
    ax_spec.yaxis.set_major_formatter(LogFormatterMathtext(base=10))
    ax_spec.grid(which="major", color="#e7e7e7", lw=0.7)
    ax_spec.tick_params(which="both", direction="out", length=3.5,
                        width=0.8, top=True, right=True)
    ax_spec.tick_params(which="minor", length=2, width=0.6)
    ax_spec.legend(loc="lower left", fontsize=8.4, frameon=True,
                   framealpha=1.0, edgecolor="#d0d0d0")
    ax_spec.set_title(r"Spectrum at $R=8.25$ kpc, $z=0$ "
                      f"($U_\\mathrm{{tot}}={U_tot[iz, iR]:.2f}$ eV cm$^{{-3}}$)",
                      fontsize=11.5)

    fig.suptitle(r"GALPROP-format ISRF cube "
                 r"MilkyWay_DR0.5_DZ0.1_DPHI10_RMAX20_ZMAX5"
                 r" (optical + infrared + CMB)", fontsize=13)
    FIG.mkdir(exist_ok=True)
    fig.savefig(FIG / "galprop_isrf_rz.png", dpi=200, bbox_inches="tight")
    fig.savefig(FIG / "galprop_isrf_rz.pdf", bbox_inches="tight")
    print("wrote figures/galprop_isrf_rz.png / .pdf")


if __name__ == "__main__":
    main()
