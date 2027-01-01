#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""Plot the GALPROP analytic gas-density model (nH.cc, official GALPROP v54
r2766) in the (R, z) plane: nHI, 2 nH2, nHII, and total n_H.

    n_H = n_HI + 2 n_H2 + n_HII   [cm^-3]

This is the target density used by calc_diffuse_gamma_gsf_ism.py with
--gas galprop.  (MilkyWay_..._galprop_format.fits.gz, by contrast, is the
ISRF cube, not the gas distribution.)
"""
from pathlib import Path
import sys

import numpy as np
import matplotlib as mpl
mpl.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.colors import LogNorm

HERE = Path(__file__).resolve().parent
ROOT = HERE.parent
FIG = ROOT / "figures"
sys.path.insert(0, str(HERE))
from calc_diffuse_gamma_gsf_ism import (  # noqa: E402
    nHI_galprop_cm3, nH2_galprop_cm3, nHII_galprop_cm3,
)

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


def main():
    R = np.linspace(0.25, 20.25, 121)
    z = np.linspace(-5.0, 5.0, 201)
    RR, ZZ = np.meshgrid(R, z)
    nHI = nHI_galprop_cm3(RR, ZZ)
    nH2 = nH2_galprop_cm3(RR, ZZ)
    nHII = nHII_galprop_cm3(RR, ZZ)
    ntot = nHI + 2.0 * nH2 + nHII

    panels = [
        (nHI, r"$n_{\rm HI}$", 1e-4, 1.0),
        (2.0 * nH2, r"$2\,n_{\rm H_2}$ (target H nuclei)", 1e-5, 2.0),
        (nHII, r"$n_{\rm HII}$", 1e-4, 0.5),
        (ntot, r"$n_{\rm H} = n_{\rm HI} + 2n_{\rm H_2} + n_{\rm HII}$",
         1e-4, 2.0),
    ]
    cmap = plt.get_cmap("magma").copy()
    cmap.set_under("#0b0b0b")

    fig, axes = plt.subplots(2, 2, figsize=(12.4, 8.2), dpi=200,
                             layout="constrained")
    for ax, (arr, title, vmin, vmax) in zip(axes.ravel(), panels):
        im = ax.pcolormesh(R, z, arr, cmap=cmap, shading="auto",
                           norm=LogNorm(vmin=vmin, vmax=vmax))
        cb = fig.colorbar(im, ax=ax, pad=0.02, fraction=0.046)
        cb.set_label(r"density [cm$^{-3}$]", fontsize=9.5)
        cb.ax.tick_params(labelsize=8.5)
        ax.set_xlabel("Galactocentric radius  $R$  [kpc]")
        ax.set_ylabel("height  $z$  [kpc]")
        ax.set_xlim(R.min(), R.max())
        ax.set_ylim(z.min(), z.max())
        ax.set_title(title, fontsize=11.5)
        ax.plot(8.5, 0.0, marker="*", ms=11, color="#7fe3ff",
                mec="white", mew=0.8, zorder=5)
        ax.annotate("Sun", xy=(8.5, 0.0), xytext=(9.6, 1.0), color="white",
                    fontsize=9,
                    arrowprops=dict(arrowstyle="-", color="white", lw=0.8))

    fig.suptitle("GALPROP analytic gas model (nH.cc, official v54 r2766): "
                 "$R$-$z$ distribution", fontsize=13)
    FIG.mkdir(exist_ok=True)
    fig.savefig(FIG / "galprop_gas_rz.png", dpi=200, bbox_inches="tight")
    fig.savefig(FIG / "galprop_gas_rz.pdf", bbox_inches="tight")
    print("wrote figures/galprop_gas_rz.png / .pdf")
    iR = np.argmin(abs(R - 8.5))
    iz = np.argmin(abs(z - 0.0))
    print(f"at Sun (R=8.5, z=0): nHI={nHI[iz, iR]:.3f}, "
          f"2nH2={2*nH2[iz, iR]:.3f}, nHII={nHII[iz, iR]:.3f}, "
          f"total={ntot[iz, iR]:.3f} cm^-3")


if __name__ == "__main__":
    main()
