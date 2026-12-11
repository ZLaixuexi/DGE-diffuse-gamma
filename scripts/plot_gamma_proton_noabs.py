#!/usr/bin/env python3
"""Proton-only diffuse gamma-ray spectrum, WITHOUT gamma-ray absorption.

    I_p(E_gamma, l, b) = xi_p(E_gamma) * N_H(l, b)

with xi_p from the proton spectrum + AAfrag p-p cross section, and N_H the
Söding prior gas column density (no e^{-tau}).  Curves: |b| <= 5 deg,
all-sky, and the Galactic-centre direction.
"""
import numpy as np
import matplotlib as mpl
mpl.use("Agg")
import matplotlib.pyplot as plt
import aafragpy
from matplotlib.ticker import LogLocator, LogFormatterMathtext

from calc_diffuse_gamma_gsf_ism import (
    column_bins, gsf_j, GSF_TARGET, PC_CM, KPC_CM,
)

EP = np.logspace(0, 11, 320)                  # GeV
EG_TEV = np.logspace(-1, 7, 241)               # TeV
EG_GEV = EG_TEV * 1e3


def xi_proton():
    cs, _, _ = aafragpy.get_cross_section(
        "gam", "p-p", EP, EG_GEV, outside_bounds="zeros")
    cs = np.nan_to_num(cs) * 1e-27
    j = gsf_j("proton", EP)
    return np.trapezoid(j[:, None] * cs, EP, axis=0)      # per GeV


def main():
    # --- gas columns on the same sky grid as the main script ---------------
    l_vals = np.arange(0.0, 360.0, 2.0)
    b_band = np.arange(-15.0, 15.5, 0.5)
    b_out = np.concatenate([np.arange(-89.5, -15.0, 1.0),
                            np.arange(15.5, 89.6, 1.0)])
    b_all = np.concatenate([b_out[:75], b_band, b_out[75:]])
    db_all = np.concatenate([np.full(75, 1.0), np.full(61, 0.5),
                             np.full(75, 1.0)])
    ll, bb = np.meshgrid(l_vals, b_all)

    print("computing gas column densities ...", flush=True)
    cols = column_bins(ll, bb, gas_model="soding")        # (nb, nl, 51)
    n_tot = cols.sum(axis=2)                              # cm^-2, no absorption
    w = np.cos(np.deg2rad(b_all)) * db_all

    def region_avg(arr, lmask, bmask):
        rows = np.where(bmask)[0]
        cols_ = np.where(lmask)[0]
        wts = w[rows][:, None]
        return (arr[np.ix_(rows, cols_)] * wts).sum(axis=(0, 1)) \
            / (w[rows].sum() * cols_.size)

    plane = np.abs(b_all) <= 5.0
    every_l = np.ones(len(l_vals), dtype=bool)
    n_plane = region_avg(n_tot, every_l, plane)
    n_sky = region_avg(n_tot, every_l,
                       np.ones(len(b_all), dtype=bool))

    ib0 = int(np.where(np.isclose(b_all, 0.0))[0][0])
    il_gc = int(np.where(np.isclose(l_vals, 0.0))[0][0])
    n_gc = n_tot[ib0, il_gc]

    print(f"  N_H: plane={n_plane:.3e}  all-sky={n_sky:.3e}  "
          f"GC={n_gc:.3e} cm^-2")

    xi_gev = xi_proton()
    xi_tev = xi_gev * 1e3                                  # per TeV

    # E^2 dN/dE in TeV units: xi_tev already carries the per-TeV conversion
    def e2(n_col):
        return EG_TEV**2 * (xi_tev * n_col)

    curves = [
        ("plane  ($|b| \\leq 5^\\circ$)", e2(n_plane), "#ec4647", "-", 2.2),
        ("all-sky", e2(n_sky), "#257de0", "-", 2.2),
        ("Galactic centre", e2(n_gc), "#191919", ":", 1.8),
    ]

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

    for label, y, color, ls, lw in curves:
        ax.plot(EG_TEV, y, color=color, ls=ls, lw=lw,
                solid_capstyle="round", label=label)

    ax.set_xlim(100, 1e4)
    ax.set_ylim(1e-14, 1e-10)
    ax.set_xlabel(r"Gamma-ray energy  $E_\gamma$  [TeV]")
    ax.set_ylabel(r"$E^2\,\mathrm{d}N/\mathrm{d}E$  "
                  r"[TeV cm$^{-2}$ s$^{-1}$ sr$^{-1}$]")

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

    leg = ax.legend(loc="upper right", frameon=True, framealpha=1.0,
                    edgecolor="#d0d0d0", fontsize=9.3, borderpad=0.6,
                    labelspacing=0.35)
    leg.get_frame().set_linewidth(0.8)

    ax.set_title(r"proton diffuse $\gamma$-ray spectrum (no absorption)",
                 fontsize=12.5, color=ink, pad=10)

    fig.tight_layout()
    fig.savefig("gamma_spectrum_proton_noabs.png", dpi=200)
    fig.savefig("gamma_spectrum_proton_noabs.pdf")
    print("wrote gamma_spectrum_proton_noabs.png / .pdf")

    np.savetxt(
        "gamma_spectrum_proton_noabs.csv",
        np.column_stack([EG_TEV, e2(n_plane), e2(n_sky), e2(n_gc)]),
        delimiter=",",
        header="E_TeV,E2_plane5deg_noabs,E2_allsky_noabs,E2_GC_noabs",
        comments="", fmt="%.6e")
    print("wrote gamma_spectrum_proton_noabs.csv")

    for et in (100, 1e3, 1e4):
        i = int(np.argmin(np.abs(EG_TEV - et)))
        print(f"E={EG_TEV[i]:.3g} TeV: plane={e2(n_plane)[i]:.3e} "
              f"sky={e2(n_sky)[i]:.3e} GC={e2(n_gc)[i]:.3e}")


if __name__ == "__main__":
    main()
