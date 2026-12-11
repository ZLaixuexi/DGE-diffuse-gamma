#!/usr/bin/env python3
"""Proton-only diffuse gamma-ray spectrum WITHOUT absorption for the two
DGE regions:

    Inner: 10 deg <= l <= 125 deg, |b| <= 5 deg
    Outer: 125 deg <  l <= 235 deg, |b| <= 5 deg

    I_p(E_gamma) = xi_p(E_gamma) * <N_H>_region

with <N_H> the line-of-sight gas column (HI + 2 H2, Söding prior, g = 0),
region-averaged with cos(b) weights, and no e^{-tau}.
"""
import numpy as np
import matplotlib as mpl
mpl.use("Agg")
import matplotlib.pyplot as plt
import matplotlib.patheffects as pe
import aafragpy
from matplotlib.ticker import LogLocator, LogFormatterMathtext

from calc_diffuse_gamma_gsf_ism import column_bins, gsf_j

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
    l_vals = np.arange(0.0, 360.0, 2.0)
    b_band = np.arange(-15.0, 15.5, 0.5)
    b_out = np.concatenate([np.arange(-89.5, -15.0, 1.0),
                            np.arange(15.5, 89.6, 1.0)])
    b_all = np.concatenate([b_out[:75], b_band, b_out[75:]])
    db_all = np.concatenate([np.full(75, 1.0), np.full(61, 0.5),
                             np.full(75, 1.0)])
    ll, bb = np.meshgrid(l_vals, b_all)

    print("computing gas column densities ...", flush=True)
    cols = column_bins(ll, bb, gas_model="soding")
    n_tot = cols.sum(axis=2)                     # no absorption
    w = np.cos(np.deg2rad(b_all)) * db_all

    def region_avg(arr, lmask, bmask):
        rows = np.where(bmask)[0]
        cols_ = np.where(lmask)[0]
        wts = w[rows][:, None]
        return (arr[np.ix_(rows, cols_)] * wts).sum(axis=(0, 1)) \
            / (w[rows].sum() * cols_.size)

    plane = np.abs(b_all) <= 5.0
    l_inner = (l_vals >= 10.0) & (l_vals <= 125.0)
    l_outer = (l_vals > 125.0) & (l_vals <= 235.0)

    n_inner = region_avg(n_tot, l_inner, plane)
    n_outer = region_avg(n_tot, l_outer, plane)
    print(f"  <N_H> Inner = {n_inner:.3e} cm^-2")
    print(f"  <N_H> Outer = {n_outer:.3e} cm^-2")

    xi_tev = xi_proton() * 1e3                    # per TeV
    e2 = lambda n_col: EG_TEV**2 * (xi_tev * n_col)

    curves = [
        (r"Inner ($10^\circ$–$125^\circ$, $|b|\leq5^\circ$)",
         e2(n_inner), "#257de0", (1000.0, 6)),
        (r"Outer ($125^\circ$–$235^\circ$, $|b|\leq5^\circ$)",
         e2(n_outer), "#f47230", (1000.0, -14)),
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

    for label, y, color, _ in curves:
        ax.plot(EG_TEV, y, color=color, lw=2.2, solid_capstyle="round",
                label=label)

    for label, y, color, (xl, off) in curves:
        yl = np.interp(np.log10(xl), np.log10(EG_TEV), np.log10(y))
        ax.annotate("Inner" if "Inner" in label else "Outer",
                    xy=(xl, 10 ** yl), xytext=(4, off),
                    textcoords="offset points", fontsize=9.5, color=ink,
                    fontweight="bold", va="bottom", ha="left",
                    path_effects=[pe.withStroke(linewidth=2.4,
                                                foreground="white")],
                    zorder=5)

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
                    edgecolor="#d0d0d0", fontsize=9.0, borderpad=0.6,
                    labelspacing=0.35)
    leg.get_frame().set_linewidth(0.8)

    ax.set_title("proton diffuse $\\gamma$-ray spectrum (no absorption)",
                 fontsize=12.5, color=ink, pad=10)

    fig.tight_layout()
    fig.savefig("gamma_spectrum_proton_inner_outer_noabs.png", dpi=200)
    fig.savefig("gamma_spectrum_proton_inner_outer_noabs.pdf")
    print("wrote gamma_spectrum_proton_inner_outer_noabs.png / .pdf")

    np.savetxt(
        "gamma_spectrum_proton_inner_outer_noabs.csv",
        np.column_stack([EG_TEV, e2(n_inner), e2(n_outer)]),
        delimiter=",",
        header="E_TeV,E2_inner_noabs,E2_outer_noabs",
        comments="", fmt="%.6e")
    print("wrote gamma_spectrum_proton_inner_outer_noabs.csv")

    for et in (100, 1e3, 1e4):
        i = int(np.argmin(np.abs(EG_TEV - et)))
        print(f"E={EG_TEV[i]:.3g} TeV: Inner={e2(n_inner)[i]:.3e} "
              f"Outer={e2(n_outer)[i]:.3e}")


if __name__ == "__main__":
    main()
