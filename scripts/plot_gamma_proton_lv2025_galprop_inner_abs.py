#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""Inner-Galaxy diffuse gamma-ray spectrum from the Lv et al. (2025) proton
spectrum alone, using the GALPROP gas model and the GALPROP-ISRF absorption
map.  No phenomenological scaling (no k_in factor) is applied.

    inner: 10 deg <= l <= 125 deg, |b| <= 5 deg
    E^2 dN/dE = E_TeV^2 * 10^3 * xi_p(E_gamma) * N_eff(E_gamma)

Curves:
  * proton (p-p), GALPROP gas, with absorption
  * proton, GALPROP gas, no absorption (dashed reference)
  * MPA 3 yr and 10 yr sensitivity (5 sigma, 6 bins 10^5.5-10^7.0 GeV)

Usage:
    PYTHONPATH=/tmp/aafrag_env python scripts/plot_gamma_proton_lv2025_galprop_inner_abs.py \
        --abs-map /path/to/absorption_map.fits
"""
import argparse
import os
from pathlib import Path

import numpy as np
import matplotlib as mpl
mpl.use("Agg")
import matplotlib.pyplot as plt
import aafragpy
from matplotlib.ticker import LogLocator, LogFormatterMathtext
from scipy.interpolate import PchipInterpolator

from calc_diffuse_gamma_gsf_ism import (
    AbsorptionMap, column_bins, gsf_j, ABS_FITS,
)

ROOT = Path(__file__).resolve().parents[1]
FIG = ROOT / "figures"
DATA = ROOT / "data"

EP = np.logspace(0, 11, 320)                  # GeV


def xi_proton(eg_tev):
    eg_gev = eg_tev * 1e3
    cs, _, _ = aafragpy.get_cross_section(
        "gam", "p-p", EP, eg_gev, outside_bounds="zeros")
    cs = np.nan_to_num(cs) * 1e-27
    j = gsf_j("proton", EP)                   # Lv et al. 2025, proton only
    return np.trapezoid(j[:, None] * cs, EP, axis=0) * 1e3   # per TeV


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--abs-map", default=os.environ.get("ABSORPTION_MAP",
                                                        ABS_FITS))
    ap.add_argument("--gas-model", choices=["galprop", "soding"],
                    default="galprop")
    ap.add_argument("--no-hii", action="store_true",
                    help="GALPROP gas without nHII")
    args = ap.parse_args()

    absmap = AbsorptionMap(args.abs_map)
    eg_tev = absmap.energy_tev

    l_vals = np.arange(0.0, 360.0, 2.0)
    b_band = np.arange(-15.0, 15.5, 0.5)
    b_out = np.concatenate([np.arange(-89.5, -15.0, 1.0),
                            np.arange(15.5, 89.6, 1.0)])
    b_all = np.concatenate([b_out[:75], b_band, b_out[75:]])
    db_all = np.concatenate([np.full(75, 1.0), np.full(61, 0.5),
                             np.full(75, 1.0)])
    ll, bb = np.meshgrid(l_vals, b_all)
    nb, nl = len(b_all), len(l_vals)

    include_hii = (args.gas_model == "galprop" and not args.no_hii)
    print("computing gas column densities ...", flush=True)
    cols = column_bins(ll, bb, gas_model=args.gas_model,
                       include_hii=include_hii)
    n_tot = cols.sum(axis=2)
    w = np.cos(np.deg2rad(b_all)) * db_all

    print("applying absorption ...", flush=True)
    b_band_idx = {round(float(b), 3): k for k, b in enumerate(b_band)}
    n_eff = np.zeros((nb, nl, len(eg_tev)))
    for ib_row in range(nb):
        b = b_all[ib_row]
        if -15.0 <= b <= 15.0:
            ib = b_band_idx[round(float(b), 3)]
        elif b < -15.0:
            ib = 0
        else:
            ib = 60
        s_bins = absmap.survival_bins(nl, ib)
        n_eff[ib_row] = np.einsum("nj,nje->ne", cols[ib_row], s_bins)
    absmap.close()

    plane = np.abs(b_all) <= 5.0
    l_inner = (l_vals >= 10.0) & (l_vals <= 125.0)

    def region_avg(arr, lmask, bmask):
        rows = np.where(bmask)[0]
        cols_ = np.where(lmask)[0]
        wts = w[rows][:, None, None] if arr.ndim == 3 else w[rows][:, None]
        return (arr[np.ix_(rows, cols_)] * wts).sum(axis=(0, 1)) \
            / (w[rows].sum() * cols_.size)

    n_in_abs = region_avg(n_eff, l_inner, plane)
    n_in_no = region_avg(n_tot, l_inner, plane)
    print(f"mean N_H (no abs) Inner = {n_in_no:.3e} cm^-2")

    xi_tev = xi_proton(eg_tev)
    e2_abs = eg_tev**2 * (xi_tev * n_in_abs)
    e2_no = eg_tev**2 * (xi_tev * n_in_no)

    # MPA sensitivity data
    sens = np.genfromtxt(DATA / "dge_sensitivity_1_3_10yr.csv",
                         delimiter=",", names=True)
    cen = sens["E_center_TeV"]
    lx = np.log10(cen)
    xs = np.linspace(lx[0], lx[-1], 300)

    ink = "#191919"
    ink2 = "#666666"
    axis_c = "#c2c2c2"
    c_p = "#257de0"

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

    fig, ax = plt.subplots(figsize=(8.6, 5.7), dpi=200)
    ax.set_xscale("log")
    ax.set_yscale("log")

    ax.plot(eg_tev, e2_abs, color=c_p, lw=2.2, solid_capstyle="round",
            label="proton (Lv et al. 2025), GALPROP gas, absorbed")
    ax.plot(eg_tev, e2_no, color=c_p, lw=1.3, ls="--", alpha=0.75,
            label="proton, GALPROP gas, no absorption")

    for label, col, color in [
            ("MPA 3 yr", "E2_3yr", "#d62728"),
            ("MPA 10 yr", "E2_10yr", "#ff7f7f")]:
        vals = sens[col]
        interp = PchipInterpolator(lx, np.log10(vals))
        ax.plot(10 ** xs, 10 ** interp(xs), color=color, lw=2.4,
                alpha=0.9, zorder=4, label=label)
        ax.plot(cen, vals, marker="o" if col == "E2_3yr" else "s",
                ms=3.4, color=color, ls="none", alpha=0.85, zorder=5)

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
                    edgecolor="#d0d0d0", fontsize=8.6, borderpad=0.5,
                    labelspacing=0.32)
    leg.get_frame().set_linewidth(0.8)

    gas_tag = "GALPROP gas"
    if args.gas_model == "galprop" and args.no_hii:
        gas_tag = "GALPROP gas (no HII)"
    ax.set_title("proton diffuse $\\gamma$-ray spectrum (Inner Galaxy, "
                 + gas_tag + ")", fontsize=12.5, color=ink, pad=10)
    fig.tight_layout()
    FIG.mkdir(exist_ok=True)
    fig.savefig(FIG / "gamma_spectrum_proton_lv2025_galprop_inner_abs.png",
                dpi=200)
    fig.savefig(FIG / "gamma_spectrum_proton_lv2025_galprop_inner_abs.pdf")
    print("wrote figures/gamma_spectrum_proton_lv2025_galprop_inner_abs.png / .pdf")

    DATA.mkdir(exist_ok=True)
    np.savetxt(
        DATA / "gamma_spectrum_proton_lv2025_galprop_inner_abs.csv",
        np.column_stack([eg_tev, e2_abs, e2_no,
                         np.interp(np.log10(eg_tev), lx, sens["E2_3yr"]),
                         np.interp(np.log10(eg_tev), lx, sens["E2_10yr"])]),
        delimiter=",",
        header="E_TeV,E2_inner_abs,E2_inner_noabs,"
               "E2_MPA_3yr_interp,E2_MPA_10yr_interp",
        comments="", fmt="%.6e")
    print("wrote data/gamma_spectrum_proton_lv2025_galprop_inner_abs.csv")

    for et in (100.0, 400.0, 1e3, 4e3, 1e4):
        i = int(np.argmin(np.abs(eg_tev - et)))
        print(f"E={eg_tev[i]:.3g} TeV: abs={e2_abs[i]:.3e}  "
              f"noabs={e2_no[i]:.3e}  N_H={n_in_no:.3e}")


if __name__ == "__main__":
    main()
