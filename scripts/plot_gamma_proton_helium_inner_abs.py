#!/usr/bin/env python3
"""Proton + helium diffuse gamma-ray spectrum for the Inner Galaxy, WITH
gamma-ray absorption — same setup and axes as
figures/gamma_spectrum_proton_inner_outer_abs.png, so the two can be compared
directly.

    inner: 10 deg <= l <= 125 deg, |b| <= 5 deg

Curves (all multiplied by the same factor 1.76 used in the proton-only figure):
  * proton (p-p), absorbed / no absorption
  * helium (He-p), absorbed / no absorption
  * proton + helium, absorbed / no absorption
  * Inner Galaxy reference model, MPA 3 yr / 10 yr sensitivity

The absorption map is read from --abs-map (default: $ABSORPTION_MAP, else the
path used by calc_diffuse_gamma_gsf_ism.py).  If it is not available locally,
it can be rebuilt from https://github.com/ZLaixuexi/absorption-map:
    cat abs_map.part_* > absorption_map.fits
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
    AbsorptionMap, column_bins, gsf_j, GSF_TARGET, ABS_FITS,
)

ROOT = Path(__file__).resolve().parents[1]

EP = np.logspace(0, 11, 320)                  # GeV
K_IN = 1.76                                   # same scaling as the proton-only plot


def xi_species(species, eg_tev):
    """Per-H gamma-ray yield for one CR species, per TeV."""
    eg_gev = eg_tev * 1e3
    cs, _, _ = aafragpy.get_cross_section(
        "gam", GSF_TARGET[species], EP, eg_gev, outside_bounds="zeros")
    cs = np.nan_to_num(cs) * 1e-27
    j = gsf_j(species, EP)
    xi_gev = np.trapezoid(j[:, None] * cs, EP, axis=0)
    return xi_gev * 1e3                        # per TeV


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--abs-map", default=os.environ.get("ABSORPTION_MAP",
                                                        ABS_FITS))
    args = ap.parse_args()

    absmap = AbsorptionMap(args.abs_map)
    eg_tev = absmap.energy_tev                 # 81 points, TeV

    # ---- same sky grid / gas columns as the proton-only script -----------
    l_vals = np.arange(0.0, 360.0, 2.0)
    b_band = np.arange(-15.0, 15.5, 0.5)
    b_out = np.concatenate([np.arange(-89.5, -15.0, 1.0),
                            np.arange(15.5, 89.6, 1.0)])
    b_all = np.concatenate([b_out[:75], b_band, b_out[75:]])
    db_all = np.concatenate([np.full(75, 1.0), np.full(61, 0.5),
                             np.full(75, 1.0)])
    ll, bb = np.meshgrid(l_vals, b_all)
    nb, nl = len(b_all), len(l_vals)

    print("computing gas column densities ...", flush=True)
    cols = column_bins(ll, bb, gas_model="soding")   # (nb, nl, 51)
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

    # ---- per-species yields ---------------------------------------------
    xi_p = xi_species("proton", eg_tev)
    xi_he = xi_species("helium", eg_tev)

    def e2(xi, n_col):
        return eg_tev**2 * (K_IN * xi * n_col)

    p_abs = e2(xi_p, n_in_abs)
    p_no = e2(xi_p, n_in_no)
    he_abs = e2(xi_he, n_in_abs)
    he_no = e2(xi_he, n_in_no)
    phe_abs = p_abs + he_abs
    phe_no = p_no + he_no

    # ---- consistency check against the proton-only CSV -------------------
    old = np.genfromtxt(ROOT / "data" / "gamma_spectrum_proton_inner_outer_abs.csv",
                        delimiter=",", names=True)
    if len(old) == len(eg_tev):
        rel = np.abs(p_abs - old["E2_inner_abs_scaled"]) \
            / np.maximum(old["E2_inner_abs_scaled"], 1e-300)
        print(f"reproduced proton Inner curve: max relative diff = {rel.max():.2e}")

    # ---- figure styling (matches the proton-only plot) -------------------
    ink = "#191919"
    ink2 = "#666666"
    axis_c = "#c2c2c2"
    c_p = "#257de0"
    c_he = "#f47230"
    c_tot = "#191919"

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

    def model(phi0, alpha, e0=50.0):
        return phi0 * eg_tev**2 * (eg_tev / e0) ** alpha

    m_inner = model(1.00e-14, -2.99)

    ax.plot(eg_tev, p_abs, color=c_p, lw=2.2, solid_capstyle="round",
            label="proton ($p$-p), absorbed")
    ax.plot(eg_tev, he_abs, color=c_he, lw=2.2, solid_capstyle="round",
            label="helium (He-p), absorbed")
    ax.plot(eg_tev, phe_abs, color=c_tot, lw=2.4, solid_capstyle="round",
            label="proton + helium, absorbed")
    ax.plot(eg_tev, p_no, color=c_p, lw=1.2, ls="--", alpha=0.65,
            label="proton, no absorption")
    ax.plot(eg_tev, phe_no, color=c_tot, lw=1.1, ls="--", alpha=0.55,
            label="proton + helium, no absorption")

    ax.plot(eg_tev, m_inner, color="#008a17", lw=1.5, ls="-.",
            label="Model: Inner Galaxy")

    # DGE diffuse sensitivity (5 sigma), same bins/values as the proton plot
    sens_lo = np.array([5.50, 5.75, 6.00, 6.25, 6.50, 6.75])
    sens_hi = sens_lo + 0.25
    cen_tev = 10 ** (0.5 * (sens_lo + sens_hi) - 3)
    sens_plot = [
        ("MPA 3 yr", np.array([1.7644e-12, 7.4547e-13, 6.5154e-13,
                               2.4243e-13, 2.1137e-13, 5.2392e-13]),
         "#d62728"),
        ("MPA 10 yr", np.array([9.6619e-13, 4.0801e-13, 3.5630e-13,
                                1.3190e-13, 1.1441e-13, 2.8520e-13]),
         "#ff7f7f"),
    ]
    lx = np.log10(cen_tev)
    xs = np.linspace(lx[0], lx[-1], 300)
    for label, vals, color in sens_plot:
        interp = PchipInterpolator(lx, np.log10(vals))
        ax.plot(10 ** xs, 10 ** interp(xs), color=color, lw=2.6, alpha=0.9,
                zorder=4, label=label)

    # helium fraction of the proton+helium sum, at two reference energies
    i100 = int(np.argmin(np.abs(eg_tev - 100.0)))
    i1pev = int(np.argmin(np.abs(eg_tev - 1e3)))
    f100 = he_abs[i100] / phe_abs[i100]
    fpev = he_abs[i1pev] / phe_abs[i1pev]
    ax.text(0.03, 0.035,
            f"curves $\\times${K_IN:.2f}   ·   "
            f"He/(p+He): {f100:.1%} @ 100 TeV, {fpev:.1%} @ 1 PeV",
            transform=ax.transAxes, fontsize=8.6, color=ink2, ha="left",
            va="bottom")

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
                    edgecolor="#d0d0d0", fontsize=7.4, borderpad=0.5,
                    labelspacing=0.28, ncol=2, columnspacing=0.8)
    leg.get_frame().set_linewidth(0.8)

    ax.set_title("proton + helium diffuse $\\gamma$-ray spectrum "
                 "(Inner Galaxy)", fontsize=12.5, color=ink, pad=10)

    fig.tight_layout()
    fig.savefig(ROOT / "figures" / "gamma_spectrum_proton_helium_inner_abs.png", dpi=200)
    fig.savefig(ROOT / "figures" / "gamma_spectrum_proton_helium_inner_abs.pdf")
    print("wrote gamma_spectrum_proton_helium_inner_abs.png / .pdf")

    np.savetxt(
        ROOT / "data" / "gamma_spectrum_proton_helium_inner_abs.csv",
        np.column_stack([eg_tev, p_abs, p_no, he_abs, he_no, phe_abs, phe_no,
                         m_inner]),
        delimiter=",",
        header="E_TeV,E2_proton_abs_scaled,E2_proton_noabs_scaled,"
               "E2_helium_abs_scaled,E2_helium_noabs_scaled,"
               "E2_pHe_abs_scaled,E2_pHe_noabs_scaled,E2_model_inner",
        comments="", fmt="%.6e")
    print("wrote gamma_spectrum_proton_helium_inner_abs.csv")

    for et in (100.0, 1e3, 1e4):
        i = int(np.argmin(np.abs(eg_tev - et)))
        print(f"E={eg_tev[i]:.3g} TeV: p={p_abs[i]:.3e} He={he_abs[i]:.3e} "
              f"p+He={phe_abs[i]:.3e} (He fraction "
              f"{he_abs[i]/phe_abs[i]:.1%}); noabs p+He={phe_no[i]:.3e}")


if __name__ == "__main__":
    main()
