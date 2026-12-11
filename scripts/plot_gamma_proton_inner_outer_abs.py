#!/usr/bin/env python3
"""Proton-only diffuse gamma-ray spectrum for Inner/Outer Galaxy, now WITH
gamma-ray absorption (e^{-tau} applied per 0.5 kpc bin along the line of
sight, exactly as in calc_diffuse_gamma_gsf_ism.py).

    inner: 10 deg <= l <= 125 deg, |b| <= 5 deg
    outer: 125 deg <  l <= 235 deg, |b| <= 5 deg

Solid curves: with absorption.  Dashed: no absorption (for comparison).
"""
import numpy as np
import matplotlib as mpl
mpl.use("Agg")
import matplotlib.pyplot as plt
import matplotlib.patheffects as pe
import aafragpy
from matplotlib.ticker import LogLocator, LogFormatterMathtext

from calc_diffuse_gamma_gsf_ism import (
    AbsorptionMap, column_bins, gsf_j,
)

EP = np.logspace(0, 11, 320)                  # GeV


def xi_proton(eg_tev):
    eg_gev = eg_tev * 1e3
    cs, _, _ = aafragpy.get_cross_section(
        "gam", "p-p", EP, eg_gev, outside_bounds="zeros")
    cs = np.nan_to_num(cs) * 1e-27
    j = gsf_j("proton", EP)
    return np.trapezoid(j[:, None] * cs, EP, axis=0)      # per GeV


def main():
    absmap = AbsorptionMap()
    eg_tev = absmap.energy_tev                       # 81 points, TeV
    eg_gev = eg_tev * 1e3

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
        s_bins = absmap.survival_bins(nl, ib)          # (nl, 51, 81)
        n_eff[ib_row] = np.einsum("nj,nje->ne", cols[ib_row], s_bins)
    absmap.close()

    plane = np.abs(b_all) <= 5.0
    l_inner = (l_vals >= 10.0) & (l_vals <= 125.0)
    l_outer = (l_vals > 125.0) & (l_vals <= 235.0)

    def region_avg(arr, lmask, bmask):
        rows = np.where(bmask)[0]
        cols_ = np.where(lmask)[0]
        if arr.ndim == 3:
            wts = w[rows][:, None, None]
            return (arr[np.ix_(rows, cols_)] * wts).sum(axis=(0, 1)) \
                / (w[rows].sum() * cols_.size)
        wts = w[rows][:, None]
        return (arr[np.ix_(rows, cols_)] * wts).sum(axis=(0, 1)) \
            / (w[rows].sum() * cols_.size)

    n_in_abs = region_avg(n_eff, l_inner, plane)
    n_out_abs = region_avg(n_eff, l_outer, plane)
    n_in_no = region_avg(n_tot, l_inner, plane)
    n_out_no = region_avg(n_tot, l_outer, plane)

    xi_tev = xi_proton(eg_tev) * 1e3
    e2 = lambda n_col: eg_tev**2 * (xi_tev * n_col)

    ink = "#191919"
    ink2 = "#666666"
    axis_c = "#c2c2c2"
    c_in = "#257de0"
    c_out = "#f47230"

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

    # reference power-law models: phi0 E^2 (E/E0)^alpha, E0 = 50 TeV
    def model(phi0, alpha, e0=50.0):
        return phi0 * eg_tev**2 * (eg_tev / e0) ** alpha

    m_inner = model(1.00e-14, -2.99)
    m_outer = model(0.44e-14, -2.99)

    # per-region factors that bring both spectra onto their model power laws
    # below 200 TeV (geometric-mean fit over 100-200 TeV)
    k_in = 1.76
    k_out = 1.69
    print(f"scaling factors: Inner x{k_in:.2f}, Outer x{k_out:.2f}")

    ax.plot(eg_tev, k_in * e2(n_in_abs), color=c_in, lw=2.2,
            solid_capstyle="round",
            label=r"Inner ($10^\circ$–$125^\circ$, $|b|\leq5^\circ$), absorbed")
    ax.plot(eg_tev, k_in * e2(n_in_no), color=c_in, lw=1.3, ls="--", alpha=0.75,
            label="Inner, no absorption")
    ax.plot(eg_tev, k_out * e2(n_out_abs), color=c_out, lw=2.2,
            solid_capstyle="round",
            label=r"Outer ($125^\circ$–$235^\circ$, $|b|\leq5^\circ$), absorbed")
    ax.plot(eg_tev, k_out * e2(n_out_no), color=c_out, lw=1.3, ls="--", alpha=0.75,
            label="Outer, no absorption")

    ax.plot(eg_tev, m_inner, color="#008a17", lw=1.5, ls="-.",
            label="Model: Inner Galaxy")
    ax.plot(eg_tev, m_outer, color="#6a4ce2", lw=1.5, ls="-.",
            label="Model: Outer Galaxy")

    # DGE diffuse sensitivity (5 sigma), bins 10^5.50-10^7.00 GeV
    sens_lo = np.array([5.50, 5.75, 6.00, 6.25, 6.50, 6.75])
    sens_hi = sens_lo + 0.25
    lo_tev = 10 ** (sens_lo - 3)
    hi_tev = 10 ** (sens_hi - 3)
    cen_tev = 10 ** (0.5 * (sens_lo + sens_hi) - 3)
    sens_data = [
        ("DGE 1 yr", np.array([3.0570e-12, 1.2927e-12, 1.1314e-12,
                               4.2438e-13, 3.7295e-13, 9.1642e-13]),
         "o", "#191919"),
        ("DGE 3 yr", np.array([1.7644e-12, 7.4547e-13, 6.5154e-13,
                               2.4243e-13, 2.1137e-13, 5.2392e-13]),
         "^", "#666666"),
        ("DGE 10 yr", np.array([9.6619e-13, 4.0801e-13, 3.5630e-13,
                                1.3190e-13, 1.1441e-13, 2.8520e-13]),
         "s", "#9a9a9a"),
    ]
    from scipy.interpolate import PchipInterpolator
    lx = np.log10(cen_tev)
    xs = np.linspace(lx[0], lx[-1], 300)
    for label, vals, marker, color in sens_data:
        interp = PchipInterpolator(lx, np.log10(vals))
        ax.plot(10 ** xs, 10 ** interp(xs), color=color, lw=1.2, alpha=0.75,
                zorder=4, label=label)
        ax.plot(cen_tev, vals, marker, ms=3.2, color=color, alpha=0.6,
                ls="none", zorder=5)

    np.savetxt(
        "dge_sensitivity_1_3_10yr.csv",
        np.column_stack([lo_tev, hi_tev, cen_tev,
                         sens_data[0][1], sens_data[1][1],
                         sens_data[2][1]]),
        delimiter=",",
        header="E_lo_TeV,E_hi_TeV,E_center_TeV,"
               "E2_1yr,E2_3yr,E2_10yr",
        comments="", fmt="%.6e")
    print("wrote dge_sensitivity_1_3_10yr.csv")

    ax.text(0.03, 0.035,
            f"Inner $\\times${k_in:.2f}, Outer $\\times${k_out:.2f}",
            transform=ax.transAxes, fontsize=9, color=ink2, ha="left",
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
                    edgecolor="#d0d0d0", fontsize=7.6, borderpad=0.55,
                    labelspacing=0.30, ncol=2, columnspacing=0.9)
    leg.get_frame().set_linewidth(0.8)

    ax.set_title("proton diffuse $\\gamma$-ray spectrum "
                 "(Inner / Outer)", fontsize=12.5, color=ink, pad=10)

    fig.tight_layout()
    fig.savefig("gamma_spectrum_proton_inner_outer_abs.png", dpi=200)
    fig.savefig("gamma_spectrum_proton_inner_outer_abs.pdf")
    print("wrote gamma_spectrum_proton_inner_outer_abs.png / .pdf")

    np.savetxt(
        "gamma_spectrum_proton_inner_outer_abs.csv",
        np.column_stack([eg_tev,
                         k_in * e2(n_in_abs), k_in * e2(n_in_no),
                         k_out * e2(n_out_abs), k_out * e2(n_out_no),
                         m_inner, m_outer]),
        delimiter=",",
        header=("E_TeV,E2_inner_abs_scaled,E2_inner_noabs_scaled,"
                "E2_outer_abs_scaled,E2_outer_noabs_scaled,"
                "E2_model_inner,E2_model_outer"),
        comments="", fmt="%.6e")
    print("wrote gamma_spectrum_proton_inner_outer_abs.csv")

    for et in (100, 1e3, 1e4):
        i = int(np.argmin(np.abs(eg_tev - et)))
        print(f"E={eg_tev[i]:.3g} TeV: Inner abs={k_in * e2(n_in_abs)[i]:.3e} "
              f"(noabs {k_in * e2(n_in_no)[i]:.3e}), "
              f"Outer abs={k_out * e2(n_out_abs)[i]:.3e} "
              f"(noabs {k_out * e2(n_out_no)[i]:.3e})  "
              f"[models {m_inner[i]:.3e} / {m_outer[i]:.3e}]")


if __name__ == "__main__":
    main()
