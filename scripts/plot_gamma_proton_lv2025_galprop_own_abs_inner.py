#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""Inner-Galaxy diffuse gamma-ray spectrum from the Lv et al. (2025) proton
spectrum with GALPROP gas and gamma-gamma absorption computed from the
GALPROP ISRF cube with the full z-dependent geometry.

    inner: 10 deg <= l <= 125 deg, |b| <= 5 deg
    E^2 dN/dE = E_TeV^2 * 10^3 * xi_p(E_gamma) * N_eff(E_gamma)

The absorption optical depth is computed in absorption_galprop.py directly
from MilkyWay_DR0.5_DZ0.1_DPHI10_RMAX20_ZMAX5_galprop_format.fits.gz
(optical + infrared + CMB, including the CMB tail beyond 2.88 cm), with
R_sun = 8.5 kpc consistently with the GALPROP gas model.
"""
import argparse
from pathlib import Path

import numpy as np
import matplotlib as mpl
mpl.use("Agg")
import matplotlib.pyplot as plt
import aafragpy
from matplotlib.ticker import LogLocator, LogFormatterMathtext
from scipy.interpolate import PchipInterpolator

from calc_diffuse_gamma_gsf_ism import (
    column_bins, gsf_j, GSF_TARGET, GALPROP_R_SUN_KPC,
)
from absorption_galprop import GalpropAbsorption

ROOT = Path(__file__).resolve().parents[1]
FIG = ROOT / "figures"
DATA = ROOT / "data"

EP = np.logspace(0, 11, 320)                  # GeV
DEFAULT_ISRF = ("/share06/soft/darksusy/6.4.1/data/FITS/"
                "MilkyWay_DR0.5_DZ0.1_DPHI10_RMAX20_ZMAX5_galprop_format.fits.gz")


def xi_species(species, eg_tev):
    eg_gev = eg_tev * 1e3
    cs, _, _ = aafragpy.get_cross_section(
        "gam", GSF_TARGET[species], EP, eg_gev, outside_bounds="zeros")
    cs = np.nan_to_num(cs) * 1e-27
    j = gsf_j(species, EP)                    # Lv et al. 2025
    return np.trapezoid(j[:, None] * cs, EP, axis=0) * 1e3   # per TeV


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--isrf-fits", default=DEFAULT_ISRF)
    ap.add_argument("--no-hii", action="store_true")
    ap.add_argument("--species", choices=["proton", "proton_helium", "all"],
                    default="proton",
                    help="proton, proton + helium, or all five Lv et al. 2025 "
                         "components (p, He, CNO, MgAlSi, Fe)")
    args = ap.parse_args()
    if args.species == "proton":
        species_list = ["proton"]
        label_sp = "proton"
        prefix = "gamma_spectrum_proton_lv2025_galprop_gas_abs_own"
    elif args.species == "proton_helium":
        species_list = ["proton", "helium"]
        label_sp = "proton + helium"
        prefix = "gamma_spectrum_proton_helium_lv2025_galprop_gas_abs_own"
    else:
        species_list = ["proton", "helium", "cno", "mgalsi", "iron"]
        label_sp = "p + He + CNO + MgAlSi + Fe"
        prefix = "gamma_spectrum_all_lv2025_galprop_gas_abs_own"
    tag = args.species

    eg_tev = np.logspace(-1, 7, 81)           # same grid as before
    l_vals = np.arange(10.0, 125.0, 2.0)      # 10, 12, ..., 124
    b_vals = np.arange(-5.0, 5.0 + 0.1, 0.5)
    ll, bb = np.meshgrid(l_vals, b_vals)
    nb, nl = len(b_vals), len(l_vals)

    include_hii = not args.no_hii
    print(f"computing GALPROP gas columns (R_sun={GALPROP_R_SUN_KPC} kpc, "
          f"include_hii={include_hii}) ...", flush=True)
    cols = column_bins(ll, bb, gas_model="galprop", include_hii=include_hii)
    n_tot = cols.sum(axis=2)
    w = np.cos(np.deg2rad(b_vals))
    n_h_avg = (n_tot * w[:, None]).sum() / (w.sum() * nl)
    print(f"  mean N_H (no abs) Inner = {n_h_avg:.3e} cm^-2", flush=True)

    print("computing own gamma-gamma optical depths from GALPROP ISRF ...",
          flush=True)
    absorp = GalpropAbsorption(args.isrf_fits, eg_tev)
    n_eff = np.zeros((nb, nl, len(eg_tev)))
    for i, b in enumerate(b_vals):
        for j, l in enumerate(l_vals):
            tau = absorp.tau_bins(l, b)       # (nE, 51)
            surv = np.exp(-tau.T)             # (51, nE)
            n_eff[i, j] = np.sum(cols[i, j, :, None] * surv, axis=0)
    n_eff_avg = (n_eff * w[:, None, None]).sum(axis=(0, 1)) / (w.sum() * nl)
    trans_avg = n_eff_avg / n_h_avg
    print(f"  <e^-tau> (effective, Inner): "
          f"1 TeV={trans_avg[np.argmin(abs(eg_tev - 1))]:.4f}, "
          f"1 PeV={trans_avg[np.argmin(abs(eg_tev - 1e3))]:.4f}, "
          f"10 PeV={trans_avg[np.argmin(abs(eg_tev - 1e4))]:.4f}")

    xi_tev = sum(xi_species(sp, eg_tev) for sp in species_list)
    e2_abs = eg_tev**2 * (xi_tev * n_eff_avg)
    e2_no = eg_tev**2 * (xi_tev * n_h_avg)
    # Inner Galaxy reference power-law model (README / calc_diffuse_gamma_gsf_ism)
    e2_model_inner = 1.00e-14 * eg_tev**2 * (eg_tev / 50.0) ** (-2.99)

    # MPA sensitivity
    sens = np.genfromtxt(DATA / "dge_sensitivity_1_3_10yr.csv",
                         delimiter=",", names=True)
    cen = sens["E_center_TeV"]
    lx = np.log10(cen)
    xs = np.linspace(lx[0], lx[-1], 300)

    # DGE Inner SED points (digitized from the DGE analysis slide; data/)
    dge_path = DATA / "dge_inner_sed_points.csv"
    dge = None
    if dge_path.exists():
        lines = [ln for ln in dge_path.read_text().splitlines()
                 if ln.strip() and not ln.startswith("#")]
        hdr = lines[0].split(",")
        arr = np.loadtxt(lines[1:], delimiter=",")
        dge = {h: arr[:, i] for i, h in enumerate(hdr)}

    # old absorption-map result (same gas and proton input) for comparison
    old_csv = DATA / "gamma_spectrum_proton_lv2025_galprop_inner_abs.csv"
    old_ok = old_csv.exists()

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

    fig, ax = plt.subplots(figsize=(8.8, 5.8), dpi=200)
    ax.set_xscale("log")
    ax.set_yscale("log")

    ax.plot(eg_tev, e2_abs, color=c_p, lw=2.2, solid_capstyle="round",
            label=f"{label_sp} (Lv et al. 2025), GALPROP gas + ISRF $e^{{-\\tau}}$")
    ax.plot(eg_tev, e2_no, color=c_p, lw=1.3, ls="--", alpha=0.75,
            label=f"{label_sp}, GALPROP gas, no absorption")
    if args.species == "proton":
        if old_ok:
            old = np.genfromtxt(old_csv, delimiter=",", names=True)
            ax.plot(old["E_TeV"], old["E2_inner_abs"], color="#9a9a9a",
                    lw=1.2, ls=":", label="old absorption cube (comparison)")
    elif args.species == "proton_helium":
        p_csv = DATA / "gamma_spectrum_proton_lv2025_galprop_gas_abs_own.csv"
        if p_csv.exists():
            pp = np.genfromtxt(p_csv, delimiter=",", names=True)
            ax.plot(pp["E_TeV"], pp["E2_inner_abs_own"], color="#9a9a9a",
                    lw=1.2, ls=":", label="proton only (comparison)")
    else:
        phe_csv = (DATA /
                   "gamma_spectrum_proton_helium_lv2025_galprop_gas_abs_own.csv")
        if phe_csv.exists():
            ph = np.genfromtxt(phe_csv, delimiter=",", names=True)
            ax.plot(ph["E_TeV"], ph["E2_inner_abs_own"], color="#9a9a9a",
                    lw=1.2, ls=":", label="proton + helium (comparison)")
    ax.plot(eg_tev, e2_model_inner, color="#008a17", lw=1.5, ls="-.",
            label="Model: Inner Galaxy")
    if dge is not None:
        m_dge = dge["E_TeV"] > 100.0   # do not plot points at <= 100 TeV
        ax.errorbar(dge["E_TeV"][m_dge],
                    dge["E2dNdE_TeV_cm2_s_sr"][m_dge],
                    yerr=[dge["errL_E2dNdE"][m_dge],
                          dge["errH_E2dNdE"][m_dge]],
                    fmt="o", ms=5.0, color="#e41a1c", mfc="#e41a1c",
                    mec="white", mew=0.5, ecolor="#e41a1c",
                    elinewidth=1.1, capsize=2.2, zorder=6,
                    label="DGE (Inner)")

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
                    edgecolor="#d0d0d0", fontsize=8.4, borderpad=0.5,
                    labelspacing=0.32)
    leg.get_frame().set_linewidth(0.8)

    ax.set_title(f"{label_sp} diffuse $\\gamma$-ray spectrum (Inner Galaxy, "
                 "GALPROP gas, own $e^{-\\tau}$)", fontsize=12.5,
                 color=ink, pad=10)
    fig.tight_layout()
    FIG.mkdir(exist_ok=True)
    fig.savefig(FIG / f"{prefix}.png", dpi=200)
    fig.savefig(FIG / f"{prefix}.pdf")
    print(f"wrote figures/{prefix}.png / .pdf")

    np.savetxt(
        DATA / f"{prefix}.csv",
        np.column_stack([eg_tev, e2_abs, e2_no, trans_avg,
                         np.interp(np.log10(eg_tev), lx, sens["E2_3yr"]),
                         np.interp(np.log10(eg_tev), lx, sens["E2_10yr"]),
                         e2_model_inner]),
        delimiter=",",
        header="E_TeV,E2_inner_abs_own,E2_inner_noabs,"
               "transmission_eff,E2_MPA_3yr_interp,E2_MPA_10yr_interp,"
               "E2_model_inner",
        comments="", fmt="%.6e")
    print(f"wrote data/{prefix}.csv")

    for et in (100.0, 400.0, 1e3, 4e3, 1e4):
        i = int(np.argmin(np.abs(eg_tev - et)))
        extra = ""
        if args.species == "proton" and old_ok:
            extra = (f"  old={old['E2_inner_abs'][i]:.3e} "
                     f"(new/old={e2_abs[i]/old['E2_inner_abs'][i]:.3f})")
        print(f"E={eg_tev[i]:.3g} TeV: abs={e2_abs[i]:.3e} "
              f"noabs={e2_no[i]:.3e}  <e^-tau>={trans_avg[i]:.3f}{extra}")


if __name__ == "__main__":
    main()
