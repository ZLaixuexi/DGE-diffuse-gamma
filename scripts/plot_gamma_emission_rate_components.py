#!/usr/bin/env python3
"""Per-target gamma-ray emission rate of each cosmic-ray component.

For every GSF species i (proton, helium, CNO, MgAlSi, iron) we compute

    xi_i(E_gamma) = integral J_i(E_p) dsigma_i/dE_gamma (E_p, E_gamma) dE_p
                  [s^-1 sr^-1 TeV^-1 per H atom]

with the AAfrag (aafragpy 2.0.4) X-p cross sections (p-p, He-p, C-p, Al-p,
Fe-p) and the SAME numerical setup as calc_diffuse_gamma_gsf_ism.py:
  E_p grid  = 1 GeV - 1e11 GeV, 320 log points
  J_i       = GSF f_i(E)/E^2 * 1e-4, zero below 10 GeV
  cross sec = aafragpy 'gam', outside_bounds='zeros', mb/GeV -> cm^2/GeV

Light-absorption does not enter at this stage (this is per target atom,
before multiplying by the gas column density).  The total (sum over species)
is drawn as a dashed reference curve.
"""
from pathlib import Path

import numpy as np
import matplotlib as mpl
mpl.use("Agg")
import matplotlib.pyplot as plt
import aafragpy
from matplotlib.ticker import LogLocator, LogFormatterMathtext

from calc_diffuse_gamma_gsf_ism import gsf_j, gsf_spectrum, GSF_TARGET

ROOT = Path(__file__).resolve().parents[1]
FIG_DIR = ROOT / "figures"
DATA_DIR = ROOT / "data"

SPECIES = ["proton", "helium", "cno", "mgalsi", "iron"]
LABELS = {
    "proton": r"proton  ($p$-p)",
    "helium": r"helium  (He-p)",
    "cno": r"CNO  (C-p)",
    "mgalsi": r"MgAlSi  (Al-p)",
    "iron": r"iron  (Fe-p)",
}
# validated categorical order (blue, orange, aqua, yellow, magenta)
COLORS = {
    "proton": "#257de0",
    "helium": "#f47230",
    "cno": "#00b894",
    "mgalsi": "#f2a600",
    "iron": "#ee7fac",
}

EP = np.logspace(0, 11, 320)                 # GeV
EG_TEV = np.logspace(-1, 7, 241)             # TeV
EG_GEV = EG_TEV * 1e3


def compute():
    comps = {}
    total = np.zeros(len(EG_GEV))
    for sp in SPECIES:
        cs, _, _ = aafragpy.get_cross_section(
            "gam", GSF_TARGET[sp], EP, EG_GEV, outside_bounds="zeros")
        cs = np.nan_to_num(cs) * 1e-27       # mb/GeV -> cm^2/GeV
        j = gsf_j(sp, EP)
        c = np.trapezoid(j[:, None] * cs, EP, axis=0)
        comps[sp] = c
        total += c
    return comps, total


def setup_log(ax):
    ax.set_xscale("log")
    ax.set_yscale("log")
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
    for s in ("top", "right"):
        ax.spines[s].set_visible(True)


def main():
    comps, total = compute()
    xi = {sp: comps[sp] * 1e3 for sp in SPECIES}       # per TeV
    e2 = {sp: EG_TEV**2 * xi[sp] for sp in SPECIES}
    xi_tot = total * 1e3
    e2_tot = EG_TEV**2 * xi_tot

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

    fig, (axl, axr) = plt.subplots(
        1, 2, figsize=(12.0, 4.9), dpi=200, layout="constrained")

    for sp in SPECIES:
        axl.plot(EG_TEV, xi[sp], color=COLORS[sp], lw=2.0,
                 solid_capstyle="round", label=LABELS[sp])
        axr.plot(EG_TEV, e2[sp], color=COLORS[sp], lw=2.0,
                 solid_capstyle="round", label=LABELS[sp])
    axl.plot(EG_TEV, xi_tot, color="#191919", lw=1.4, ls="--",
             label="total")
    axr.plot(EG_TEV, e2_tot, color="#191919", lw=1.4, ls="--",
             label="total")

    for ax in (axl, axr):
        setup_log(ax)
        ax.set_xlim(0.1, 1e5)
        ax.set_xlabel(r"Gamma-ray energy  $E_\gamma$  [TeV]")

    axl.set_ylim(1e-62, 1e-27)
    axl.set_ylabel(r"$\mathrm{d}N/\mathrm{d}E_\gamma$ per H atom"
                   "\n" r"[s$^{-1}$ sr$^{-1}$ TeV$^{-1}$]")
    axl.set_title("differential rate", fontsize=11.5, color=ink, pad=8)

    axr.set_ylim(1e-37, 1e-31)
    axr.set_ylabel(r"$E_\gamma^2\,\mathrm{d}N/\mathrm{d}E_\gamma$ per H atom"
                   "\n" r"[TeV s$^{-1}$ sr$^{-1}$]")
    axr.set_title("energy-weighted rate", fontsize=11.5, color=ink, pad=8)

    # --- proton spectrum (curve + LHAASO points) on the right-hand scale ----
    f0_proton = gsf_spectrum("proton", EG_TEV * 1e3) / 1e3   # TeV m^-2 s^-1 sr^-1
    lhaaso = np.genfromtxt(DATA_DIR / "proton_spectrum_lhaaso.csv",
                           delimiter=",", names=True)
    e_cr = lhaaso["E_TeV"]
    f_cr = lhaaso["E2dNdE_TeV"]
    f_lo = lhaaso["E2dNdE_lo"]
    f_hi = lhaaso["E2dNdE_hi"]
    c_gsf = "#6a4ce2"
    c_lha = "#ec4647"
    c_ax = "#666666"
    axp = axr.twinx()
    ln_gsf, = axp.plot(EG_TEV, f0_proton, color=c_gsf, lw=1.8, ls="-",
                       zorder=2, label="proton spectrum")
    ln_lha, = axp.plot(e_cr, f_cr, "o", ms=5.0, mfc="none", mec=c_lha,
                       mew=1.2, zorder=6, label="LHAASO")
    vis = np.arange(len(e_cr)) >= 14
    axp.errorbar(e_cr[vis], f_cr[vis],
                 yerr=[f_cr[vis] - f_lo[vis], f_hi[vis] - f_cr[vis]],
                 fmt="none", ecolor=c_lha, elinewidth=1.0,
                 capsize=3.0, zorder=5)
    axp.set_xscale("log")
    axp.set_yscale("log")
    axp.set_ylim(1e-6, 1.0)
    axp.yaxis.set_major_locator(LogLocator(base=10, numticks=12))
    axp.yaxis.set_minor_locator(LogLocator(base=10,
                                           subs=np.arange(2, 10) * 0.1,
                                           numticks=100))
    axp.yaxis.set_major_formatter(LogFormatterMathtext(base=10))
    axp.tick_params(axis="y", which="major", direction="out", length=3.5,
                    width=0.8, colors=c_ax, left=False)
    axp.tick_params(axis="y", which="minor", length=2, width=0.6,
                    colors=c_ax, left=False)
    axp.tick_params(axis="x", which="both", top=False, bottom=False,
                    labeltop=False, labelbottom=False)
    axp.spines["right"].set_color(c_ax)
    axp.spines["right"].set_linewidth(1.1)
    for side in ("left", "top", "bottom"):
        axp.spines[side].set_visible(False)
    axp.set_ylabel(r"proton spectrum  $E^2\mathrm{d}N/\mathrm{d}E$"
                   "\n" r"[TeV m$^{-2}$ s$^{-1}$ sr$^{-1}$]",
                   color=c_ax, fontsize=9.5, labelpad=10)

    # gamma-rate y ticks stay on the left side only
    axr.tick_params(axis="y", which="both", right=False)

    leg2 = axp.legend([ln_gsf, ln_lha], [r"proton spectrum", r"LHAASO"],
                      loc="lower left", frameon=True, framealpha=1.0,
                      edgecolor="#d0d0d0", fontsize=8.2, borderpad=0.4)
    leg2.get_frame().set_linewidth(0.8)

    leg = axl.legend(loc="upper right", frameon=True, framealpha=1.0,
                     edgecolor="#d0d0d0", fontsize=8.6, borderpad=0.55,
                     labelspacing=0.35, ncol=1, columnspacing=0.9)
    leg.get_frame().set_linewidth(0.8)

    fig.suptitle(r"per-target $\gamma$-ray emission rate by cosmic-ray "
                 r"component (AAfrag $X$-$p$, no absorption)",
                 fontsize=13, color=ink)

    FIG_DIR.mkdir(exist_ok=True)
    png = FIG_DIR / "gamma_emission_rate_components.png"
    pdf = FIG_DIR / "gamma_emission_rate_components.pdf"
    fig.savefig(png, dpi=200, bbox_inches="tight")
    fig.savefig(pdf, bbox_inches="tight")
    print(f"wrote {png}")
    print(f"wrote {pdf}")

    DATA_DIR.mkdir(exist_ok=True)
    cols = [EG_TEV]
    header = ["E_TeV"]
    for sp in SPECIES:
        cols.append(xi[sp])
        header.append(f"xi_{sp}_per_TeV")
    cols += [xi_tot, e2_tot]
    header += ["xi_total_per_TeV", "E2_total"]
    csv = DATA_DIR / "gamma_emission_rate_components.csv"
    np.savetxt(csv, np.column_stack(cols), delimiter=",",
               header=",".join(header), comments="", fmt="%.6e")
    print(f"wrote {csv}")

    for et in (0.1, 1, 10, 1e2, 1e3, 1e4, 1e5, 1e6, 1e7):
        i = int(np.argmin(np.abs(EG_TEV - et)))
        parts = " ".join(f"{sp}={xi[sp][i]:.2e}" for sp in SPECIES)
        print(f"E_gamma={EG_TEV[i]:.3g} TeV: {parts} total={xi_tot[i]:.2e}")


if __name__ == "__main__":
    main()
