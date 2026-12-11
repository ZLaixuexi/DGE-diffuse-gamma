#!/usr/bin/env python3
"""Plot the Söding et al. (2023) analytic gas distribution (prior profile, g=0).

Same layout/style as plot_gsf_proton.py:
  - left panel: midplane number density n(r, z=0) vs galactocentric radius
  - right panel: vertical profile n(r=R_sun, z) at the solar radius
HI and H2 use the parameters of ism气体模型.pdf, Eq. (2)-(4).
"""
import numpy as np
import matplotlib as mpl
mpl.use("Agg")
import matplotlib.pyplot as plt
import matplotlib.patheffects as pe
from matplotlib.ticker import LogLocator, LogFormatterMathtext, MultipleLocator

# --- gas model parameters (Söding et al. 2023, prior profile) ---------------
R_SUN_KPC = 8.15
A_HI = 0.778                      # cm^-3
A_H2 = 0.376                      # cm^-3

ZH_HI0_PC = 150.0
ZH_HI_R_BREAK_KPC = 5.0
ZH_HI_R_SCALE_KPC = 9.8
RAD_SCALE_HI_KPC = 3.15
RAD_CUT_HI_KPC = 7.0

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


# --- style -----------------------------------------------------------------
ink = "#191919"
ink2 = "#666666"
grid = "#e7e7e7"
axis_c = "#c2c2c2"
hi_c = "#257de0"
h2_c = "#f47230"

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
    1, 2, figsize=(11.0, 4.8), dpi=200, sharey=True,
    layout="constrained", gridspec_kw=dict(wspace=0.06),
)

# --- left: midplane radial profile ----------------------------------------
r = np.linspace(0, 20, 1000)
axl.plot(r, n_HI(r, 0.0), color=hi_c, lw=2.2, solid_capstyle="round",
         label="HI", zorder=3)
axl.plot(r, n_H2(r, 0.0), color=h2_c, lw=2.2, solid_capstyle="round",
         label=r"H$_2$ (molecules)", zorder=3)
axl.axvline(R_SUN_KPC, color="#9a9a9a", lw=1.2, ls=(0, (4, 3)), zorder=1)
axl.annotate(r"$R_\odot$", xy=(R_SUN_KPC, 0.025), xytext=(4, 4),
             textcoords="offset points", fontsize=9.5, color=ink2)
axl.set_xlim(0, 20)
axl.set_xlabel(r"Galactocentric radius  $r$  [kpc]")
axl.set_ylabel(r"Number density  $n$  [cm$^{-3}$]")
axl.set_title("midplane  $n(r,\,z=0)$", fontsize=11.5, color=ink, pad=8)
axl.xaxis.set_major_locator(MultipleLocator(5))
axl.xaxis.set_minor_locator(MultipleLocator(1))

# --- right: vertical profile at the solar radius ---------------------------
z = np.linspace(0, 1.0, 1000)
axr.plot(z, n_HI(R_SUN_KPC, z), color=hi_c, lw=2.2, solid_capstyle="round",
         label="HI", zorder=3)
axr.plot(z, n_H2(R_SUN_KPC, z), color=h2_c, lw=2.2, solid_capstyle="round",
         label=r"H$_2$ (molecules)", zorder=3)
axr.set_xlim(0, 1.0)
axr.set_xlabel(r"Height above the plane  $|z|$  [kpc]")
axr.set_title(r"vertical  $n(r=R_\odot,\, z)$", fontsize=11.5, color=ink,
              pad=8)
axr.xaxis.set_major_locator(MultipleLocator(0.2))
axr.xaxis.set_minor_locator(MultipleLocator(0.05))

# --- shared y / ticks / grid ----------------------------------------------
axl.set_yscale("log")
axl.set_ylim(1e-9, 3.0)
axl.yaxis.set_major_locator(LogLocator(base=10, numticks=12))
axl.yaxis.set_minor_locator(LogLocator(base=10, subs=np.arange(2, 10) * 0.1,
                                       numticks=100))
axl.yaxis.set_major_formatter(LogFormatterMathtext(base=10))

for ax in (axl, axr):
    ax.grid(which="major", color=grid, lw=0.7)
    ax.tick_params(which="both", direction="out", length=3.5, width=0.8,
                   top=True, right=True)
    ax.tick_params(which="minor", length=2, width=0.6)
    ax.spines["top"].set_visible(True)
    ax.spines["right"].set_visible(True)

# --- direct labels (identity never carried by color alone) -----------------
labels = [
    (axl, 1.0, n_HI(1.0, 0.0), "HI", (4, 8)),
    (axl, 1.0, n_H2(1.0, 0.0), r"H$_2$", (4, -16)),
    (axr, 0.22, n_HI(R_SUN_KPC, 0.22), "HI", (4, 8)),
    (axr, 0.11, n_H2(R_SUN_KPC, 0.11), r"H$_2$", (4, -16)),
]
for ax, x, y, text, off in labels:
    ax.annotate(text, xy=(x, y), xytext=off, textcoords="offset points",
                fontsize=9.5, color=ink, fontweight="bold", va="bottom",
                ha="left",
                path_effects=[pe.withStroke(linewidth=2.5,
                                            foreground="white")], zorder=5)

# one legend is enough for both panels (same two series)
leg = axl.legend(loc="lower left", frameon=True, framealpha=1.0,
                 edgecolor="#d0d0d0", fontsize=9.5, borderpad=0.6,
                 labelspacing=0.35)
leg.get_frame().set_linewidth(0.8)

fig.suptitle("gas distribution", fontsize=13.5, color=ink)
fig.savefig("gas_distribution.png", dpi=200)
fig.savefig("gas_distribution.pdf")
print("wrote gas_distribution.png / gas_distribution.pdf")
for rr in (0.0, 4.0, 8.15, 12.0, 20.0):
    print(f"r={rr:5.2f} kpc (z=0): n_HI={n_HI(rr,0.0):.4g}  "
          f"n_H2={n_H2(rr,0.0):.4g}")
