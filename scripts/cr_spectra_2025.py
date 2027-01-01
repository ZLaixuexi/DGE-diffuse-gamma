#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""Updated proton / helium cosmic-ray spectra (LHAASO 2025 + DAMPE 2026).

The baseline parameterisation of Lv et al., ApJ 979, 225 (2025) is kept for
all species and for energies below the direct measurements.  For proton and
helium the measured fluxes replace it from ~50-80 GeV upward:

  * DAMPE p / He (arXiv:2511.05409, Nature 653, 52-55 (2026)) below ~130 TeV
  * LHAASO p (arXiv:2505.14447, Science Bulletin 70, 4173 (2025))
    and He (arXiv:2511.05013, PRL 136, 121001) above ~0.18 PeV, EPOS-LHC
    columns

Construction (in total energy E, units GeV):
  - anchors: DAMPE points with E_total < 1.5e5 GeV, then all LHAASO points;
  - piecewise log-log linear interpolation between anchors;
  - below the first anchor the Lv 2025 spectrum is rescaled smoothly from 1
    at 10 GeV to the measured value at the first DAMPE point;
  - above the last LHAASO point (12.6/13 PeV) the last three points define a
    power-law extrapolation (log f0 vs log E slope).

f0(E) = E^2 dN/dE in [GeV m^-2 s^-1 sr^-1].
"""
from pathlib import Path
import numpy as np

ROOT = Path(__file__).resolve().parents[1]
DATA = ROOT / "data"
SPECIES = ("proton", "helium")

_cache = {}


def _read_csv(path):
    lines = Path(path).read_text().splitlines()
    n_com = sum(1 for ln in lines if ln.startswith("#"))
    header = lines[n_com].split(",")
    return np.genfromtxt(path, delimiter=",", names=header,
                         skip_header=n_com + 1, dtype=None, encoding="ascii")


def _load_lhaaso(fname):
    return _read_csv(DATA / fname)


def _load_dampe():
    return _read_csv(DATA / "dampe_elemental_spectra_2026.csv")


def _anchors(species):
    if species in _cache:
        return _cache[species]
    if species == "proton":
        lha = _load_lhaaso("lhaaso_proton_spectrum_2025.csv")
        name = "p"
    elif species == "helium":
        lha = _load_lhaaso("lhaaso_helium_spectrum_2025.csv")
        name = "He"
    else:
        raise ValueError(species)

    dam = _load_dampe()
    sel = (dam["species"] == name) & (dam["E_total_GeV"] < 1.5e5)
    dE = dam["E_total_GeV"][sel].astype(float)
    dF = dam["E2dNdE_GeV_m2_s_sr"][sel].astype(float)
    lE = lha["E_center_GeV"].astype(float)
    lF = lha["E2dNdE_EPOS_GeV_m2_s_sr"].astype(float)

    E = np.concatenate([dE, lE])
    F = np.concatenate([dF, lF])
    order = np.argsort(E)
    E, F = E[order], F[order]
    ok = (E > 0) & (F > 0)
    E, F = E[ok], F[ok]

    # power-law slope of the last three LHAASO points in log(f0) vs log(E)
    s_tail = np.polyfit(np.log10(E[-3:]), np.log10(F[-3:]), 1)[0]

    # low-energy matching factor against Lv 2025 at the first anchor
    from calc_diffuse_gamma_gsf_ism import gsf_spectrum
    E_first, F_first = E[0], F[0]
    lv_first = gsf_spectrum(species, np.array([E_first]))[0]
    ratio = F_first / lv_first
    d = dict(E=E, F=F, E_first=E_first, F_first=F_first,
             ratio=ratio, s_tail=s_tail)
    _cache[species] = d
    return d


def lhaaso2025_f0(species, x_gev):
    """E^2 dN/dE [GeV m^-2 s^-1 sr^-1] for proton/helium (updated spectra)."""
    if species not in SPECIES:
        raise ValueError("lhaaso2025_f0 only defined for proton/helium")
    x = np.asarray(x_gev, dtype=float)
    shape = x.shape
    xx = x.ravel()

    from calc_diffuse_gamma_gsf_ism import gsf_spectrum, GSF_MASS, M_P_GEV
    lv = gsf_spectrum(species, xx)

    d = _anchors(species)
    E_a, F_a = d["E"], d["F"]
    logE_a, logF_a = np.log10(E_a), np.log10(F_a)
    s_tail = d["s_tail"]

    out = np.zeros_like(xx)
    logx = np.log10(np.maximum(xx, 1e-300))

    # region 1: below first DAMPE anchor -> Lv with smooth normalization ramp
    m1 = xx < E_a[0]
    if np.any(m1):
        E0 = 10.0
        frac = np.clip((logx[m1] - np.log10(E0)) /
                       (np.log10(E_a[0]) - np.log10(E0)), 0.0, 1.0)
        factor = 10.0 ** (np.log10(d["ratio"]) * frac)
        out[m1] = lv[m1] * factor

    # region 2: between anchors -> log-log linear interpolation
    m2 = (xx >= E_a[0]) & (xx <= E_a[-1])
    if np.any(m2):
        out[m2] = 10.0 ** np.interp(logx[m2], logE_a, logF_a)

    # region 3: above last LHAASO point -> power-law extrapolation
    m3 = xx > E_a[-1]
    if np.any(m3):
        out[m3] = F_a[-1] * (xx[m3] / E_a[-1]) ** s_tail

    # same kinematic threshold as the Lv parameterisation
    m_cut = GSF_MASS[species] * M_P_GEV
    out[xx <= m_cut] = 0.0
    return out.reshape(shape)


if __name__ == "__main__":
    for sp in SPECIES:
        d = _anchors(sp)
        print(f"{sp}: anchors={len(d['E'])}, first={d['E_first']:.3g} GeV, "
              f"ratio_to_Lv={d['ratio']:.3f}, tail_slope(f0)={d['s_tail']:.2f}")
        for e in (1e2, 1e3, 1e5, 1e6, 1e7, 1e8):
            print(f"  E={e:.0e} GeV: f0={lhaaso2025_f0(sp, e):.3e}")
