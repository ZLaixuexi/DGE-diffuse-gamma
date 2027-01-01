#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""Extract published cosmic-ray spectrum tables from arXiv LaTeX sources.

Sources (tables are in the arXiv source tarballs, not in separate data files):
  1) LHAASO proton spectrum: arXiv:2505.14447, Science Bulletin 70 (2025)
     4173-4180, Table `table:protonSpectrumText` in main.tex.
  2) LHAASO helium spectrum (and the iterated proton table used to derive it):
     arXiv:2511.05013, Table `tab:helium`, `tab:proton` in supplement.tex.
  3) DAMPE p, He, C, O, Fe spectra: arXiv:2511.05409, Nature 653 (2026) 52-55,
     Tables `Table:{p,He,C,O,Fe}_flux_ek` in main.tex.

Usage:
    python3 scripts/extract_cr_spectrum_tables.py \
        --proton-tex /path/to/2505.14447/main.tex \
        --helium-tex /path/to/2511.05013/supplement.tex \
        --dampe-tex  /path/to/2511.05409/main.tex

Outputs (data/):
    lhaaso_proton_spectrum_2025.csv
    lhaaso_proton_iterated_spectrum_2025.csv
    lhaaso_helium_spectrum_2025.csv
    dampe_elemental_spectra_2026.csv

Units:
  * LHAASO: E in PeV bin edges 10^loglo .. 10^loghi; flux dN/dE in
    PeV^-1 m^-2 s^-1 sr^-1; derived E^2dN/dE in GeV m^-2 s^-1 sr^-1 via
    E^2dN/dE = flux * E_PeV^2 * 1e6.
  * DAMPE: E_t bin edges in GeV (total kinetic energy); flux dN/dE in
    GeV^-1 m^-2 s^-1 sr^-1; total energy E_tot = E_t + A m_p used for
    E^2dN/dE = flux * E_tot^2.
"""
import argparse
import re
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
DATA = ROOT / "data"
M_P_GEV = 0.938272


def parse_lhaaso_table(path, label):
    s = Path(path).read_text()
    idx = s.index("\\label{" + label + "}")
    start = s.rfind("\\begin{table", 0, idx)
    end = s.index("\\end{table", idx)
    body = s[start:end]
    body = body[body.index("\\begin{tabular}"):body.index("\\end{tabular}")]
    rows = []
    for raw in body.split("\\\\"):
        if "\\pm" not in raw:
            continue
        line = " ".join(raw.replace("\n", " ").replace("$", "").split())
        cells = line.split("&")
        m0 = re.search(
            r"([-−+]?\s*\d+(?:\.\d+)?)\s*(?:--|\\sim|~)\s*"
            r"([-−+]?\s*\d+(?:\.\d+)?)", cells[0])
        if not m0:
            continue
        loglo = float(m0.group(1).replace("−", "-").replace(" ", ""))
        loghi = float(m0.group(2).replace("−", "-").replace(" ", ""))
        fluxes = []
        for c in cells[1:]:
            m = re.search(
                r"\(\s*([0-9.]+)\s*\\pm\s*([0-9.]+)\s*\\pm\s*([0-9.]+)\s*\)"
                r"\s*\\times\s*10\^\{?([-−]?\d+)\}?", c)
            if m:
                val, st, sy, ex = m.groups()
                ex = int(ex.replace("−", "-"))
                fluxes.append((float(val) * 10**ex,
                               float(st) * 10**ex,
                               float(sy) * 10**ex))
        if len(fluxes) == 3:
            rows.append((loglo, loghi, fluxes))
    return rows


def write_lhaaso_csv(path, rows, prov):
    E_lo = 10.0 ** np.array([r[0] for r in rows])
    E_hi = 10.0 ** np.array([r[1] for r in rows])
    E_c = np.sqrt(E_lo * E_hi)                       # PeV
    E_c_gev = E_c * 1e6
    # columns: QGSJET, EPOS, SIBYLL
    fl = np.array([[r[2][i][0] for r in rows] for i in range(3)]).T
    st = np.array([[r[2][i][1] for r in rows] for i in range(3)]).T
    sy = np.array([[r[2][i][2] for r in rows] for i in range(3)]).T
    conv = E_c ** 2 * 1e6                            # PeV^-1 -> GeV f0
    e2 = fl[:, 1] * conv
    e2_st = st[:, 1] * conv
    e2_sy = sy[:, 1] * conv
    cols = [E_lo, E_hi, E_c, E_c_gev,
            fl[:, 0], st[:, 0], sy[:, 0],
            fl[:, 1], st[:, 1], sy[:, 1],
            fl[:, 2], st[:, 2], sy[:, 2],
            e2, e2_st, e2_sy]
    header = ("E_lo_PeV,E_hi_PeV,E_center_PeV,E_center_GeV,"
              "flux_QGSJET,stat_QGSJET,syst_QGSJET,"
              "flux_EPOS,stat_EPOS,syst_EPOS,"
              "flux_SIBYLL,stat_SIBYLL,syst_SIBYLL,"
              "E2dNdE_EPOS_GeV_m2_s_sr,E2dNdE_stat_EPOS,E2dNdE_syst_EPOS")
    with open(path, "w") as f:
        for line in prov:
            f.write("# " + line + "\n")
        f.write("# flux and stat/syst columns: dN/dE in PeV^-1 m^-2 s^-1 sr^-1\n")
        f.write("# E2dNdE_EPOS columns: E^2 dN/dE in GeV m^-2 s^-1 sr^-1\n")
        f.write(header + "\n")
        np.savetxt(f, np.column_stack(cols), delimiter=",", fmt="%.6e")


def parse_dampe_table(path, label):
    s = Path(path).read_text()
    idx = s.index("\\label{" + label + "}")
    start = s.rfind("\\begin{table", 0, idx)
    end = s.index("\\end{table", idx)
    body = s[start:end]
    body = body[body.index("\\begin{tabular}"):body.index("\\end{tabular}")]
    rows = []
    for raw in body.split("\\\\"):
        if "\\pm" not in raw:
            continue
        line = " ".join(raw.replace("\n", " ").replace("$", "").split())
        cells = line.split("&")
        if len(cells) < 2:
            continue
        nums = re.findall(r"[-−]?\d+(?:\.\d+)?", cells[0])
        if len(nums) < 2:
            continue
        elo, ehi = float(nums[0]), float(nums[1])
        m = re.search(
            r"\(\s*([0-9.]+)\s*\\pm\s*([0-9.]+)\s*\\pm\s*([0-9.]+)\s*"
            r"\\pm\s*([0-9.]+)\s*\)\s*\\times\s*10\^\{?([-−]?\d+)\}?",
            cells[1])
        if not m:
            continue
        val, st, sa, sh, ex = m.groups()
        ex = int(ex.replace("−", "-"))
        rows.append((elo, ehi, float(val) * 10**ex, float(st) * 10**ex,
                     float(sa) * 10**ex, float(sh) * 10**ex))
    return rows


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--proton-tex", required=True)
    ap.add_argument("--helium-tex", required=True)
    ap.add_argument("--dampe-tex", required=True)
    args = ap.parse_args()

    DATA.mkdir(exist_ok=True)

    p_rows = parse_lhaaso_table(args.proton_tex, "table:protonSpectrumText")
    write_lhaaso_csv(
        DATA / "lhaaso_proton_spectrum_2025.csv", p_rows,
        ["LHAASO proton spectrum, arXiv:2505.14447, Science Bulletin 70 (2025) 4173-4180",
         "Table table:protonSpectrumText (EPOS-LHC column is the default)"])

    pi_rows = parse_lhaaso_table(args.helium_tex, "tab:proton")
    write_lhaaso_csv(
        DATA / "lhaaso_proton_iterated_spectrum_2025.csv", pi_rows,
        ["LHAASO iterated proton spectrum from arXiv:2511.05013 (helium paper),",
         "Table tab:proton (the proton spectrum used to derive He = Light - p)"])

    he_rows = parse_lhaaso_table(args.helium_tex, "tab:helium")
    write_lhaaso_csv(
        DATA / "lhaaso_helium_spectrum_2025.csv", he_rows,
        ["LHAASO helium spectrum, arXiv:2511.05013, PRL 136, 121001",
         "Table tab:helium (EPOS-LHC column is the default)"])

    dampe_species = [("p", 1, "Table:p_flux_ek"),
                     ("He", 4, "Table:He_flux_ek"),
                     ("C", 12, "Table:C_flux_ek"),
                     ("O", 16, "Table:O_flux_ek"),
                     ("Fe", 56, "Table:Fe_flux_ek")]
    out = []
    for name, A, label in dampe_species:
        rows = parse_dampe_table(args.dampe_tex, label)
        for elo, ehi, f, st, sa, sh in rows:
            Ec = np.sqrt(elo * ehi)
            Etot = Ec + A * M_P_GEV
            e2 = f * Etot**2
            out.append((name, A, elo, ehi, Ec, Etot, f, st, sa, sh,
                        e2, st * Etot**2, sa * Etot**2, sh * Etot**2))
    header = ("species,A,E_t_lo_GeV,E_t_hi_GeV,E_t_center_GeV,E_total_GeV,"
              "flux_GeV_inv_m2_s_sr,stat,syst_ana,syst_had,"
              "E2dNdE_GeV_m2_s_sr,E2dNdE_stat,E2dNdE_syst_ana,"
              "E2dNdE_syst_had")
    with open(DATA / "dampe_elemental_spectra_2026.csv", "w") as f:
        f.write("# DAMPE p, He, C, O, Fe spectra, arXiv:2511.05409, "
                "Nature 653 (2026) 52-55\n")
        f.write("# E_t = total kinetic energy per nucleus (GeV); "
                "E_total = E_t + A*m_p\n")
        f.write("# flux: dN/dE in GeV^-1 m^-2 s^-1 sr^-1; "
                "E2dNdE: E_total^2 * flux in GeV m^-2 s^-1 sr^-1\n")
        f.write(header + "\n")
        for row in out:
            f.write(",".join([row[0], str(row[1])] +
                             [f"{v:.6e}" for v in row[2:]]) + "\n")

    print(f"proton rows: {len(p_rows)}")
    print(f"iterated proton rows: {len(pi_rows)}")
    print(f"helium rows: {len(he_rows)}")
    print(f"dampe rows: {len(out)}")
    print("wrote data/lhaaso_proton_spectrum_2025.csv")
    print("wrote data/lhaaso_proton_iterated_spectrum_2025.csv")
    print("wrote data/lhaaso_helium_spectrum_2025.csv")
    print("wrote data/dampe_elemental_spectra_2026.csv")


if __name__ == "__main__":
    main()
