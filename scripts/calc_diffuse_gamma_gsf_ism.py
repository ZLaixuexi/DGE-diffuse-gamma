#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
用 plot_spectrum.c 中的 GSF 宇宙线谱替换 ism_gamma_ref 里的质子谱，
结合 ISM 气体模型（可用 --gas 选择 Söding+2023 先验剖面或 GALPROP 解析模型），
并乘以吸收模型 absorption_map.fits 的光子存活概率 e^{-tau}，
计算 p-p 弥散伽马谱。

气体模型选择
------------
--gas soding  ：Söding+2023 (arXiv:2309.14075, ism气体模型.pdf) 式 (2)-(4) 的
                轴对称先验剖面（g=0），按太阳处面密度归一到 N_HI=5e20、
                N_H2=1e20 cm^-2。默认。
--gas galprop ：GALPROP v54/v56 源码 nH.cc 的解析 3D 气体模型
                nHI(R,z) + 2 nH2(R,z) + nHII(R,z)（R_sun=8.5 kpc，X_CO=1.9e20，
                kpc2cm=3.08568e21，与 nH.cc 完全一致）；--no-hii 可去掉 HII。
                输出文件自动加后缀 _galprop / _galprop_nohii。
--ecut-pev X  ：对所有 GSF 成分加 exp(-E_p/E_c)，E_c = X PeV（唯象截断），
                输出后缀再加 _ecutXpev。注意：GSF 原始谱含一个延伸到 ~EeV
                的硬成分（质子/氦公式第 4 项），因此 PeV 处没有明显膝；要复现
                参考图的膝需要这个截断或改用带 PeV 截断的 local CR 谱。

物理设置
--------
* 宇宙线：GSF 模型给出的 5 组能谱（Proton / Helium / CNO / MgAlSi / Iron），
  原函数形如 E^2 dN/dE [GeV m^-2 s^-1 sr^-1]。取其 dN/dE：
      J_i(E) = f_i(E) / E^2 * 1e-4   [cm^-2 s^-1 sr^-1 GeV^-1]
  这与参考脚本 get_cosmic_ray_flux 的量级一致（100 GeV-100 TeV 内比值约 1）。
* 截面：aafragpy 2.0.4 的 AAfrag 微分截面 dsigma/dE_gamma [mb/GeV]，
  X-p 组合（CNO 用 C-p，MgAlSi 用 Al-p）。靶为 ISM 中的氢核。
* 气体模型（PDF 式 (2)-(4)，取 g=0 的平均先验剖面）：
      P_z   = exp(-|z| / z_h)
      P_rad = exp((R_cut - R) / R_scale)  (R > R_cut)，否则 1
      n = A P_z P_rad
  HI: z_h = 150 pc exp((R - R_sun)/9.8 kpc) (R>5 kpc)，R_scale=3.15 kpc, R_cut=7 kpc
  H2: z_h = 50 pc, R_scale=1.0 kpc, R_cut=8 kpc
  幅度 A 由太阳处观测到的气体面密度归一（含 He 修正 1.4）。注意 R_sun 已落在
  径向截断之外（HI: 7 kpc, H2: 8 kpc），归一化要计入 P_rad(R_sun)：
      Sigma_HI(R_sun) ~ 5.6 Msun/pc^2 -> N_HI(R_sun) = 5e20 cm^-2 -> A_HI = 0.778 cm^-3
      Sigma_H2(R_sun) ~ 2.2 Msun/pc^2 -> N_H2(R_sun) = 1e20 cm^-2 -> A_H2 = 0.376 cm^-3
  靶氢核密度 n_H = n_HI + 2 n_H2。
* 吸收：吸收模型 /share02/users/z/zhanglei/work/absorbed/absorb_github/
  absorption_map.fits，4D 立方体 e^{-tau}(l, b, d, E)：
      l: 0-360 deg, step 2 (181)
      b: -15..15 deg, step 0.5 (61)
      d: 0-25 kpc, step 0.5 (51)
      E: 0.1-1e7 TeV, log, 81 points
  d=0 的切片在原文件中全部为 NaN（C 程序未输出），这里按 e^{-tau}=1 处理。
  |b| > 15 deg 没有数据，用最近的 b=+-15 deg 值近似（该模型由 CMB 吸收主导，
  在 |b|<=15 内几乎不随 b 变化）。

计算
----
另外把用户给的 Inner / Outer Galaxy 参考模型
      E^2 dN/dE = phi0 * E^2 * (E/E0)^alpha,  E in TeV
（Inner: phi0=1.00e-14, alpha=-2.99, E0=50；Outer: phi0=0.44e-14）
作为独立参考曲线写入 CSV（E2_model_inner / E2_model_outer）并画在同一张图上。
图中的黑色圆点/灰色方点分别是 DGE_1year.txt / DGE_10year.txt 的灵敏度数据
（E [TeV], E^2 dN/dE [TeV cm^-2 s^-1 sr^-1]，直接读取工作目录下的同名文件）。

同时按天区给出本计算自己的 Inner / Outer Galaxy 谱（与 DGE 分析区域一致）：
      Inner: 10° <= l <= 125°  （LHAASO DGE 论文用 15° <= l <= 125°）
      Outer: 125° < l <= 235°
两者都先在 |b| <= 5 deg 的银道面内按立体角平均（另存全天平均列）。
输出 E2_inner_plane_* / E2_outer_plane_* / E2_inner_sky_* / E2_outer_sky_*，
并单独画一张 diffuse_gamma_inner_outer_gsf_ism.png。

均匀宇宙线假设（各方向都用本地 GSF 谱）。单位靶核的伽马产生率
      xi(E_gamma) = sum_i \int J_i(E_p) dsigma_i/dE_gamma (E_p, E_gamma) dE_p
                  [s^-1 sr^-1 GeV^-1 per H atom]
沿视线积分，并把距离 s 处的发射按 e^{-tau}(l,b,s,E) 衰减：
      I(E_gamma, l, b) = xi(E_gamma) \int n_H(s) e^{-tau}(l,b,s,E) ds
                       [cm^-2 s^-1 sr^-1 GeV^-1]
数值上把视线分成 0.5 kpc 的 51 个 bin（0-25 kpc，外加 25-30 kpc 一个 bin），
先算每 bin 的气体柱密度，再用吸收立方体在 bin 中点处的 e^{-tau} 加权。

输出
----
diffuse_gamma_spectrum_gsf_ism.csv / .png / .pdf
（E^2 dN/dE 单位 TeV cm^-2 s^-1 sr^-1，与 DGE_sensitivity 中的量纲一致）

依赖：numpy, scipy, matplotlib, aafragpy==2.0.4, astropy（均在 ./pylibs）
运行：PYTHONPATH=./pylibs <python3.11> calc_diffuse_gamma_gsf_ism.py
"""

import os
import warnings

import numpy as np

warnings.filterwarnings("ignore")
import aafragpy

# ---------------------------------------------------------------------------
# 常数
# ---------------------------------------------------------------------------
PC_CM = 3.08567758e18
KPC_CM = PC_CM * 1.0e3
M_SUN_G = 1.989e33
M_P_G = 1.6726219e-24
M_P_GEV = 0.938272

R_SUN_KPC = 8.15          # 太阳银心距
Z_SUN_KPC = 0.0           # 太阳离银道面高度（忽略 27 pc 的微小影响）
D_MAX_KPC = 30.0          # 视线积分上限（PDF 的重建网格 r_max = 28 kpc）

# 气体幅度（cm^-3），由太阳处观测面密度归一（见文件头说明）
A_HI = 0.778              # HI 幅度（R_sun 处 P_rad=0.694 -> 本地 N_HI=5e20）
A_H2 = 0.376              # H2 幅度（R_sun 处 P_rad=0.861 -> 本地 N_H2=1e20）

# HI 剖面参数（PDF 2.2 节）
ZH_HI0_PC = 150.0
ZH_HI_R_BREAK_KPC = 5.0
ZH_HI_R_SCALE_KPC = 9.8
RAD_SCALE_HI_KPC = 3.15
RAD_CUT_HI_KPC = 7.0

# H2 剖面参数
ZH_H2_PC = 50.0
RAD_SCALE_H2_KPC = 1.0
RAD_CUT_H2_KPC = 8.0

# 吸收立方体
ABS_FITS = "/share02/users/z/zhanglei/work/absorbed/absorb_github/absorption_map.fits"

# GSF 能谱：各成分 sqrt 项中最大的核质量数，用于屏蔽阈值以下点
GSF_MASS = {"proton": 1.0, "helium": 4.0, "cno": 16.0, "mgalsi": 28.0, "iron": 56.0}
GSF_TARGET = {"proton": "p-p", "helium": "He-p", "cno": "C-p",
              "mgalsi": "Al-p", "iron": "Fe-p"}


# ---------------------------------------------------------------------------
# GSF 能谱（直接照抄 plot_spectrum.c，x 为 GeV，返回 E^2 dN/dE [GeV m^-2 s^-1 sr^-1]）
# ---------------------------------------------------------------------------
def gsf_spectrum(species, x_gev, cr_model="lv2025"):
    """E^2 dN/dE [GeV m^-2 s^-1 sr^-1].

    cr_model="lv2025"     : five-component parameterisation of Lv et al.,
                            ApJ 979, 225 (2025) (historically "GSF" here).
    cr_model="lhaaso2025" : proton/helium replaced by LHAASO 2025 + DAMPE
                            2026 measurements (see cr_spectra_2025.py);
                            heavier species still use the Lv 2025 curves.
    """
    if cr_model not in ("lv2025", "lhaaso2025"):
        raise ValueError(cr_model)
    x = np.asarray(x_gev, dtype=float)
    if cr_model == "lhaaso2025" and species in ("proton", "helium"):
        from cr_spectra_2025 import lhaaso2025_f0
        return lhaaso2025_f0(species, x)
    out = np.zeros_like(x)
    m_cut = GSF_MASS[species] * M_P_GEV
    ok = x > m_cut
    xx = x[ok]

    if species == "proton":
        out[ok] = xx**2 * (
            4.5e-5 * (xx / 1000.) ** -2.90 * np.exp(-xx / (1 * 3e4))
            + 2.8e-5 * (xx / 1000.) ** -2.45 * np.exp(-xx / (1 * 4.8e6))
            + 2.3e-4 * (xx / 1000.) ** -2.77 * np.exp(-xx / (1 * 3.6e4))
            * np.exp(-18.4 / (np.sqrt(xx**2 - (1 * M_P_GEV)**2) / (1 * 4)) ** 0.33)
            + 8.0e-19 * (xx / 100e6) ** -2.67 * np.exp(-xx / (1 * 1e9))
            / np.cosh((1 * 19e6) / xx)
        )
    elif species == "helium":
        out[ok] = xx**2 * (
            4.4e-5 * (xx / 1000.) ** -2.81 * np.exp(-xx / (2 * 3e4))
            + 2.1e-5 * (xx / 1000.) ** -2.45 * np.exp(-xx / (2 * 4.8e6))
            + 1.5e-4 * (xx / 1000.) ** -2.45 * np.exp(-xx / (2 * 3.6e4))
            * np.exp(-18.4 / (np.sqrt(xx**2 - (4 * M_P_GEV)**2) / (2 * 4)) ** 0.33)
            + 8.5e-19 * (xx / 100e6) ** -2.67 * np.exp(-xx / (2 * 1e9))
            / np.cosh((2 * 19e6) / xx)
        )
    elif species == "cno":
        out[ok] = xx**2 * (
            1.1e-5 * (xx / 1000.) ** -2.77 * np.exp(-xx / (6 * 3e4))
            + 2.1e-5 * (xx / 1000.) ** -2.77 * np.exp(-xx / (8 * 3e4))
            + 2.4e-6 * (xx / 1000.) ** -2.45 * np.exp(-xx / (6 * 4.8e6))
            + 3.1e-6 * (xx / 1000.) ** -2.45 * np.exp(-xx / (8 * 4.8e6))
            + 3.2e-5 * (xx / 1000.) ** -2.45 * np.exp(-xx / (6 * 3.6e4))
            * np.exp(-18.4 / (np.sqrt(xx**2 - (12 * M_P_GEV)**2) / (6 * 4)) ** 0.33)
            + 4.5e-5 * (xx / 1000.) ** -2.45 * np.exp(-xx / (8 * 3.6e4))
            * np.exp(-18.4 / (np.sqrt(xx**2 - (16 * M_P_GEV)**2) / (8 * 4)) ** 0.33)
        )
    elif species == "mgalsi":
        out[ok] = xx**2 * (
            5.0e-6 * (xx / 1000.) ** -2.75 * np.exp(-xx / (10 * 3e4))
            + 8.3e-6 * (xx / 1000.) ** -2.75 * np.exp(-xx / (12 * 3e4))
            + 9.4e-6 * (xx / 1000.) ** -2.75 * np.exp(-xx / (14 * 3e4))
            + 6.0e-7 * (xx / 1000.) ** -2.45 * np.exp(-xx / (10 * 4.8e6))
            + 7.8e-7 * (xx / 1000.) ** -2.45 * np.exp(-xx / (12 * 4.8e6))
            + 8.3e-7 * (xx / 1000.) ** -2.45 * np.exp(-xx / (14 * 4.8e6))
            + 1.5e-5 * (xx / 1000.) ** -2.45 * np.exp(-xx / (10 * 3.6e4))
            * np.exp(-18.4 / (np.sqrt(xx**2 - (20 * M_P_GEV)**2) / (10 * 4)) ** 0.33)
            + 1.7e-5 * (xx / 1000.) ** -2.45 * np.exp(-xx / (12 * 3.6e4))
            * np.exp(-18.4 / (np.sqrt(xx**2 - (24 * M_P_GEV)**2) / (12 * 4)) ** 0.33)
            + 2.0e-5 * (xx / 1000.) ** -2.45 * np.exp(-xx / (14 * 3.6e4))
            * np.exp(-18.4 / (np.sqrt(xx**2 - (28 * M_P_GEV)**2) / (14 * 4)) ** 0.33)
        )
    elif species == "iron":
        out[ok] = xx**2 * (
            2.9e-5 * (xx / 1000.) ** -2.75 * np.exp(-xx / (26 * 3e4))
            + 1.6e-6 * (xx / 1000.) ** -2.38 * np.exp(-xx / (26 * 4.8e6))
            + 1.8e-5 * (xx / 1000.) ** -2.45 * np.exp(-xx / (26 * 3.6e4))
            * np.exp(-18.4 / (np.sqrt(xx**2 - (56 * M_P_GEV)**2) / (26 * 4)) ** 0.33)
        )
    else:
        raise ValueError(species)
    return out


def gsf_j(species, e_gev, cr_model="lv2025"):
    """GSF 微分通量 J = E^2dN/dE / E^2，GeV m^-2 -> cm^-2，并取 E<10 GeV 为 0。"""
    j = gsf_spectrum(species, e_gev, cr_model) / e_gev**2 * 1e-4
    j[e_gev < 10.0] = 0.0
    return j


# ---------------------------------------------------------------------------
# 参考弥散伽马模型（用户提供）
#   E^2 dN/dE = phi0 * E^2 * (E/E0)^alpha,  E in TeV
# ---------------------------------------------------------------------------
DIFFUSE_MODELS = {
    "Inner Galaxy": {"phi0": 1.00e-14, "alpha": -2.99, "E0": 50.0},
    "Outer Galaxy": {"phi0": 0.44e-14, "alpha": -2.99, "E0": 50.0},
}


def diffuse_model(e_tev, phi0, alpha, E0=50.0):
    """E^2 dN/dE = phi0 * E^2 * (E/E0)^alpha（E、E0 单位 TeV）。"""
    return phi0 * e_tev**2 * (e_tev / E0) ** alpha


# DGE 灵敏度数据（E[TeV], E^2 dN/dE [TeV cm^-2 s^-1 sr^-1]）
# 用本工作目录下的版本（不是 DGE_sensitivity/ 里的旧副本）
_HERE = os.path.dirname(os.path.abspath(__file__))
DGE_FILES = {
    "DGE 1 year": os.path.join(_HERE, "DGE_1year.txt"),
    "DGE 10 years": os.path.join(_HERE, "DGE_10year.txt"),
}
DGE_STYLES = {
    "DGE 1 year": dict(marker="o", color="black", ls="--", lw=1.1, ms=6),
    "DGE 10 years": dict(marker="s", color="0.35", ls="-", lw=1.1, ms=6),
}


# ---------------------------------------------------------------------------
# ISM 气体模型 (Söding+2023, Eq. 2-4, g=0)
# ---------------------------------------------------------------------------
def n_HI_cm3(r_kpc, z_cm):
    """HI 氢核数密度 [cm^-3]。r_kpc 为银心柱半径，z_cm 为离面高度。"""
    r = np.asarray(r_kpc, dtype=float)
    z = np.asarray(z_cm, dtype=float)
    growth = np.where(r > ZH_HI_R_BREAK_KPC,
                      np.exp((r - R_SUN_KPC) / ZH_HI_R_SCALE_KPC), 1.0)
    z_h = ZH_HI0_PC * PC_CM * growth
    p_rad = np.where(r > RAD_CUT_HI_KPC,
                     np.exp((RAD_CUT_HI_KPC - r) / RAD_SCALE_HI_KPC), 1.0)
    return A_HI * np.exp(-np.abs(z) / z_h) * p_rad


def n_H2_cm3(r_kpc, z_cm):
    """H2 分子数密度 [cm^-3]。"""
    r = np.asarray(r_kpc, dtype=float)
    z = np.asarray(z_cm, dtype=float)
    p_rad = np.where(r > RAD_CUT_H2_KPC,
                     np.exp((RAD_CUT_H2_KPC - r) / RAD_SCALE_H2_KPC), 1.0)
    return A_H2 * np.exp(-np.abs(z) / (ZH_H2_PC * PC_CM)) * p_rad


def n_H_cm3(r_kpc, z_cm):
    """靶氢核总数密度（HI + 2 H2）[cm^-3]。"""
    return n_HI_cm3(r_kpc, z_cm) + 2.0 * n_H2_cm3(r_kpc, z_cm)


# ---------------------------------------------------------------------------
# GALPROP 解析 3D 气体模型（逐行移植自 version_54/source/nH.cc）
#   nHI(R,z)、nH2(R,z)、nHII(R,z)，R 为银心柱半径、z 为离面高度，单位均为 kpc。
#   GALPROP 常数：Rsun=8.5 kpc, X_CO=1.9e20, kpc2cm=3.08568e21。
# ---------------------------------------------------------------------------
GALPROP_R_SUN_KPC = 8.5
GALPROP_X_CO = 1.9e20
GALPROP_KPC2CM = 3.08568e21

# nHI: Y(R) from Gordon & Burton (1976) Table 1
_G_HI_R = np.array([0.0, 2.0, 2.5, 3.0, 3.5, 4.0, 4.5, 5.0, 5.5, 6.0,
                    6.5, 7.0, 7.5, 8.0, 8.5, 9.0, 9.5, 10.0, 10.5, 11.0,
                    11.5, 12.0, 12.5, 13.0, 13.5, 14.0, 14.5, 15.0, 15.5, 16.0])
_G_HI_Y = np.array([.10, .13, .14, .16, .19, .25, .30, .33, .32, .31,
                    .30, .37, .38, .36, .32, .29, .38, .40, .25, .23,
                    .32, .36, .32, .25, .16, .10, .09, .08, .06, .00])
_G_HI_MID = 0.5 * (_G_HI_R[:-1] + _G_HI_R[1:])
_G_HI_KNOT_X = np.concatenate([[0.0], _G_HI_MID])
_G_HI_KNOT_Y = np.concatenate([[_G_HI_Y[0]], _G_HI_Y[:29]])

# nH2: Bronfman+1988 / Ferrière+2007 / Wouterloot+1990, Table from nH.cc
_G_H2_R = np.array([0.00, 0.10, 0.20, 0.30, 0.40, 0.50, 0.60, 0.70, 0.80,
                    0.90, 1.00, 1.10, 1.20, 1.30, 1.40, 1.50,
                    2.25, 2.75, 3.25, 3.75, 4.25, 4.75, 5.25, 5.75,
                    6.25, 6.75, 7.25, 7.75, 8.25, 8.75, 9.25, 9.75,
                    10.0, 11.0, 12.0, 13.0, 14.0, 15.0, 16.0, 17.0,
                    18.0, 19.0, 20.0, 21.0])
_G_H2_Y = np.array([43.7, 24.5, 10.7, 1.6, 1.4, 1.5, 1.1, 0.9, 0.8,
                    0.7, 0.6, 0.5, 0.4, 0.3, 0.2, 0.1,
                    1.5, 3.3, 5.8, 5.5, 8.4, 9.0, 9.6, 8.6,
                    9.1, 7.9, 9.2, 7.7, 5.0, 3.6, 4.8, 1.7,
                    0.4, 1.2, 1.0, 0.7, 0.3, 0.15, 0.09, 0.07,
                    0.05, 0.005, 0.008, 0.004])
_G_H2_Z0 = np.array([0.000, 0, 0, 0, 0, 0, 0, 0, 0,
                     0, 0, 0, 0, 0, 0, 0,
                     0.039, 0.036, 0.000, -.008, 0.001, -.010, -.001, -.004,
                     -.019, -.022, -.014, -.009, -.004, 0.013, -.004, -.020,
                     0, 0, 0, 0, 0, 0, 0, 0,
                     0, 0, 0, 0])
_G_H2_ZH = np.array([0.070, 0.070, 0.070, 0.070, 0.070, 0.070, 0.070, 0.070, 0.070,
                     0.070, 0.070, 0.070, 0.070, 0.070, 0.070, 0.070,
                     0.077, 0.080, 0.061, 0.065, 0.071, 0.072, 0.082, 0.083,
                     0.073, 0.063, 0.058, 0.072, 0.080, 0.066, 0.023, 0.147,
                     0.111, 0.136, 0.147, 0.160, 0.223, 0.257, 0.220, 0.200,
                     0.188, 0.200, 0.200, 0.200])
_G_H2_MID = 0.5 * (_G_H2_R[:-1] + _G_H2_R[1:])
_G_H2_KNOT_X = np.concatenate([[0.0], _G_H2_MID, [_G_H2_R[-1]]])
_G_H2_KNOT_Y = np.concatenate([[_G_H2_Y[0]], _G_H2_Y[:43], [_G_H2_Y[43]]])
_G_H2_KNOT_Z0 = np.concatenate([[_G_H2_Z0[0]], _G_H2_Z0[:43], [_G_H2_Z0[43]]])
_G_H2_KNOT_ZH = np.concatenate([[_G_H2_ZH[0]], _G_H2_ZH[:43], [_G_H2_ZH[43]]])
# 注意：nH.cc 在 R>mid_last 处的插值会读过数组边界，但对应 Y/Z 值可忽略
# （nH2 ~ 2.5e-4 cm^-3）；这里在 R=21 kpc 处线性收尾，R>21 kpc 取 0。

_G_LN2 = np.log(2.0)


def nHI_galprop_cm3(r_kpc, z_kpc):
    """GALPROP nHI(R,z)，单位 cm^-3（nH.cc 逐行移植）。"""
    r = np.asarray(r_kpc, dtype=float)
    z = np.abs(np.asarray(z_kpc, dtype=float))

    f_r = np.interp(r, _G_HI_KNOT_X, _G_HI_KNOT_Y)
    r_last = _G_HI_MID[-1]                       # 15.75 kpc
    f_r = np.where(r > r_last,
                   _G_HI_Y[28] * np.exp(-(r - r_last) / 3.0), f_r)

    # Z-distribution: [DL90] for R<8, [C86] for R>10, linear in 8-10
    a1, z1 = 0.395, 0.212 / 2.0
    a2, z2 = 0.107, 0.530 / 2.0
    b, zh = 0.064, 0.403
    fz1 = (a1 * np.exp(-_G_LN2 * (z / z1) ** 2)
           + a2 * np.exp(-_G_LN2 * (z / z2) ** 2)
           + b * np.exp(-z / zh))
    fz2 = 0.57 * np.exp(-(z / (0.0523 * np.exp(0.11 * r))) ** 2)
    fz = np.where(r <= 8.0, fz1,
                  np.where(r >= 10.0, fz2, fz1 + (fz2 - fz1) / 2.0 * (r - 8.0)))
    return fz * f_r / 0.33                       # nGB = 0.33 cm^-3


def nH2_galprop_cm3(r_kpc, z_kpc):
    """GALPROP nH2(R,z)，单位 cm^-3（H2 分子数密度）。"""
    r = np.asarray(r_kpc, dtype=float)
    z = np.asarray(z_kpc, dtype=float)

    f_r = np.interp(r, _G_H2_KNOT_X, _G_H2_KNOT_Y)
    f_z0 = np.interp(r, _G_H2_KNOT_X, _G_H2_KNOT_Z0)
    f_zh = np.interp(r, _G_H2_KNOT_X, _G_H2_KNOT_ZH)
    n = (f_r * np.exp(-_G_LN2 * ((z - f_z0) / f_zh) ** 2)
         * GALPROP_X_CO / GALPROP_KPC2CM)
    return np.where((r > _G_H2_R[-1]) | (r < 0.0), 0.0, np.maximum(n, 0.0))


def nHII_galprop_cm3(r_kpc, z_kpc):
    """GALPROP nHII(R,z) model 1（Cordes+1991），单位 cm^-3。"""
    r = np.asarray(r_kpc, dtype=float)
    z = np.abs(np.asarray(z_kpc, dtype=float))
    ne1 = 0.025 * np.exp(-z / 1.00) * np.exp(-(r / 20.0) ** 2)
    ne2 = 0.200 * np.exp(-z / 0.15) * np.exp(-((r - 4.0) / 2.0) ** 2)
    return ne1 + ne2


def n_H_galprop_cm3(r_kpc, z_kpc, include_hii=True):
    """靶氢核总数密度：nHI + 2 nH2 (+ nHII)。"""
    n = nHI_galprop_cm3(r_kpc, z_kpc) + 2.0 * nH2_galprop_cm3(r_kpc, z_kpc)
    if include_hii:
        n = n + nHII_galprop_cm3(r_kpc, z_kpc)
    return n


# 视线积分网格：近处 5 pc 捕捉 50 pc 的 H2 薄盘，远处 50 pc
_DS_CM = np.concatenate([np.arange(2.5, 1000.0, 5.0),
                         np.arange(1000.0 + 25.0, D_MAX_KPC * 1000.0, 50.0)]) * PC_CM
_STEP_CM = np.concatenate([np.full(200, 5.0),
                           np.full(len(_DS_CM) - 200, 50.0)]) * PC_CM
# 吸收 bin 索引：0.5 kpc 一个 bin，0..49 覆盖 0-25 kpc，50 覆盖 25-30 kpc
_BIN_IDX = np.minimum(((_DS_CM / KPC_CM) // 0.5).astype(int), 50)


def column_bins(l_deg, b_deg, gas_model="soding", include_hii=False):
    """每 0.5 kpc bin 的氢核柱密度 [cm^-2]，shape (nb, nl, 51)。

    l_deg/b_deg 为二维网格 (nb, nl)。gas_model="soding" 用 PDF 先验剖面，
    "galprop" 用 GALPROP nH.cc 的解析 3D 模型（Rsun=8.5 kpc）。
    """
    if gas_model not in ("soding", "galprop"):
        raise ValueError(gas_model)
    r_sun_kpc = GALPROP_R_SUN_KPC if gas_model == "galprop" else R_SUN_KPC

    l_rad = np.deg2rad(np.asarray(l_deg, dtype=float))
    b_rad = np.deg2rad(np.asarray(b_deg, dtype=float))
    cos_b, sin_b, cos_l = np.cos(b_rad), np.sin(b_rad), np.cos(l_rad)
    cols = np.zeros(np.shape(l_rad) + (51,))
    r_sun = r_sun_kpc * KPC_CM
    for d_cm, step_cm, ibin in zip(_DS_CM, _STEP_CM, _BIN_IDX):
        r_xy = d_cm * cos_b
        r_kpc = np.sqrt(r_sun**2 + r_xy**2 - 2.0 * r_sun * r_xy * cos_l) / KPC_CM
        z_cm = Z_SUN_KPC * KPC_CM + d_cm * sin_b
        if gas_model == "soding":
            dens = n_H_cm3(r_kpc, z_cm)
        else:
            dens = n_H_galprop_cm3(r_kpc, z_cm / KPC_CM, include_hii)
        cols[..., ibin] += dens * step_cm
    return cols


# ---------------------------------------------------------------------------
# 吸收立方体
# ---------------------------------------------------------------------------
class AbsorptionMap:
    """absorption_map.fits: e^{-tau}(l, b, d, E)。"""

    def __init__(self, path=ABS_FITS):
        from astropy.io import fits
        self.hdul = fits.open(path, memmap=True)
        self.cube = self.hdul[0].data                  # (l=181, b=61, d=51, E=81)
        self.energy_tev = self.hdul[1].data["E_TeV"].astype(float)

        self.l_n, self.b_n, self.d_n, self.e_n = self.cube.shape
        self.l_vals = np.arange(self.l_n) * 2.0
        self.b_vals = -15.0 + np.arange(self.b_n) * 0.5
        self.d_vals = np.arange(self.d_n) * 0.5

    def survival_bins(self, n_l, ib):
        """在 0.5 kpc bin 中点处的 e^{-tau}，shape (n_l, 51, n_E)。

        bin 0..49 用相邻 d 节点的平均值，bin 50（25-30 kpc）沿用 d=25 kpc 的值。
        d=0 的节点在原文件中为 NaN（C 程序未输出），物理上取 e^{-tau}(d=0)=1。
        """
        s = np.asarray(self.cube[:n_l, ib, :, :], dtype=float)   # (n_l, 51, 81)
        s[:, 0, :] = 1.0
        s_mid = 0.5 * (s[:, :-1, :] + s[:, 1:, :])               # (n_l, 50, 81)
        return np.concatenate([s_mid, s[:, -1:, :]], axis=1)

    def close(self):
        self.hdul.close()


# ---------------------------------------------------------------------------
# 单位靶核的伽马产生率 xi(E_gamma)
# ---------------------------------------------------------------------------
def gamma_yield_per_target(e_gamma_gev, e_p_gev, ecut_gev=None,
                           cr_model="lv2025"):
    species = ["proton", "helium", "cno", "mgalsi", "iron"]
    xi = np.zeros_like(e_gamma_gev)
    components = {}
    for sp in species:
        cs, _, _ = aafragpy.get_cross_section(
            "gam", GSF_TARGET[sp], e_p_gev, e_gamma_gev, outside_bounds="zeros"
        )
        cs = np.nan_to_num(cs) * 1e-27            # mb/GeV -> cm^2/GeV
        j = gsf_j(sp, e_p_gev, cr_model)          # cm^-2 s^-1 sr^-1 GeV^-1
        if ecut_gev is not None:                  # 可选 PeV 指数截断（唯象）
            j = j * np.exp(-e_p_gev / ecut_gev)
        integrand = j[:, None] * cs               # per target
        comp = np.trapezoid(integrand, e_p_gev, axis=0)
        components[sp] = comp
        xi += comp
    return xi, components


# ---------------------------------------------------------------------------
# 主流程
# ---------------------------------------------------------------------------
def main():
    import argparse
    parser = argparse.ArgumentParser(description="DGE diffuse gamma spectrum")
    parser.add_argument("--gas", choices=["soding", "galprop"], default="soding",
                        help="气体模型：soding（PDF 先验剖面，默认）或 galprop（nH.cc 解析模型）")
    parser.add_argument("--no-hii", action="store_true",
                        help="GALPROP 模型中去掉 nHII 成分")
    parser.add_argument("--ecut-pev", type=float, default=None,
                        help="对所有 GSF 成分加 exp(-E_p/E_c) 唯象截断，E_c 以 PeV 为单位")
    parser.add_argument("--cr-model", choices=["lv2025", "lhaaso2025"],
                        default="lv2025",
                        help="宇宙线谱：lv2025（五成分 Lv et al. 2025，默认）或 "
                             "lhaaso2025（质子/氦用 LHAASO 2025 + DAMPE 2026 实测谱）")
    parser.add_argument("--abs-map", default=ABS_FITS,
                        help="absorption_map.fits 路径（默认用脚本内写死的路径）")
    args = parser.parse_args()

    gas_model = args.gas
    include_hii = (gas_model == "galprop" and not args.no_hii)
    if gas_model == "soding":
        suffix, gas_label = "", "Söding prior"
    elif include_hii:
        suffix, gas_label = "_galprop", "GALPROP (HI+2H2+HII)"
    else:
        suffix, gas_label = "_galprop_nohii", "GALPROP (HI+2H2)"
    cr_model = args.cr_model
    if cr_model != "lv2025":
        suffix += "_" + cr_model
    ecut_gev = None
    if args.ecut_pev is not None:
        ecut_gev = args.ecut_pev * 1e6
        suffix += "_ecut{:g}pev".format(args.ecut_pev)
        gas_label += " + cut {:g} PeV".format(args.ecut_pev)

    out_csv = "diffuse_gamma_spectrum_gsf_ism{}.csv".format(suffix)
    out_png = "diffuse_gamma_spectrum_gsf_ism{}.png".format(suffix)
    print("[*] 气体模型: {} (Rsun = {:.2f} kpc)".format(
        gas_label, GALPROP_R_SUN_KPC if gas_model == "galprop" else R_SUN_KPC))

    absmap = AbsorptionMap(args.abs_map)
    e_gamma_tev = absmap.energy_tev                  # 0.1 .. 1e7 TeV, 81 点
    e_gamma_gev = e_gamma_tev * 1e3
    e_p_gev = np.logspace(0, 11, 320)                # 1 GeV .. 1e11 GeV
    print("[*] 能量网格: E_gamma = {:.2g} .. {:.2g} TeV ({} 点)".format(
        e_gamma_tev[0], e_gamma_tev[-1], len(e_gamma_tev)))

    print("[*] 计算 xi(E_gamma) ...", flush=True)
    xi, comps = gamma_yield_per_target(e_gamma_gev, e_p_gev, ecut_gev,
                                       cr_model=cr_model)
    for sp in comps:
        i = np.argmin(abs(e_gamma_tev - 1.0))
        print("    {:7s}: E^2 dN/dE per target at 1 TeV = {:.3e}".format(
            sp, comps[sp][i] * (e_gamma_gev[i] ** 2) * 1e-3))

    # ---- 天区网格（与吸收立方体在 l、b 上对齐）----
    l_vals = np.arange(0.0, 360.0, 2.0)              # 180，对应 il=0..179
    b_band = np.arange(-15.0, 15.5, 0.5)             # 61，对应 ib=0..60
    b_out = np.concatenate([np.arange(-89.5, -15.0, 1.0),
                            np.arange(15.5, 89.6, 1.0)])  # 150
    b_all = np.concatenate([b_out[:75], b_band, b_out[75:]])
    db_all = np.concatenate([np.full(75, 1.0), np.full(61, 0.5), np.full(75, 1.0)])
    nb, nl = len(b_all), len(l_vals)
    ll, bb = np.meshgrid(l_vals, b_all)               # (nb, nl)

    print("[*] 计算气体柱密度（每 0.5 kpc bin）...", flush=True)
    cols = column_bins(ll, bb, gas_model=gas_model,
                       include_hii=include_hii)      # (nb, nl, 51)
    n_tot = cols.sum(axis=2)                         # 无吸收柱密度

    print("[*] 乘以吸收存活概率 ...", flush=True)
    n_eff = np.zeros((nb, nl, len(e_gamma_tev)))
    b_band_idx = {round(float(b), 3): k for k, b in enumerate(b_band)}
    for ib_row in range(nb):
        b = b_all[ib_row]
        if -15.0 <= b <= 15.0:
            ib = b_band_idx[round(float(b), 3)]
        elif b < -15.0:
            ib = 0
        else:
            ib = 60
        s_bins = absmap.survival_bins(nl, ib)         # (nl, 51, 81)
        n_eff[ib_row] = np.einsum("nj,nje->ne", cols[ib_row], s_bins)

    # ---- 平均 ----
    w = np.cos(np.deg2rad(b_all)) * db_all           # 天区权重（l 间距均匀，略去）
    n_sky_abs = (n_eff * w[:, None, None]).sum(axis=(0, 1)) / (w.sum() * nl)
    n_sky_no = (n_tot * w[:, None]).sum(axis=(0, 1)) / (w.sum() * nl)

    plane = np.abs(b_all) <= 5.0
    n_pl_abs = (n_eff[plane] * w[plane, None, None]).sum(axis=(0, 1)) / (w[plane].sum() * nl)
    n_pl_no = (n_tot[plane] * w[plane, None]).sum(axis=(0, 1)) / (w[plane].sum() * nl)

    ib0 = int(np.where(np.isclose(b_all, 0.0))[0][0])
    il_gc = int(np.where(np.isclose(l_vals, 0.0))[0][0])
    il_anti = int(np.where(np.isclose(l_vals, 180.0))[0][0])
    n_gc_abs, n_gc_no = n_eff[ib0, il_gc], n_tot[ib0, il_gc]

    print("    天空平均 N_H (无吸收) = {:.3e} cm^-2".format(n_sky_no))
    print("    |b|<5 平均 N_H (无吸收) = {:.3e} cm^-2".format(n_pl_no))
    print("    银心方向 N_H (无吸收) = {:.3e} cm^-2".format(n_gc_no))
    print("    银心方向 N_H (含吸收, 1 TeV) = {:.3e} cm^-2".format(
        n_gc_abs[np.argmin(np.abs(e_gamma_tev - 1.0))]))

    def e2(n_col):
        # I [cm^-2 s^-1 sr^-1 GeV^-1] -> E^2 dN/dE [TeV cm^-2 s^-1 sr^-1]
        return e_gamma_tev**2 * (xi * n_col) * 1e3

    i_sky_abs, i_sky_no = xi * n_sky_abs, xi * n_sky_no
    i_pl_abs, i_pl_no = xi * n_pl_abs, xi * n_pl_no
    i_gc_abs, i_gc_no = xi * n_gc_abs, xi * n_gc_no
    e2_sky_abs, e2_sky_no = e2(n_sky_abs), e2(n_sky_no)
    e2_pl_abs, e2_pl_no = e2(n_pl_abs), e2(n_pl_no)
    e2_gc_abs, e2_gc_no = e2(n_gc_abs), e2(n_gc_no)

    # 参考模型（用户提供）：Inner / Outer Galaxy
    e2_model = {name: diffuse_model(e_gamma_tev, **p) for name, p in DIFFUSE_MODELS.items()}

    # DGE 灵敏度数据点
    dge_data = {}
    for lbl, path in DGE_FILES.items():
        try:
            d = np.loadtxt(path, delimiter=",")
            dge_data[lbl] = d
        except Exception as exc:
            print("[WARN] 读取 {} 失败: {}".format(path, exc))

    # ---- 按天区划分的 Inner / Outer Galaxy 谱 ----
    # 与 LHAASO DGE 分析一致：Inner 10°<=l<=125°，Outer 125°<l<=235°，
    # 均在 |b| <= 5 deg 平均（论文的 Inner 下边界是 15°，这里按用户要求取 10°）。
    l_inner = (l_vals >= 10.0) & (l_vals <= 125.0)
    l_outer = (l_vals > 125.0) & (l_vals <= 235.0)

    def region_average(arr, lmask, bmask):
        rows = np.where(bmask)[0]
        cols = np.where(lmask)[0]
        wts = w[rows][:, None, None] if arr.ndim == 3 else w[rows][:, None]
        return (arr[np.ix_(rows, cols)] * wts).sum(axis=(0, 1)) / (w[rows].sum() * cols.size)

    n_in_pl_abs = region_average(n_eff, l_inner, plane)
    n_in_pl_no = region_average(n_tot, l_inner, plane)
    n_out_pl_abs = region_average(n_eff, l_outer, plane)
    n_out_pl_no = region_average(n_tot, l_outer, plane)
    n_in_sky_abs = region_average(n_eff, l_inner, np.ones(nb, dtype=bool))
    n_in_sky_no = region_average(n_tot, l_inner, np.ones(nb, dtype=bool))
    n_out_sky_abs = region_average(n_eff, l_outer, np.ones(nb, dtype=bool))
    n_out_sky_no = region_average(n_tot, l_outer, np.ones(nb, dtype=bool))

    e2_in_pl_abs, e2_in_pl_no = e2(n_in_pl_abs), e2(n_in_pl_no)
    e2_out_pl_abs, e2_out_pl_no = e2(n_out_pl_abs), e2(n_out_pl_no)
    e2_in_sky_abs, e2_in_sky_no = e2(n_in_sky_abs), e2(n_in_sky_no)
    e2_out_sky_abs, e2_out_sky_no = e2(n_out_sky_abs), e2(n_out_sky_no)

    # ---- CSV ----
    header = ("E_GeV,E_TeV,"
              "N_H_skyavg,I_skyavg_abs,E2_skyavg_abs,I_skyavg_noabs,E2_skyavg_noabs,"
              "N_H_plane5deg,I_plane5deg_abs,E2_plane5deg_abs,"
              "I_plane5deg_noabs,E2_plane5deg_noabs,"
              "N_H_GC,I_GC_abs,E2_GC_abs,I_GC_noabs,E2_GC_noabs,"
              "E2_inner_plane_abs,E2_inner_plane_noabs,"
              "E2_outer_plane_abs,E2_outer_plane_noabs,"
              "E2_inner_sky_abs,E2_inner_sky_noabs,"
              "E2_outer_sky_abs,E2_outer_sky_noabs,"
              "E2_model_inner,E2_model_outer")
    data = np.column_stack([e_gamma_gev, e_gamma_tev,
                            n_sky_abs, i_sky_abs, e2_sky_abs, i_sky_no, e2_sky_no,
                            n_pl_abs, i_pl_abs, e2_pl_abs, i_pl_no, e2_pl_no,
                            n_gc_abs, i_gc_abs, e2_gc_abs, i_gc_no, e2_gc_no,
                            e2_in_pl_abs, e2_in_pl_no, e2_out_pl_abs, e2_out_pl_no,
                            e2_in_sky_abs, e2_in_sky_no, e2_out_sky_abs, e2_out_sky_no,
                            e2_model["Inner Galaxy"], e2_model["Outer Galaxy"]])
    np.savetxt(out_csv, data, delimiter=",", header=header, comments="", fmt="%.6e")
    print("[*] 已写出 {}".format(out_csv))

    # ---- 画图 ----
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    fig, ax = plt.subplots(figsize=(8.6, 6.0))
    ax.loglog(e_gamma_tev, e2_pl_abs, "r-", lw=2.2,
              label=gas_label + r", $|b| \leq 5^\circ$  (with absorption)")
    ax.loglog(e_gamma_tev, e2_pl_no, "r--", lw=1.3, alpha=0.75,
              label=gas_label + r", $|b| \leq 5^\circ$  (no absorption)")
    ax.loglog(e_gamma_tev, e2_sky_abs, "b-", lw=2.2,
              label=gas_label + ", all-sky  (with absorption)")
    ax.loglog(e_gamma_tev, e2_sky_no, "b--", lw=1.3, alpha=0.75,
              label=gas_label + ", all-sky  (no absorption)")
    ax.loglog(e_gamma_tev, e2_gc_abs, "k:", lw=1.8,
              label=r"Galactic centre  (with absorption)")
    ax.loglog(e_gamma_tev, e2_model["Inner Galaxy"], color="green", lw=1.4, ls="-.",
              label="Model: Inner Galaxy")
    ax.loglog(e_gamma_tev, e2_model["Outer Galaxy"], color="darkorange", lw=1.4, ls="-.",
              label="Model: Outer Galaxy")
    for lbl, d in dge_data.items():
        ax.plot(d[:, 0], d[:, 1], label=lbl, **DGE_STYLES[lbl])
    ax.set_xlim(100.0, 10000.0)
    ax.set_ylim(1e-15, 1e-9)
    ax.set_xlabel(r"$E_\gamma$ [TeV]", fontsize=13)
    ax.set_ylabel(r"$E^2 \mathrm{d}N/\mathrm{d}E$ [TeV cm$^{-2}$ s$^{-1}$ sr$^{-1}$]",
                  fontsize=13)
    ax.set_title("Diffuse $\\gamma$ from cosmic rays: " + gas_label
                 + r" gas ($pp$) + absorption", fontsize=12.5)
    ax.grid(True, which="both", ls="--", alpha=0.35)
    ax.legend(fontsize=9, loc="upper right")
    fig.tight_layout()
    fig.savefig(out_png, dpi=160)
    fig.savefig(out_png.replace(".png", ".pdf"))
    print("[*] 已写出 {} / .pdf".format(out_png))

    # ---- 第二张图：按天区划分的 Inner / Outer Galaxy vs 参考模型 ----
    out_png2 = "diffuse_gamma_inner_outer_gsf_ism{}.png".format(suffix)
    fig2, ax2 = plt.subplots(figsize=(8.2, 5.8))
    ax2.loglog(e_gamma_tev, e2_in_pl_abs, color="m", ls="-", lw=2.2,
               label=gas_label + r": Inner ($10^\circ<l<125^\circ$, $|b|\leq5^\circ$, absorbed)")
    ax2.loglog(e_gamma_tev, e2_in_pl_no, color="m", ls="--", lw=1.2, alpha=0.7,
               label=gas_label + ": Inner (no absorption)")
    ax2.loglog(e_gamma_tev, e2_out_pl_abs, color="c", ls="-", lw=2.2,
               label=gas_label + r": Outer ($125^\circ<l<235^\circ$, $|b|\leq5^\circ$, absorbed)")
    ax2.loglog(e_gamma_tev, e2_out_pl_no, color="c", ls="--", lw=1.2, alpha=0.7,
               label=gas_label + ": Outer (no absorption)")
    ax2.loglog(e_gamma_tev, e2_model["Inner Galaxy"], color="green", lw=1.4, ls="-.",
               label="Model: Inner Galaxy")
    ax2.loglog(e_gamma_tev, e2_model["Outer Galaxy"], color="darkorange", lw=1.4, ls="-.",
               label="Model: Outer Galaxy")
    for lbl, d in dge_data.items():
        ax2.plot(d[:, 0], d[:, 1], label=lbl, **DGE_STYLES[lbl])
    ax2.set_xlim(100.0, 10000.0)
    ax2.set_ylim(1e-15, 1e-9)
    ax2.set_xlabel(r"$E_\gamma$ [TeV]", fontsize=13)
    ax2.set_ylabel(r"$E^2 \mathrm{d}N/\mathrm{d}E$ [TeV cm$^{-2}$ s$^{-1}$ sr$^{-1}$]",
                   fontsize=13)
    ax2.set_title("Inner / Outer Galaxy diffuse $\\gamma$: " + gas_label
                  + " gas vs reference models", fontsize=12)
    ax2.grid(True, which="both", ls="--", alpha=0.35)
    ax2.legend(fontsize=8.5, loc="upper right")
    fig2.tight_layout()
    fig2.savefig(out_png2, dpi=160)
    fig2.savefig(out_png2.replace(".png", ".pdf"))
    print("[*] 已写出 {} / .pdf".format(out_png2))

    absmap.close()

    print("\n结果摘要 (E^2 dN/dE, TeV cm^-2 s^-1 sr^-1；括号内为无吸收；"
          "Inner/Outer 为 |b|<=5° 平均):")
    for et in [1.0, 1e2, 1e3, 1e4, 1e5, 1e6]:
        i = np.argmin(abs(e_gamma_tev - et))
        print("  E = {:6.1e} TeV: Inner={:.3e} ({:.3e})  Outer={:.3e} ({:.3e})  "
              "plane={:.3e}  GC={:.3e}  model={:.3e}/{:.3e}".format(
                  e_gamma_tev[i], e2_in_pl_abs[i], e2_in_pl_no[i],
                  e2_out_pl_abs[i], e2_out_pl_no[i],
                  e2_pl_abs[i], e2_gc_abs[i],
                  e2_model["Inner Galaxy"][i], e2_model["Outer Galaxy"][i]))


if __name__ == "__main__":
    main()
