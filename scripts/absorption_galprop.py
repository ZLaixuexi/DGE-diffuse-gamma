#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""Gamma-gamma absorption optical depth from the GALPROP ISRF cube.

Computes e^{-tau} for gamma rays propagating through the Galactic ISRF
(optical + infrared + CMB) using the full z-dependent ISRF cube
MilkyWay_DR0.5_DZ0.1_DPHI10_RMAX20_ZMAX5_galprop_format.fits.gz, with
R_sun = 8.5 kpc consistently with the GALPROP gas model.

Physics:
    kappa(E_gamma) = int d(ln lambda) [lambda u_lambda / eps_lambda]
                     * sigma_eff(E_gamma, eps_lambda)
    sigma_eff(x) = (2/x^2) int_1^x s sigma_gg(s) ds,  x = E eps / m_e^2
    sigma_gg(s) = (pi r_e^2 / 2)(1-beta^2)
                  [(3-beta^4) ln((1+beta)/(1-beta)) - 2 beta (2-beta^2)]
    beta = sqrt(1 - 1/s)

The CMB component inside the cube is used up to its longest wavelength
(2.88 cm); beyond that an analytic Planck CMB tail is added.

Returns tau at the centers of the 51 0.5-kpc gas bins (last bin 25-30 kpc).
"""
import numpy as np
from astropy.io import fits
from scipy.integrate import cumulative_trapezoid

M_E = 0.51099895e6           # eV
R_E2 = (2.8179403262e-13) ** 2   # cm^2
HC_EV_UM = 1.239841984       # eV * micron
KPC_CM = 3.08567758e21
R_SUN_ISRF_DEFAULT = 8.5

D_CENTERS_KPC = np.concatenate([(np.arange(50) + 0.5) * 0.5, [27.5]])
D_WIDTHS_KPC = np.concatenate([np.full(50, 0.5), [5.0]])


def sigma_gg(s):
    """Breit-Wheeler cross section [cm^2] as a function of s = 2Eeps(1-mu)/4m^2?"""
    s = np.asarray(s, dtype=float)
    out = np.zeros_like(s)
    m = s > 1.0
    beta = np.sqrt(1.0 - 1.0 / s[m])
    out[m] = (np.pi * R_E2 / 2.0) * (1.0 - beta**2) * (
        (3.0 - beta**4) * np.log((1.0 + beta) / (1.0 - beta))
        - 2.0 * beta * (2.0 - beta**2))
    return out


# dimensionless s = E1 E2 (1-mu) / (2 m_e^2); threshold s=1
_S_GRID = np.logspace(0.0, 10.0, 4000)
_S_GRID[0] = 1.0 + 1e-8
_YCUM = cumulative_trapezoid(_S_GRID * sigma_gg(_S_GRID), _S_GRID,
                             initial=0.0)
_LOG_Y = np.log(np.maximum(_YCUM, 1e-300))
_LOG_S = np.log10(_S_GRID)


def sigma_eff(x):
    """Angle-averaged gamma-gamma cross section <sigma>(E, eps) [cm^2]."""
    x = np.asarray(x, dtype=float)
    out = np.zeros_like(x)
    m = x > 1.0
    if np.any(m):
        log_y = np.interp(np.log10(x[m]), _LOG_S, _LOG_Y)
        out[m] = 2.0 / x[m]**2 * np.exp(log_y)
    return out


class GalpropAbsorption:
    def __init__(self, fits_path, energy_tev, r_sun_kpc=R_SUN_ISRF_DEFAULT):
        self.r_sun_kpc = r_sun_kpc
        self.energy_tev = np.asarray(energy_tev, dtype=float)
        self.energy_ev = self.energy_tev * 1e12

        with fits.open(fits_path) as hdul:
            hdr = hdul[0].header
            cube = hdul[0].data.astype(float)         # (comp, lam, z, R)
        ncomp, nlam, nz, nR = cube.shape
        self.R = hdr["CRVAL1"] + np.arange(nR) * hdr["CDELT1"]
        self.z = hdr["CRVAL2"] + np.arange(nz) * hdr["CDELT2"]
        loglam = hdr["CRVAL3"] + np.arange(nlam) * hdr["CDELT3"]
        lam_um = 10.0 ** loglam
        eps = HC_EV_UM / lam_um

        # total ISRF energy density per ln(lambda) summed over components
        A_tot = cube.sum(axis=0)                      # (lam, z, R)

        x = self.energy_ev[:, None] * eps[None, :] / M_E**2
        se = sigma_eff(x)
        dl = loglam[1] - loglam[0] if nlam > 1 else 1.0
        wlog = np.full(nlam, dl)
        wlog[0] *= 0.5
        wlog[-1] *= 0.5
        W = (np.log(10.0) * wlog[None, :]) * se / eps[None, :]
        K = (W @ A_tot.reshape(nlam, nz * nR)).reshape(
            len(self.energy_tev), nz, nR)            # cm^-1

        # analytic CMB tail beyond the cube's longest wavelength
        Tcmb = 2.7255
        kB = 8.617333262e-5
        Ucmb = 0.2602
        lam_tail = 10.0 ** np.linspace(np.log10(lam_um[-1]), 9.0, 600)
        eps_tail = HC_EV_UM / lam_tail
        xt = eps_tail / (kB * Tcmb)
        A_tail = Ucmb * (15.0 / np.pi**4) * xt**4 / np.expm1(xt)
        se_tail = sigma_eff(self.energy_ev[:, None] * eps_tail[None, :]
                            / M_E**2)
        lnlam_tail = np.log(lam_tail)
        K_tail = np.array([
            np.trapezoid((A_tail / eps_tail) * se_tail[i], lnlam_tail)
            for i in range(len(self.energy_tev))])
        self.K = K + K_tail[:, None, None]
        self.K_tail = K_tail

        self.widths_cm = D_WIDTHS_KPC * KPC_CM
        self.d_centers = D_CENTERS_KPC

    def _kappa_at(self, Rq, zq):
        """Bilinear interpolation of K(E,z,R) at points Rq,zq -> (nE,...)."""
        Rc = np.clip(Rq, self.R[0], self.R[-1] - 1e-9)
        zc = np.clip(zq, self.z[0], self.z[-1] - 1e-9)
        fR = (Rc - self.R[0]) / (self.R[1] - self.R[0])
        iR = fR.astype(int)
        wR = fR - iR
        fz = (zc - self.z[0]) / (self.z[1] - self.z[0])
        iz = fz.astype(int)
        wz = fz - iz
        K = self.K
        return (K[:, iz, iR] * (1 - wz) * (1 - wR)
                + K[:, iz, iR + 1] * (1 - wz) * wR
                + K[:, iz + 1, iR] * wz * (1 - wR)
                + K[:, iz + 1, iR + 1] * wz * wR)

    def tau_bins(self, l_deg, b_deg):
        """Optical depth tau(E) at the centers of the 51 distance bins.

        Returns array shape (n_energy, 51).
        """
        lrad = np.deg2rad(l_deg)
        brad = np.deg2rad(b_deg)
        d = self.d_centers
        rxy = d * np.cos(brad)
        Rq = np.sqrt(self.r_sun_kpc**2 + rxy**2
                     - 2.0 * self.r_sun_kpc * rxy * np.cos(lrad))
        zq = d * np.sin(brad)
        kap = self._kappa_at(Rq, zq)                 # (nE, 51)
        inc = kap * self.widths_cm[None, :]
        tau = np.cumsum(inc, axis=1) - 0.5 * inc
        return tau
