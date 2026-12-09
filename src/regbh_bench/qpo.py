"""Kerr-Hayward equatorial epicyclic frequencies and RXTE microquasar 3:2 HFQPO benchmarks."""
from __future__ import annotations

import math
from typing import Any

import numpy as np
from scipy.optimize import brentq

from .hayward import DEFAULT_CORE_SCALE_KM, G_M_SUN_KM

C_SI = 299792458.0
HZ_PER_GEOM_UNIT = C_SI / (2.0 * math.pi * (G_M_SUN_KM * 1.0e3))

RXTE_MICROQUASARS: tuple[dict[str, Any], ...] = (
    {"name": "GRO_J1655_40", "M_Msun": 5.4, "nu_u_obs": 450.0, "nu_l_obs": 300.0, "a_ind": 0.70},
    {"name": "XTE_J1550_564", "M_Msun": 9.1, "nu_u_obs": 276.0, "nu_l_obs": 184.0, "a_ind": 0.49},
    {"name": "GRS_1915_105", "M_Msun": 12.4, "nu_u_obs": 168.0, "nu_l_obs": 113.0, "a_ind": 0.98},
)


def kerr_isco_bpt(a_star: float) -> float:
    """Exact Bardeen-Press-Teukolsky prograde Kerr ISCO radius in M=1 geometric units."""
    a = abs(a_star)
    z1 = 1.0 + ((1.0 - a * a) ** (1.0 / 3.0)) * (((1.0 + a) ** (1.0 / 3.0)) + ((1.0 - a) ** (1.0 / 3.0)))
    z2 = math.sqrt(3.0 * a * a + z1 * z1)
    return float(3.0 + z2 - math.sqrt((3.0 - z1) * (3.0 + z1 + 2.0 * z2)))


def _metric_coeffs(r: float, th: float, a: float, ell_over_m: float) -> tuple[float, float, float, float, float]:
    sin_t = math.sin(th)
    cos_t = math.cos(th)
    s2 = sin_t * sin_t
    sig = r * r + a * a * cos_t * cos_t
    m_r = (r ** 3) / ((r ** 3) + 2.0 * (ell_over_m ** 2))
    delta = r * r - 2.0 * m_r * r + a * a
    g_tt = -(1.0 - (2.0 * m_r * r) / sig)
    g_tphi = -(2.0 * m_r * r * a * s2) / sig
    g_phiphi = (r * r + a * a + (2.0 * m_r * r * a * a * s2) / sig) * s2
    g_rr = sig / max(delta, 1.0e-12)
    g_thth = sig
    return float(g_tt), float(g_tphi), float(g_phiphi), float(g_rr), float(g_thth)


def kerr_hayward_circular_orbit(r: float, a_star: float, ell_over_m: float) -> dict[str, float]:
    """Compute exact equatorial Omega_phi, Omega_r^2, and Omega_theta^2 in Kerr-Hayward (M=1)."""
    th0 = 0.5 * math.pi
    h_r = max(1.0e-5, 1.0e-5 * r)
    g_tt, g_tp, g_pp, g_rr, g_th = _metric_coeffs(r, th0, a_star, ell_over_m)

    def _d1_r(idx: int) -> float:
        m_p = _metric_coeffs(r + h_r, th0, a_star, ell_over_m)[idx]
        m_m = _metric_coeffs(r - h_r, th0, a_star, ell_over_m)[idx]
        m_p2 = _metric_coeffs(r + 2.0 * h_r, th0, a_star, ell_over_m)[idx]
        m_m2 = _metric_coeffs(r - 2.0 * h_r, th0, a_star, ell_over_m)[idx]
        return (8.0 * (m_p - m_m) - (m_p2 - m_m2)) / (12.0 * h_r)

    dg_tt = _d1_r(0)
    dg_tp = _d1_r(1)
    dg_pp = _d1_r(2)
    disc = max(0.0, dg_tp * dg_tp - dg_tt * dg_pp)
    om_phi = (-dg_tp + math.sqrt(disc)) / dg_pp

    norm2 = -(g_tt + 2.0 * g_tp * om_phi + g_pp * om_phi * om_phi)
    u_t = 1.0 / math.sqrt(max(norm2, 1.0e-15))
    energy = -(g_tt + g_tp * om_phi) * u_t
    ang_l = (g_tp + g_pp * om_phi) * u_t

    def _u_eff(rv: float, thv: float) -> float:
        gt, gtp, gph, _, _ = _metric_coeffs(rv, thv, a_star, ell_over_m)
        det = gt * gph - gtp * gtp
        return (gph / det) * energy * energy - 2.0 * (-gtp / det) * energy * ang_l + (gt / det) * ang_l * ang_l + 1.0

    h_r2 = max(1.0e-3, 1.5e-3 * r)
    u0 = _u_eff(r, th0)
    up1 = _u_eff(r + h_r2, th0)
    um1 = _u_eff(r - h_r2, th0)
    up2 = _u_eff(r + 2.0 * h_r2, th0)
    um2 = _u_eff(r - 2.0 * h_r2, th0)
    d2_r = (-up2 + 16.0 * up1 - 30.0 * u0 + 16.0 * um1 - um2) / (12.0 * h_r2 * h_r2)
    h_th = 2.0e-3
    d2_th = (_u_eff(r, th0 + h_th) - 2.0 * u0 + _u_eff(r, th0 - h_th)) / (h_th * h_th)

    om_r2 = d2_r / (2.0 * g_rr * u_t * u_t)
    om_th2 = d2_th / (2.0 * g_th * u_t * u_t)
    return {
        "Omega_phi": float(om_phi),
        "Omega_r2": float(om_r2),
        "Omega_theta2": float(om_th2),
    }


def solve_32_hfqpo(
    mass_msun: float,
    a_star: float,
    ell_over_m: float,
    mode: str = "theta_r",
) -> dict[str, float]:
    """Solve nu_upper / nu_r = 1.5 resonance frequency [Hz] for mode in {'theta_r', 'phi_r'}."""
    r_grid = np.linspace(18.0, 1.05, 160)

    def _ratio(rv: float) -> tuple[float, float, float]:
        q = kerr_hayward_circular_orbit(rv, a_star, ell_over_m)
        if q["Omega_r2"] <= 0.0:
            return 0.0, 0.0, 0.0
        nu_r = math.sqrt(q["Omega_r2"])
        nu_u = math.sqrt(max(0.0, q["Omega_theta2"])) if mode == "theta_r" else abs(q["Omega_phi"])
        return nu_u / nu_r, nu_u, nu_r

    p_r = float(r_grid[0])
    p_rat, _, _ = _ratio(p_r)
    r_lo, r_hi = None, None
    for rv in r_grid[1:]:
        rv_f = float(rv)
        rat, _, _ = _ratio(rv_f)
        if rat <= 0.0:
            break
        if (p_rat - 1.5) * (rat - 1.5) <= 0.0:
            r_lo, r_hi = rv_f, p_r
            break
        p_r, p_rat = rv_f, rat

    if r_lo is None or r_hi is None:
        return {"r_32_M": p_r, "nu_upper_Hz": 0.0, "nu_lower_Hz": 0.0}

    r_star = float(brentq(lambda rv: _ratio(rv)[0] - 1.5, r_lo, r_hi, xtol=1.0e-7))
    _, nu_u_geom, nu_r_geom = _ratio(r_star)
    hz_scale = HZ_PER_GEOM_UNIT / mass_msun
    return {
        "r_32_M": r_star,
        "nu_upper_Hz": float(hz_scale * nu_u_geom),
        "nu_lower_Hz": float(hz_scale * nu_r_geom),
    }


def infer_spin_from_hfqpo(
    mass_msun: float,
    target_nu_u_hz: float,
    ell_over_m: float,
    mode: str = "theta_r",
) -> dict[str, Any]:
    """Invert upper 3:2 HFQPO frequency to dimensionless Kerr/Kerr-Hayward spin a_*."""
    a_grid = np.linspace(0.0, 0.99, 25)
    vals = [solve_32_hfqpo(mass_msun, float(a), ell_over_m, mode=mode)["nu_upper_Hz"] for a in a_grid]
    for i in range(len(a_grid) - 1):
        v0, v1 = vals[i], vals[i + 1]
        if v0 > 0.0 and v1 > 0.0 and (v0 - target_nu_u_hz) * (v1 - target_nu_u_hz) <= 0.0:
            a_fit = float(
                brentq(
                    lambda av: solve_32_hfqpo(mass_msun, av, ell_over_m, mode=mode)["nu_upper_Hz"] - target_nu_u_hz,
                    float(a_grid[i]),
                    float(a_grid[i + 1]),
                    xtol=1.0e-5,
                )
            )
            return {"status": "bracketed", "a_fit": a_fit}
    return {"status": "out_of_range", "nu_min_a0": float(vals[0]), "nu_max_a0p99": float(vals[-1]), "a_fit": None}


def evaluate_rxte_microquasars(ell_km: float = DEFAULT_CORE_SCALE_KM) -> list[dict[str, Any]]:
    """Compare Kerr vs Kerr-Hayward 3:2 parametric resonance predictions across 3 RXTE microquasars."""
    rows: list[dict[str, Any]] = []
    for src in RXTE_MICROQUASARS:
        m = src["M_Msun"]
        ell_over_m = ell_km / (G_M_SUN_KM * m)
        f_kerr = solve_32_hfqpo(m, src["a_ind"], 0.0, mode="theta_r")["nu_upper_Hz"]
        f_reg = solve_32_hfqpo(m, src["a_ind"], ell_over_m, mode="theta_r")["nu_upper_Hz"]
        shift_hz = f_reg - f_kerr
        rel_shift_pct = 100.0 * shift_hz / max(f_kerr, 1.0e-12)
        spin_kerr = infer_spin_from_hfqpo(m, src["nu_u_obs"], 0.0, mode="theta_r")
        spin_reg = infer_spin_from_hfqpo(m, src["nu_u_obs"], ell_over_m, mode="theta_r")
        rows.append(
            {
                "name": src["name"],
                "M_Msun": m,
                "nu_u_obs_Hz": src["nu_u_obs"],
                "ell_over_M": ell_over_m,
                "nu_u_Kerr_Hz": f_kerr,
                "nu_u_Hayward_Hz": f_reg,
                "delta_nu_Hz": shift_hz,
                "rel_shift_pct": rel_shift_pct,
                "a_fit_Kerr": spin_kerr["a_fit"],
                "a_fit_Hayward": spin_reg["a_fit"],
            }
        )
    return rows
