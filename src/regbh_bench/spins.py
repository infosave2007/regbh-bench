"""Kerr-Hayward equatorial ISCO, radiative efficiency eta, and X-ray binary spin benchmarks.

Kerr-Hayward (ell = 2.201673 km) is adopted as a phenomenological regular-core hypothesis
(not derived from a healthy 4D covariant action). Continuum-fitting spin comparisons are
performed on coordinate-independent observables (r_ISCO and radiative efficiency eta = 1 - E_ISCO)
rather than raw Boyer-Lindquist spin parameter a_*.
"""
from __future__ import annotations

import math
from typing import Any, Sequence

import numpy as np
from scipy.optimize import brentq

from .hayward import DEFAULT_CORE_SCALE_KM, G_M_SUN_KM, _require_non_negative, _require_positive

PHENOMENOLOGICAL_CAVEAT = (
    "Phenomenological Kerr-Hayward metric (ell = 2.201673 km) adopted as a hypothesis; "
    "not derived from a healthy 4D covariant action. Evaluates (r_ISCO, eta = 1 - E_ISCO) "
    "reachability rather than full Novikov-Thorne disk spectral refitting."
)

# Galactic X-ray binary continuum-fitting dataset (declared.json, T2_spin benchmark)
XRAY_BINARY_SPINS: tuple[dict[str, Any], ...] = (
    {
        "name": "Cyg X-1",
        "M_Msun": 21.2,
        "M_minus": 2.2,
        "M_plus": 2.2,
        "a_lo": 0.9985,
        "a_hi": 1.0,
        "M_ref": "Miller-Jones+2021",
        "a_ref": "Zhao+2021, 3 sigma lower limit",
    },
    {
        "name": "GRS 1915+105",
        "M_Msun": 12.4,
        "M_minus": 1.8,
        "M_plus": 2.0,
        "a_lo": 0.98,
        "a_hi": 1.0,
        "M_ref": "Reid+2014",
        "a_ref": "McClintock+2006",
    },
    {
        "name": "GRO J1655-40",
        "M_Msun": 6.30,
        "M_minus": 0.27,
        "M_plus": 0.27,
        "M_alt": (5.4, 0.3, 0.3),
        "a_lo": 0.65,
        "a_hi": 0.75,
        "M_ref": "Greene+2001",
        "a_ref": "Shafee+2006",
    },
    {
        "name": "LMC X-1",
        "M_Msun": 10.91,
        "M_minus": 1.41,
        "M_plus": 1.41,
        "a_lo": 0.85,
        "a_hi": 0.97,
        "M_ref": "Orosz+2009",
        "a_ref": "Gou+2009",
    },
    {
        "name": "M33 X-7",
        "M_Msun": 15.65,
        "M_minus": 1.45,
        "M_plus": 1.45,
        "M_alt": (11.4, 1.7, 3.3),
        "a_lo": 0.79,
        "a_hi": 0.89,
        "M_ref": "Orosz+2007",
        "a_ref": "Liu+2008/2010",
    },
    {
        "name": "4U 1543-47",
        "M_Msun": 9.4,
        "M_minus": 1.0,
        "M_plus": 1.0,
        "a_lo": 0.70,
        "a_hi": 0.90,
        "M_ref": "Orosz 2003",
        "a_ref": "Shafee+2006",
    },
    {
        "name": "LMC X-3",
        "M_Msun": 6.98,
        "M_minus": 0.56,
        "M_plus": 0.56,
        "a_lo": 0.09,
        "a_hi": 0.38,
        "M_ref": "Orosz+2014",
        "a_ref": "Steiner+2014",
    },
    {
        "name": "XTE J1550-564",
        "M_Msun": 9.10,
        "M_minus": 0.61,
        "M_plus": 0.61,
        "a_lo": 0.06,
        "a_hi": 0.54,
        "M_ref": "Orosz+2011",
        "a_ref": "Steiner+2011",
    },
    {
        "name": "A0620-00",
        "M_Msun": 6.61,
        "M_minus": 0.25,
        "M_plus": 0.25,
        "M_alt": (5.86, 0.24, 0.24),
        "a_lo": -0.07,
        "a_hi": 0.31,
        "M_ref": "Cantrell+2010",
        "a_ref": "Gou+2010",
    },
)


def kerr_isco_and_efficiency(a_star: float) -> dict[str, float]:
    """Exact Bardeen-Press-Teukolsky Kerr r_ISCO, E_ISCO, and radiative efficiency eta = 1 - E_ISCO.

    Supports prograde (a_star >= 0) and retrograde (a_star < 0) equatorial orbits for |a_star| <= 1.
    """
    if not math.isfinite(a_star) or abs(a_star) > 1.0:
        raise ValueError(f"a_star must lie in [-1, 1], got {a_star!r}")
    if abs(a_star) == 1.0:
        r_is = 1.0 if a_star > 0.0 else 9.0
        e_is = math.sqrt(1.0 - 2.0 / (3.0 * r_is))
        return {"r_ISCO_M": r_is, "E_ISCO": e_is, "eta": 1.0 - e_is}

    sgn = 1.0 if a_star >= 0.0 else -1.0
    aa = abs(a_star)
    one_minus = max(0.0, 1.0 - aa)
    z1 = 1.0 + (max(0.0, 1.0 - aa * aa) ** (1.0 / 3.0)) * (
        ((1.0 + aa) ** (1.0 / 3.0)) + (one_minus ** (1.0 / 3.0))
    )
    z2 = math.sqrt(3.0 * aa * aa + z1 * z1)
    r_is = float(3.0 + z2 - sgn * math.sqrt(max(0.0, (3.0 - z1) * (3.0 + z1 + 2.0 * z2))))
    e_is = float(math.sqrt(1.0 - 2.0 / (3.0 * r_is)))
    return {"r_ISCO_M": r_is, "E_ISCO": e_is, "eta": float(1.0 - e_is)}


def _ell_over_m_sq(mass_msun: float, ell_km: float) -> float:
    _require_positive("mass_msun", mass_msun)
    _require_non_negative("ell_km", ell_km)
    ell_m = ell_km / (G_M_SUN_KM * mass_msun)
    return ell_m * ell_m


def _degenerate_horizon(l2: float) -> tuple[float, float]:
    """Return (r_degenerate, a_max) where F(r) = 2 r m(r) - r^2 reaches its maximum."""
    if l2 == 0.0:
        return 1.0, 1.0

    def _dF(rv: float) -> float:
        d = (rv ** 3) + 2.0 * l2
        return (2.0 * (rv ** 6) + 16.0 * l2 * (rv ** 3)) / (d * d) - 2.0 * rv

    rs = np.linspace(2.0, 0.05, 401)
    vals = [_dF(float(x)) for x in rs]
    for idx in range(len(rs) - 1):
        if vals[idx] < 0.0 < vals[idx + 1]:
            r_star = float(brentq(_dF, float(rs[idx + 1]), float(rs[idx]), xtol=1.0e-14))
            m_star = (r_star ** 3) / ((r_star ** 3) + 2.0 * l2)
            f_val = 2.0 * r_star * m_star - r_star * r_star
            return r_star, (math.sqrt(f_val) if f_val > 0.0 else 0.0)
    return 0.0, 0.0


def kerr_hayward_a_max(mass_msun: float, ell_km: float = DEFAULT_CORE_SCALE_KM) -> dict[str, float]:
    """Return Kerr-Hayward extremal spin bound a_max(M, ell) preserving an outer horizon."""
    l2 = _ell_over_m_sq(mass_msun, ell_km)
    r_deg, a_max = _degenerate_horizon(l2)
    return {
        "mass_Msun": float(mass_msun),
        "ell_km": float(ell_km),
        "ell_over_M": float(math.sqrt(l2)),
        "r_degenerate_M": float(r_deg),
        "a_max": float(a_max),
    }


def _outer_horizon(a_star: float, l2: float) -> float | None:
    r_deg, a_max = _degenerate_horizon(l2)
    if a_max <= 0.0 or abs(a_star) > a_max:
        return None
    if abs(a_star) == a_max:
        return r_deg
    if l2 == 0.0:
        return 1.0 + math.sqrt(max(0.0, 1.0 - a_star * a_star))
    return float(
        brentq(
            lambda rv: rv * rv - 2.0 * (rv ** 4) / ((rv ** 3) + 2.0 * l2) + a_star * a_star,
            r_deg,
            3.0,
            xtol=1.0e-14,
        )
    )


def _orbit_energy(r: float, a_star: float, l2: float) -> float | None:
    """Exact equatorial circular orbit specific energy E(r) in Kerr-Hayward (M=1)."""
    r2 = r * r
    r3 = r2 * r
    d = r3 + 2.0 * l2
    m = r3 / d
    mp = 6.0 * l2 * r2 / (d * d)
    mu = m / r
    mup = (mp * r - m) / r2

    g_tt = -(1.0 - 2.0 * mu)
    g_tp = -2.0 * a_star * mu
    g_pp = r2 + a_star * a_star + 2.0 * a_star * a_star * mu
    dg_tt = 2.0 * mup
    dg_tp = -2.0 * a_star * mup
    dg_pp = 2.0 * r + 2.0 * a_star * a_star * mup

    disc = dg_tp * dg_tp - dg_tt * dg_pp
    if disc < 0.0:
        return None
    om = (-dg_tp + math.sqrt(disc)) / dg_pp
    norm2 = -(g_tt + 2.0 * g_tp * om + g_pp * om * om)
    if norm2 <= 0.0:
        return None
    return float(-(g_tt + g_tp * om) / math.sqrt(norm2))


def _dE_dr(r: float, a_star: float, l2: float) -> float | None:
    h = max(1.0e-6 * r, 1.0e-7)
    ep1 = _orbit_energy(r + h, a_star, l2)
    em1 = _orbit_energy(r - h, a_star, l2)
    ep2 = _orbit_energy(r + 2.0 * h, a_star, l2)
    em2 = _orbit_energy(r - 2.0 * h, a_star, l2)
    if ep1 is None or em1 is None or ep2 is None or em2 is None:
        return None
    return float((8.0 * (ep1 - em1) - (ep2 - em2)) / (12.0 * h))


def kerr_hayward_isco_and_efficiency(
    mass_msun: float,
    a_star: float,
    ell_km: float = DEFAULT_CORE_SCALE_KM,
) -> dict[str, float]:
    """Compute Kerr-Hayward equatorial r_ISCO, E_ISCO, and eta = 1 - E_ISCO (M=1 units).

    Raises ValueError if |a_star| exceeds a_max(mass_msun, ell_km) (no horizon).
    """
    l2 = _ell_over_m_sq(mass_msun, ell_km)
    if l2 == 0.0:
        bpt = kerr_isco_and_efficiency(a_star)
        rp = 1.0 + math.sqrt(max(0.0, 1.0 - a_star * a_star))
        bpt["r_plus_M"] = float(rp)
        return bpt

    rp = _outer_horizon(a_star, l2)
    if rp is None:
        raise ValueError(f"|a_star|={abs(a_star):.6f} exceeds horizon bound a_max at M={mass_msun}, ell={ell_km}")

    prev_r: float | None = None
    for exp_k in range(15, -90, -1):
        rv = rp + (10.0 ** (exp_k / 10.0))
        deriv = _dE_dr(rv, a_star, l2)
        if deriv is None or deriv <= 0.0:
            if prev_r is None:
                break
            lo, hi = rv, prev_r
            for _ in range(90):
                mid = 0.5 * (lo + hi)
                d_mid = _dE_dr(mid, a_star, l2)
                if d_mid is None or d_mid <= 0.0:
                    lo = mid
                else:
                    hi = mid
                if hi - lo < 1.0e-12 * hi:
                    break
            e_is = _orbit_energy(hi, a_star, l2)
            if e_is is None:
                break
            return {
                "r_ISCO_M": float(hi),
                "E_ISCO": float(e_is),
                "eta": float(1.0 - e_is),
                "r_plus_M": float(rp),
            }
        prev_r = rv

    raise RuntimeError(f"Failed to bracket Kerr-Hayward ISCO for M={mass_msun}, a_*={a_star}, ell={ell_km}")


def kerr_equivalent_max_spin_curve(
    masses_msun: Sequence[float] = (2.0, 2.5, 3.0, 4.0, 5.0, 6.0, 7.0, 8.0, 10.0),
    ell_km: float = DEFAULT_CORE_SCALE_KM,
) -> list[dict[str, float]]:
    """Compute extremal Kerr-Hayward eta_max(M) and Kerr-equivalent max spin curve a_max^Kerr(M).

    Kerr-Hayward is evaluated at a_* = a_max * (1 - 1e-10) just below the horizon merger bound
    for phenomenological ell = 2.201673 km.
    """
    rows: list[dict[str, float]] = []
    for m in masses_msun:
        bound = kerr_hayward_a_max(float(m), ell_km=ell_km)
        a_max = bound["a_max"]
        if a_max <= 0.0:
            rows.append(
                {
                    "mass_Msun": float(m),
                    "ell_over_M": bound["ell_over_M"],
                    "a_max_KH": 0.0,
                    "r_ISCO_min_M": float("nan"),
                    "eta_max": float("nan"),
                    "a_Kerr_equiv_by_eta": float("nan"),
                    "a_Kerr_equiv_by_risco": float("nan"),
                }
            )
            continue

        ext = kerr_hayward_isco_and_efficiency(float(m), a_max * (1.0 - 1.0e-10), ell_km=ell_km)
        a_eq_eta = float(
            brentq(lambda av: kerr_isco_and_efficiency(av)["eta"] - ext["eta"], -0.9999999, 0.99999999, xtol=1.0e-12)
        )
        a_eq_risco = float(
            brentq(
                lambda av: kerr_isco_and_efficiency(av)["r_ISCO_M"] - ext["r_ISCO_M"],
                -0.9999999,
                0.99999999,
                xtol=1.0e-12,
            )
        )
        rows.append(
            {
                "mass_Msun": float(m),
                "ell_over_M": bound["ell_over_M"],
                "a_max_KH": float(a_max),
                "r_ISCO_min_M": float(ext["r_ISCO_M"]),
                "eta_max": float(ext["eta"]),
                "a_Kerr_equiv_by_eta": a_eq_eta,
                "a_Kerr_equiv_by_risco": a_eq_risco,
            }
        )
    return rows


def _check_mass_window(
    m_central: float,
    m_minus: float,
    m_plus: float,
    r_obs_lo: float,
    r_obs_hi: float,
    eta_obs_lo: float,
    eta_obs_hi: float,
    ell_km: float,
    n_grid: int = 21,
) -> dict[str, Any]:
    masses = np.linspace(m_central - m_minus, m_central + m_plus, n_grid)
    pass_count = 0
    best_a_max = 0.0
    best_eta_max = 0.0
    best_r_min = float("inf")

    for mv in masses:
        m_val = float(mv)
        a_max = kerr_hayward_a_max(m_val, ell_km=ell_km)["a_max"]
        if a_max <= 0.0:
            continue
        pro = kerr_hayward_isco_and_efficiency(m_val, a_max * (1.0 - 1.0e-10), ell_km=ell_km)
        ret = kerr_hayward_isco_and_efficiency(m_val, -a_max * (1.0 - 1.0e-10), ell_km=ell_km)
        r_kh_lo, r_kh_hi = pro["r_ISCO_M"], ret["r_ISCO_M"]
        eta_kh_lo, eta_kh_hi = ret["eta"], pro["eta"]
        best_a_max = max(best_a_max, a_max)
        best_eta_max = max(best_eta_max, eta_kh_hi)
        best_r_min = min(best_r_min, r_kh_lo)
        intersects_r = max(r_kh_lo, r_obs_lo) <= min(r_kh_hi, r_obs_hi)
        intersects_eta = max(eta_kh_lo, eta_obs_lo) <= min(eta_kh_hi, eta_obs_hi)
        if intersects_r and intersects_eta:
            pass_count += 1

    return {
        "M_central": float(m_central),
        "M_range": [float(m_central - m_minus), float(m_central + m_plus)],
        "passed": pass_count > 0,
        "n_mass_points_passing": pass_count,
        "n_mass_points": n_grid,
        "KH_a_max_upper": float(best_a_max),
        "KH_r_min_M": float(best_r_min),
        "KH_eta_max": float(best_eta_max),
    }


def evaluate_xray_binary_spins(ell_km: float = DEFAULT_CORE_SCALE_KM) -> dict[str, Any]:
    """Test whether all 9 Galactic X-ray binaries lie within Kerr-Hayward (r_ISCO, eta) bounds.

    Both primary and alternative literature mass intervals (where defined) are checked.
    """
    _require_non_negative("ell_km", ell_km)
    rows: list[dict[str, Any]] = []
    passed_count = 0

    for src in XRAY_BINARY_SPINS:
        k_lo = kerr_isco_and_efficiency(src["a_lo"])
        k_hi = kerr_isco_and_efficiency(src["a_hi"])
        r_obs_lo, r_obs_hi = k_hi["r_ISCO_M"], k_lo["r_ISCO_M"]
        eta_obs_lo, eta_obs_hi = k_lo["eta"], k_hi["eta"]

        prim = _check_mass_window(
            src["M_Msun"],
            src["M_minus"],
            src["M_plus"],
            r_obs_lo,
            r_obs_hi,
            eta_obs_lo,
            eta_obs_hi,
            ell_km,
        )
        alt_res = None
        if "M_alt" in src:
            ma, mm, mp = src["M_alt"]
            alt_res = _check_mass_window(
                ma, mm, mp, r_obs_lo, r_obs_hi, eta_obs_lo, eta_obs_hi, ell_km
            )
        passed = prim["passed"] and (alt_res["passed"] if alt_res is not None else True)
        if passed:
            passed_count += 1

        rows.append(
            {
                "name": src["name"],
                "M_Msun": src["M_Msun"],
                "a_interval_Kerr": [src["a_lo"], src["a_hi"]],
                "eta_obs_interval": [eta_obs_lo, eta_obs_hi],
                "r_ISCO_obs_interval": [r_obs_lo, r_obs_hi],
                "primary_mass_check": prim,
                "alt_mass_check": alt_res,
                "passed": passed,
            }
        )

    return {
        "ell_km": float(ell_km),
        "passed_count": passed_count,
        "total_count": len(rows),
        "all_passed": passed_count == len(rows),
        "caveat": PHENOMENOLOGICAL_CAVEAT,
        "binaries": rows,
    }
