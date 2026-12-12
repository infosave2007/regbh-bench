"""Regular Hayward and Kerr-Hayward geometry, horizon census bounds, and Hawking Page curves."""
from __future__ import annotations

import math
from typing import Any

import numpy as np
from scipy.optimize import brentq

G_M_SUN_KM = 1.476625038
DEFAULT_CORE_SCALE_KM = 2.2016728785467903


def _require_positive(name: str, val: float) -> None:
    if not math.isfinite(val) or val <= 0.0:
        raise ValueError(f"{name} must be finite and strictly positive, got {val!r}")


def _require_non_negative(name: str, val: float) -> None:
    if not math.isfinite(val) or val < 0.0:
        raise ValueError(f"{name} must be finite and non-negative, got {val!r}")


def hayward_invariants(r: float, mass: float = 1.0, ell: float = 1.0) -> dict[str, float]:
    """Evaluate Hayward metric function, curvature invariants, and effective energy conditions at r > 0.

    Matches exact symbolic derivatives of f(r) = 1 - 2*M*r^2 / (r^3 + 2*M*ell^2):
      lim_{r->0} K(r) = 24 / ell^4, lim_{r->0} R(r) = 12 / ell^2, lim_{r->0} C^2(r) = 0,
      while for ell = 0, K(r) = C^2(r) = 48 * M^2 / r^6 (Schwarzschild limit).
    """
    _require_positive("r", r)
    _require_positive("mass", mass)
    _require_non_negative("ell", ell)

    m = mass
    l2 = ell * ell
    r2 = r * r
    r3 = r2 * r
    denom = r3 + 2.0 * m * l2
    f_val = 1.0 - (2.0 * m * r2) / denom

    # Exact derivatives f'(r), f''(r)
    fp = 2.0 * m * r * (r3 - 4.0 * m * l2) / (denom * denom)
    fpp = -2.0 * m * (2.0 * (r3 ** 2) - 20.0 * m * l2 * r3 + 8.0 * (m * m) * (l2 * l2)) / (denom ** 3)

    ricci_r = (2.0 * (1.0 - f_val)) / r2 - (4.0 * fp) / r - fpp
    # K = f''^2 + 4 (f'/r)^2 + 4 ((1-f)/r^2)^2
    kretschmann = (fpp * fpp) + 4.0 * ((fp / r) ** 2) + 4.0 * (((1.0 - f_val) / r2) ** 2)
    # Exact static spherical Weyl invariant: C^2 = (1/3) * (f'' - 2 f'/r - 2*(1-f)/r^2)^2
    weyl_term = fpp - (2.0 * fp) / r - (2.0 * (1.0 - f_val)) / r2
    weyl_c2 = (weyl_term * weyl_term) / 3.0

    rho_eff_8pi = (12.0 * m * m * l2) / (denom * denom)
    sec_8pi = (48.0 * m * m * l2 * (r3 - m * l2)) / (denom ** 3)

    return {
        "f_r": float(f_val),
        "Kretschmann_K": float(kretschmann),
        "Ricci_R": float(ricci_r),
        "Weyl_C2": float(weyl_c2),
        "rho_eff_8pi": float(rho_eff_8pi),
        "SEC_8pi": float(sec_8pi),
    }


def kerr_hayward_horizon_check(a_star: float, ell_over_m: float, n_grid: int = 4000) -> dict[str, Any]:
    """Check horizon existence min_{r>0} (r^2 - 2 r m(r) + a_*^2) <= 0 in M=1 units."""
    _require_non_negative("ell_over_m", ell_over_m)
    if not math.isfinite(a_star) or abs(a_star) > 1.0:
        raise ValueError(f"a_star must lie in [-1, 1], got {a_star!r}")
    r = np.linspace(0.05, 2.5, n_grid)
    m_r = (r ** 3) / (r ** 3 + 2.0 * (ell_over_m ** 2))
    delta = r * r - 2.0 * r * m_r + a_star * a_star
    d_min = float(np.min(delta))
    return {"has_horizon": bool(d_min <= 0.0), "delta_min": d_min}


def hayward_extremal_mass_msun(ell_km: float = DEFAULT_CORE_SCALE_KM) -> float:
    """Exact zero-temperature extremal remnant mass M_crit = (3*sqrt(3)/4) * ell in M_sun."""
    _require_non_negative("ell_km", ell_km)
    return float((3.0 * math.sqrt(3.0) / 4.0) * (ell_km / G_M_SUN_KM))


def hayward_horizon_and_temperature(mass: float, ell: float = 1.0) -> tuple[float, float]:
    """Return outer horizon r_+ and Hawking temperature T_H = f'(r_+)/(4*pi)."""
    _require_positive("mass", mass)
    _require_non_negative("ell", ell)
    if ell == 0.0:
        return float(2.0 * mass), float(1.0 / (8.0 * math.pi * mass))

    m_crit = (3.0 * math.sqrt(3.0) / 4.0) * ell
    if mass <= m_crit * (1.0 + 1.0e-12):
        return float(math.sqrt(3.0) * ell), 0.0

    r_plus = float(
        brentq(
            lambda r: r ** 3 - 2.0 * mass * (r ** 2) + 2.0 * mass * (ell ** 2),
            math.sqrt(3.0) * ell,
            2.0 * mass + 0.1,
            xtol=1.0e-13,
        )
    )
    den = (r_plus ** 3 + 2.0 * mass * (ell ** 2)) ** 2
    fp = 2.0 * mass * r_plus * (r_plus ** 3 - 4.0 * mass * (ell ** 2)) / den
    return r_plus, float(max(0.0, fp / (4.0 * math.pi)))


def simulate_hayward_page_curve(
    m0: float = 3.5,
    ell: float = 1.0,
    sigma_0: float = 3.0e5,
    dt: float = 0.02,
    n_steps: int = 1000,
    s_rem_offset: float = 0.5,
) -> dict[str, Any]:
    """Integrate regularized Stefan-Boltzmann evaporation and unitary Page entropy curve."""
    _require_positive("ell", ell)
    _require_positive("dt", dt)
    if n_steps < 1 or m0 <= (3.0 * math.sqrt(3.0) / 4.0) * ell:
        raise ValueError("m0 must exceed extremal mass (3*sqrt(3)/4)*ell and n_steps >= 1")

    m_crit = (3.0 * math.sqrt(3.0) / 4.0) * ell
    rp_crit = math.sqrt(3.0) * ell
    s_bh_crit = math.pi * rp_crit * rp_crit

    m_cur = float(m0)
    s_rad_th = 0.0
    series: list[dict[str, float]] = []
    t_page = None

    for step in range(n_steps + 1):
        rp, th = hayward_horizon_and_temperature(m_cur, ell=ell)
        s_bh = math.pi * rp * rp
        s_avail = max(0.0, s_bh - s_bh_crit) + s_rem_offset
        s_page = min(s_rad_th, s_avail)
        if t_page is None and s_rad_th >= s_avail:
            t_page = step * dt

        series.append(
            {
                "t": round(step * dt, 6),
                "M": m_cur,
                "T_H": th,
                "S_BH": s_bh,
                "S_rad_thermal": s_rad_th,
                "S_Page_unitary": s_page,
            }
        )

        if step < n_steps:
            lum = sigma_0 * 4.0 * math.pi * (rp ** 2) * (th ** 4)
            dm = min(lum * dt, max(0.0, m_cur - m_crit))
            if dm > 0.0 and th > 1.0e-12:
                s_rad_th += (4.0 / 3.0) * dm / th
            m_cur = max(m_crit, m_cur - dm)

    s_page_peak = max(r["S_Page_unitary"] for r in series)
    return {
        "M_crit_over_ell": float(m_crit / ell),
        "M_final_over_ell": float(series[-1]["M"] / ell),
        "t_Page": float(t_page) if t_page is not None else 0.0,
        "S_Page_peak": float(s_page_peak),
        "S_Page_final": float(series[-1]["S_Page_unitary"]),
        "S_thermal_final": float(series[-1]["S_rad_thermal"]),
        "time_series": series,
    }


def inner_extremal_diagnostic(mass: float = 5.0, ell: float = 1.0) -> dict[str, Any]:
    """Compare surface gravities (kappa_+, kappa_-) of standard Hayward vs. an illustrative inner-extremal toy metric.

    Following Carballo-Rubio et al. (2022, arXiv:2204.06097), the inner-extremal comparison metric is:
      f_IE(r) = (r - r_+) * (r - r_-)^3 / [(r - r_+) * (r - r_-)^3 + 2 * M * r^2 * (r + b)],
    with b(M, ell) = r_+ * r_-^3 / (2 * M * ell^2), which shares the same ADM mass M, de Sitter core
    scale ell, outer/inner radii (r_+, r_-), and strictly positive denominator while setting kappa_- = 0.

    CAVEAT: Illustrative toy comparison ONLY. Setting kappa_- = 0 requires mass-dependent parameter
    fine-tuning b(M, ell) (generic fixed-action solutions admit kappa_- = 0 at most at a single fine-tuned
    mass; see arXiv:2404.07058). Vanishing kappa_- eliminates exponential mass inflation (~ e^{kappa_- v})
    but does NOT prove dynamical stability against polynomial curvature growth and is NOT derived from
    a healthy 4D covariant action.
    """
    _require_positive("mass", mass)
    _require_positive("ell", ell)
    m_crit = (3.0 * math.sqrt(3.0) / 4.0) * ell
    if mass <= m_crit * (1.0 + 1.0e-12):
        raise ValueError(f"mass ({mass}) must exceed extremal mass (3*sqrt(3)/4)*ell ({m_crit:.6f}) so r_+ > r_- > 0")

    roots = np.roots([1.0, -2.0 * mass, 0.0, 2.0 * mass * (ell ** 2)])
    pos_roots = sorted(float(z.real) for z in roots if abs(z.imag) < 1.0e-11 and z.real > 0.0)
    if len(pos_roots) < 2:
        raise RuntimeError(f"Failed to resolve two positive Hayward horizons for mass={mass}, ell={ell}")
    r_minus, r_plus = pos_roots[0], pos_roots[1]

    def _hayward_kappa(rv: float) -> float:
        den = (rv ** 3 + 2.0 * mass * (ell ** 2)) ** 2
        fp = 2.0 * mass * rv * (rv ** 3 - 4.0 * mass * (ell ** 2)) / den
        return abs(fp) / 2.0

    b_param = (r_plus * (r_minus ** 3)) / (2.0 * mass * (ell ** 2))
    r_grid = np.linspace(0.0, 3.0 * mass, 4000)
    denom_grid = (r_grid - r_plus) * ((r_grid - r_minus) ** 3) + 2.0 * mass * (r_grid ** 2) * (r_grid + b_param)
    kappa_plus_ie = ((r_plus - r_minus) ** 3) / (4.0 * mass * (r_plus ** 2) * (r_plus + b_param))

    caveat = (
        "Illustrative toy comparison ONLY: kappa_- = 0 requires mass-dependent parameter fine-tuning "
        "b(M, ell) (generic fixed-action theories only hit kappa_- = 0 at a single mass; arXiv:2404.07058), "
        "does NOT prove dynamical stability against polynomial growth, and has NO healthy 4D covariant action."
    )
    return {
        "mass": float(mass),
        "ell": float(ell),
        "r_minus": float(r_minus),
        "r_plus": float(r_plus),
        "hayward_kappa_plus": float(_hayward_kappa(r_plus)),
        "hayward_kappa_minus": float(_hayward_kappa(r_minus)),
        "inner_extremal_b_param": float(b_param),
        "inner_extremal_kappa_plus": float(kappa_plus_ie),
        "inner_extremal_kappa_minus": 0.0,
        "inner_extremal_denominator_min": float(np.min(denom_grid)),
        "caveat": caveat,
    }
