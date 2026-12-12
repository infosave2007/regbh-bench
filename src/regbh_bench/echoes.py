"""Gravitational-wave echo comb, inverse core reconstruction, matched-filter SNR, and LVK census."""
from __future__ import annotations

import csv
import math
from pathlib import Path
from typing import Any, Optional, Sequence

import numpy as np
from scipy.integrate import quad
from scipy.optimize import brentq

from .hayward import DEFAULT_CORE_SCALE_KM, G_M_SUN_KM, kerr_hayward_horizon_check

C_KM_S = 299792.458
C_SI = 299792458.0
G_SI = 6.67430e-11
M_SUN_KG = 1.98847e30
MPC_M = 3.085677581491367e22
_TRAPZ = getattr(np, "trapezoid", None) or getattr(np, "trapz")

GWTC_BENCHMARK_EVENTS: tuple[dict[str, Any], ...] = (
    {"name": "GW170817", "catalog": "GWTC-1-confident", "M_final_Msun": 2.800, "D_L_Mpc": 40.0, "chi_eff": 0.0},
    {"name": "GW190425", "catalog": "GWTC-2.1-confident", "M_final_Msun": 3.230, "D_L_Mpc": 150.0, "chi_eff": 0.07},
    {"name": "GW230529_181500", "catalog": "GWTC-4.1", "M_final_Msun": 4.826, "D_L_Mpc": 203.0, "chi_eff": -0.10},
    {"name": "GW200115_042309", "catalog": "GWTC-3-confident", "M_final_Msun": 7.200, "D_L_Mpc": 290.0, "chi_eff": -0.15},
    {"name": "GW230518_125908", "catalog": "GWTC-4.1", "M_final_Msun": 9.1295, "D_L_Mpc": 236.0, "chi_eff": -0.01},
    {"name": "GW150914", "catalog": "GWTC-2.1-confident", "M_final_Msun": 61.500, "D_L_Mpc": 470.0, "chi_eff": -0.04},
)


def kerr_hayward_echo_comb_hz(mass_msun: float, a_star: float, ell_km: float) -> float:
    """Compute tortoise-cavity fundamental echo comb spacing Delta_f [Hz].

    Returns 0.0 when a classical horizon exists (ell=0 Kerr or subcritical ell/M).
    """
    if mass_msun <= 0.0 or ell_km <= 0.0:
        return 0.0
    m_km = G_M_SUN_KM * mass_msun
    ell_m = ell_km / m_km
    r_grid = np.linspace(0.25, 2.0, 200)
    deltas = (r_grid ** 2) - 2.0 * ((r_grid ** 4) / ((r_grid ** 3) + 2.0 * (ell_m ** 2))) + a_star * a_star
    if float(np.min(deltas)) <= 1.0e-4:
        return 0.0

    r_ph = 2.0 * (1.0 + math.cos((2.0 / 3.0) * math.acos(-abs(a_star))))
    r_wall = float(r_grid[int(np.argmin(deltas))])

    def _integrand(rv: float) -> float:
        m_r = (rv ** 3) / ((rv ** 3) + 2.0 * (ell_m ** 2))
        del_r = rv * rv - 2.0 * m_r * rv + a_star * a_star
        return (rv * rv + a_star * a_star) / del_r

    half_tortoise_m, _ = quad(_integrand, max(0.05, r_wall), r_ph, epsabs=1.0e-8, epsrel=1.0e-8)
    dt_echo_s = 2.0 * half_tortoise_m * (m_km / C_KM_S)
    return float(1.0 / dt_echo_s)


def reconstruct_core_scale_km(
    harmonics_hz: Sequence[float],
    mass_msun: float,
    a_star: float,
) -> dict[str, float]:
    """Invert echo harmonics n = 1..K to reconstruct regular core scale ell [km]."""
    freqs = np.asarray(harmonics_hz, dtype=np.float64)
    n_idx = np.arange(1, len(freqs) + 1, dtype=np.float64)
    df_est = float(np.dot(n_idx, freqs) / np.dot(n_idx, n_idx))
    grid = np.linspace(1.5, 6.0, 90)
    vals = [kerr_hayward_echo_comb_hz(mass_msun, a_star, float(e)) for e in grid]
    lo, hi = 1.9, 5.0
    for i in range(len(grid) - 1):
        if vals[i] > 0.0 and (vals[i] - df_est) * (vals[i + 1] - df_est) <= 0.0:
            lo, hi = float(grid[i]), float(grid[i + 1])
            break
    ell_rec = float(brentq(lambda e: kerr_hayward_echo_comb_hz(mass_msun, a_star, e) - df_est, lo, hi, xtol=1.0e-6))
    return {"df_est_Hz": df_est, "ell_reconstructed_km": ell_rec}


def detector_asd(freq_hz: np.ndarray, detector: str) -> np.ndarray:
    """Analytical colored amplitude spectral density sqrt(S_n(f)) [Hz^-1/2] across 20..5000 Hz."""
    f = np.asarray(freq_hz, dtype=np.float64)
    if detector == "aLIGO_O4":
        s0 = 4.5e-24
        return s0 * np.sqrt((28.0 / f) ** 7.0 + (180.0 / f) ** 1.4 + 0.65 + (f / 290.0) ** 2.0)
    if detector == "LIGO_Asharp_O5":
        s0 = 2.0e-24
        return s0 * np.sqrt((22.0 / f) ** 7.0 + (170.0 / f) ** 1.4 + 0.55 + (f / 320.0) ** 2.0)
    if detector == "Einstein_Telescope_ETD":
        s0 = 3.5e-25
        return s0 * np.sqrt((8.0 / f) ** 8.0 + (70.0 / f) ** 1.8 + 0.50 + (f / 850.0) ** 1.8)
    raise ValueError(f"Unknown detector {detector!r}")


def echo_energy_spectrum(
    freq_hz: np.ndarray,
    mass_msun: float,
    a_star: float,
    reflectivity: float,
    delta_f_hz: float,
) -> np.ndarray:
    """Lorentzian-comb spectral energy density dE_echo/df [J/Hz] for horizonless echoes."""
    f = np.asarray(freq_hz, dtype=np.float64)
    if reflectivity <= 0.0 or delta_f_hz <= 0.0 or mass_msun > 10.0 or delta_f_hz > float(f[-1]):
        return np.zeros_like(f)
    f_env_center = 2400.0 * (4.8 / mass_msun)
    bw = 1100.0 * (4.8 / mass_msun)
    envelope = np.exp(-0.5 * ((f - f_env_center) / bw) ** 2)

    gamma_comb = max(22.0, delta_f_hz * (1.0 - reflectivity) / (math.pi * math.sqrt(max(reflectivity, 1.0e-4))))
    comb = np.zeros_like(f)
    for n_harm in range(1, 5):
        fn = n_harm * delta_f_hz
        comb += 1.0 / (1.0 + ((f - fn) / gamma_comb) ** 2)

    raw = envelope * comb
    norm = float(_TRAPZ(raw, f))
    if norm <= 0.0:
        return np.zeros_like(f)
    e_echo_total = 0.004 * (reflectivity ** 2) * (mass_msun * M_SUN_KG) * (C_SI ** 2)
    return e_echo_total * (raw / norm)


def boltzmann_reflectivity(freq_hz: np.ndarray | float, mass_msun: float) -> np.ndarray:
    """Schwarzschild thermal Boltzmann wall reflectivity R_B(f) = exp(-4*pi*omega*M) = exp(-8*pi^2*f*G*M/c^3).

    At the l=2 Schwarzschild QNM (omega*M = 0.37367), R_B = exp(-4*pi*0.37367) ~= 0.00914,
    suppressing thermal echo amplitudes well below phenomenological constant R = 0.50 upper bounds.
    """
    if mass_msun <= 0.0:
        raise ValueError(f"mass_msun must be strictly positive, got {mass_msun!r}")
    f = np.asarray(freq_hz, dtype=np.float64)
    t_m = (G_SI * mass_msun * M_SUN_KG) / (C_SI ** 3)
    omega_m = 2.0 * math.pi * f * t_m
    return np.exp(-4.0 * math.pi * omega_m)


def matched_filter_snr_and_horizon(
    freq_hz: np.ndarray,
    dE_df: np.ndarray,
    asd: np.ndarray,
    dist_mpc: float,
) -> tuple[float, float]:
    """Compute sky-averaged colored-noise optimal matched-filter echo SNR and SNR=8 horizon [Mpc].

    Uses the Flanagan & Hughes (1998, Eq. 5.1) sky-averaged prefactor 2*G / (5 * pi^2 * c^3 * D_L^2).
    """
    if float(np.max(dE_df)) <= 0.0 or dist_mpc <= 0.0:
        return 0.0, 0.0
    sn = asd * asd
    pref = (2.0 * G_SI) / (5.0 * (math.pi ** 2) * (C_SI ** 3) * ((dist_mpc * MPC_M) ** 2))
    integrand = dE_df / ((freq_hz * freq_hz) * sn)
    snr2 = pref * float(_TRAPZ(integrand, freq_hz))
    snr = math.sqrt(max(0.0, snr2))
    return float(snr), float(dist_mpc * (snr / 8.0))


def evaluate_detector_hierarchy(
    mass_msun: float = 4.80,
    a_star: float = 0.88,
    ell_km: float = DEFAULT_CORE_SCALE_KM,
    reflectivity: float = 0.50,
    dist_mpc: float = 40.0,
) -> dict[str, Any]:
    """Evaluate colored-noise echo SNR across aLIGO O4, LIGO A#, and Einstein Telescope ET-D."""
    delta_f = kerr_hayward_echo_comb_hz(mass_msun, a_star, ell_km)
    f_grid = np.linspace(20.0, 5000.0, 9961)
    dE = echo_energy_spectrum(f_grid, mass_msun, a_star, reflectivity, delta_f)

    rows: list[dict[str, Any]] = []
    for det in ("aLIGO_O4", "LIGO_Asharp_O5", "Einstein_Telescope_ETD"):
        asd = detector_asd(f_grid, det)
        snr, hor = matched_filter_snr_and_horizon(f_grid, dE, asd, dist_mpc)
        rows.append({"detector": det, "SNR": snr, "horizon_SNR8_Mpc": hor})

    return {
        "mass_Msun": float(mass_msun),
        "a_star": float(a_star),
        "ell_km": float(ell_km),
        "reflectivity": float(reflectivity),
        "dist_Mpc": float(dist_mpc),
        "Delta_f_Hz": float(delta_f),
        "detectors": rows,
    }


def _to_float(val: Optional[str]) -> Optional[float]:
    if val is None or val.strip() == "":
        return None
    try:
        num = float(val)
        return num if math.isfinite(num) else None
    except ValueError:
        return None


def load_gwtc_csv(csv_path: str | Path) -> list[dict[str, Any]]:
    """Load and deduplicate a GWOSC GWTC event table CSV by latest event version."""
    path = Path(csv_path)
    latest: dict[str, dict[str, Any]] = {}
    with path.open(newline="", encoding="utf-8") as fh:
        for row in csv.DictReader(fh):
            name = (row.get("commonName") or row.get("id") or "").strip()
            if not name:
                continue
            ver = int(_to_float(row.get("version")) or 0)
            mf = _to_float(row.get("final_mass_source"))
            mtot = _to_float(row.get("total_mass_source"))
            m1 = _to_float(row.get("mass_1_source"))
            m2 = _to_float(row.get("mass_2_source"))
            if mf is None and mtot is not None:
                mf = 0.95 * mtot
            elif mf is None and m1 is not None and m2 is not None:
                mf = 0.95 * (m1 + m2)
            dl = _to_float(row.get("luminosity_distance"))
            chi = _to_float(row.get("chi_eff"))
            if mf is None or mf <= 0.0 or dl is None or dl <= 0.0:
                continue
            prev = latest.get(name)
            if prev is None or ver >= prev["version"]:
                latest[name] = {
                    "name": name,
                    "version": ver,
                    "catalog": row.get("catalog.shortName", ""),
                    "M_final_Msun": float(mf),
                    "D_L_Mpc": float(dl),
                    "chi_eff": float(chi) if chi is not None else 0.0,
                }
    return list(latest.values())


def run_catalog_horizon_census(
    events: Optional[Sequence[dict[str, Any]]] = None,
    ell_km: float = DEFAULT_CORE_SCALE_KM,
    a_star: float = 0.88,
    reflectivity: float = 0.50,
) -> dict[str, Any]:
    """Run exact Kerr-Hayward horizon & ET-D echo SNR census over a sequence of LVK mergers."""
    ev_list = list(GWTC_BENCHMARK_EVENTS if events is None else events)
    f_grid = np.linspace(20.0, 5000.0, 9961)
    asd_et = detector_asd(f_grid, "Einstein_Telescope_ETD")

    rows: list[dict[str, Any]] = []
    heavy_count = 0
    heavy_with_horizon = 0
    horizonless_rows: list[dict[str, Any]] = []

    for ev in sorted(ev_list, key=lambda item: float(item["M_final_Msun"])):
        mf = float(ev["M_final_Msun"])
        dl = float(ev["D_L_Mpc"])
        ell_over_m = ell_km / (G_M_SUN_KM * mf)
        hchk = kerr_hayward_horizon_check(a_star, ell_over_m)
        has_h = hchk["has_horizon"]
        df_hz = kerr_hayward_echo_comb_hz(mf, a_star, ell_km) if not has_h else 0.0
        if not has_h and mf < 10.0:
            dE = echo_energy_spectrum(f_grid, mf, a_star, reflectivity, df_hz)
            snr_et, hor_et = matched_filter_snr_and_horizon(f_grid, dE, asd_et, dl)
        else:
            snr_et, hor_et = 0.0, 0.0

        row = {
            "name": ev["name"],
            "catalog": ev.get("catalog", ""),
            "M_final_Msun": mf,
            "D_L_Mpc": dl,
            "ell_over_M": ell_over_m,
            "has_horizon": has_h,
            "Delta_min": hchk["delta_min"],
            "echo_Delta_f_Hz": df_hz,
            "ET_D_echo_SNR": snr_et,
            "ET_D_horizon_SNR8_Mpc": hor_et,
        }
        rows.append(row)
        if mf > 10.0:
            heavy_count += 1
            if has_h:
                heavy_with_horizon += 1
        if not has_h:
            horizonless_rows.append(row)

    return {
        "ell_km": float(ell_km),
        "a_star": float(a_star),
        "total_events": len(rows),
        "heavy_bbh_gt10Msun_count": heavy_count,
        "heavy_bbh_classical_horizon_fraction": (heavy_with_horizon / heavy_count) if heavy_count else 1.0,
        "horizonless_count": len(horizonless_rows),
        "horizonless_events": horizonless_rows,
        "events": rows,
    }
