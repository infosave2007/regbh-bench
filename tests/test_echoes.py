"""Tests for echo comb inversion, colored-noise matched filter, and LVK catalog census."""
from __future__ import annotations

import math

import numpy as np
import pytest

from regbh_bench.echoes import (
    C_SI,
    DEFAULT_CORE_SCALE_KM,
    G_SI,
    MPC_M,
    boltzmann_reflectivity,
    echo_energy_spectrum,
    evaluate_detector_hierarchy,
    kerr_hayward_echo_comb_hz,
    matched_filter_snr_and_horizon,
    reconstruct_core_scale_km,
    run_catalog_horizon_census,
)


def test_kerr_and_subcritical_horizon_give_zero_echoes() -> None:
    assert kerr_hayward_echo_comb_hz(4.8, 0.88, 0.0) == 0.0
    assert kerr_hayward_echo_comb_hz(4.8, 0.88, 1.2) == 0.0


def test_inverse_echo_comb_recovery() -> None:
    df = kerr_hayward_echo_comb_hz(4.80, 0.88, DEFAULT_CORE_SCALE_KM)
    assert 1950.0 < df < 1985.0
    rng = np.random.default_rng(20261209)
    noisy = np.arange(1, 9, dtype=float) * df * (1.0 + rng.normal(0.0, 0.01, size=8))
    rec = reconstruct_core_scale_km(noisy, 4.80, 0.88)
    rel_err = abs(rec["ell_reconstructed_km"] - DEFAULT_CORE_SCALE_KM) / DEFAULT_CORE_SCALE_KM
    assert rel_err < 0.01


def test_flanagan_hughes_prefactor_exact() -> None:
    freq = np.linspace(100.0, 200.0, 1001)
    dE = np.full_like(freq, 1.0e44)
    asd = np.full_like(freq, 1.0e-23)
    dist_mpc = 40.0
    snr, horizon = matched_filter_snr_and_horizon(freq, dE, asd, dist_mpc)

    expected_pref = (2.0 * G_SI) / (5.0 * (math.pi ** 2) * (C_SI ** 3) * ((dist_mpc * MPC_M) ** 2))
    # Integral of 1 / f^2 over [100, 200] is (1/100 - 1/200) = 0.005
    expected_snr = math.sqrt(expected_pref * (1.0e44 / 1.0e-46) * 0.005)
    assert math.isclose(snr, expected_snr, rel_tol=1.0e-5)
    assert math.isclose(horizon, dist_mpc * (expected_snr / 8.0), rel_tol=1.0e-5)


def test_boltzmann_reflectivity_and_offband_guard() -> None:
    # Schwarzschild fundamental l=2 QNM frequency: omega * M = 0.37367 -> R_B = exp(-4*pi*0.37367)
    mass_msun = 4.80
    t_m = (G_SI * mass_msun * 1.98847e30) / (C_SI ** 3)
    f_qnm = 0.37367 / (2.0 * math.pi * t_m)
    r_qnm = float(boltzmann_reflectivity(f_qnm, mass_msun))
    assert math.isclose(r_qnm, math.exp(-4.0 * math.pi * 0.37367), rel_tol=1.0e-9)
    assert abs(r_qnm - 0.00914) < 1.0e-4

    f_grid = np.linspace(20.0, 5000.0, 200)
    assert float(np.max(echo_energy_spectrum(f_grid, 2.80, 0.88, 0.50, 17007.0))) == 0.0
    with pytest.raises(ValueError):
        boltzmann_reflectivity(f_qnm, 0.0)


def test_detector_hierarchy_and_lvk_census() -> None:
    res = evaluate_detector_hierarchy(4.80, 0.88, DEFAULT_CORE_SCALE_KM, 0.50, 40.0)
    by_det = {row["detector"]: row for row in res["detectors"]}
    o4 = by_det["aLIGO_O4"]["SNR"]
    a_sharp = by_det["LIGO_Asharp_O5"]["SNR"]
    et = by_det["Einstein_Telescope_ETD"]["SNR"]

    assert o4 < 0.5
    assert 0.8 < a_sharp < 1.1
    assert o4 < a_sharp < et
    assert 9.4 < et < 9.8
    assert 47.5 < by_det["Einstein_Telescope_ETD"]["horizon_SNR8_Mpc"] < 48.5

    census = run_catalog_horizon_census()
    assert census["heavy_bbh_classical_horizon_fraction"] == 1.0
    assert census["horizonless_count"] == 3
    names = {r["name"] for r in census["horizonless_events"]}
    assert names == {"GW170817", "GW190425", "GW230529_181500"}
    by_ev = {r["name"]: r for r in census["horizonless_events"]}
    assert 1800.0 < by_ev["GW230529_181500"]["echo_Delta_f_Hz"] < 1900.0
    assert 1.8 < by_ev["GW230529_181500"]["ET_D_echo_SNR"] < 2.1
    assert by_ev["GW170817"]["echo_Delta_f_Hz"] > 5000.0
    assert by_ev["GW170817"]["ET_D_echo_SNR"] == 0.0
