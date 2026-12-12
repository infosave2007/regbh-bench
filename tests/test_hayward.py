"""Tests for Hayward geometry invariants, extremal remnant, and unitary Page curve."""
from __future__ import annotations

import math

import pytest

from regbh_bench.hayward import (
    DEFAULT_CORE_SCALE_KM,
    hayward_extremal_mass_msun,
    hayward_horizon_and_temperature,
    hayward_invariants,
    inner_extremal_diagnostic,
    kerr_hayward_horizon_check,
    simulate_hayward_page_curve,
)


def test_schwarzschild_negative_control_exact() -> None:
    inv = hayward_invariants(r=3.0, mass=2.0, ell=0.0)
    expected_k = 48.0 * (2.0 ** 2) / (3.0 ** 6)
    assert math.isclose(inv["Kretschmann_K"], expected_k, rel_tol=1.0e-12)
    assert math.isclose(inv["Weyl_C2"], expected_k, rel_tol=1.0e-12)
    assert abs(inv["Ricci_R"]) < 1.0e-12

    rp, th = hayward_horizon_and_temperature(mass=4.0, ell=0.0)
    assert math.isclose(rp, 8.0, rel_tol=1.0e-12)
    assert math.isclose(th, 1.0 / (8.0 * math.pi * 4.0), rel_tol=1.0e-12)


def test_universal_desitter_core_invariants_and_sec_reversal() -> None:
    ell = 0.8
    for mass in (1.0, 5.0):
        inv_core = hayward_invariants(r=1.0e-4, mass=mass, ell=ell)
        assert math.isclose(inv_core["Kretschmann_K"], 24.0 / (ell ** 4), rel_tol=1.0e-6)
        assert math.isclose(inv_core["Ricci_R"], 12.0 / (ell ** 2), rel_tol=1.0e-6)
        assert inv_core["Weyl_C2"] < 1.0e-8

    r_sec = (5.0 ** (1.0 / 3.0)) * (ell ** (2.0 / 3.0))
    assert hayward_invariants(r=0.9 * r_sec, mass=5.0, ell=ell)["SEC_8pi"] < 0.0
    assert hayward_invariants(r=1.1 * r_sec, mass=5.0, ell=ell)["SEC_8pi"] > 0.0


def test_extremal_remnant_and_unitary_page_curve() -> None:
    m_rem = hayward_extremal_mass_msun(DEFAULT_CORE_SCALE_KM)
    assert abs(m_rem - 1.93689) < 1.0e-4

    _, th_crit = hayward_horizon_and_temperature(3.0 * math.sqrt(3.0) / 4.0, ell=1.0)
    assert th_crit == 0.0

    page = simulate_hayward_page_curve(m0=3.5, ell=1.0)
    assert 1.2990 <= page["M_final_over_ell"] < 1.35
    assert 0.15 < page["t_Page"] < 0.40
    assert page["S_Page_peak"] > 20.0
    assert page["S_Page_final"] < 1.5
    assert page["S_thermal_final"] > 150.0


def test_horizon_check_and_validation() -> None:
    assert kerr_hayward_horizon_check(0.88, 0.024)["has_horizon"]
    assert not kerr_hayward_horizon_check(0.88, 0.5325)["has_horizon"]
    with pytest.raises(ValueError):
        hayward_invariants(r=0.0, mass=1.0, ell=1.0)


def test_inner_extremal_diagnostic_toy_comparison() -> None:
    diag = inner_extremal_diagnostic(mass=5.0, ell=1.0)
    assert diag["r_plus"] > diag["r_minus"] > 0.0
    assert diag["hayward_kappa_minus"] > 0.5
    assert diag["inner_extremal_kappa_minus"] == 0.0
    assert diag["inner_extremal_denominator_min"] > 0.0
    assert "fine-tuning" in diag["caveat"].lower()
    with pytest.raises(ValueError):
        inner_extremal_diagnostic(mass=1.2, ell=1.0)
