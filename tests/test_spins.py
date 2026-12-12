"""Tests for Kerr-Hayward ISCO, eta-matched maximum spin curve, and 9 X-ray binaries."""
from __future__ import annotations

import math

import pytest

from regbh_bench.hayward import DEFAULT_CORE_SCALE_KM
from regbh_bench.spins import (
    evaluate_xray_binary_spins,
    kerr_equivalent_max_spin_curve,
    kerr_hayward_a_max,
    kerr_hayward_isco_and_efficiency,
    kerr_isco_and_efficiency,
)


def test_bpt_kerr_limit_recovery() -> None:
    for a_star in (-0.9, 0.0, 0.5, 0.9, 0.99):
        bpt = kerr_isco_and_efficiency(a_star)
        kh = kerr_hayward_isco_and_efficiency(mass_msun=10.0, a_star=a_star, ell_km=0.0)
        assert math.isclose(kh["r_ISCO_M"], bpt["r_ISCO_M"], rel_tol=1.0e-8)
        assert math.isclose(kh["eta"], bpt["eta"], rel_tol=1.0e-8)


def test_kerr_equivalent_max_spin_curve_t2() -> None:
    curve = {
        row["mass_Msun"]: row
        for row in kerr_equivalent_max_spin_curve(ell_km=DEFAULT_CORE_SCALE_KM)
    }
    expected = {
        2.0: 0.302815,
        2.5: 0.648875,
        3.0: 0.779527,
        4.0: 0.897256,
        5.0: 0.947669,
        6.0: 0.972598,
        7.0: 0.985744,
        8.0: 0.992842,
        10.0: 0.998081,
    }
    for mass, ref_a in expected.items():
        assert abs(curve[mass]["a_Kerr_equiv_by_eta"] - ref_a) < 1.0e-4

    assert kerr_hayward_a_max(1.5, ell_km=DEFAULT_CORE_SCALE_KM)["a_max"] == 0.0
    with pytest.raises(ValueError):
        kerr_hayward_isco_and_efficiency(mass_msun=1.5, a_star=0.1, ell_km=DEFAULT_CORE_SCALE_KM)


def test_nine_xray_binaries_pass_eta_and_risco() -> None:
    res = evaluate_xray_binary_spins(ell_km=DEFAULT_CORE_SCALE_KM)
    assert res["total_count"] == 9
    assert res["passed_count"] == 9
    assert res["all_passed"] is True
    assert "phenomenological" in res["caveat"].lower()
