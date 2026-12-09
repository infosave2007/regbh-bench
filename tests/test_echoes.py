"""Tests for echo comb inversion, colored-noise matched filter, and LVK catalog census."""
from __future__ import annotations

import math

import numpy as np

from regbh_bench.echoes import (
    DEFAULT_CORE_SCALE_KM,
    evaluate_detector_hierarchy,
    kerr_hayward_echo_comb_hz,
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


def test_detector_hierarchy_and_lvk_census() -> None:
    res = evaluate_detector_hierarchy(4.80, 0.88, DEFAULT_CORE_SCALE_KM, 0.50, 40.0)
    by_det = {row["detector"]: row for row in res["detectors"]}
    o4 = by_det["aLIGO_O4"]["SNR"]
    a_sharp = by_det["LIGO_Asharp_O5"]["SNR"]
    et = by_det["Einstein_Telescope_ETD"]["SNR"]

    assert o4 < 1.5
    assert o4 < a_sharp < et
    assert et > 20.0
    assert by_det["Einstein_Telescope_ETD"]["horizon_SNR8_Mpc"] > 115.0

    census = run_catalog_horizon_census()
    assert census["heavy_bbh_classical_horizon_fraction"] == 1.0
    assert census["horizonless_count"] == 3
    names = {r["name"] for r in census["horizonless_events"]}
    assert names == {"GW170817", "GW190425", "GW230529_181500"}
