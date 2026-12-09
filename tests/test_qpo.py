"""Tests for Kerr-Hayward equatorial epicyclic frequencies and RXTE microquasar QPOs."""
from __future__ import annotations

import math

from regbh_bench.qpo import (
    evaluate_rxte_microquasars,
    kerr_hayward_circular_orbit,
    kerr_isco_bpt,
)


def test_schwarzschild_circular_orbit_analytic_match() -> None:
    r = 10.8
    q = kerr_hayward_circular_orbit(r=r, a_star=0.0, ell_over_m=0.0)
    om_phi_exact = 1.0 / (r ** 1.5)
    om_r2_exact = (1.0 - 6.0 / r) / (r ** 3)
    assert math.isclose(q["Omega_phi"], om_phi_exact, rel_tol=1.0e-8)
    assert math.isclose(q["Omega_r2"], om_r2_exact, rel_tol=1.0e-6)
    assert math.isclose(kerr_isco_bpt(0.0), 6.0, rel_tol=1.0e-12)


def test_rxte_microquasar_spin_shift() -> None:
    rows = {r["name"]: r for r in evaluate_rxte_microquasars()}
    gro = rows["GRO_J1655_40"]
    assert 4.0 < gro["delta_nu_Hz"] < 8.0
    assert gro["a_fit_Kerr"] is not None and gro["a_fit_Hayward"] is not None
    assert gro["a_fit_Hayward"] < gro["a_fit_Kerr"]
