"""regbh-bench: Regular Hayward / Kerr-Hayward black hole & GW echo benchmarks."""
from __future__ import annotations

from .echoes import (
    GWTC_BENCHMARK_EVENTS,
    boltzmann_reflectivity,
    detector_asd,
    echo_energy_spectrum,
    evaluate_detector_hierarchy,
    kerr_hayward_echo_comb_hz,
    load_gwtc_csv,
    matched_filter_snr_and_horizon,
    reconstruct_core_scale_km,
    run_catalog_horizon_census,
)
from .hayward import (
    DEFAULT_CORE_SCALE_KM,
    G_M_SUN_KM,
    hayward_extremal_mass_msun,
    hayward_horizon_and_temperature,
    hayward_invariants,
    inner_extremal_diagnostic,
    kerr_hayward_horizon_check,
    simulate_hayward_page_curve,
)
from .qpo import (
    RXTE_MICROQUASARS,
    evaluate_rxte_microquasars,
    infer_spin_from_hfqpo,
    kerr_hayward_circular_orbit,
    kerr_isco_bpt,
    solve_32_hfqpo,
)
from .spins import (
    XRAY_BINARY_SPINS,
    evaluate_xray_binary_spins,
    kerr_equivalent_max_spin_curve,
    kerr_hayward_a_max,
    kerr_hayward_isco_and_efficiency,
    kerr_isco_and_efficiency,
)

__version__ = "0.2.0"

__all__ = [
    "__version__",
    "DEFAULT_CORE_SCALE_KM",
    "GWTC_BENCHMARK_EVENTS",
    "G_M_SUN_KM",
    "RXTE_MICROQUASARS",
    "XRAY_BINARY_SPINS",
    "boltzmann_reflectivity",
    "detector_asd",
    "echo_energy_spectrum",
    "evaluate_detector_hierarchy",
    "evaluate_rxte_microquasars",
    "evaluate_xray_binary_spins",
    "hayward_extremal_mass_msun",
    "hayward_horizon_and_temperature",
    "hayward_invariants",
    "infer_spin_from_hfqpo",
    "inner_extremal_diagnostic",
    "kerr_equivalent_max_spin_curve",
    "kerr_hayward_a_max",
    "kerr_hayward_circular_orbit",
    "kerr_hayward_echo_comb_hz",
    "kerr_hayward_horizon_check",
    "kerr_hayward_isco_and_efficiency",
    "kerr_isco_and_efficiency",
    "kerr_isco_bpt",
    "load_gwtc_csv",
    "matched_filter_snr_and_horizon",
    "reconstruct_core_scale_km",
    "run_catalog_horizon_census",
    "simulate_hayward_page_curve",
    "solve_32_hfqpo",
]
