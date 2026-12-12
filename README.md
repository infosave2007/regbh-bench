# regbh-bench

[![CI](https://github.com/infosave2007/regbh-bench/actions/workflows/ci.yml/badge.svg)](https://github.com/infosave2007/regbh-bench/actions/workflows/ci.yml)
[![PyPI version](https://img.shields.io/pypi/v/regbh-bench.svg)](https://pypi.org/project/regbh-bench/)
[![License: MIT](https://img.shields.io/badge/License-MIT-blue.svg)](LICENSE)
[![Python 3.9+](https://img.shields.io/badge/python-3.9%2B-green.svg)](pyproject.toml)

**`regbh-bench`** is an open-source, dependency-light (`numpy` + `scipy` only) Python benchmark suite for **regular Hayward and Kerr–Hayward black holes**, **gravitational-wave echo matched-filter detectability**, **LVK catalog horizon censuses**, and **X-ray microquasar 3:2 HFQPO tests**.

1. **Exact Regular-Core Geometry & Thermodynamics (`regbh_bench.hayward`)**:
   - Curvature invariants ($K(0) = 24/\ell^4$, $R(0) = 12/\ell^2$, $C^2(0) = 0$) vs. Schwarzschild control ($48M^2/r^6$).
   - Zero-temperature extremal remnant mass $M_{\mathrm{crit}} = \frac{3\sqrt{3}}{4}\ell$ ($1.93689\,M_\odot$ at $\ell = 2.201673\,\mathrm{km}$), bounded Hawking peak $T_{\max} = 0.01768\,\ell^{-1}$, and regularized Stefan–Boltzmann unitary Page curve (`t_Page = 0.26`).
2. **GW Echo Inverse Reconstruction, Matched Filter & LVK Census (`regbh_bench.echoes`)**:
   - Tortoise-cavity echo comb $\Delta f(M, a_*, \ell)$ and blind harmonic inversion (`reconstruct_core_scale_km`).
   - Colored-noise optimal matched-filter SNR across `aLIGO_O4`, `LIGO_Asharp_O5`, and `Einstein_Telescope_ETD`.
   - Deduplicated GWOSC CSV catalog census (`load_gwtc_csv`, `run_catalog_horizon_census`).
3. **Microquasar 3:2 High-Frequency QPOs (`regbh_bench.qpo`)**:
   - Rotating Kerr–Hayward equatorial epicyclic frequencies ($\Omega_\phi$, $\Omega_r^2$, $\Omega_\theta^2$) benchmarked against RXTE microquasars (`GRO J1655-40`, `XTE J1550-564`, `GRS 1915+105`).
4. **$\eta$-Matched Spin Bounds & X-Ray Binaries (`regbh_bench.spins`)**:
   - Coordinate-independent $(r_{\mathrm{ISCO}}, \eta = 1 - E_{\mathrm{ISCO}})$ reachability across 9 Galactic X-ray binaries (`9/9` pass) and the Kerr-equivalent maximum spin curve $a_{\max}^{\mathrm{Kerr}}(M)$ under the phenomenological Kerr–Hayward hypothesis ($\ell = 2.201673\,\mathrm{km}$).

> **Scope & Honest Caveat:** In `regbh-bench`, the Kerr–Hayward metric ($\ell = 2.201673\,\mathrm{km}$) is adopted as a phenomenological regular-core hypothesis (not yet derived from a healthy 4D covariant action), `R = 0.50` is an upper-bound echo reflectivity (thermal Boltzmann reflectivity yields `SNR < 1`), and `inner_extremal_diagnostic` ($\kappa_- = 0$) is an illustrative mass-dependent comparison only. See [Equations & Validity Limits](docs/MODELS.md).

---

## Installation

```bash
pip install regbh-bench
```

For local editable development and tests:

```bash
git clone https://github.com/infosave2007/regbh-bench.git
cd regbh-bench
pip install -e ".[dev]"
pytest -v
```

---

## Quickstart (CLI)

```bash
# 1. Hayward extremal remnant mass, Hawking peak & unitary Page curve
regbh-bench thermodynamics

# 2. Colored-noise echo SNR hierarchy across O4, LIGO A#, and Einstein Telescope
regbh-bench echoes --mass 4.80 --spin 0.88 --dist-mpc 40

# 3. Kerr-Hayward horizon census (built-in benchmarks or any GWOSC CSV)
regbh-bench census

# 4. RXTE microquasar 3:2 HFQPO frequency shifts & inferred spin bounds
regbh-bench qpo

# 5. eta-matched Kerr-equivalent maximum spin curve & 9 X-ray binaries
regbh-bench spins

# 6. Live Markdown benchmark tables
regbh-bench report
```

---

## Verified Benchmark Tables

Generated directly from code (`regbh-bench report` — checked against live code in `tests/test_docs_sync.py`):

<!-- BEGIN:BENCHMARK_TABLES -->
### LVK Benchmark Events (`ell = 2.201673 km`, `a_* = 0.88`, `R = 0.50` upper bound)

| Event | `M_f` [`M_sun`] | `ell / M_f` | Horizon (`a_*=0.88`) | `Delta_f` [Hz] | `ET-D SNR` | `D_{SNR=8}` [Mpc] |
|---|---:|---:|:---:|---:|---:|---:|
| `GW170817` | `2.800` | `0.5325` | No | `17007.0` | `0.00` | `0.0` |
| `GW190425` | `3.230` | `0.4616` | No | `10532.5` | `0.00` | `0.0` |
| `GW230529_181500` | `4.826` | `0.3090` | No | `1848.1` | `1.92` | `48.8` |
| `GW200115_042309` | `7.200` | `0.2071` | Yes | `0.0` | `0.00` | `0.0` |
| `GW230518_125908` | `9.130` | `0.1633` | Yes | `0.0` | `0.00` | `0.0` |
| `GW150914` | `61.500` | `0.0242` | Yes | `0.0` | `0.00` | `0.0` |

### Detector Echo Sensitivity (`M = 4.80 M_sun`, `a_* = 0.88`, `D_L = 40 Mpc`, `R = 0.50` upper bound)

| Detector | Matched-Filter SNR | `SNR = 8` Horizon [Mpc] |
|---|---:|---:|
| `aLIGO_O4` | `0.39` | `1.96` |
| `LIGO_Asharp_O5` | `0.94` | `4.72` |
| `Einstein_Telescope_ETD` | `9.60` | `48.01` |

### Kerr-Equivalent Maximum Spin Curve (`ell = 2.201673 km`, phenomenological Kerr–Hayward hypothesis)

| `M` [`M_sun`] | `a_max` (KH) | `eta_max = 1 - E_ISCO` | `a_max^Kerr` (`eta`-matched) |
|---:|---:|---:|---:|
| `2.0` | `0.1939` | `0.06950` | `0.303` |
| `2.5` | `0.5236` | `0.09674` | `0.649` |
| `3.0` | `0.6585` | `0.11759` | `0.780` |
| `4.0` | `0.7923` | `0.15441` | `0.897` |
| `5.0` | `0.8586` | `0.18790` | `0.948` |
| `6.0` | `0.8972` | `0.21924` | `0.973` |
| `7.0` | `0.9218` | `0.24898` | `0.986` |
| `8.0` | `0.9386` | `0.27742` | `0.993` |
| `10.0` | `0.9593` | `0.32221` | `0.998` |
<!-- END:BENCHMARK_TABLES -->

---

## Documentation

- [Equations, Curvature Invariants & Validity Limits](docs/MODELS.md)
- [Changelog](CHANGELOG.md) | [Contributing](CONTRIBUTING.md) | [MIT License](LICENSE)
