# Changelog

## [0.2.0] - 2026-12-11
- **Fixed Flanagan–Hughes SNR Prefactor (`regbh_bench.echoes`):** Corrected `matched_filter_snr_and_horizon` sky-averaged prefactor from `4*G/(5*pi*c^3*D_L^2)` to exact `2*G/(5*pi^2*c^3*D_L^2)` (removing a $\sqrt{2\pi} \approx 2.5066\times$ SNR overstatement). For `4.80 M_sun`, `a_* = 0.88`, `D_L = 40 Mpc`, `R = 0.50`, corrected values are `aLIGO_O4 = 0.39`, `LIGO_Asharp_O5 = 0.94`, and `Einstein_Telescope_ETD = 9.60` (`SNR=8` horizon `48.01 Mpc`).
- **Exact Cavity Comb & Band Guard in Census:** `run_catalog_horizon_census` now evaluates exact `kerr_hayward_echo_comb_hz` instead of linear scaling, and `echo_energy_spectrum` returns zeros when the fundamental harmonic `delta_f_hz` exceeds the detector band upper edge (`GW170817`, `GW190425` fall above `5000 Hz`; `GW230529_181500` gives `Delta_f = 1848.1 Hz`, `ET-D SNR = 1.92`, `horizon = 48.8 Mpc`).
- **Added `boltzmann_reflectivity`:** Added thermal wall reflectivity $R_B(f) = \exp(-4\pi\omega M)$ to contrast phenomenological `R = 0.50` upper bounds with thermal suppression.
- **Added `regbh_bench.spins` & `regbh-bench spins` CLI:** Added coordinate-independent $(r_{\mathrm{ISCO}}, \eta = 1 - E_{\mathrm{ISCO}})$ spin bounds, the Kerr-equivalent maximum spin curve `a_max^Kerr(M)` (`2..10 M_sun`), and the 9 Galactic X-ray binary reachability test (`9/9` pass under the phenomenological Kerr–Hayward hypothesis).
- **Added `inner_extremal_diagnostic` (`regbh_bench.hayward`):** Added illustrative standard-Hayward vs. fine-tuned $\kappa_- = 0$ comparison with explicit validity caveats in code and `docs/MODELS.md`.

## [0.1.0] - 2026-12-09
- Initial public release of `regbh-bench`: Hayward/Kerr–Hayward invariants and unitary Page curve, GW echo comb inversion & colored-noise matched-filter SNR (`aLIGO_O4`, `LIGO_Asharp_O5`, `Einstein_Telescope_ETD`), GWOSC catalog horizon census, RXTE microquasar 3:2 HFQPO benchmarks, CLI, and 6-platform CI.
