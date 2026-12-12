# Regular Black Hole Equations and Validity Boundaries

## 1. Hayward & Kerr–Hayward Geometry (`regbh_bench.hayward`)
Static metric:
$$ds^2 = -f(r)\,dt^2 + \frac{dr^2}{f(r)} + r^2 d\Omega^2, \qquad f(r) = 1 - \frac{2 M r^2}{r^3 + 2 M \ell^2}.$$
Rotating Boyer–Lindquist extension (`m(r) = M r^3 / (r^3 + 2M\ell^2)`):
$$\Delta(r) = r^2 - 2 r m(r) + a^2.$$
Outer and inner horizons merge at zero temperature strictly at:
$$M_{\mathrm{crit}} = \frac{3\sqrt{3}}{4}\,\ell \approx 1.299038\,\ell, \qquad r_{+,\mathrm{crit}} = \sqrt{3}\,\ell.$$

## 2. Tortoise Cavity & Echo Matched Filter (`regbh_bench.echoes`)
When $\min_{r>0}\Delta(r) > 0$, post-merger echoes repeat at $\Delta f = 1/(2\Delta r_*)$ integrating $(r^2 + a^2)/\Delta(r)$ from the regular wall to the photon sphere. Sky-averaged matched-filter SNR (Flanagan & Hughes 1998, Eq. 5.1) integrates:
$$\mathrm{SNR}^2 = \frac{2 G}{5 \pi^2 c^3 D_L^2}\int_{20\,\mathrm{Hz}}^{5000\,\mathrm{Hz}} \frac{dE_{\mathrm{echo}}/df}{f^2 S_n(f)}\,df.$$
- **Validity:** Phenomenological post-merger echo energy fraction $\eta_{\mathrm{echo}} = 0.004\,R^2$ (`0.1%` at upper-bound reflectivity `R=0.50`) and analytical colored ASDs matching published O4/A#/ET-D sensitivity bands.
- **Thermal Reflectivity Comparison (`boltzmann_reflectivity`):** A thermal Boltzmann horizon wall $R_B(f) = \exp(-4\pi\omega M) \approx 0.00914$ at the fundamental QNM ($\omega M = 0.37367$) suppresses thermal echo SNR below $1$ in ET-D (`~0.51` in Regge–Wheeler cavity synthesis).

## 3. Equatorial Epicyclic QPOs (`regbh_bench.qpo`)
Fourth-order finite-difference Hessian of effective geodesic potential yields $(\Omega_\phi, \Omega_r^2, \Omega_\theta^2)$, recovering exact Bardeen–Press–Teukolsky Kerr ISCO at $\ell = 0$.

## 4. Equatorial ISCO & Radiative Efficiency Spin Bounds (`regbh_bench.spins`)
Continuum-fitting spin comparisons are performed on coordinate-independent observables rather than raw Boyer–Lindquist spin parameter $a_*$:
$$\eta = 1 - E_{\mathrm{ISCO}}, \qquad r_{\mathrm{ISCO}} = \arg\min_{r > r_+} E_{\mathrm{circ}}(r).$$
Mapping extremal Kerr–Hayward efficiency $\eta_{\max}(M, \ell)$ to the equivalent Kerr spin yields a parameter-free upper envelope $a_{\max}^{\mathrm{Kerr}}(M)$ (`0.303` at $2\,M_\odot$, `0.780` at $3\,M_\odot$, `0.948` at $5\,M_\odot$, `0.998` at $10\,M_\odot$ for $\ell = 2.201673\,\mathrm{km}$), while `9/9` Galactic X-ray binaries lie within Kerr–Hayward reachable $(r_{\mathrm{ISCO}}, \eta)$ intervals (testing observable reachability rather than full Novikov–Thorne disk spectral refitting).

## 5. Validity Boundaries & Open Theoretical Problems
1. **Phenomenological Metric Status:** Kerr–Hayward ($\ell = 2.201673\,\mathrm{km}$) is adopted as a phenomenological benchmark metric, **not** derived from a healthy four-dimensional covariant action (known 4D non-polynomial lifts fail healthy perturbation theory or require mass-dependent charge/scale constraints).
2. **Inner-Horizon Mass Inflation (`inner_extremal_diagnostic`):** Standard Hayward has inner surface gravity $\kappa_- > 0$ and undergoes exponential mass inflation $\propto e^{\kappa_- v}$ under two-flux perturbations. The illustrative inner-extremal toy metric ($\kappa_- = 0$, Carballo-Rubio et al. 2022, `arXiv:2204.06097`) requires mass-dependent parameter fine-tuning $b(M,\ell)$ (generic fixed-action solutions admit $\kappa_- = 0$ at most at a single fine-tuned mass; see `arXiv:2404.07058`) and does not resolve polynomial curvature growth or provide a covariant action.
3. **Echo Detectability Caveats:** The `ET-D SNR = 9.60` (`48.0 Mpc` reach) at $4.80\,M_\odot$ assumes rapid spin $a_* = 0.88$ and a phenomenological upper-bound reflectivity `R = 0.50`; lower spins retain a classical horizon and thermal Boltzmann walls yield sub-threshold echoes.
