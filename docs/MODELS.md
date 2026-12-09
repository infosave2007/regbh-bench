# Regular Black Hole Equations and Validity Boundaries

## 1. Hayward & Kerr–Hayward Geometry (`regbh_bench.hayward`)
Static metric:
$$ds^2 = -f(r)\,dt^2 + \frac{dr^2}{f(r)} + r^2 d\Omega^2, \qquad f(r) = 1 - \frac{2 M r^2}{r^3 + 2 M \ell^2}.$$
Rotating Boyer–Lindquist extension (`m(r) = M r^3 / (r^3 + 2M\ell^2)`):
$$\Delta(r) = r^2 - 2 r m(r) + a^2.$$
Outer and inner horizons merge at zero temperature strictly at:
$$M_{\mathrm{crit}} = \frac{3\sqrt{3}}{4}\,\ell \approx 1.299038\,\ell, \qquad r_{+,\mathrm{crit}} = \sqrt{3}\,\ell.$$

## 2. Tortoise Cavity & Echo Matched Filter (`regbh_bench.echoes`)
When $\min_{r>0}\Delta(r) > 0$, post-merger echoes repeat at $\Delta f = 1/(2\Delta r_*)$ integrating $(r^2 + a^2)/\Delta(r)$ from the regular wall to the photon sphere. Matched-filter SNR integrates:
$$\mathrm{SNR}^2 = \frac{4 G}{5 \pi c^3 D_L^2}\int_{20\,\mathrm{Hz}}^{5000\,\mathrm{Hz}} \frac{dE_{\mathrm{echo}}/df}{f^2 S_n(f)}\,df.$$
- **Validity:** Phenomenological post-merger echo energy fraction $\eta_{\mathrm{echo}} = 0.004\,R^2$ (`0.1%` at `R=0.50`) and analytical colored ASDs matching published O4/A#/ET-D sensitivity bands.

## 3. Equatorial Epicyclic QPOs (`regbh_bench.qpo`)
Fourth-order finite-difference Hessian of effective geodesic potential yields $(\Omega_\phi, \Omega_r^2, \Omega_\theta^2)$, recovering exact Bardeen–Press–Teukolsky Kerr ISCO at $\ell = 0$.
