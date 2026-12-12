"""Command-line interface for regbh-bench."""
from __future__ import annotations

import argparse
import json
import sys
from typing import Optional, Sequence

from .echoes import (
    DEFAULT_CORE_SCALE_KM,
    evaluate_detector_hierarchy,
    load_gwtc_csv,
    run_catalog_horizon_census,
)
from .hayward import (
    hayward_extremal_mass_msun,
    hayward_horizon_and_temperature,
    simulate_hayward_page_curve,
)
from .qpo import evaluate_rxte_microquasars
from .spins import evaluate_xray_binary_spins, kerr_equivalent_max_spin_curve


def _cmd_thermo(ell_km: float, as_json: bool) -> int:
    m_rem = hayward_extremal_mass_msun(ell_km)
    page = simulate_hayward_page_curve()
    _, t_max_est = max(
        ((m, hayward_horizon_and_temperature(m, 1.0)[1]) for m in [1.4 + 0.05 * i for i in range(40)]),
        key=lambda item: item[1],
    )
    payload = {
        "ell_km": ell_km,
        "M_crit_over_ell": page["M_crit_over_ell"],
        "M_remnant_Msun": m_rem,
        "T_H_peak_over_inv_ell": t_max_est,
        "page_curve": {k: v for k, v in page.items() if k != "time_series"},
    }
    if as_json:
        print(json.dumps(payload, indent=2))
        return 0
    print(f"Hayward Thermodynamics (ell = {ell_km:.6f} km):")
    print(f"  Extremal mass M_crit : {page['M_crit_over_ell']:.6f} ell = {m_rem:.5f} M_sun")
    print(f"  Hawking peak T_max   : {t_max_est:.5f} ell^-1 (T_H(M_crit) = 0)")
    print(
        f"  Page curve turnover  : t_Page = {page['t_Page']:.2f}, "
        f"S_Page: {page['S_Page_peak']:.2f} -> {page['S_Page_final']:.2f} "
        f"(vs thermal {page['S_thermal_final']:.2f})"
    )
    return 0


def _cmd_echoes(mass: float, spin: float, ell_km: float, dist_mpc: float, as_json: bool) -> int:
    res = evaluate_detector_hierarchy(mass_msun=mass, a_star=spin, ell_km=ell_km, dist_mpc=dist_mpc)
    if as_json:
        print(json.dumps(res, indent=2))
        return 0
    print(f"Echo Matched-Filter Hierarchy (M={mass:.2f} M_sun, a_*={spin:.2f}, ell={ell_km:.4f} km, D_L={dist_mpc:.1f} Mpc):")
    print(f"  Comb spacing Delta_f = {res['Delta_f_Hz']:.2f} Hz")
    for row in res["detectors"]:
        print(f"  {row['detector']:<25}: SNR = {row['SNR']:>6.2f}  |  SNR=8 reach = {row['horizon_SNR8_Mpc']:>6.2f} Mpc")
    return 0


def _cmd_census(csv_path: Optional[str], ell_km: float, spin: float, as_json: bool) -> int:
    events = load_gwtc_csv(csv_path) if csv_path else None
    res = run_catalog_horizon_census(events=events, ell_km=ell_km, a_star=spin)
    if as_json:
        print(json.dumps(res, indent=2))
        return 0
    print(
        f"LVK Horizon Census (N={res['total_events']}, ell={ell_km:.4f} km, a_*={spin:.2f}): "
        f"heavy BBH w/ horizon = {100.0 * res['heavy_bbh_classical_horizon_fraction']:.1f}% "
        f"({res['heavy_bbh_gt10Msun_count']}), horizonless = {res['horizonless_count']}"
    )
    for row in res["events"]:
        if row["M_final_Msun"] < 10.0 or row["name"] == "GW150914":
            hor = "Yes" if row["has_horizon"] else "No"
            print(
                f"  {row['name']:<18} M={row['M_final_Msun']:>6.3f} M_sun  "
                f"ell/M={row['ell_over_M']:.4f}  Hor={hor:<3}  ET-D SNR={row['ET_D_echo_SNR']:.2f}"
            )
    return 0


def _cmd_qpo(ell_km: float, as_json: bool) -> int:
    rows = evaluate_rxte_microquasars(ell_km=ell_km)
    if as_json:
        print(json.dumps({"ell_km": ell_km, "microquasars": rows}, indent=2))
        return 0
    print(f"RXTE 3:2 HFQPO Comparison (ell = {ell_km:.4f} km):")
    for r in rows:
        ak = f"{r['a_fit_Kerr']:.4f}" if r["a_fit_Kerr"] is not None else "n/a"
        ah = f"{r['a_fit_Hayward']:.4f}" if r["a_fit_Hayward"] is not None else "n/a"
        print(
            f"  {r['name']:<14} M={r['M_Msun']:>4.1f} M_sun  shift={r['delta_nu_Hz']:>+5.2f} Hz "
            f"({r['rel_shift_pct']:>+4.2f}%)  a_fit: {ak} -> {ah}"
        )
    return 0


def _cmd_spins(ell_km: float, as_json: bool) -> int:
    curve = kerr_equivalent_max_spin_curve(ell_km=ell_km)
    binaries = evaluate_xray_binary_spins(ell_km=ell_km)
    if as_json:
        print(json.dumps({"ell_km": ell_km, "spin_curve": curve, "xray_binaries": binaries}, indent=2))
        return 0
    print(
        f"Phenomenological Kerr-Hayward eta-Matched Spin Bounds (ell = {ell_km:.6f} km; hypothesis metric):"
    )
    for row in curve:
        print(
            f"  M={row['mass_Msun']:>4.1f} M_sun  a_max(KH)={row['a_max_KH']:.4f}  "
            f"eta_max={row['eta_max']:.5f}  a_max^Kerr(eta)={row['a_Kerr_equiv_by_eta']:.3f}"
        )
    print(f"X-ray binaries passing (r_ISCO, eta) check: {binaries['passed_count']}/{binaries['total_count']}")
    return 0


def generate_markdown_report() -> str:
    """Generate live-computed Markdown benchmark tables synced with README.md."""
    census = run_catalog_horizon_census()
    echo = evaluate_detector_hierarchy()
    spin_curve = kerr_equivalent_max_spin_curve()
    lines = [
        "### LVK Benchmark Events (`ell = 2.201673 km`, `a_* = 0.88`, `R = 0.50` upper bound)",
        "",
        "| Event | `M_f` [`M_sun`] | `ell / M_f` | Horizon (`a_*=0.88`) | `Delta_f` [Hz] | `ET-D SNR` | `D_{SNR=8}` [Mpc] |",
        "|---|---:|---:|:---:|---:|---:|---:|",
    ]
    for ev in census["events"]:
        hor = "Yes" if ev["has_horizon"] else "No"
        lines.append(
            f"| `{ev['name']}` | `{ev['M_final_Msun']:.3f}` | `{ev['ell_over_M']:.4f}` | {hor} | "
            f"`{ev['echo_Delta_f_Hz']:.1f}` | `{ev['ET_D_echo_SNR']:.2f}` | `{ev['ET_D_horizon_SNR8_Mpc']:.1f}` |"
        )
    lines.extend([
        "",
        "### Detector Echo Sensitivity (`M = 4.80 M_sun`, `a_* = 0.88`, `D_L = 40 Mpc`, `R = 0.50` upper bound)",
        "",
        "| Detector | Matched-Filter SNR | `SNR = 8` Horizon [Mpc] |",
        "|---|---:|---:|",
    ])
    for d in echo["detectors"]:
        lines.append(f"| `{d['detector']}` | `{d['SNR']:.2f}` | `{d['horizon_SNR8_Mpc']:.2f}` |")
    lines.extend([
        "",
        "### Kerr-Equivalent Maximum Spin Curve (`ell = 2.201673 km`, phenomenological Kerr–Hayward hypothesis)",
        "",
        "| `M` [`M_sun`] | `a_max` (KH) | `eta_max = 1 - E_ISCO` | `a_max^Kerr` (`eta`-matched) |",
        "|---:|---:|---:|---:|",
    ])
    for s in spin_curve:
        lines.append(
            f"| `{s['mass_Msun']:.1f}` | `{s['a_max_KH']:.4f}` | `{s['eta_max']:.5f}` | `{s['a_Kerr_equiv_by_eta']:.3f}` |"
        )
    return "\n".join(lines)


def _cmd_report(as_json: bool) -> int:
    if as_json:
        print(
            json.dumps(
                {
                    "census": run_catalog_horizon_census(),
                    "echoes": evaluate_detector_hierarchy(),
                    "spin_curve": kerr_equivalent_max_spin_curve(),
                    "xray_binaries": evaluate_xray_binary_spins(),
                },
                indent=2,
            )
        )
        return 0
    print(generate_markdown_report())
    return 0


def build_parser() -> argparse.ArgumentParser:
    parser = argparse.ArgumentParser(
        prog="regbh-bench",
        description="Regular Hayward / Kerr-Hayward black hole, GW echo, LVK census, and QPO benchmarks.",
    )
    sub = parser.add_subparsers(dest="command", required=True)

    p_th = sub.add_parser("thermodynamics", help="Hayward extremal mass, Hawking peak, and Page curve.")
    p_th.add_argument("--ell-km", type=float, default=DEFAULT_CORE_SCALE_KM)
    p_th.add_argument("--json", action="store_true")

    p_ec = sub.add_parser("echoes", help="Echo comb frequency and colored-noise detector SNR hierarchy.")
    p_ec.add_argument("--mass", type=float, default=4.80)
    p_ec.add_argument("--spin", type=float, default=0.88)
    p_ec.add_argument("--ell-km", type=float, default=DEFAULT_CORE_SCALE_KM)
    p_ec.add_argument("--dist-mpc", type=float, default=40.0)
    p_ec.add_argument("--json", action="store_true")

    p_ce = sub.add_parser("census", help="Kerr-Hayward horizon census over LVK benchmarks or custom CSV.")
    p_ce.add_argument("--csv", default=None, help="Optional GWOSC CSV path.")
    p_ce.add_argument("--ell-km", type=float, default=DEFAULT_CORE_SCALE_KM)
    p_ce.add_argument("--spin", type=float, default=0.88)
    p_ce.add_argument("--json", action="store_true")

    p_qp = sub.add_parser("qpo", help="RXTE 3:2 HFQPO frequency shifts in Kerr-Hayward.")
    p_qp.add_argument("--ell-km", type=float, default=DEFAULT_CORE_SCALE_KM)
    p_qp.add_argument("--json", action="store_true")

    p_sp = sub.add_parser("spins", help="eta-matched Kerr-equivalent spin bounds and 9-binary check.")
    p_sp.add_argument("--ell-km", type=float, default=DEFAULT_CORE_SCALE_KM)
    p_sp.add_argument("--json", action="store_true")

    p_rep = sub.add_parser("report", help="Print live-computed Markdown tables synced to README.md.")
    p_rep.add_argument("--json", action="store_true")

    return parser


def main(argv: Optional[Sequence[str]] = None) -> int:
    parser = build_parser()
    args = parser.parse_args(argv)
    if args.command == "thermodynamics":
        return _cmd_thermo(args.ell_km, args.json)
    if args.command == "echoes":
        return _cmd_echoes(args.mass, args.spin, args.ell_km, args.dist_mpc, args.json)
    if args.command == "census":
        return _cmd_census(args.csv, args.ell_km, args.spin, args.json)
    if args.command == "qpo":
        return _cmd_qpo(args.ell_km, args.json)
    if args.command == "spins":
        return _cmd_spins(args.ell_km, args.json)
    if args.command == "report":
        return _cmd_report(args.json)
    parser.error(f"Unknown command: {args.command}")
    return 2


if __name__ == "__main__":
    sys.exit(main())
