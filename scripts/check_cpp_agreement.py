#!/usr/bin/env python3
"""Compare independent zero-warning ISO C++17 cross-check output against Python T1-T4 JSON."""
from __future__ import annotations

import json
import os
import pathlib
import subprocess
import sys

if (not __debug__) or (os.environ.get("PYTHONOPTIMIZE", "") not in ("", "0")):
    sys.stderr.write("ERROR: Optimized Python mode (-O / PYTHONOPTIMIZE) is refused.\n")
    raise SystemExit(2)

ROOT = pathlib.Path(__file__).resolve().parent.parent
CPP_SRC = ROOT / "cpp" / "crosscheck.cpp"
CPP_BIN = ROOT / "cpp" / "crosscheck"
OUT_JSON = ROOT / "data" / "cpp_crosscheck.json"


def arb_mid(s: str) -> float:
    # arb.str() may print "[1.234 +/- 1e-20]" or plain decimal "1.234"
    s = s.strip()
    if s.startswith("["):
        inner = s[1:].split("+/-")[0].strip()
        return float(inner)
    return float(s)


def rel_err(a: float, b: float) -> float:
    return abs(a - b) / max(abs(b), 1e-30)


def main() -> None:
    if not CPP_BIN.exists() or os.environ.get("REBUILD_CPP", "1") == "1":
        cmd = ["g++", "-std=c++17", "-O2", "-Wall", "-Wextra", "-Werror", str(CPP_SRC), "-o", str(CPP_BIN)]
        subprocess.run(cmd, check=True)

    proc = subprocess.run([str(CPP_BIN)], check=True, capture_output=True, text=True)
    cpp = json.loads(proc.stdout)

    t1 = json.loads((ROOT / "data" / "results_t1.json").read_text())
    t2 = json.loads((ROOT / "data" / "results_t2.json").read_text())
    t3 = json.loads((ROOT / "data" / "results_t3.json").read_text())
    t4 = json.loads((ROOT / "data" / "results_t4.json").read_text())

    hls_31 = arb_mid([r for r in t1["hls_table"] if r["d"] == 3 and r["s"] == 1.0][0]["C_HLS"])
    hls_15 = arb_mid([r for r in t1["hls_table"] if r["d"] == 1 and r["s"] == 0.5][0]["C_HLS"])
    g1 = arb_mid([r for r in t1["formula_regression_checks_not_increment_bounds"] if r["N"] == 1 and r["s"] == 0.5 and r["M_tilde"] == 1000.0][0]["gap_lb"])
    g2 = arb_mid([r for r in t1["formula_regression_checks_not_increment_bounds"] if r["N"] == 2 and r["s"] == 0.5 and r["M_tilde"] == 10000.0][0]["gap_lb"])
    g4 = arb_mid([r for r in t1["formula_regression_checks_not_increment_bounds"] if r["N"] == 4 and r["s"] == 0.8 and r["M_tilde"] == 10000.0][0]["gap_lb"])

    t2_05 = [r for r in t2["phi_star_normalization_table"] if r["s"] == 0.5][0]
    q075 = arb_mid(t2["s05_q075_exact_4_over_3pi"])
    bp05 = arb_mid(t2_05["bulk_to_peak_ratio"])
    ac05 = arb_mid(t2_05["max_finite_moment_alpha"])

    t3_h05 = [r for r in t3["hessian_checks"] if r["s"] == 0.5][0]
    neg_z05 = float(t3_h05["neg_zeta_s"])
    neg_zm15 = -float(t3_h05["zeta_s_minus_2"])
    A02 = float([r for r in t3["A_star_table"] if r["s"] == 0.2][0]["A_star"])
    A05 = float([r for r in t3["A_star_table"] if r["s"] == 0.5][0]["A_star"])
    A08 = float([r for r in t3["A_star_table"] if r["s"] == 0.8][0]["A_star"])
    sn2 = float([r for r in t3["sin_s05_finite_N"] if r["N"] == 2][0]["gap_times_N2"])
    sn4 = float([r for r in t3["sin_s05_finite_N"] if r["N"] == 4][0]["gap_times_N2"])
    sn8 = float([r for r in t3["sin_s05_finite_N"] if r["N"] == 8][0]["gap_times_N2"])

    b10 = float([r for r in t4["flat_box_rows"] if r["s"] == 0.5 and r["N"] == 10][0]["quotient"])
    b50 = float([r for r in t4["flat_box_rows"] if r["s"] == 0.5 and r["N"] == 50][0]["quotient"])
    c0_1d = float([r for r in t4["ion_sphere_1d"] if r["s"] == 0.5][0]["C0_1d"])
    c0_3d = arb_mid(t4["coulomb_3d_benchmarks"]["C0_3d_exact"])

    checks = [
        ("T1", "c_hls_d3_s1", cpp["t1_c_hls_d3_s1"], hls_31, 1e-13),
        ("T1", "c_hls_d1_s05", cpp["t1_c_hls_d1_s05"], hls_15, 1e-13),
        ("T1", "formula_reg_N1_s05_M1000", cpp["t1_formula_reg_N1_s05_M1000"], g1, 1e-13),
        ("T1", "formula_reg_N2_s05_M10000", cpp["t1_formula_reg_N2_s05_M10000"], g2, 1e-13),
        ("T1", "formula_reg_N4_s08_M10000", cpp["t1_formula_reg_N4_s08_M10000"], g4, 1e-13),
        ("T2", "q075_s05", cpp["t2_q075_s05"], q075, 1e-14),
        ("T2", "bulk_to_peak_s05", cpp["t2_bulk_to_peak_s05"], bp05, 1e-14),
        ("T2", "alpha_crit_s05", cpp["t2_alpha_crit_s05"], ac05, 1e-14),
        ("T3", "neg_zeta_05", cpp["t3_neg_zeta_05"], neg_z05, 1e-13),
        ("T3", "neg_zeta_m15", cpp["t3_neg_zeta_m15"], neg_zm15, 1e-12),
        ("T3", "A_star_02", cpp["t3_A_star_02"], A02, 1e-12),
        ("T3", "A_star_05", cpp["t3_A_star_05"], A05, 1e-12),
        ("T3", "A_star_08", cpp["t3_A_star_08"], A08, 1e-12),
        ("T3", "sin_s05_gap_N2", cpp["t3_sin_s05_gap_N2"], sn2, 1e-9),
        ("T3", "sin_s05_gap_N4", cpp["t3_sin_s05_gap_N4"], sn4, 1e-9),
        ("T3", "sin_s05_gap_N8", cpp["t3_sin_s05_gap_N8"], sn8, 1e-9),
        ("T4", "box_N10_s05", cpp["t4_box_N10_s05"], b10, 1e-13),
        ("T4", "box_N50_s05", cpp["t4_box_N50_s05"], b50, 1e-13),
        ("T4", "c0_1d_05", cpp["t4_c0_1d_05"], c0_1d, 1e-14),
        ("T4", "c0_3d", cpp["t4_c0_3d"], c0_3d, 1e-14),
    ]

    max_by_t = {}
    details = []
    for th, name, cv, pv, tol in checks:
        re = rel_err(cv, pv)
        assert re <= tol, f"C++ mismatch {th}.{name}: cpp={cv} py={pv} rel={re} > tol={tol}"
        max_by_t[th] = max(max_by_t.get(th, 0.0), re)
        details.append({"theorem": th, "metric": name, "cpp": cv, "python": pv, "rel_err": re, "tol": tol})

    out = {
        "compiler_flags": "-std=c++17 -O2 -Wall -Wextra -Werror",
        "max_rel_err_by_theorem": {k: float(f"{v:.3e}") for k, v in sorted(max_by_t.items())},
        "checks": details,
        "count": len(details),
    }
    OUT_JSON.write_text(json.dumps(out, indent=2, sort_keys=True) + "\n")
    summary = ", ".join(f"{k}={v:.2e}" for k, v in sorted(max_by_t.items()))
    print(f"CPP CROSSCHECK OK ({len(details)} checks: {summary})")


if __name__ == "__main__":
    main()
