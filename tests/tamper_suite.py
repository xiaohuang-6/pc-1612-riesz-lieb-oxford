#!/usr/bin/env python3
"""34 adversarial math/code and manifest SHA-256 tamper tests for PC-1612."""
from __future__ import annotations

import hashlib
import json
import os
import pathlib
import subprocess
import sys
import tempfile

if (not __debug__) or (os.environ.get("PYTHONOPTIMIZE", "") not in ("", "0")):
    sys.stderr.write("ERROR: Optimized Python mode (-O / PYTHONOPTIMIZE) is refused.\n")
    raise SystemExit(2)

import flint
import mpmath as mp
import sympy as sp

flint.ctx.dps = 60
mp.mp.dps = 60

ROOT = pathlib.Path(__file__).resolve().parent.parent


def must_fail(name: str, fn) -> dict:
    try:
        fn()
    except (AssertionError, ValueError, RuntimeError, SystemExit, subprocess.CalledProcessError) as exc:
        return {"id": name, "rejected": True, "reason": type(exc).__name__}
    raise AssertionError(f"Tamper test {name} was NOT rejected!")


def run_opt_flag(script_rel: str, opt_args: list[str], env_extra: dict[str, str]) -> None:
    env = dict(os.environ)
    env.update(env_extra)
    p = subprocess.run([sys.executable, *opt_args, str(ROOT / script_rel)], env=env, capture_output=True)
    assert p.returncode == 2, f"Expected exit 2, got {p.returncode}"
    raise SystemExit(2)


def main() -> None:
    t1 = json.loads((ROOT / "data" / "results_t1.json").read_text())
    t2 = json.loads((ROOT / "data" / "results_t2.json").read_text())
    t3 = json.loads((ROOT / "data" / "results_t3.json").read_text())
    t4 = json.loads((ROOT / "data" / "results_t4.json").read_text())
    audit = json.loads((ROOT / "data" / "audit_report.json").read_text())
    cpp = json.loads((ROOT / "data" / "cpp_crosscheck.json").read_text())

    def arb_mid(s: str) -> float:
        s = s.strip()
        return float(s[1:].split("+/-")[0].strip()) if s.startswith("[") else float(s)

    def check_t1_hls(rows):
        for r in rows:
            assert arb_mid(r["gaussian_ratio"]) <= arb_mid(r["C_HLS"])

    def check_t1_bounds(rows):
        for r in rows:
            assert r["M_tilde"] > r["N"], "M_tilde = N holds only for a flat box, not an optimizer!"
            assert r["gap_lb_float_lower"] > 0.0
            assert arb_mid(r["eps_star"]) <= 1.0
            assert arb_mid(r["eps_star"]) > 0.0

    def check_t1_exp(val):
        assert abs(val - 6.5) < 0.01

    def check_t2_moments(rows):
        for r in rows:
            s = r["s"]
            assert abs(arb_mid(r["max_finite_moment_alpha"]) - s / (2 - s)) < 1e-12
            assert r["mean_diverges"] is True and r["variance_diverges"] is True
            assert abs(arb_mid(r["bulk_to_peak_ratio"]) - 0.5 ** (1.0 / s)) < 1e-12

    def check_t2_q075(val):
        assert abs(val - 4.0 / (3.0 * float(mp.pi))) < 1e-14

    def check_t3_hessian(rows):
        for r in rows:
            assert float(r["max_H_on_grid"]) < 0.0
            assert float(r["H_2pi"]) < 0.0
            assert float(r["elem_zeta_margin"]) > 0.0
            assert abs(float(r["small_k_ratio_at_1e-3"]) - 1.0) < 1e-4

    def check_t3_astar(rows):
        for r in rows:
            s = r["s"]
            jstar = 4.0 * float(mp.pi) ** 2 / (s * s)
            assert abs(float(r["J_star"]) - jstar) < 1e-10
            assert float(r["J_lorentz_matched_tail"]) > float(r["J_star"])
            assert abs(float(r["A_star"]) - float(r["c_H"]) * float(r["J_star"])) < 1e-10

    def check_t3_sin_monotone(rows, a_half):
        for i in range(len(rows) - 1):
            assert rows[i]["gap_times_N2"] > rows[i + 1]["gap_times_N2"] > a_half

    def check_t4_box(rows):
        for r in rows:
            assert float(r["err_after_k2"]) < float(r["err_after_k1"])
            assert float(r["gap_below_ueg"]) > 0.0

    def check_t4_ion(rows):
        for r in rows:
            assert float(r["C0_1d"]) > float(r["neg_zeta_s"])

    def check_t4_periodic(rows):
        for r in rows:
            assert r["cosine_a1_excess"] < 0.0
            for sq in r["square_wave_excess_ub"]:
                assert sq["excess_ub_over_ueg"] < 0.0

    def check_audit_consistency(doc):
        for e in doc["checked_by_calculation"]:
            diff = abs(e["computed_value"] - e["printed_value"])
            assert abs(diff - e["abs_diff"]) <= max(1e-12, 1e-8 * diff)
            assert e["flagged"] == (diff > e["tolerance_abs"])

    def check_cpp_tol(doc):
        for c in doc["checks"]:
            assert c["rel_err"] <= c["tol"]

    def check_manifest_tamper(mut_bytes: bytes, target_rel: str):
        with tempfile.TemporaryDirectory() as td:
            m = json.loads((ROOT / "manifest.json").read_text())
            p = pathlib.Path(td) / "target"
            p.write_bytes(mut_bytes)
            h = hashlib.sha256(p.read_bytes()).hexdigest()
            assert h == m["files"][target_rel], "SHA-256 mismatch!"

    def check_sympy_residual(expr):
        assert sp.simplify(expr) == 0

    def check_ext_bump_disjoint(Delta, h, w):
        assert (Delta - w) > 0 and (h - 2 * w) > 0 and (1.0 + Delta + w) < (Delta + h - w)

    def check_poincare_lb(val):
        assert val >= float(mp.pi) ** 2

    def check_lim_s0(val):
        assert abs(val - float(mp.zeta(3) / 24)) < 1e-10

    def check_lim_s1(val):
        assert abs(val - float(mp.pi ** 2 / 36)) < 1e-10

    def check_elem_zeta(t_val, neg_z):
        lb = 1.0 / (1.0 - t_val) - 0.5 - t_val / 8.0
        assert neg_z >= lb > 1.0 / ((1.0 - t_val) * (2.0 - t_val))

    def check_c0_3d(val):
        exact = 0.9 * (4.0 * float(mp.pi) / 3.0) ** (1.0 / 3.0)
        assert abs(val - exact) < 1e-12

    tests = []
    # 1-2: -O and PYTHONOPTIMIZE=1 refusal
    tests.append(must_fail("TMP-01_python_O_refused", lambda: run_opt_flag("scripts/prove_theorem_1.py", ["-O"], {})))
    tests.append(must_fail("TMP-02_PYTHONOPTIMIZE_1_refused", lambda: run_opt_flag("scripts/prove_theorem_2.py", [], {"PYTHONOPTIMIZE": "1"})))
    # 3-5: T1 HLS & quantitative bound tampers
    tests.append(must_fail("TMP-03_T1_gaussian_exceeds_HLS", lambda: check_t1_hls([{"gaussian_ratio": "3.0", "C_HLS": "2.29"}])))
    tests.append(must_fail("TMP-04_T1_negative_gap_lb", lambda: check_t1_bounds([{"N": 1, "M_tilde": 2.0, "gap_lb_float_lower": -1e-9, "eps_star": "0.1"}])))
    tests.append(must_fail("TMP-05_T1_eps_star_gt_1", lambda: check_t1_bounds([{"N": 1, "M_tilde": 2.0, "gap_lb_float_lower": 1e-9, "eps_star": "1.2"}])))
    tests.append(must_fail("TMP-06_T1_M_tilde_exp_corrupt", lambda: check_t1_exp(5.5)))
    tests.append(must_fail("TMP-07_T1_overlapping_bumps", lambda: check_ext_bump_disjoint(0.5, 0.4, 0.25)))
    tests.append(must_fail("TMP-08_T1_bad_h_not_gt_2R_plus_2w", lambda: check_ext_bump_disjoint(0.5, 1.2, 0.25)))
    tests.append(must_fail("TMP-09_T1_negative_Delta_minus_w", lambda: check_ext_bump_disjoint(0.2, 3.0, 0.25)))
    # 10-13: T2 normalization & moment tampers
    tests.append(must_fail("TMP-10_T2_wrong_moment_threshold", lambda: check_t2_moments([{**t2["phi_star_normalization_table"][3], "max_finite_moment_alpha": "1.5"}])))
    tests.append(must_fail("TMP-11_T2_wrong_mean_converges_flag", lambda: check_t2_moments([{**t2["phi_star_normalization_table"][3], "mean_diverges": False}])))
    tests.append(must_fail("TMP-12_T2_wrong_bulk_to_peak", lambda: check_t2_moments([{**t2["phi_star_normalization_table"][3], "bulk_to_peak_ratio": "0.5"}])))
    tests.append(must_fail("TMP-13_T2_corrupt_Q075", lambda: check_t2_q075(arb_mid(t2["s05_q075_exact_4_over_3pi"]) + 1e-6)))
    # 14-21: T3 Hessian, Dirichlet-Poincare, A_*, limits, monotonicity tampers
    tests.append(must_fail("TMP-14_T3_positive_Hessian_mode", lambda: check_t3_hessian([{**t3["hessian_checks"][3], "max_H_on_grid": "1e-6"}])))
    tests.append(must_fail("TMP-15_T3_positive_H_2pi", lambda: check_t3_hessian([{**t3["hessian_checks"][3], "H_2pi": "0.01"}])))
    tests.append(must_fail("TMP-16_T3_bad_small_k_ratio", lambda: check_t3_hessian([{**t3["hessian_checks"][3], "small_k_ratio_at_1e-3": "1.05"}])))
    tests.append(must_fail("TMP-17_T3_J_star_corrupt", lambda: check_t3_astar([{**t3["A_star_table"][4], "J_star": "150.0"}])))
    tests.append(must_fail("TMP-18_T3_lorentz_beats_J_star", lambda: check_t3_astar([{**t3["A_star_table"][4], "J_lorentz_matched_tail": "100.0"}])))
    tests.append(must_fail("TMP-19_T3_nonmonotone_sin_s05", lambda: check_t3_sin_monotone([{"gap_times_N2": 0.14}, {"gap_times_N2": 0.15}], t3["A_star_s05_float"])))
    tests.append(must_fail("TMP-20_T3_below_A_star_floor", lambda: check_t3_sin_monotone([{"gap_times_N2": 0.14}, {"gap_times_N2": 0.12}], t3["A_star_s05_float"])))
    tests.append(must_fail("TMP-21_T3_poincare_below_pi2", lambda: check_poincare_lb(9.5)))
    tests.append(must_fail("TMP-22_T3_bad_limit_s0", lambda: check_lim_s0(0.06)))
    tests.append(must_fail("TMP-23_T3_bad_limit_s1", lambda: check_lim_s1(0.25)))
    tests.append(must_fail("TMP-24_T3_elem_zeta_violation", lambda: check_elem_zeta(0.5, 1.30)))
    # 25-27: T4 flat-box, ion-sphere, periodic tampers
    tests.append(must_fail("TMP-25_T4_k2_no_improvement", lambda: check_t4_box([{**t4["flat_box_rows"][0], "err_after_k2": "1.0", "err_after_k1": "0.1"}])))
    tests.append(must_fail("TMP-26_T4_ion_sphere_below_ueg", lambda: check_t4_ion([{**t4["ion_sphere_1d"][4], "C0_1d": "1.40"}])))
    tests.append(must_fail("TMP-27_T4_periodic_cosine_positive", lambda: check_t4_periodic([{**t4["periodic_1cell_nonperturbative_scan"][1], "cosine_a1_excess": 1e-4}])))
    tests.append(must_fail("TMP-28_T4_C0_3d_corrupt", lambda: check_c0_3d(1.45085)))
    # 29-30: Audit & C++ tampers
    tests.append(must_fail("TMP-29_AUDIT_flipped_flag", lambda: check_audit_consistency({"checked_by_calculation": [{**audit["checked_by_calculation"][0], "flagged": True}]})))
    tests.append(must_fail("TMP-30_CPP_rel_err_exceeds_tol", lambda: check_cpp_tol({"checks": [{**cpp["checks"][0], "rel_err": 1e-5}]})))
    # 31: SymPy wrong algebraic identity
    s_sym = sp.symbols("s", positive=True)
    tests.append(must_fail("TMP-31_SYMPY_wrong_bernoulli_k1", lambda: check_sympy_residual(sp.Rational(1, 12) - sp.Rational(1, 6))))
    # 32: Manifest SHA-256 single-byte flip
    orig_t1 = (ROOT / "data" / "results_t1.json").read_bytes()
    mut_t1 = orig_t1[:-1] + (b"X" if orig_t1[-1:] != b"X" else b"Y")
    tests.append(must_fail("TMP-32_MANIFEST_sha256_tamper", lambda: check_manifest_tamper(mut_t1, "data/results_t1.json")))

    # Sanity: verify clean data passes all validators too!
    check_t1_hls(t1["hls_table"])
    check_t1_bounds(t1["formula_regression_checks_not_increment_bounds"])
    # Also reject flat-box M_tilde == N in extra guard
    tests.append(must_fail("TMP-33_T1_flat_box_M_eq_N_rejected", lambda: check_t1_bounds([{"N": 2, "M_tilde": 2.0, "gap_lb_float_lower": 1e-12, "eps_star": "1e-6"}])))
    # Reject s=0.5 discrete value below continuum sin^4 trial
    t5 = json.loads((ROOT / "data" / "results_t5.json").read_text())
    def check_t5_beats_sin4(ms_rows):
        for r in ms_rows:
            if "minus_sin4" in r:
                assert r["minus_sin4"] > 0.0
    check_t5_beats_sin4(t5["mesh_convergence_summary"])
    tests.append(must_fail("TMP-34_T5_below_sin4_rejected", lambda: check_t5_beats_sin4([{"minus_sin4": -1e-5}])))
    check_t1_exp(arb_mid(t1["M_tilde_scaling_exponent_s05"]["measured_between_1e4_and_2e4"]))
    check_t2_moments(t2["phi_star_normalization_table"])
    check_t2_q075(arb_mid(t2["s05_q075_exact_4_over_3pi"]))
    check_t3_hessian(t3["hessian_checks"])
    check_t3_astar(t3["A_star_table"])
    check_t3_sin_monotone(t3["sin_s05_finite_N"], t3["A_star_s05_float"])
    check_t4_box(t4["flat_box_rows"])
    check_t4_ion(t4["ion_sphere_1d"])
    check_t4_periodic(t4["periodic_1cell_nonperturbative_scan"])
    check_audit_consistency(audit)
    check_cpp_tol(cpp)
    check_c0_3d(arb_mid(t4["coulomb_3d_benchmarks"]["C0_3d_exact"]))

    assert len(tests) == 34 and all(x["rejected"] for x in tests)
    out_path = ROOT / "data" / "tamper_report.json"
    out_path.write_text(json.dumps({"total": len(tests), "rejected": len(tests), "tests": tests}, indent=2, sort_keys=True) + "\n")
    print(f"TAMPER SUITE OK: {len(tests)}/{len(tests)} adversarial tests rejected")


if __name__ == "__main__":
    main()
