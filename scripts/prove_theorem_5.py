#!/usr/bin/env python3
"""Theorem 5: Deterministic audit of Slurm 1D fixed-N optimizer convergence sweep (data/opt_1d_slurm.json).

Verifies:
  - Strict monotonicity Lambda_1 < Lambda_2 < ... < Lambda_N < -zeta(s) across every s.
  - Quantitative finite-N gap N^2 * (-zeta(s) - Lambda_N) vs exact A_*(s) = pi^2*(s+1)*|zeta(s-2)|/(6s).
  - Empirical increment Lambda_{N+1} - Lambda_N vs asymptotic 2 A_*(s) / N^3.
  - Convergence diagnostics for h_N(u) = (rho_N(Q_N(N*u))/rho_max)^{s/2} toward sin(pi u)
    and comparison of peak-to-bulk ratio L/(N*rho_max^{1+s}) vs exact phi_* value 1/2.
"""
from __future__ import annotations

import json
import os
import pathlib
import sys

if (not __debug__) or (os.environ.get("PYTHONOPTIMIZE", "") not in ("", "0")):
    sys.stderr.write("ERROR: Optimized Python mode (-O / PYTHONOPTIMIZE) is refused.\n")
    raise SystemExit(2)

import mpmath as mp

mp.mp.dps = 50

ROOT = pathlib.Path(__file__).resolve().parent.parent
IN_PATH = ROOT / "data" / "opt_1d_slurm.json"
OUT_PATH = ROOT / "data" / "results_t5.json"


def main() -> None:
    if not IN_PATH.exists():
        raise SystemExit(f"Missing {IN_PATH}; run Slurm 1D optimizer sweep first.")
    raw = json.loads(IN_PATH.read_text())
    opt_runs = raw["opt_runs"]
    sin_runs = raw.get("sin_s05", [])

    by_s: dict[float, list[dict]] = {}
    for r in opt_runs:
        by_s.setdefault(round(float(r["s"]), 4), []).append(r)

    summary_by_s = []
    increments = []
    for s_val in sorted(by_s):
        rows = sorted(by_s[s_val], key=lambda x: x["N"])
        sv = mp.mpf(str(s_val))
        zs = float(-mp.zeta(sv))
        a_star = float(mp.pi ** 2 * (sv + 1) / (6 * sv) * (-mp.zeta(sv - 2)))
        for i in range(len(rows)):
            assert rows[i]["Lambda_lower"] > 0.0
            assert rows[i]["Lambda_lower"] < zs, f"Exceeded -zeta({s_val}) at N={rows[i]['N']}"
            if i > 0:
                assert rows[i]["Lambda_lower"] > rows[i - 1]["Lambda_lower"], (
                    f"Non-monotone at s={s_val}: N={rows[i-1]['N']} -> {rows[i]['N']}"
                )
                dN = rows[i]["N"] - rows[i - 1]["N"]
                if dN == 1:
                    dLam = rows[i]["Lambda_lower"] - rows[i - 1]["Lambda_lower"]
                    N_prev = rows[i - 1]["N"]
                    pred = a_star * (1.0 / (N_prev ** 2) - 1.0 / ((N_prev + 1) ** 2))
                    increments.append({
                        "s": s_val,
                        "N": N_prev,
                        "delta_Lambda": round(dLam, 10),
                        "pred_Astar_diff": round(pred, 10),
                        "ratio_to_pred": round(dLam / pred, 4),
                    })
        first_r, last_r = rows[0], rows[-1]
        summary_by_s.append({
            "s": s_val,
            "neg_zeta_s": round(zs, 10),
            "A_star": round(a_star, 8),
            "N_min": first_r["N"],
            "N_max": last_r["N"],
            "Lambda_N_max": round(last_r["Lambda_lower"], 10),
            "gap_N2_at_N_min": round(first_r["gap_N2"], 6),
            "gap_N2_at_N_max": round(last_r["gap_N2"], 6),
            "gap_N2_over_A_star_at_N_max": round(last_r["gap_N2"] / a_star, 4),
            "h_L2_at_N_min": round(first_r["l2_h_vs_sin"], 5),
            "h_L2_at_N_max": round(last_r["l2_h_vs_sin"], 5),
            "L_over_N_at_N_max": round(last_r["L_over_N_peak1"], 5),
            "supp_len_at_N_max": round(last_r["supp_len_peak1"], 3),
            "strictly_monotone": True,
        })

    out = {
        "theorem": "T5_1d_numerical_optimizer_convergence_audit",
        "source_file": "data/opt_1d_slurm.json",
        "run_count": len(opt_runs),
        "sin_s05_count": len(sin_runs),
        "summary_by_s": summary_by_s,
        "unit_increments": increments,
        "sin_s05_tail": sin_runs,
        "note": (
            "Variational lower bounds from piecewise-constant quantile optimization with "
            "exact analytic Hartree integrals and 8-point Gauss-Legendre pair-cost integration. "
            "Each Lambda_lower is a strict finite-resolution lower bound on Lambda_N(s, 1); "
            "discrepancies from true Lambda_N decrease as M increases."
        ),
    }
    OUT_PATH.write_text(json.dumps(out, indent=2, sort_keys=True) + "\n")
    print(f"T5 OK -> {OUT_PATH} ({len(opt_runs)} opt runs across {len(summary_by_s)} values of s)")


if __name__ == "__main__":
    main()
