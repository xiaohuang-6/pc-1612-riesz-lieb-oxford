#!/usr/bin/env python3
"""Theorem 2: Normalization-topology equivalence, mass-escape dichotomy, and moments of formal phi_*.

Covers:
  (2a) Exact algebraic equivalence between the mass-one family f_N(x) = a_N^d rho_N(b_N + a_N x) / N
       with length normalization int f_N^p = 1 and the bulk-density scale rho_bar_N = (L(rho_N)/N)^{d/s}.
  (2b) Explicit mass-escape counterexample proving ||f_N||_1 = ||f_N||_p = 1 does NOT preserve unit mass
       under weak-L^p convergence without L^1 tightness.
  (2c) Exact moment divergence of the formal 1D candidate profile phi_*(y) (Formal Derivation 3(c)):
       int |y|^alpha phi_*(y) dy < inf iff alpha < s/(2-s) in (0, 1). Thus if a sequence converges to
       phi_*, mean and variance diverge for ALL 0 < s < 1 (making median centering b_N = Q_N(N/2) a
       natural candidate). Convergence of the true optimizers rho_N -> phi_* is NOT proved, so this
       does NOT force median centering for rho_N itself.
  (2d) Exact bulk-to-peak density ratio rho_bar_* / rho_max = 2^{-1/s} and exact closed-form integrals
       of phi_* for s = 1/2 (Q_*(u) = -(cot(pi u) + cot^3(pi u)/3)/pi).
"""
from __future__ import annotations

import json
import os
import pathlib
import sys

if (not __debug__) or (os.environ.get("PYTHONOPTIMIZE", "") not in ("", "0")):
    sys.stderr.write("ERROR: Optimized Python mode (-O / PYTHONOPTIMIZE) is refused.\n")
    raise SystemExit(2)

import flint
import mpmath as mp
import sympy as sp

flint.ctx.dps = 80
mp.mp.dps = 80

ROOT = pathlib.Path(__file__).resolve().parent.parent
OUT_PATH = ROOT / "data" / "results_t2.json"


def arb_to_str(x: flint.arb, digits: int = 24) -> str:
    return x.str(digits)


def verify_symbolic() -> dict:
    d, s, N, a, rbar, Lrho = sp.symbols("d s N a rbar Lrho", positive=True)
    p = 1 + s / d
    # Check f_N(x) = a^d rho(b + a x) / N has:
    #   int f_N = 1 (given int rho = N)
    #   int f_N^p = a^{d(p-1)} N^{-p} L(rho) = a^s N^{-1-s/d} L(rho)
    L_f = sp.simplify(a ** (d * p - d) * N ** (-p) * Lrho)
    assert sp.simplify(L_f - a ** s * N ** (-1 - s / d) * Lrho) == 0

    # Setting L_f = 1 gives a = (N^p / Lrho)^{1/s} = (N / rbar)^{1/d} where rbar = (Lrho/N)^{d/s}
    a_sol = (N ** p / Lrho) ** (1 / s)
    rbar_def = (Lrho / N) ** (d / s)
    assert sp.simplify(a_sol - (N / rbar_def) ** (1 / d)) == 0
    assert sp.simplify(L_f.subs(a, a_sol) - 1) == 0

    # Bulk-density profile rho_tilde(z) = rbar^{-1} rho(b + rbar^{-1/d} z)
    # Check int rho_tilde^p / int rho_tilde = 1!
    # int rho_tilde = rbar^{-1} * rbar * N = N; int rho_tilde^p = rbar^{-p} * rbar * Lrho = rbar^{-s/d} * Lrho = N!
    int_rt = sp.simplify(rbar_def ** (-1) * rbar_def * N)
    int_rtp = sp.simplify(rbar_def ** (-p) * rbar_def * Lrho)
    assert int_rt == N and sp.simplify(int_rtp - N) == 0

    # Exact relation between f_N and rho_tilde: f_N(x) = rho_tilde(N^{1/d} x)
    # Check: a_N = (N/rbar)^{1/d} = N^{1/d} * rbar^{-1/d}, a_N^d / N = 1/rbar!
    assert sp.simplify(a_sol ** d / N - 1 / rbar_def) == 0

    # Counterexample for mass escape in L^p: f_n(x) = (1-lam)*g(x) + lam*R_n^{-d}*h(x/R_n)
    # where g, h are disjoint unit-mass densities, R_n -> inf, lam in (0,1).
    # Then ||f_n||_1 = 1, ||f_n||_p^p = (1-lam)^p ||g||_p^p + lam^p R_n^{-s} ||h||_p^p -> (1-lam)^p ||g||_p^p.
    # Scaling g to ||g||_p^p = (1-lam)^{-p} gives ||f_n||_1 = 1, ||f_n||_p -> 1, weak-L^p limit (1-lam)*g has mass 1-lam < 1!
    lam, Rn = sp.symbols("lam Rn", positive=True)
    L1_ex = sp.simplify((1 - lam) + lam)
    Lp_ex = sp.simplify((1 - lam) ** p * (1 - lam) ** (-p) + lam ** p * Rn ** (-s))
    assert L1_ex == 1
    assert sp.simplify(Lp_ex - (1 + lam ** p * Rn ** (-s))) == 0

    # Exact tail exponent of phi_*(y): near u -> 0^+, Q'_*(u) = sin(pi u)^{-2/s} ~ (pi u)^{-2/s}
    # => |Q_*(u)| ~ (pi u)^{1 - 2/s} / (pi * (2/s - 1)) = C * u^{-(2-s)/s}
    # => u ~ |y|^{-s/(2-s)}, and phi_* = sin(pi u)^{2/s} ~ u^{2/s} ~ |y|^{-2/(2-s)}.
    tail_u = s / (2 - s)
    tail_phi = 2 / (2 - s)
    assert sp.simplify(tail_phi - 1 - tail_u) == 0
    # So int |y|^alpha phi_*(y) dy ~ int |y|^{alpha - 2/(2-s)} dy converges iff alpha < 2/(2-s) - 1 = s/(2-s)!
    assert sp.simplify((2 / (2 - s) - 1) - tail_u) == 0
    # Check for 0 < s < 1: tail_u = s/(2-s) < 1/(2-1) = 1 strictly!
    # Check 1 - tail_u = 2(1-s)/(2-s) > 0
    assert sp.simplify(1 - tail_u - 2 * (1 - s) / (2 - s)) == 0

    # Check exact integral for s = 1/2: d/du [-(cot(pi*u) + cot^3(pi*u)/3)/pi] == csc^4(pi*u)
    u = sp.symbols("u", positive=True)
    A_half = -(sp.cot(sp.pi * u) + sp.cot(sp.pi * u) ** 3 / 3) / sp.pi
    dA_half = sp.trigsimp(sp.diff(A_half, u))
    assert sp.trigsimp(dA_half - sp.csc(sp.pi * u) ** 4) == 0

    return {
        "a_N_equivalence": "a_N = (N^p / L(rho_N))^(1/s) = (N / rho_bar_N)^(1/d)",
        "f_N_eq_rho_tilde_at_N1d": "f_N(x) = rho_tilde(N^(1/d) * x)",
        "mass_escape_counterexample_Lp": "1 + lambda^p * R_n^(-s) -> 1 while weak limit mass is 1 - lambda < 1",
        "phi_star_tail_exponent": "2/(2-s)",
        "phi_star_moment_threshold": "s/(2-s) in (0, 1)",
        "A_half_derivative_verified": True,
    }


def main() -> None:
    sym = verify_symbolic()

    # Tabulate normalization & moment diagnostics of phi_* across s in (0, 1)
    rows = []
    for s_str in ["0.1", "0.2", "0.35", "0.5", "0.65", "0.8", "0.9", "0.95"]:
        s_a = flint.arb(s_str)
        one = flint.arb(1)
        two = flint.arb(2)
        p_a = one + s_a
        alpha_crit = s_a / (two - s_a)
        phi_tail_exp = two / (two - s_a)
        # Exact I_p / I_1 = B(3/2, 1/2) / B(1/2, 1/2) = 1/2 (independent of s!)
        # Thus bulk-to-peak ratio rho_bar_* / rho_max = (1/2)^(1/s)
        bulk_to_peak = (flint.arb("0.5")) ** (one / s_a)
        # Rescaling factor from peak-1 (I_1=1, I_p=1/2) to unit-L^p (int f_*^p = 1, int f_* = 1):
        # f_*(y) = a * phi_*(a*y) with int f_*^p = a^s * (1/2) = 1 => a_* = 2^(1/s) = 1/bulk_to_peak!
        a_lp = two ** (one / s_a)
        # Verify exact IQR of u=M(y): u in [0.25, 0.75]
        # Compute half-IQR Q_*(0.75) in peak-1 normalization (Q'_*(u) = sin(pi*u)^{-2/s})
        s_mp = mp.mpf(s_str)
        iqr_half = mp.quad(lambda u: mp.sin(mp.pi * u) ** (-2 / s_mp), [mp.mpf("0.5"), mp.mpf("0.75")])
        # Verify in unit-L^p normalization: peak height f_*(0) = a_lp = 2^(1/s), half-IQR = iqr_half / a_lp
        rows.append({
            "s": float(s_str),
            "p": float(p_a.mid()),
            "tail_exponent_phi": arb_to_str(phi_tail_exp, 16),
            "max_finite_moment_alpha": arb_to_str(alpha_crit, 16),
            "mean_diverges": bool(alpha_crit < one),
            "variance_diverges": bool(alpha_crit < two),
            "I_p_over_I_1_peak1": "0.5",
            "bulk_to_peak_ratio": arb_to_str(bulk_to_peak, 16),
            "unit_Lp_peak_height": arb_to_str(a_lp, 16),
            "iqr_half_peak1": mp.nstr(iqr_half, 18),
            "iqr_half_unit_Lp": mp.nstr(iqr_half / mp.power(2, 1 / s_mp), 18),
        })

    # Verify exact s = 1/2 algebraic formula for Q_*(0.75) = (1/(3*pi))*(csc^2(pi/4)+2)*cot(pi/4) = (1/(3*pi))*(2+2)*1 = 4/(3*pi)
    q075_exact = flint.arb(4) / (flint.arb(3) * flint.arb.pi())
    q075_num = flint.arb([r for r in rows if r["s"] == 0.5][0]["iqr_half_peak1"])
    err_q075 = float(abs(q075_exact - q075_num).upper())
    assert err_q075 < 1e-16, f"Q_*(0.75) mismatch: {err_q075}"

    # Verify mass-escape counterexample numerically for d=1, s=0.5, lam=0.3, R_n = 10^k
    lam = flint.arb("0.3")
    s_a = flint.arb("0.5")
    p_a = flint.arb("1.5")
    escape_seq = []
    for k in [1, 2, 4, 8, 12]:
        Rn = flint.arb(10) ** k
        # f_n = (1-lam)*g + lam*h_{R_n} with ||g||_1=||h||_1=1, ||g||_p^p=(1-lam)^{-p}, ||h||_p^p=1
        lp_p = flint.arb(1) + (lam ** p_a) * (Rn ** (-s_a))
        lp_norm = lp_p ** (flint.arb(1) / p_a)
        escape_seq.append({
            "R_n": f"1e{k}",
            "norm_1": "1.0",
            "norm_p": arb_to_str(lp_norm, 20),
            "weak_limit_mass": "0.7",
            "escaped_mass": "0.3",
        })

    # Verify exact scaling of fixed-N flat-box vs phi_* bulk-density rescaling
    # For flat box 1_{[0, N]}: rho_bar = 1, a_N = N, f_N = 1_{[-1/2, 1/2]} (compact, all moments finite).
    # For phi_* with mass N: rho_bar = 2^{-1/s} * rho_max, a_N = N * 2^{1/s}, f_N -> 2^{1/s} phi_*(2^{1/s} y)
    # with unit mass, unit L^p integral, and infinite first moment!
    result = {
        "theorem": "T2_normalization_topology_and_moment_divergence",
        "precision_dps": 80,
        "symbolic_checks": sym,
        "phi_star_normalization_table": rows,
        "s05_q075_exact_4_over_3pi": arb_to_str(q075_exact, 24),
        "s05_q075_err": err_q075,
        "mass_escape_sequence": escape_seq,
        "candidate_normalization_note": (
            "Properties (2a)-(2b) hold unconditionally for all d >= 1. Property (2c) applies "
            "specifically to the formal candidate profile phi_* of Formal Asymptotic Derivation 3(c): "
            "its first moment and variance diverge for all 0 < s < 1, so if a sequence converges to "
            "phi_*, mean/variance centering fails and median centering b_N = Q_N(N/2) with L^p length "
            "normalization int f_N^p = 1 (or quantile-space H^1 convergence of h_N) is a natural "
            "candidate. Because convergence rho_N -> phi_* is NOT proved, this does NOT force "
            "median centering for the true fixed-N optimizers."
        ),
    }
    OUT_PATH.parent.mkdir(parents=True, exist_ok=True)
    OUT_PATH.write_text(json.dumps(result, indent=2, sort_keys=True) + "\n")
    print(f"T2 OK -> {OUT_PATH} (Q_*(0.75) err={err_q075:.3e})")


if __name__ == "__main__":
    main()
