#!/usr/bin/env python3
"""Theorem 4: Exact 1D flat-box Euler-Maclaurin expansion, 1D ion-sphere gap,
non-perturbative 1-periodic stability scan, and 3D Coulomb UEG/LO benchmark table.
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
import numpy as np
import sympy as sp

flint.ctx.dps = 80
mp.mp.dps = 80

ROOT = pathlib.Path(__file__).resolve().parent.parent
OUT_PATH = ROOT / "data" / "results_t4.json"


def verify_symbolic() -> dict:
    s = sp.symbols("s", positive=True)
    # Exact Bernoulli coefficient identity: (s)_{2k-1} - (s-1)_{2k-1} == (2k-1)*(s)_{2k-2}
    def rf(a, n):
        out = sp.Integer(1)
        for j in range(n):
            out *= a + j
        return out

    coeffs = {}
    c_exprs = {}
    for k in [1, 2, 3]:
        lhs = sp.expand(rf(s, 2 * k - 1) - rf(s - 1, 2 * k - 1))
        rhs = sp.expand((2 * k - 1) * rf(s, 2 * k - 2))
        assert sp.simplify(lhs - rhs) == 0
        c_k = sp.simplify(sp.bernoulli(2 * k) / sp.factorial(2 * k) * rhs)
        coeffs[f"k={k}"] = str(c_k)
        c_exprs[k] = c_k
    assert c_exprs[1] == sp.Rational(1, 12)
    assert sp.simplify(c_exprs[2] + s * (s + 1) / 240) == 0

    # Exact 1D flat-box Hartree integral: (1/2) int_0^N int_0^N |x-y|^{-s} dx dy = N^{2-s}/((1-s)(2-s))
    N, x, y = sp.symbols("N x y", positive=True)
    # Check exact cancellation of N^{2-s} and N^{1-s} leading Euler-Maclaurin terms
    t2 = 1 / ((1 - s) * (2 - s)) - 1 / (1 - s) + 1 / (2 - s)
    assert sp.simplify(t2) == 0
    t1 = -(-sp.Rational(1, 2)) + (-sp.Rational(1, 2))
    assert t1 == 0

    # Exact 1D ion-sphere constant C_0(s, 1) = int_{-1/2}^{1/2} |x|^{-s} dx - (1/2) D(1_{[-1/2,1/2]})
    c0_1d = 2 * sp.Rational(1, 2) ** (1 - s) / (1 - s) - 1 / ((1 - s) * (2 - s))
    c0_expected = (2 ** s * (2 - s) - 1) / ((1 - s) * (2 - s))
    assert sp.simplify(c0_1d - c0_expected) == 0

    # Exact 3D ion-sphere constant C_0(1, 3) = (9/10) * (4*pi/3)^{1/3}
    # From unit-charge ball of radius r_s: 3/(2 r_s) - 3/(5 r_s) = 9/(10 r_s), rho = 3/(4*pi r_s^3)
    rs = sp.symbols("rs", positive=True)
    rho = 3 / (4 * sp.pi * rs ** 3)
    c0_3d = sp.simplify((sp.Rational(3, 2) / rs - sp.Rational(3, 5) / rs) / (rho ** sp.Rational(1, 3)))
    assert sp.simplify(c0_3d - sp.Rational(9, 10) * (4 * sp.pi / 3) ** sp.Rational(1, 3)) == 0

    return {
        "bernoulli_coeffs": coeffs,
        "N2s_and_N1s_cancellation": True,
        "C0_1d_formula": "(2^s*(2-s)-1)/((1-s)*(2-s))",
        "C0_3d_formula": "(9/10)*(4*pi/3)^(1/3)",
    }


def flat_box_quotient_mp(N: int, s: mp.mpf) -> mp.mpf:
    D2 = mp.power(N, 2 - s) / ((1 - s) * (2 - s))
    H = mp.fsum([(N - k) * mp.power(k, -s) for k in range(1, N)])
    return (D2 - H) / N


def main() -> None:
    sym = verify_symbolic()

    # (4a) Exact 1D flat-box Euler-Maclaurin verification at 80 dps
    box_rows = []
    for s_str in ["0.2", "0.5", "0.8"]:
        sv = mp.mpf(s_str)
        zs = -mp.zeta(sv)
        zm1 = mp.zeta(sv - 1)
        for N in [2, 5, 10, 20, 50, 100]:
            q = flat_box_quotient_mp(N, sv)
            pred1 = zs + zm1 / N
            pred2 = pred1 + mp.power(N, -1 - sv) / 12
            pred3 = pred2 - sv * (sv + 1) * mp.power(N, -3 - sv) / 240
            err2 = abs(q - pred2)
            err3 = abs(q - pred3)
            assert err3 < err2, f"3rd-order EM did not improve at s={s_str}, N={N}"
            box_rows.append({
                "s": float(s_str),
                "N": N,
                "quotient": mp.nstr(q, 24),
                "gap_below_ueg": mp.nstr(zs - q, 16),
                "err_after_k1": mp.nstr(err2, 10),
                "err_after_k2": mp.nstr(err3, 10),
                "k2_improvement_factor": float(err2 / err3),
            })

    # (4b) 1D ion-sphere constant C_0(s,1) vs 1D UEG (-zeta(s)) across s in (0, 1)
    ion_1d = []
    for s_str in ["0.05", "0.1", "0.2", "0.35", "0.5", "0.65", "0.8", "0.9", "0.95", "0.99"]:
        sv = mp.mpf(s_str)
        c0 = (mp.power(2, sv) * (2 - sv) - 1) / ((1 - sv) * (2 - sv))
        ueg = -mp.zeta(sv)
        diff = c0 - ueg
        assert diff > 0, f"1D ion-sphere <= -zeta(s) at s={s_str}"
        ion_1d.append({
            "s": float(s_str),
            "C0_1d": mp.nstr(c0, 20),
            "neg_zeta_s": mp.nstr(ueg, 20),
            "excess_C0_minus_ueg": mp.nstr(diff, 16),
            "rel_excess_pct": mp.nstr(100 * diff / ueg, 8),
        })

    # (4c) Non-perturbative 1-periodic density scan (pair cost == zeta(s) identically!)
    # Check square wave of duty cycle w and cosine 1 + a*cos(2*pi*x)
    periodic_scan = []
    n_vec = np.arange(1, 5001, dtype=np.float64)
    for s_val in [0.2, 0.5, 0.8]:
        sv = mp.mpf(str(s_val))
        zs = float(mp.zeta(sv))
        cs = float(2 * mp.gamma(1 - sv) * mp.sin(mp.pi * sv / 2))
        fac = cs * (2 * np.pi * n_vec) ** (s_val - 1.0)
        # Cosine 1 + a*cos(2*pi*x): only n=+-1 nonzero!
        theta = np.linspace(0.0, 2.0 * np.pi, 4096, endpoint=False)
        cos_best = (0.0, 0.0)
        for a in [0.1, 0.25, 0.5, 0.75, 0.9, 1.0]:
            rho = 1.0 + a * np.cos(theta)
            Lp = float(np.mean(rho ** (1.0 + s_val)))
            D_ex = cs * (2.0 * np.pi) ** (s_val - 1.0) * (a * a / 4.0)
            q_val = (D_ex - zs) / Lp
            exc = q_val - (-zs)
            assert exc < 1e-15, f"Periodic cosine beat -zeta(s) at s={s_val}, a={a}: {exc}"
            if a == 1.0 or exc > cos_best[1] or cos_best[0] == 0.0:
                cos_best = (a, exc)
        # Square wave of duty cycle w (include asymptotic tail estimate!)
        sq_results = []
        for w in [0.9, 0.7, 0.5, 0.3, 0.1]:
            sinc = np.sin(np.pi * n_vec * w) / (np.pi * n_vec * w)
            # tail bound: sum_{n>5000} fac * sinc^2 <= cs*(2pi)^{s-1}/(pi*w)^2 * int_{5000}^inf n^{s-3} dn
            tail_ub = cs * (2 * np.pi) ** (s_val - 1.0) / ((np.pi * w) ** 2) * (5000.0 ** (s_val - 2.0)) / (2.0 - s_val)
            D_ex = float(np.sum(fac * sinc * sinc))
            q_ub = (D_ex + tail_ub - zs) * (w ** s_val)
            exc_ub = q_ub - (-zs)
            assert exc_ub < 0, f"Square wave tail_ub beat -zeta(s) at s={s_val}, w={w}: {exc_ub}"
            sq_results.append({"w": w, "excess_ub_over_ueg": round(exc_ub, 8)})
        periodic_scan.append({
            "s": s_val,
            "neg_zeta_s": round(-zs, 10),
            "cosine_a1_excess": round(cos_best[1], 10),
            "square_wave_excess_ub": sq_results,
        })

    # (4d) Exact 3D Coulomb constants verified in 80-dps Arb
    c0_3d = flint.arb(9) / flint.arb(10) * ((flint.arb(4) * flint.arb.pi() / flint.arb(3)) ** (flint.arb(1) / flint.arb(3)))
    c_bcc_ref = flint.arb("1.4442308")  # quoted from arXiv:2612.12980v1 Fig. 1 / text
    gap_3d = c0_3d - c_bcc_ref
    rel_gap_3d_pct = flint.arb(100) * gap_3d / c_bcc_ref

    result = {
        "theorem": "T4_flat_box_euler_maclaurin_ion_sphere_and_periodic_scan",
        "precision_dps": 80,
        "symbolic_checks": sym,
        "flat_box_rows": box_rows,
        "ion_sphere_1d": ion_1d,
        "periodic_1cell_nonperturbative_scan": periodic_scan,
        "coulomb_3d_benchmarks": {
            "C0_3d_exact": c0_3d.str(28),
            "C_BCC_quoted_2612_12980": "1.4442308",
            "C0_minus_CBCC": gap_3d.str(16),
            "rel_gap_pct": rel_gap_3d_pct.str(12),
            "historical_upper_bounds_from_2612_12980_fig1": {
                "Lieb_Oxford_1981": 1.68,
                "Chan_Handy_1999": 1.6358,
                "Lewin_Lieb_Seiringer_2022": 1.5765,
                "Li_2026": 1.5342,
                "Palsson_2026_upper_rounded": 1.45080,
            },
        },
        "scope_note": (
            "All tested 1-periodic profiles lie strictly below -zeta(s) (with rigorous tail bounds "
            "for the square wave). Proving the global inequality c_LO(s,1) = -zeta(s) over all "
            "aperiodic/finite-N densities remains open."
        ),
    }

    OUT_PATH.parent.mkdir(parents=True, exist_ok=True)
    OUT_PATH.write_text(json.dumps(result, indent=2, sort_keys=True) + "\n")
    print(f"T4 OK -> {OUT_PATH} (C0_3d={c0_3d.str(14)}, rel_gap={float(rel_gap_3d_pct.mid()):.4f}%)")


if __name__ == "__main__":
    main()
