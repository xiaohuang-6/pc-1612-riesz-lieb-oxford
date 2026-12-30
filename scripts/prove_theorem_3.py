#!/usr/bin/env python3
"""Theorem 3: 1D UEG linear-response stability (proved), Dirichlet-Poincare lemma on H_0^1(0,1)
(proved), and formal asymptotic derivation of phi_* and A_*(s) (NOT rigorously proved for rho_N).

Covers:
  (3a) [PROVED] Exact 1-periodic Hessian H_s(k) of G(rho) - (-zeta(s)) L(rho) around rho = 1,
       exact cancellation of O(k^{s-1}) and O(k^0) as k -> 0^+, and leading term
       H_s(k) = (s(s+1)/12) * zeta(s-2) * k^2 + O(k^4) < 0.
  (3b) [PROVED] Elementary 2-line proof of H_s(2*pi*n) < 0 for ALL n >= 1 and ALL 0 < s < 1
       via -zeta(t) >= 1/(1-t) - 1/2 - t/8 = 1/((1-t)(2-t)) + t(2+t)/(8(2-t)),
       plus rigorous asymptotic cutoff k_0(s) and dense 80-dps check on (0, k_0(s)].
  (3c-var) [PROVED LEMMA on H_0^1(0,1)] Dirichlet-Poincare inequality:
         J[phi] = int (phi')^2 phi^{s-3} dy / int phi^{1+s} dy
                = (4/s^2) * int_0^1 (h')^2 du / int_0^1 h^2 du >= 4*pi^2 / s^2,
       with unique equality (up to translation/dilation) at h_*(u) = sin(pi u) for h in H_0^1(0,1).
  (3c-asymp) [FORMAL ASYMPTOTIC DERIVATION] Connecting J_* = 4*pi^2/s^2 to the bulk gradient
       term c_H(s) = (s(s+1)/24)*|zeta(s-2)| yields the formal candidate profile phi_*(Q_*(u)) =
       sin(pi u)^{2/s} and formal coefficient A_*(s) = (pi^2 (s+1) / (6s)) * |zeta(s-2)|, with
       limits zeta(3)/24 (s->0+) and pi^2/36 (s->1-). Justification of the Dirichlet boundary
       condition h(0)=h(1)=0, control of the finite-N oscillatory remainder, and convergence
       rho_N -> phi_* are NOT proved.
  (3d) Exact finite-N evaluation of the trial profile phi_* at s = 1/2 for N = 2, 4, 8, 16, 32,
       showing gap * N^2 decreases monotonically toward A_*(1/2) = 0.12576443.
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
OUT_PATH = ROOT / "data" / "results_t3.json"


def arb_to_str(x: flint.arb, digits: int = 24) -> str:
    return x.str(digits)


def mp_H_s(s: mp.mpf, k: mp.mpf) -> mp.mpf:
    """Exact 1D Hessian H_s(k) of G - (-zeta(s))L around rho = 1."""
    t1 = 2 * mp.gamma(1 - s) * mp.sin(mp.pi * s / 2) * mp.power(k, s - 1)
    S = mp.zeta(s + 2) - mp.re(mp.polylog(s + 2, mp.exp(1j * k)))
    t2 = -2 * s * (s + 1) / (k * k) * S
    t3 = s * (s + 1) * mp.zeta(s)
    return t1 + t2 + t3


def verify_symbolic() -> dict:
    t, s = sp.symbols("t s", positive=True)
    # 2-line proof identity: (1/(1-t) - 1/2 - t/8) - 1/((1-t)(2-t)) == t(2+t)/(8(2-t))
    diff_id = sp.simplify((1 / (1 - t) - sp.Rational(1, 2) - t / 8) - 1 / ((1 - t) * (2 - t)))
    assert sp.simplify(diff_id - t * (2 + t) / (8 * (2 - t))) == 0

    # Check A_*(s) = c_H(s) * J_*(s)
    zm2 = sp.symbols("zm2", positive=True)
    c_H = s * (s + 1) / 24 * zm2
    J_star = 4 * sp.pi ** 2 / s ** 2
    A_star = sp.simplify(c_H * J_star)
    assert sp.simplify(A_star - sp.pi ** 2 * (s + 1) * zm2 / (6 * s)) == 0

    # Check exact I_1, I_p, I_g via Beta functions for h(u) = sin(pi u), phi = sin(pi u)^(2/s)
    # In u in (0,1): I_1 = 1, I_p = int_0^1 sin^2(pi u) du = 1/2,
    # I_g = (4/s^2) int_0^1 (pi cos(pi u))^2 du = 2*pi^2 / s^2, so J_* = I_g / I_p = 4*pi^2 / s^2.
    u = sp.symbols("u", real=True)
    I_p = sp.integrate(sp.sin(sp.pi * u) ** 2, (u, 0, 1))
    I_g_factor = sp.integrate((sp.pi * sp.cos(sp.pi * u)) ** 2, (u, 0, 1))
    assert I_p == sp.Rational(1, 2)
    assert I_g_factor == sp.pi ** 2 / 2
    assert sp.simplify((4 / s ** 2) * I_g_factor / I_p - J_star) == 0

    # Check second harmonic strictly higher (uniqueness of Dirichlet ground state):
    I_p2 = sp.integrate(sp.sin(2 * sp.pi * u) ** 2, (u, 0, 1))
    I_g2 = sp.integrate((2 * sp.pi * sp.cos(2 * sp.pi * u)) ** 2, (u, 0, 1))
    assert sp.simplify(I_g2 / I_p2 - 4 * sp.pi ** 2) == 0

    # Check 1D periodic cancellation identity for Q(m+k/2) - Q(m-k/2) = k*q + (k^3/24)*q''
    q, q1, q2, q3, k = sp.symbols("q q1 q2 q3 k")
    Qm = lambda z: q * z + sp.Rational(1, 2) * q1 * z ** 2 + sp.Rational(1, 6) * q2 * z ** 3 + sp.Rational(1, 24) * q3 * z ** 4
    sym_diff = sp.expand(Qm(k / 2) - Qm(-k / 2))
    assert sym_diff == k * q + k ** 3 * q2 / 24

    # Check IBP in mass coordinate: q^{-s-1} q'' = (q^{-s-1} q')' + (s+1) q^{-s-2} (q')^2
    # Convert to y with dm = phi dy, q = 1/phi, q' = -phi' / phi^3:
    phi, phip = sp.symbols("phi phip", positive=True)
    integrand_y = sp.simplify((1 / phi) ** (-s - 2) * (-phip / phi ** 3) ** 2 * phi)
    assert sp.simplify(integrand_y - phip ** 2 * phi ** (s - 3)) == 0

    # Check change of variable h(u) = g(u)^{s/2} in mass coordinate:
    # (g')^2 g^{s-2} == (4/s^2) * (d/du g^{s/2})^2
    g_fn = sp.Function("g")(u)
    lhs = sp.diff(g_fn, u) ** 2 * g_fn ** (s - 2)
    rhs = (4 / s ** 2) * sp.diff(g_fn ** (s / 2), u) ** 2
    assert sp.simplify(lhs - rhs) == 0

    # Check exact s = 1/2 endpoint values and A_*(s) limits:
    # zeta'(-2) = -zeta(3) / (4*pi^2) verified numerically below.
    return {
        "reciprocal_ineq_gap": "t*(2+t)/(8*(2-t)) > 0",
        "I_p_exact": "1/2",
        "I_g_exact_coeff": "2*pi^2/s^2",
        "J_star_exact": "4*pi^2/s^2",
        "A_star_exact": "pi^2*(s+1)*|zeta(s-2)|/(6*s)",
        "midpoint_expansion_exact": "k*q + k^3*q''/24",
        "dirichlet_poincare_change_of_var": True,
        "all_symbolic_checks_passed": True,
    }


def eval_sin_s05(N: int) -> dict:
    """High-accuracy singularity-free evaluation of the s=1/2 trial phi_* at particle number N."""
    s = 0.5

    def A_s(u_arr: np.ndarray) -> np.ndarray:
        th = np.pi * u_arr
        ct = np.cos(th) / np.sin(th)
        return -(ct + ct ** 3 / 3.0) / np.pi

    pts, wts = np.polynomial.legendre.leggauss(24)
    W = 0.0
    for k in range(1, N):
        npan = max(8, N - k)
        edges = np.linspace(0.0, float(N - k), npan + 1)
        for a, b in zip(edges[:-1], edges[1:]):
            t = 0.5 * (a + b) + 0.5 * (b - a) * pts
            wt = 0.5 * (b - a) * wts
            d = N * (A_s((t + k) / N) - A_s(t / N))
            W += float(np.sum(wt * (d ** (-s))))

    # Log-graded panel edges near u=0 and u=1 for <1e-13 accuracy on I_D even at N=64!
    half_edges = [0.0, 1e-6, 1e-5, 1e-4, 3e-4, 1e-3, 3e-3, 0.01, 0.025, 0.05, 0.1, 0.18, 0.28, 0.39, 0.5]
    uedges = np.array(half_edges + [1.0 - x for x in reversed(half_edges[:-1])])
    pu, wu = np.polynomial.legendre.leggauss(24)
    pt, wt = np.polynomial.legendre.leggauss(32)
    tau = 0.5 * (pt + 1.0)
    wtau = 0.5 * wt
    r_tau = tau ** (1.0 / (1.0 - s))
    I_D = 0.0
    for a, b in zip(uedges[:-1], uedges[1:]):
        u = 0.5 * (a + b) + 0.5 * (b - a) * pu
        w_u = 0.5 * (b - a) * wu
        du = (1.0 - u)[:, None] * r_tau[None, :]
        w = u[:, None] + du
        dA = A_s(w) - A_s(u[:, None])
        ratio = dA / du
        val = (ratio ** (-s)) * ((1.0 - u[:, None]) ** (1.0 - s) / (1.0 - s))
        I_D += float(np.sum(w_u[:, None] * wtau[None, :] * val))
    D2 = (N ** (2.0 - s)) * I_D
    L = 0.5 * N
    q = (D2 - W) / L
    zs = float(-mp.zeta(mp.mpf("0.5")))
    gap = zs - q
    return {
        "N": N,
        "D2": round(D2, 13),
        "W": round(W, 13),
        "L": L,
        "quotient": round(q, 13),
        "gap": round(gap, 13),
        "gap_times_N2": round(gap * N * N, 10),
    }


def main() -> None:
    sym = verify_symbolic()

    # (3a) Verify H_s(k) small-k cancellation & coefficient (s(s+1)/12)*zeta(s-2) at 80 dps
    hessian_checks = []
    for s_str in ["0.1", "0.2", "0.35", "0.5", "0.65", "0.8", "0.9", "0.95"]:
        sv = mp.mpf(s_str)
        coeff = sv * (sv + 1) / 12 * mp.zeta(sv - 2)
        k_small = mp.mpf("1e-3")
        h_small = mp_H_s(sv, k_small)
        ratio_small = h_small / (coeff * k_small ** 2)
        assert abs(ratio_small - 1) < mp.mpf("1e-5"), f"Small-k mismatch at s={s_str}: {ratio_small}"

        # Exact cutoff k_0(s) above which H_s(k) < 0 rigorously
        k0 = mp.power(
            2 * mp.gamma(1 - sv) * mp.sin(mp.pi * sv / 2) / (sv * (sv + 1) * (-mp.zeta(sv))),
            1 / (1 - sv),
        )
        # Verify H_s(k) < 0 across dense grid on (0, k0] plus reciprocal lattice n=1..5
        ks = [k0 * mp.mpf(j) / 24 for j in range(1, 25)] + [2 * mp.pi * n for n in range(1, 6)]
        h_max = max(mp_H_s(sv, kk) for kk in ks)
        assert h_max < 0, f"Positive Hessian found at s={s_str}: {h_max}"
        # Check reciprocal lattice exact formula H_s(2*pi) == (-zeta(s))*(1/(-zeta(1-s)) - s(s+1))
        h_2pi_direct = mp_H_s(sv, 2 * mp.pi)
        h_2pi_exact = (-mp.zeta(sv)) * (1 / (-mp.zeta(1 - sv)) - sv * (sv + 1))
        assert abs(h_2pi_direct - h_2pi_exact) < mp.mpf("1e-70")

        # Elementary lower bound on -zeta(1-s)
        t = 1 - sv
        lb_elem = 1 / (1 - t) - mp.mpf("0.5") - t / 8
        target_lb = 1 / ((1 - t) * (2 - t))
        assert -mp.zeta(t) >= lb_elem > target_lb

        hessian_checks.append({
            "s": float(s_str),
            "neg_zeta_s": mp.nstr(-mp.zeta(sv), 24),
            "zeta_s_minus_2": mp.nstr(mp.zeta(sv - 2), 24),
            "small_k_coeff": mp.nstr(coeff, 20),
            "small_k_ratio_at_1e-3": mp.nstr(ratio_small, 12),
            "k0_rigorous_cutoff": mp.nstr(k0, 16),
            "max_H_on_grid": mp.nstr(h_max, 12),
            "H_2pi": mp.nstr(h_2pi_exact, 16),
            "H_2pi_formula_err": float(abs(h_2pi_direct - h_2pi_exact)),
            "elem_zeta_margin": mp.nstr(lb_elem - target_lb, 16),
        })

    # (3c) Exact A_*(s) table, Lorentzian optimality gap, and exact s->0+, s->1- limits
    a_star_table = []
    for s_str in ["0.05", "0.1", "0.2", "0.35", "0.5", "0.65", "0.8", "0.9", "0.95", "0.99"]:
        sv = mp.mpf(s_str)
        J_star = 4 * mp.pi ** 2 / (sv * sv)
        c_H = sv * (sv + 1) / 24 * (-mp.zeta(sv - 2))
        A_star = mp.pi ** 2 * (sv + 1) / (6 * sv) * (-mp.zeta(sv - 2))
        assert abs(A_star - c_H * J_star) < mp.mpf("1e-70")
        # Compare with Lorentzian trial at alpha = 1/(2-s) (matching tail exponent!)
        a_lor = 1 / (2 - sv)
        b_lor = 2 - a_lor * (1 - sv)
        I1_l = mp.sqrt(mp.pi) * mp.gamma(a_lor - mp.mpf("0.5")) / mp.gamma(a_lor)
        Ip_l = mp.sqrt(mp.pi) * mp.gamma(a_lor * (1 + sv) - mp.mpf("0.5")) / mp.gamma(a_lor * (1 + sv))
        num_l = 4 * a_lor ** 2 * mp.mpf("0.5") * mp.sqrt(mp.pi) * mp.gamma(b_lor - mp.mpf("1.5")) / mp.gamma(b_lor)
        J_lor = num_l * (I1_l ** 2) / Ip_l
        assert J_lor > J_star, f"Lorentzian beat J_star at s={s_str}!"

        a_star_table.append({
            "s": float(s_str),
            "c_H": mp.nstr(c_H, 20),
            "J_star": mp.nstr(J_star, 20),
            "J_lorentz_matched_tail": mp.nstr(J_lor, 20),
            "J_lorentz_over_J_star": mp.nstr(J_lor / J_star, 12),
            "A_star": mp.nstr(A_star, 24),
        })

    # Exact limits s -> 0+ and s -> 1-
    lim0_exact = flint.arb(mp.nstr(mp.zeta(3) / 24, 70))
    lim1_exact = flint.arb.pi() ** 2 / flint.arb(36)
    s_tiny = mp.mpf("1e-12")
    a_tiny = mp.pi ** 2 * (s_tiny + 1) / (6 * s_tiny) * (-mp.zeta(s_tiny - 2))
    err_lim0 = float(abs(a_tiny - mp.zeta(3) / 24))
    assert err_lim0 < 1e-11
    s_near1 = mp.mpf("1") - mp.mpf("1e-12")
    a_near1 = mp.pi ** 2 * (s_near1 + 1) / (6 * s_near1) * (-mp.zeta(s_near1 - 2))
    err_lim1 = float(abs(a_near1 - mp.pi ** 2 / 36))
    assert err_lim1 < 1e-10

    # Verify exact Euler-Maclaurin identity for F(k) = (k + a*k^3)^{-s} at s=0.5, a=1e-4
    sv = mp.mpf("0.5")
    a_em = mp.mpf("1e-4")
    I_em = mp.power(a_em, (sv - 1) / 2) * mp.quad(lambda u: (u + u ** 3) ** (-sv), [0, mp.mpf("0.1"), 1, 10, mp.inf])
    S_em = mp.nsum(lambda k: (k + a_em * k ** 3) ** (-sv), [1, mp.inf], method="euler-maclaurin")
    em_diff = I_em - S_em - (-mp.zeta(sv))
    em_pred = sv * a_em * mp.zeta(sv - 2)
    em_ratio = em_diff / em_pred
    assert abs(em_ratio - 1) < mp.mpf("1e-4")

    # (3d) Exact finite-N convergence of the s=1/2 trial phi_* toward A_*(1/2)
    A_half = float(mp.pi ** 2 * mp.mpf("1.5") / 3 * (-mp.zeta(mp.mpf("-1.5"))))
    sin_s05_rows = [eval_sin_s05(N) for N in [2, 4, 8, 16, 32]]
    for i in range(len(sin_s05_rows) - 1):
        assert sin_s05_rows[i]["gap_times_N2"] > sin_s05_rows[i + 1]["gap_times_N2"] > A_half

    result = {
        "theorem": "T3_1d_ueg_stability_and_formal_dirichlet_poincare_derivation",
        "precision_dps": 80,
        "symbolic_checks": sym,
        "hessian_checks": hessian_checks,
        "A_star_table": a_star_table,
        "A_star_limit_s0": {
            "exact_formula": "zeta(3)/24",
            "value": arb_to_str(lim0_exact, 24),
            "check_err_at_1e-12": err_lim0,
        },
        "A_star_limit_s1": {
            "exact_formula": "pi^2/36",
            "value": arb_to_str(lim1_exact, 24),
            "check_err_at_1e-12": err_lim1,
        },
        "euler_maclaurin_test_k_plus_ak3": {
            "s": 0.5,
            "a": "1e-4",
            "measured_diff": mp.nstr(em_diff, 16),
            "predicted_s_a_zeta": mp.nstr(em_pred, 16),
            "ratio": mp.nstr(em_ratio, 12),
        },
        "sin_s05_finite_N": sin_s05_rows,
        "A_star_s05_float": A_half,
        "scope_note": (
            "PROVED: (3a)-(3b) strict second-order local optimality of rho=1 in L^2(T) for all "
            "0<s<1 via -zeta(t) >= 1/(1-t)-1/2-t/8, and (3c-var) Dirichlet-Poincare inequality "
            "J[phi] >= 4*pi^2/s^2 for h = (phi o Q)^{s/2} in H_0^1(0,1). FORMAL ASYMPTOTIC "
            "DERIVATION ONLY: phi_*(Q_*(u)) = sin(pi u)^{2/s} and A_*(s) = pi^2*(s+1)*|zeta(s-2)|/(6s); "
            "the Dirichlet boundary condition h(0)=h(1)=0, the finite-N Euler-Maclaurin oscillatory "
            "remainder, global equality c_LO(s,1) = -zeta(s), and convergence rho_N -> phi_* are "
            "NOT proved."
        ),
    }

    OUT_PATH.parent.mkdir(parents=True, exist_ok=True)
    OUT_PATH.write_text(json.dumps(result, indent=2, sort_keys=True) + "\n")
    print(f"T3 OK -> {OUT_PATH} (A_*(0.5)={A_half:.8f}, N=32 gap*N^2={sin_s05_rows[-1]['gap_times_N2']:.8f})")


if __name__ == "__main__":
    main()
