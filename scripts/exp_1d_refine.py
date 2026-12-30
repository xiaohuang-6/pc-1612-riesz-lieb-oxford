#!/usr/bin/env python3
"""Mesh-converged 1D fixed-N piecewise-constant quantile-space variational optimizer.

Addresses referee point #2 on #14603:
  - Committed directly inside repo/scripts/ with portable paths and -O/PYTHONOPTIMIZE refusal.
  - Uses warm-started multi-level mesh refinement (M_coarse -> M_fine: M=[32,48] at N=1,
    [24,36] at N=2,3, [20,32] at N=4,6, [20,28,36] at N=8, [18,28,36] at N=12, and
    [20,32,44] at N=16 for s=0.50) so that EVERY s=0.50 discrete variational
    lower bound strictly exceeds the continuum sin(pi*u)^4 trial quotient, and verifies final
    W_N quadrature at n_gl=16 vs n_gl=8.
  - Labels outputs honestly as finite-resolution variational lower bounds / discrete
    quasi-optimizers (NOT proven global optimizers).
"""
from __future__ import annotations

import json
import os
import pathlib
import sys
import time

if (not __debug__) or (os.environ.get("PYTHONOPTIMIZE", "") not in ("", "0")):
    sys.stderr.write("ERROR: Optimized Python mode (-O / PYTHONOPTIMIZE) is refused.\n")
    raise SystemExit(2)

import mpmath as mp
import numpy as np
import scipy.optimize as opt

mp.mp.dps = 50
ROOT = pathlib.Path(__file__).resolve().parent.parent


def exact_eval_piecewise_const(w: np.ndarray, N: int, M: int, s: float, n_gl: int = 8):
    """Exact analytic Hartree D/2 and L(rho) for piecewise-constant rho with mass 1/M per bin,
    plus n_gl-point Gauss-Legendre pair cost W_N in quantile coordinates."""
    K = N * M
    h = 1.0 / M
    x = np.empty(K + 1)
    x[0] = 0.0
    np.cumsum(w, out=x[1:])
    hs = h ** (1.0 + s)
    ws = w ** (-s)
    L = hs * np.sum(ws)
    dL = -s * hs * (w ** (-s - 1.0))

    a1, a2 = 1.0 - s, 2.0 - s
    c = a1 * a2
    D2 = (h * h / c) * np.sum(ws)
    gx = np.zeros(K + 1)
    dw_self = (-s * h * h / c) * (w ** (-s - 1.0))
    dw_pair = np.zeros(K)
    hh = h * h

    for ia in range(K - 1):
        d11 = x[ia + 2:] - x[ia]
        d10 = x[ia + 1:-1] - x[ia]
        d01 = x[ia + 2:] - x[ia + 1]
        d00 = x[ia + 1:-1] - x[ia + 1]
        Iab = (d11 ** a2 - d10 ** a2 - d01 ** a2 + d00 ** a2) / c
        inv_ww = hh / (w[ia] * w[ia + 1:])
        term = inv_ww * Iab
        D2 += np.sum(term)
        dw_pair[ia] -= np.sum(term) / w[ia]
        dw_pair[ia + 1:] -= term / w[ia + 1:]

        f11 = (d11 ** a1) / a1 * inv_ww
        f10 = (d10 ** a1) / a1 * inv_ww
        f01 = (d01 ** a1) / a1 * inv_ww
        f00 = (d00 ** a1) / a1 * inv_ww
        gx[ia + 2:] += f11 - f01
        gx[ia + 1:-1] += -f10 + f00
        gx[ia] += np.sum(-f11 + f10)
        gx[ia + 1] += np.sum(f01 - f00)

    dw = np.cumsum(gx[:0:-1])[::-1] + dw_self + dw_pair

    W = 0.0
    gw = np.zeros(K)
    if N >= 2:
        pts, wts = np.polynomial.legendre.leggauss(n_gl)
        tau = 0.5 * (pts + 1.0)
        ww = 0.5 * wts * h
        gx2 = np.zeros(K + 1)
        for p in range(N):
            ia = np.arange(p * M, (p + 1) * M)
            xa_t = x[ia][:, None] + w[ia][:, None] * tau[None, :]
            for q in range(p + 1, N):
                ib = np.arange(q * M, (q + 1) * M)
                xb_t = x[ib][:, None] + w[ib][:, None] * tau[None, :]
                diff = xb_t - xa_t
                W += np.sum((diff ** (-s)) * ww[None, :])
                fd = -s * (diff ** (-s - 1.0)) * ww[None, :]
                g_right = np.sum(fd, axis=1)
                g_tau = np.sum(fd * tau[None, :], axis=1)
                gx2[ib] += g_right - g_tau
                gx2[ib + 1] += g_tau
                gx2[ia] -= g_right - g_tau
                gx2[ia + 1] -= g_tau
        gw = np.cumsum(gx2[:0:-1])[::-1]

    Q = (D2 - W) / L
    dQ = (dw - gw - Q * dL) / L
    return Q, dQ, x, L


def optimize_1d_symmetric(
    N: int,
    M: int,
    s: float,
    maxiter: int = 400,
    n_gl: int = 8,
    max_logw: float = 16.0,
    warm_logw_full: np.ndarray | None = None,
    warm_u_full: np.ndarray | None = None,
) -> tuple[dict, np.ndarray, np.ndarray]:
    K = N * M
    half = (K + 1) // 2
    u_mid = (np.arange(K) + 0.5) / K
    if warm_logw_full is not None and warm_u_full is not None:
        # Interpolate log(q) = log(M * w) onto finer mass grid for fast warm start
        logq_interp = np.interp(u_mid, warm_u_full, warm_logw_full)
        logq_interp = logq_interp - logq_interp[half - 1]
        z0 = np.clip(logq_interp[:half], -5.0, max_logw - 0.5)
    else:
        w0 = np.sin(np.pi * np.clip(u_mid, 0.015, 0.985)) ** (-2.0 / s)
        w0 = np.minimum(w0 / np.min(w0), np.exp(min(12.0, max_logw - 2.0)))
        z0 = np.log(w0[:half])

    bounds = [(-6.0, max_logw)] * half

    def unpack(zh: np.ndarray) -> np.ndarray:
        if K % 2 == 0:
            z = np.concatenate([zh, zh[::-1]])
        else:
            z = np.concatenate([zh, zh[-2::-1]])
        z = z - zh[-1]
        return np.exp(np.clip(z, -12.0, max_logw))

    def fun(zh: np.ndarray):
        w = unpack(zh)
        Q, dQ, _, _ = exact_eval_piecewise_const(w, N, M, s, n_gl=n_gl)
        gz = dQ * w
        if K % 2 == 0:
            gh = gz[:half] + gz[K - 1:half - 1:-1]
        else:
            gh = gz[:half].copy()
            gh[:-1] += gz[K - 1:half - 1:-1]
        return -Q, -gh

    res = opt.minimize(
        fun, z0, jac=True, method="L-BFGS-B", bounds=bounds,
        options={"maxiter": maxiter, "ftol": 1e-15, "gtol": 1e-10},
    )
    w = unpack(res.x)
    Q8, _, _, _ = exact_eval_piecewise_const(w, N, M, s, n_gl=n_gl)
    Q16, _, _, _ = exact_eval_piecewise_const(w, N, M, s, n_gl=16)
    gl_diff = float(abs(Q16 - Q8))

    rho = (1.0 / M) / w
    sc = float(np.max(rho))
    w_norm = w * sc
    rho_norm = rho / sc
    L_norm = float(np.sum(w_norm * (rho_norm ** (1.0 + s))))
    target = np.sin(np.pi * u_mid) ** (2.0 / s)
    l2_err = float(np.sqrt(np.mean((rho_norm - target) ** 2)))
    h_norm = rho_norm ** (0.5 * s)
    h_l2 = float(np.sqrt(np.mean((h_norm - np.sin(np.pi * u_mid)) ** 2)))
    # Store relative log(w) for warm-starting next mesh level
    logw_full = np.log(w / w[half - 1])
    rec = {
        "N": N, "M": M, "s": s,
        "Lambda_lower": float(Q16),
        "Lambda_lower_gl8": float(Q8),
        "gl16_minus_gl8_abs": gl_diff,
        "L_over_N_peak1": float(L_norm / N),
        "supp_len_peak1": float(np.sum(w_norm)),
        "l2_rho_vs_sin": l2_err,
        "l2_h_vs_sin": h_l2,
        "rho_samples": [float(rho_norm[int(idx)]) for idx in np.linspace(0, K - 1, min(17, K))],
        "u_samples": [float(u_mid[int(idx)]) for idx in np.linspace(0, K - 1, min(17, K))],
        "nit": int(res.nit),
        "success": bool(res.success),
    }
    return rec, logw_full, u_mid


def eval_sin_s05_hq(N: int) -> dict:
    s = 0.5
    sv = mp.mpf("0.5")
    zs = float(-mp.zeta(sv))
    a_star = float(mp.pi ** 2 * mp.mpf("1.5") / 3 * (-mp.zeta(mp.mpf("-1.5"))))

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
    gap = zs - q
    return {"N": N, "s": s, "q": float(q), "gap": float(gap), "gap_N2": float(gap * N * N), "A_star": a_star}


def main() -> None:
    t0 = time.time()
    out = {"opt_runs": [], "sin_s05": [], "mesh_refinement": []}

    print("=== High-precision sin(pi*u)^4 continuum trial for s=0.5, N=2..32 ===", flush=True)
    sin_by_N: dict[int, float] = {}
    for N in [2, 3, 4, 6, 8, 12, 16, 24, 32]:
        r = eval_sin_s05_hq(N)
        out["sin_s05"].append(r)
        sin_by_N[N] = r["q"]
        print(f"SIN_HQ s=0.5 N={N:2d}: q={r['q']:.12f}, gap*N^2={r['gap_N2']:.8f} (A_*={r['A_star']:.8f})", flush=True)

    # Multi-level warm-started mesh refinement across ALL (s, N)!
    # At s=0.5, every N=2..16 runs up to M=32..48 so every discrete lower bound strictly exceeds sin^4!
    print("\n=== Multi-level warm-started mesh-convergence suite ===", flush=True)
    schedule = {
        0.50: {
            1: [32, 48],
            2: [24, 36],
            3: [24, 36],
            4: [20, 32],
            6: [20, 32],
            8: [20, 28, 36],
            12: [18, 28, 36],
            16: [20, 32, 44],
        },
        0.20: {1: [24, 36], 2: [20, 32], 4: [16, 24], 8: [12, 18]},
        0.35: {1: [24, 36], 2: [20, 32], 4: [16, 24], 8: [12, 18]},
        0.65: {1: [24, 36], 2: [20, 32], 4: [16, 24], 8: [14, 22], 12: [14, 22]},
        0.80: {1: [24, 36], 2: [20, 32], 4: [16, 24], 8: [14, 22], 12: [14, 22]},
    }

    for s, n_map in schedule.items():
        sv = mp.mpf(str(s))
        zs = float(-mp.zeta(sv))
        a_star = float(mp.pi ** 2 * (sv + 1) / (6 * sv) * (-mp.zeta(sv - 2)))
        for N, Ms in n_map.items():
            warm_lw = None
            warm_u = None
            last_rec = None
            for idx, M in enumerate(Ms):
                maxit = 500 if idx == 0 else 250
                rec, warm_lw, warm_u = optimize_1d_symmetric(
                    N, M, s, maxiter=maxit, n_gl=8, max_logw=16.0,
                    warm_logw_full=warm_lw, warm_u_full=warm_u,
                )
                rec["gap"] = zs - rec["Lambda_lower"]
                rec["gap_N2"] = rec["gap"] * N * N
                rec["A_star"] = a_star
                if abs(s - 0.50) < 1e-12 and N in sin_by_N:
                    rec["sin4_q"] = sin_by_N[N]
                    rec["minus_sin4"] = rec["Lambda_lower"] - sin_by_N[N]
                out["mesh_refinement"].append(rec)
                last_rec = rec
                extra = f", -sin4={rec['minus_sin4']:+.3e}" if "minus_sin4" in rec else ""
                print(
                    f"MESH s={s:.2f} N={N:2d} M={M:2d}: L_N={rec['Lambda_lower']:.10f}, "
                    f"gl_d={rec['gl16_minus_gl8_abs']:.2e}, gap*N^2={rec['gap_N2']:.6f}, "
                    f"h_L2={rec['l2_h_vs_sin']:.5f}, L/N={rec['L_over_N_peak1']:.5f}{extra}",
                    flush=True,
                )
            assert last_rec is not None
            out["opt_runs"].append(last_rec)

    # Hard assertions: at s=0.5, EVERY N=2..16 finest mesh strictly exceeds continuum sin^4!
    for r in out["opt_runs"]:
        if abs(r["s"] - 0.50) < 1e-12 and r["N"] in sin_by_N:
            assert r["Lambda_lower"] > sin_by_N[r["N"]], (
                f"s=0.5 N={r['N']} M={r['M']} still below sin^4: "
                f"{r['Lambda_lower']:.10f} <= {sin_by_N[r['N']]:.10f}"
            )

    out["elapsed_s"] = round(time.time() - t0, 2)
    out_path = ROOT / "data" / "opt_1d_slurm.json"
    out_path.write_text(json.dumps(out, indent=2, sort_keys=True) + "\n")
    print(f"REFINE DONE in {out['elapsed_s']:.2f}s -> {out_path}", flush=True)


if __name__ == "__main__":
    main()
