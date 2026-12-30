#!/usr/bin/env python3
"""Initial exploratory 1D fixed-N piecewise-constant quantile-space variational optimizer.

Committed verbatim (with portable paths and -O/PYTHONOPTIMIZE refusal guard) for full
reproducibility of the initial Slurm run (job 64171995, dbgPackB 64173461). Note the
mesh-converged production suite is scripts/exp_1d_refine.py.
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

mp.mp.dps = 35
ROOT = pathlib.Path(__file__).resolve().parent.parent


def exact_eval_piecewise_const(w, N, M, s, n_gl=8):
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


def optimize_1d_symmetric(N, M, s, maxiter=400, z_init=None, n_gl=8):
    K = N * M
    half = (K + 1) // 2
    if z_init is None:
        u = np.linspace(0.0, 1.0, K + 1)
        um = 0.5 * (u[:-1] + u[1:])
        w0 = np.sin(np.pi * np.clip(um, 1e-3, 1.0 - 1e-3)) ** (-2.0 / s)
        w0 = w0 / np.min(w0)
        z0 = np.log(w0[:half])
    else:
        z0 = z_init.copy()

    def unpack(zh):
        zh = np.clip(zh, -12.0, 22.0)
        if K % 2 == 0:
            z = np.concatenate([zh, zh[::-1]])
        else:
            z = np.concatenate([zh, zh[-2::-1]])
        z = z - zh[-1]
        return np.exp(z)

    def fun(zh):
        w = unpack(zh)
        Q, dQ, _, _ = exact_eval_piecewise_const(w, N, M, s, n_gl=n_gl)
        gz = dQ * w
        if K % 2 == 0:
            gh = gz[:half] + gz[K - 1:half - 1:-1]
        else:
            gh = gz[:half].copy()
            gh[:-1] += gz[K - 1:half - 1:-1]
        return -Q, -gh

    res = opt.minimize(fun, z0, jac=True, method="L-BFGS-B",
                       options={"maxiter": maxiter, "ftol": 1e-15, "gtol": 1e-10})
    w = unpack(res.x)
    Q, _, x, L = exact_eval_piecewise_const(w, N, M, s, n_gl=n_gl)
    rho = (1.0 / M) / w
    sc = np.max(rho)
    w_norm = w * sc
    rho_norm = rho / sc
    L_norm = np.sum(w_norm * (rho_norm ** (1.0 + s)))
    u_mid = (np.arange(K) + 0.5) / K
    target = np.sin(np.pi * u_mid) ** (2.0 / s)
    l2_err = float(np.sqrt(np.mean((rho_norm - target) ** 2)))
    linf_err = float(np.max(np.abs(rho_norm - target)))
    h_norm = rho_norm ** (0.5 * s)
    h_target = np.sin(np.pi * u_mid)
    h_l2 = float(np.sqrt(np.mean((h_norm - h_target) ** 2)))
    return {
        "N": N, "M": M, "s": s, "Lambda_lower": float(Q),
        "L_over_N_peak1": float(L_norm / N),
        "supp_len_peak1": float(np.sum(w_norm)),
        "l2_rho_vs_sin": l2_err, "linf_rho_vs_sin": linf_err,
        "l2_h_vs_sin": h_l2,
        "rho_samples": [float(rho_norm[int(idx)]) for idx in np.linspace(0, K - 1, min(17, K))],
        "u_samples": [float(u_mid[int(idx)]) for idx in np.linspace(0, K - 1, min(17, K))],
        "nit": int(res.nit), "success": bool(res.success),
    }


def main() -> None:
    t0 = time.time()
    out = {"opt_runs": []}
    configs = {
        0.5: [(1, 40), (2, 30), (3, 24), (4, 20), (6, 16), (8, 14), (10, 12), (12, 12), (16, 10), (20, 8)],
        0.2: [(1, 30), (2, 24), (4, 16), (8, 12), (12, 10)],
        0.35: [(1, 30), (2, 24), (4, 16), (8, 12), (12, 10)],
        0.65: [(1, 30), (2, 24), (4, 16), (8, 12), (12, 10)],
        0.8: [(1, 30), (2, 24), (4, 16), (8, 12), (12, 10)],
    }
    for s, pairs in configs.items():
        sv = mp.mpf(str(s))
        zs = float(-mp.zeta(sv))
        a_star = float(mp.pi ** 2 * (sv + 1) / (6 * sv) * (-mp.zeta(sv - 2)))
        for N, M in pairs:
            r = optimize_1d_symmetric(N, M, s, maxiter=500, n_gl=8)
            r["gap"] = zs - r["Lambda_lower"]
            r["gap_N2"] = r["gap"] * N * N
            r["A_star"] = a_star
            out["opt_runs"].append(r)
            print(f"OPT s={s:.2f} N={N:2d} M={M:2d}: L_N={r['Lambda_lower']:.10f}, h_L2={r['l2_h_vs_sin']:.5f}", flush=True)
    out["elapsed_s"] = round(time.time() - t0, 2)
    out_path = ROOT / "data" / "opt_1d_exploratory.json"
    out_path.write_text(json.dumps(out, indent=2, sort_keys=True) + "\n")
    print(f"EXPLORATORY DONE in {out['elapsed_s']:.2f}s -> {out_path}", flush=True)


if __name__ == "__main__":
    main()
