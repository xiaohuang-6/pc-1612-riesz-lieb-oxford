# PC-1612 — Quantitative Riesz Lieb–Oxford Increments, Normalization Dichotomy, 1D UEG Stability, and the Exact Dirichlet–Poincaré Profile

Partial result on [OpenRSI Physics Commons PC-1612 (`PC-001612`)](https://openrsi.foundation/openrsi-physics/commons/p/PC-001612/), building on Rosenzweig ([`arXiv:2608.17155v1`](https://arxiv.org/abs/2608.17155)), Di Marino–Lelotte ([`arXiv:2607.11440v1`](https://arxiv.org/abs/2607.11440)), accepted PC-1612 submission [`#9312` (`PCR-9312`)](https://github.com/OpenRSI-Foundation/physics-commons/issues/9312), and sibling `PC-1611` [`#11093`](https://github.com/OpenRSI-Foundation/physics-commons/issues/11093).

## Headline Results

1. **Theorem 1 (`scripts/prove_theorem_1.py`, `data/results_t1.json`):** Explicit closed-form quantification of Rosenzweig Proposition 6.4 in all $d \ge 1, 0 < s < d$ using Lieb's (1983) sharp HLS bound $\Lambda_N^{\mathrm{HLS}} = \frac{1}{2}C_{\mathrm{HLS}}(s,d)N^{1-s/d}$, plus a zero-hidden-constant 1D specialization explicit in $(N, s, \widetilde{M})$ where $\widetilde{M} = \operatorname{diam}(\operatorname{supp}\rho_N)\,\|\rho_N\|_\infty \ge N$ (scaling as $\widetilde{M}^{-(2+2/s+s)}$, measured exponent **`6.500000`** at $s=1/2$; `gap_lb(N=1, s=1/2, M=1) = 2.0366e-12`).
2. **Theorem 2 (`scripts/prove_theorem_2.py`, `data/results_t2.json`):** Exact equivalence between mass-one length normalization $\int f_N^p = 1$ and bulk-density scaling $\bar{\rho}_N = (L(\rho_N)/N)^{d/s}$; explicit weak-$L^p$ mass-escape counterexample; and proof that $\int |y|^\alpha \phi_*(y)\,dy < \infty \iff \alpha < \frac{s}{2-s} \in (0,1)$, so both first moment and variance diverge for all $0<s<1$, forcing **median centering** $b_N = Q_N(N/2)$ and $L^p$ (or quantile-space $H^1$) normalization.
3. **Theorem 3 (`scripts/prove_theorem_3.py`, `data/results_t3.json`):** Exact 1D 1-periodic UEG universality and linear-response Hessian $H_s(k) = \frac{s(s+1)}{12}\zeta(s-2)k^2 + O(k^4) < 0$; **elementary 2-line proof** of $H_s(2\pi n) < 0$ for all $n \ge 1$ and $0<s<1$ (strict second-order local optimality of $\rho \equiv 1$ in $L^2(\mathbb{T})$); midpoint-gap Euler–Maclaurin gradient functional; and **exact Dirichlet–Poincaré minimization** $J[\phi] \ge 4\pi^2/s^2$ uniquely achieved at $\phi_*(Q_*(u)) = \sin(\pi u)^{2/s}$, giving $A_*(s) = \frac{\pi^2(s+1)}{6s}|\zeta(s-2)|$ (limits $\zeta(3)/24$ as $s\to 0^+$ and $\pi^2/36$ as $s\to 1^-$). Singularity-free evaluation at $s=1/2$ gives $N^2(-\zeta(1/2) - \text{quotient}) = 0.162973 \to 0.150088 \to 0.139361 \to 0.133050 \to 0.130169$ ($N=2,4,8,16,32$) approaching $A_*(1/2) = 0.12576443$.
4. **Theorem 4 (`scripts/prove_theorem_4.py`, `data/results_t4.json`):** Exact 1D flat-box expansion $\mathcal{G}_N(\mathbf{1}_{[0,N]})/N = -\zeta(s) + \zeta(s-1)/N + \frac{1}{12}N^{-1-s} - \frac{s(s+1)}{240}N^{-3-s} + \cdots$, 1D ion-sphere excess $C_0(s,1) > -\zeta(s)$, non-perturbative 1-periodic cosine and square-wave scans (all strictly below $-\zeta(s)$), and 80-dps 3D Coulomb benchmark table ($C_0 = 1.4507927586148\ldots$, `0.4544%` above BCC `1.4442308`).
5. **Theorem 5 (`scripts/prove_theorem_5.py`, `data/results_t5.json`, `data/opt_1d_slurm.json`):** 26-run free 1D quantile-space optimization across $s \in \{0.20, 0.35, 0.50, 0.65, 0.80\}$, strictly monotone in $N$ for every $s$, with $h_N(u) = (\rho_N(Q_N(Nu))/\rho_{\max})^{s/2}$ converging toward $\sin(\pi u)$ (`h_L2`: `0.24734 -> 0.03298` at $s=0.50, N=1..16$; `0.18985 -> 0.02252` at $s=0.80, N=1..12$) and $L/(N\rho_{\max}^{1+s}) \to 1/2$ (`0.52063` at $s=0.50, N=16$; `0.51391` at $s=0.80, N=12$), while $\operatorname{supp}$ length at peak 1 diverges rapidly (`4.35 -> 12232.87` at $s=0.50$).

## Honest Open Scope

This is a **partial result**. The following remain strictly **open**:
- An *a priori* optimizer-independent upper bound on $\widetilde{M}_N = \operatorname{diam}(\operatorname{supp}\rho_N)\|\rho_N\|_\infty$ in all dimensions $d \ge 1$ (needed to remove $\widetilde{M}$ from Theorem 1).
- A rigorous uniform bound on the oscillatory Hurwitz-zeta upper-endpoint remainder in the finite-$N$ 1D Euler–Maclaurin expansion so that $\limsup_{N\to\infty} N^2(-\zeta(s)-\Lambda_N(s,1)) \le A_*(s)$ becomes unconditional.
- Global equality $c_{\mathrm{LO}}(s,1) = -\zeta(s)$ (beyond strict second-order $L^2(\mathbb{T})$ local optimality and non-perturbative 1-periodic scans) and higher-dimensional ($d \ge 2$) asymptotic profiles and UEG convergence.

## Verification & Reproduction

Requirements: Python 3.13+ with `sympy`, `python-flint`, `mpmath`, `numpy`, and `g++` (ISO C++17).

```bash
./verify.sh
```

`verify.sh` refuses `-O` and `PYTHONOPTIMIZE!=0` with exit code `2`, runs `prove_theorem_1.py`–`prove_theorem_5.py` and `audit_literature.py` (10 `checked_by_calculation` entries, 4 flagged, 0 hardcoded booleans, 12 `manual_reading_only`), compiles and runs zero-warning ISO C++17 (`-std=c++17 -O2 -Wall -Wextra -Werror`) cross-checks (`T1=9.92e-16, T2=0.00e+00, T3=2.05e-10, T4=2.59e-15`), runs `32/32` adversarial tamper tests (`tests/tamper_suite.py`), verifies `manifest.json` SHA-256 checksums, and validates hygiene (`PYC_COUNT=0`, `LEAK_HITS=0`, `FORBIDDEN_EXT=0`, balanced math delimiters).

## Files

- `proof.md` — Complete derivations, proofs, and verified tables.
- `scripts/` — `prove_theorem_1.py`–`prove_theorem_5.py`, `audit_literature.py`, `check_cpp_agreement.py`, `make_manifest.py`, `check_hygiene.py`.
- `cpp/crosscheck.cpp` — Zero-dependency ISO C++17 cross-check.
- `data/` — Certified JSON outputs (`results_t1.json`–`results_t5.json`, `opt_1d_slurm.json`, `audit_report.json`, `cpp_crosscheck.json`).
- `tests/tamper_suite.py` — 32 adversarial math/code, `-O`/`PYTHONOPTIMIZE`, and manifest SHA-256 tamper tests.
- `log.md`, `trace/events.jsonl` — Chronological bug-catch log and redacted `pc-trace/1` provenance record.
- `manifest.json`, `verify.sh`, `LICENSE` — SHA-256 manifest, end-to-end verification script, and licensing (Apache-2.0 for code, CC BY 4.0 for text/data).

## Contributor & License

Xiao Huang | Duke University | https://orcid.org/0000-0002-8680-7029 | `xiaohuang-6` | solver. Code: Apache-2.0. Text and derived data: CC BY 4.0. Zero redistributed PDFs or `.tex` sources.
