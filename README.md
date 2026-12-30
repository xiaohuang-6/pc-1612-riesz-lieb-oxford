# PC-1612 — Conditional Riesz Lieb–Oxford Increments, Normalization Dichotomy, 1D UEG Stability, and a Formal Dirichlet–Poincaré Profile

Partial result on [OpenRSI Physics Commons PC-1612 (`PC-001612`)](https://openrsi.foundation/openrsi-physics/commons/p/PC-1612/), building on Rosenzweig ([`arXiv:2608.17155v1`](https://arxiv.org/abs/2608.17155)), Di Marino–Lelotte ([`arXiv:2607.11440v1`](https://arxiv.org/abs/2607.11440)), accepted PC-1612 submission [`#9312` (`PCR-9312`)](https://github.com/OpenRSI-Foundation/physics-commons/issues/9312), and sibling `PC-1611` [`#11093`](https://github.com/OpenRSI-Foundation/physics-commons/issues/11093).

## Headline Results

1. **Theorem 1 — Conditional increment bounds (`scripts/prove_theorem_1.py`, `data/results_t1.json`):** Closed-form quantification of Rosenzweig Proposition 6.4 in all $d \ge 1, 0 < s < d$ using Lieb's (1983) sharp HLS bound $\Lambda_N^{\mathrm{HLS}} = \frac{1}{2}C_{\mathrm{HLS}}(s,d)N^{1-s/d}$, **conditional** on $\delta > 0$ and $L(\nu)$ in general $d$, and a zero-hidden-constant 1D specialization **conditional** on an unproved *a priori* bound $\operatorname{diam}(\operatorname{supp}\rho_N)\,\|\rho_N\|_\infty \le \widetilde{M}$ (with $\widetilde{M} > N$ strictly; flat-box $\widetilde{M} = N$ rows removed). At $s=1/2, \Delta=0.5, h=2.5, w=0.25$, conditional evaluations give `gap_lb(N=1, M=2) = 2.2502e-14`, `gap_lb(N=2, M=4) = 4.9722e-16`, `gap_lb(N=4, M=8) = 1.0987e-17`, `gap_lb(N=8, M=16) = 2.4279e-19`; scaling exponent between $\widetilde{M}=10$ and $20$ at $N=2, s=1/2$ is **`6.500000`** (exact $2+2/s+s=6.5$).
2. **Theorem 2 — Normalization equivalence & moments of formal $\phi_*$ (`scripts/prove_theorem_2.py`, `data/results_t2.json`):** Unconditional exact equivalence between mass-one length normalization $\int f_N^p = 1$ and bulk-density scaling $\bar{\rho}_N = (L(\rho_N)/N)^{d/s}$, and explicit weak-$L^p$ mass-escape counterexample. For the **formal candidate profile** $\phi_*$ of Formal Derivation 3(c), $\int |y|^\alpha \phi_*(y)\,dy < \infty \iff \alpha < \frac{s}{2-s} \in (0,1)$, so mean and variance diverge for $\phi_*$ (making median centering $b_N = Q_N(N/2)$ and $L^p$ normalization natural *if* a sequence converges to $\phi_*$; because $\rho_N \to \phi_*$ is **not** proved, this does **not** force median centering for true optimizers $\rho_N$).
3. **Theorem 3 — Proved 1D UEG stability, proved $H_0^1$ lemma, and formal asymptotic derivation (`scripts/prove_theorem_3.py`, `data/results_t3.json`):** **[Proved]** exact 1D 1-periodic UEG universality, linear-response Hessian $H_s(k) = \frac{s(s+1)}{12}\zeta(s-2)k^2 + O(k^4) < 0$, elementary 2-line proof of $H_s(2\pi n) < 0$ for all $n \ge 1$ and $0<s<1$ (strict second-order local optimality of $\rho \equiv 1$ in $L^2(\mathbb{T})$), and the $H_0^1(0,1)$ Dirichlet–Poincaré lemma $J[\phi] \ge 4\pi^2/s^2$. **[Formal asymptotic derivation only]** candidate profile $\phi_*(Q_*(u)) = \sin(\pi u)^{2/s}$ and coefficient $A_*(s) = \frac{\pi^2(s+1)}{6s}|\zeta(s-2)|$ (limits $\zeta(3)/24$ as $s\to 0^+$ and $\pi^2/36$ as $s\to 1^-$); singularity-free trial evaluation at $s=1/2$ gives $N^2(-\zeta(1/2) - \text{quotient}) = 0.162973 \to 0.150088 \to 0.139361 \to 0.133050 \to 0.130169$ ($N=2,4,8,16,32$) approaching $A_*(1/2) = 0.12576443$.
4. **Theorem 4 — Flat-box, ion-sphere, and periodic scans (`scripts/prove_theorem_4.py`, `data/results_t4.json`):** Exact 1D flat-box expansion $\mathcal{G}_N(\mathbf{1}_{[0,N]})/N = -\zeta(s) + \zeta(s-1)/N + \frac{1}{12}N^{-1-s} - \frac{s(s+1)}{240}N^{-3-s} + \cdots$, 1D ion-sphere excess $C_0(s,1) > -\zeta(s)$, non-perturbative 1-periodic cosine and square-wave scans (all strictly below $-\zeta(s)$), and 80-dps 3D Coulomb benchmark table ($C_0 = 1.4507927586148\ldots$, `0.4544%` above BCC `1.4442308`).
5. **Theorem 5 — Mesh-converged 1D discrete variational lower bounds (`scripts/exp_1d_refine.py`, `scripts/prove_theorem_5.py`, `data/results_t5.json`, `data/opt_1d_slurm.json`):** 55 warm-started multi-level mesh runs across 26 `(s, N)` pairs (`s in {0.20, 0.35, 0.50, 0.65, 0.80}`, `max |gl16 - gl8| <= 2.26e-13`, and `<= 8.88e-16` at `s=0.50`), yielding **finite-resolution variational lower bounds / discrete quasi-optimizers** (NOT proven global continuum optimizers). At $s = 0.50$, **every** $N \in \{2,3,4,6,8,12,16\}$ strictly exceeds the continuum $\sin(\pi u)^4$ trial quotient (`N=12, M=36`: `1.4595325096`, `+1.169e-4` above `sin^4`; `N=16, M=44`: `1.4598865089`, `+5.173e-5` above `sin^4`), with `h_L2`: `0.24692 -> 0.03125`, `L/N`: `0.72525 -> 0.51922`, and peak-1 support length `4.526 -> 18765.451`.

## Honest Open Scope

This is a **partial result**. The following remain strictly **open**:
- An *a priori* optimizer-independent upper bound on $\delta/L(\nu)^{d/(d+s)}$ in general $d$ and on $\widetilde{M}_N = \operatorname{diam}(\operatorname{supp}\rho_N)\|\rho_N\|_\infty$ in 1D (needed to make Theorem 1 unconditional).
- Proof of the Dirichlet boundary condition $h(0)=h(1)=0$, a rigorous uniform bound on the oscillatory Hurwitz-zeta upper-endpoint remainder in the finite-$N$ 1D Euler–Maclaurin expansion, and convergence $\rho_N \to \phi_*$.
- Global equality $c_{\mathrm{LO}}(s,1) = -\zeta(s)$ (beyond strict second-order $L^2(\mathbb{T})$ local optimality and non-perturbative 1-periodic scans) and higher-dimensional ($d \ge 2$) asymptotic profiles and UEG convergence.

## Verification & Reproduction

Requirements: Python 3.13+ with `sympy`, `python-flint`, `mpmath`, `numpy`, `scipy`, and `g++` (ISO C++17).

```bash
./verify.sh
```

Set `RERUN_OPT=1 ./verify.sh` (on a compute node; `~80s`) to regenerate `data/opt_1d_slurm.json` via `scripts/exp_1d_refine.py`. `verify.sh` caps all BLAS/OpenMP/FLINT thread counts to `1`, refuses `-O` and `PYTHONOPTIMIZE!=0` with exit code `2`, runs `prove_theorem_1.py`–`prove_theorem_5.py` and `audit_literature.py` (10 `checked_by_calculation` entries, 4 flagged, 0 hardcoded booleans, 12 `manual_reading_only`), compiles and runs zero-warning ISO C++17 (`-std=c++17 -O2 -Wall -Wextra -Werror`) cross-checks (`T1=9.92e-16, T2=0.00e+00, T3=2.05e-10, T4=2.59e-15`), runs `34/34` adversarial tamper tests (`tests/tamper_suite.py`, including flat-box `M_tilde <= N` and below-`sin^4` rejections), verifies `manifest.json` SHA-256 checksums (`28` files), and validates hygiene (`PYC_COUNT=0`, `LEAK_HITS=0`, `FORBIDDEN_EXT=0`, balanced math delimiters).

## Files

- `proof.md` — Complete derivations, proofs, honest scoping, and verified tables.
- `scripts/` — `prove_theorem_1.py`–`prove_theorem_5.py`, `exp_1d_refine.py` (mesh-converged production optimizer), `exp_1d_opt.py` (initial exploratory optimizer), `audit_literature.py`, `check_cpp_agreement.py`, `make_manifest.py`, `check_hygiene.py`.
- `cpp/crosscheck.cpp` — Zero-dependency ISO C++17 cross-check.
- `data/` — Certified JSON outputs (`results_t1.json`–`results_t5.json`, `opt_1d_slurm.json`, `audit_report.json`, `cpp_crosscheck.json`).
- `tests/tamper_suite.py` — 34 adversarial math/code, `-O`/`PYTHONOPTIMIZE`, `M_tilde <= N`, below-`sin^4`, and manifest SHA-256 tamper tests.
- `log.md`, `trace/events.jsonl` — Chronological bug-catch log (including `iter101` review revision) and redacted `pc-trace/1` provenance record.
- `manifest.json`, `verify.sh`, `LICENSE` — SHA-256 manifest, end-to-end verification script, and licensing (Apache-2.0 for code, CC BY 4.0 for text/data).

## Contributor & License

Xiao Huang | Duke University | https://orcid.org/0000-0002-8680-7029 | `xiaohuang-6` | solver. Code: Apache-2.0. Text and derived data: CC BY 4.0. Zero redistributed PDFs or `.tex` sources.
