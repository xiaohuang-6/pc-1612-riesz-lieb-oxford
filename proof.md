# Partial Result on PC-1612: Conditional Riesz Lieb–Oxford Increments, Normalization-Topology Dichotomy, 1D UEG Stability, and a Formal Dirichlet–Poincaré Profile

## Problem statement and scope

Fix an integer $d \ge 1$, exponent $0 < s < d$, and $p = 1 + s/d$. For $\rho \ge 0$ in $L^1 \cap L^p(\mathbb{R}^d)$ with $\int_{\mathbb{R}^d} \rho = N$, write

$$
D(\rho) = \iint_{\mathbb{R}^d \times \mathbb{R}^d} \frac{\rho(x)\rho(y)}{|x-y|^s}\,dx\,dy, \qquad
L(\rho) = \int_{\mathbb{R}^d} \rho(x)^p\,dx,
$$

and define $\mathcal{W}_N(\rho)$ as the minimum expected pair energy $\sum_{1 \le i < j \le N} |x_i - x_j|^{-s}$ over symmetric probability measures $P \in \mathcal{P}_{\mathrm{sym}}((\mathbb{R}^d)^N)$ with summed marginal $\rho_P = \rho$. Let $\mathcal{G}_N(\rho) = \frac{1}{2} D(\rho) - \mathcal{W}_N(\rho)$ and

$$
\Lambda_N(s, d) = \max_{\rho \ge 0,\;\int \rho = N} \frac{\mathcal{G}_N(\rho)}{L(\rho)}.
$$

Rosenzweig (`arXiv:2608.17155v1`, Theorem 1.1) proved that for every $d \ge 1$, $0 < s < d$, and $N \ge 1$, $\Lambda_N(s,d)$ is attained by a compactly supported density (using Di Marino–Lelotte, `arXiv:2607.11440v1`) and satisfies $0 < \Lambda_1 < \Lambda_2 < \cdots < c_{\mathrm{LO}}(s,d)$. Accepted submission `#9312` (`PCR-9312`, Feng-Yuan Kuang) converted the strict inequality into a computable, non-explicit terminating algorithm returning a positive rational lower bound on $\Lambda_{N+1}-\Lambda_N$, without giving a closed $(N,s,d)$ formula or addressing large-$N$ optimizer profiles.

This note proves **partial results** addressing all three open components of `PC-1612`, while explicitly scoping what remains **open**:

1. **Theorem 1 (Conditional quantitative increments):** A closed-form quantification of Rosenzweig's Proposition 6.4 in all $d \ge 1$ (via Lieb's 1983 sharp HLS constant), **conditional** on $\delta > 0$ and $L(\nu)$ (no *a priori* bound on $\mathrm{Var}_{P_N}(\widetilde{H})/\|f\|_\infty$ is proved here), together with a zero-hidden-constant 1D specialization **conditional** on an unproved *a priori* bound $\operatorname{diam}(\operatorname{supp}\rho_N)\,\|\rho_N\|_\infty \le \widetilde{M}$ (with $\widetilde{M} > N$ strictly for any non-box density; $\widetilde{M} = N$ holds only for a flat box, which is not an optimizer).
2. **Theorem 2 (Normalization & convergence topology):** Unconditional exact algebraic equivalence between the mass-one length normalization $\int f_N^p = 1$ and the bulk-density scale $\bar{\rho}_N = (L(\rho_N)/N)^{d/s}$; an unconditional mass-escape counterexample in weak $L^p(\mathbb{R}^d)$; and a tail/moment computation for the **formal candidate profile** $\phi_*$ of Formal Derivation 3(c) showing $\int |y|^\alpha \phi_*(y)\,dy < \infty \iff \alpha < s/(2-s) \in (0,1)$ (so mean and variance diverge for $\phi_*$ for every $0 < s < 1$, making median centering $b_N = Q_N(N/2)$ and $L^p$ length rescaling a natural candidate *if* a sequence converges to $\phi_*$; because $\rho_N \to \phi_*$ is **not** proved, this does **not** force median centering for true optimizers $\rho_N$).
3. **Theorem 3 (Proved 1D UEG stability, proved $H_0^1$ lemma, and formal asymptotic derivation of $\phi_*$ and $A_*(s)$):** Exact 1-periodic universality in 1D (Colombo–De Pascale–Di Marino 2015); exact linear-response Hessian $H_s(k)$ with cancellation of $O(k^{s-1})$ and $O(k^0)$ as $k \to 0^+$ leaving $\frac{s(s+1)}{12}\zeta(s-2)k^2 + O(k^4) < 0$; an **elementary 2-line proof** that $H_s(2\pi n) < 0$ for all $n \ge 1$ and all $0 < s < 1$ (strict second-order local optimality of $\rho \equiv 1$ in $L^2(\mathbb{T})$); the proved variational Dirichlet–Poincaré lemma $J[\phi] \ge 4\pi^2/s^2$ on $H_0^1(0,1)$; and a **formal asymptotic derivation** (not a rigorous proof for $\rho_N$) yielding the candidate profile $\phi_*(Q_*(u)) = \sin(\pi u)^{2/s}$ and coefficient $A_*(s) = \frac{\pi^2(s+1)}{6s}|\zeta(s-2)|$. The Dirichlet boundary condition $h(0)=h(1)=0$, a uniform bound on the finite-$N$ oscillatory Hurwitz-zeta remainder, convergence $\rho_N \to \phi_*$, and global equality $c_{\mathrm{LO}}(s,1) = -\zeta(s)$ all remain **open**.
4. **Theorem 4 (Exact 1D flat-box benchmark, 1D ion-sphere gap, periodic scan, and 3D Coulomb table):** All-order Euler–Maclaurin expansion of $\mathcal{G}_N(\mathbf{1}_{[0,N]})/N = -\zeta(s) + \zeta(s-1)/N + \frac{1}{12}N^{-1-s} - \frac{s(s+1)}{240}N^{-3-s} + \cdots$, proving any smooth profile with $O(N^{-2})$ gap strictly beats the flat box's $O(N^{-1})$ surface penalty; exact 1D ion-sphere excess $C_0(s,1) = \frac{2^s(2-s)-1}{(1-s)(2-s)} > -\zeta(s)$; non-perturbative 1-periodic cosine/square-wave scans all strictly below $-\zeta(s)$; and 80-dps cross-checked 3D Coulomb constants from `arXiv:2612.12980v1`.
5. **Theorem 5 (Mesh-converged 1D discrete variational lower bounds):** Warm-started multi-level piecewise-constant quantile-space optimization (`scripts/exp_1d_refine.py`, 55 mesh runs across 26 `(s, N)` pairs, audited in `scripts/prove_theorem_5.py` against `data/opt_1d_slurm.json`), yielding **finite-resolution variational lower bounds / discrete quasi-optimizers** (NOT proven global continuum optimizers). At $s = 0.50$, every $N \in \{2,3,4,6,8,12,16\}$ strictly exceeds the continuum $\sin(\pi u)^4$ trial quotient. Initial exploratory script `scripts/exp_1d_opt.py` is also committed for provenance.

---

## Theorem 1 — Conditional quantitative lower bounds on $\Lambda_{N+1}(s,d) - \Lambda_N(s,d)$

*Conditionality statement:* Neither part (1a) nor part (1b) yields an unconditional bound explicit in $(N, s, d)$ alone. Part (1a) is **conditional** on $\delta = t\,\mathrm{Var}_{P_N}(\widetilde{H}) > 0$ and $L(\nu)$ (no *a priori* optimizer-independent lower bound on $\mathrm{Var}_{P_N}(\widetilde{H})/\|f\|_\infty$ is proved here). Part (1b) is **conditional** on an unproved *a priori* upper bound $\operatorname{diam}(\operatorname{supp}\rho_N)\,\|\rho_N\|_\infty \le \widetilde{M}$ (with $\widetilde{M} > N$ strictly for any non-box density; $\widetilde{M} = N$ holds only for a uniform box, which is not an optimizer).

### 1(a). General dimension $d \ge 1$, $0 < s < d$

By Lieb's (1983) sharp Hardy–Littlewood–Sobolev inequality at $\sigma = \frac{2d}{2d-s}$,

$$
D(f) \le C_{\mathrm{HLS}}(s,d)\,\|f\|_\sigma^2, \qquad
C_{\mathrm{HLS}}(s,d) = \pi^{s/2} \frac{\Gamma\!\left(\frac{d-s}{2}\right)}{\Gamma\!\left(d-\frac{s}{2}\right)} \left(\frac{\Gamma(d)}{\Gamma(d/2)}\right)^{1-s/d}.
$$

Hölder interpolation with $\frac{1}{\sigma} = \frac{\theta}{1} + \frac{1-\theta}{p}$, $\theta = \frac{d-s}{2d}$, $1-\theta = \frac{d+s}{2d}$, satisfies $2(1-\theta)/p = 1$ and $2\theta = 1 - s/d$, giving $\|f\|_\sigma^2 \le \|f\|_1^{1-s/d} L(f)$ and therefore the explicit upper bound

$$
\Lambda_N(s,d) \le \Lambda_N^{\mathrm{HLS}}(s,d) := \frac{1}{2}\,C_{\mathrm{HLS}}(s,d)\,N^{1-s/d}.
$$

Let $\rho_N$ be any optimizer of $\Lambda_N(s,d)$ with optimal plan $P_N$, translated and dilated so that $L(\rho_N) = 1$ and $\operatorname{supp}\rho_N \subset \overline{B_R(0)}$ (finite by `arXiv:2607.11440v1`). Let $\nu = \frac{1}{2}(\nu_0 + \nu_1)$ be a smooth probability density supported on two disjoint exterior regions $S_0, S_1 \subset \mathbb{R}^d \setminus \overline{B_R(0)}$, with $g = +1$ on $S_0$ and $g = -1$ on $S_1$. Set

$$
\widetilde{H}(X) := \int_{\mathbb{R}^d} g(y)\,W(X,y)\,\nu(y)\,dy, \qquad f(X) := \widetilde{H}(X) - \mathbb{E}_{P_N}[\widetilde{H}], \qquad W(X,y) := \sum_{i=1}^N |x_i - y|^{-s}.
$$

For any $t \in (0, \|f\|_\infty^{-1}]$, the perturbed coupling $d\pi_t(X,y) = (1 - t f(X) g(y))\,dP_N(X)\nu(y)\,dy$ is nonnegative, preserves marginals $P_N$ and $\nu$, and lowers the cross-interaction by $\delta = t\,\mathrm{Var}_{P_N}(\widetilde{H}) > 0$.

In Rosenzweig's Proposition 6.4 (`arXiv:2608.17155v1`, Eqs. (6.30)–(6.37)), take $\eta_{\varepsilon, R_{\mathrm{far}}} = \varepsilon \nu + (1-\varepsilon)\zeta_{R_{\mathrm{far}}}$ and send $R_{\mathrm{far}} \to \infty$ **first** at fixed $\varepsilon \in (0,1)$ (so $D(\zeta_{R_{\mathrm{far}}}) \to 0$, $L(\zeta_{R_{\mathrm{far}}}) \to 0$, and $D(\rho_N, \zeta_{R_{\mathrm{far}}}) \to 0$). Dropping $\frac{1}{2}\varepsilon^2 D(\nu) \ge 0$ yields

$$
\Lambda_{N+1}(s,d) - \Lambda_N(s,d) \ge \sup_{\varepsilon \in (0,1)} \frac{\varepsilon\delta - \Lambda_N L(\nu)\,\varepsilon^p}{1 + L(\nu)\,\varepsilon^p}.
$$

The strictly concave numerator $h(\varepsilon) = \varepsilon\delta - \Lambda_N^{\mathrm{HLS}} L(\nu)\,\varepsilon^p$ attains its unique maximum at

$$
\varepsilon_* = \min\!\left\{1,\;\left(\frac{d}{d+s}\,\frac{\delta}{\Lambda_N^{\mathrm{HLS}} L(\nu)}\right)^{d/s}\right\},
$$

yielding (when $\varepsilon_* < 1$) the closed-form lower bound

$$
\Lambda_{N+1}(s,d) - \Lambda_N(s,d) \ge \frac{\frac{s}{d+s}\,\delta\,\varepsilon_*}{1 + \frac{d}{d+s}\,\frac{\delta\,\varepsilon_*}{\Lambda_N^{\mathrm{HLS}}}} = \frac{s}{d+s}\left(\frac{d}{d+s}\right)^{d/s} \frac{\delta^{1+d/s}}{(\Lambda_N^{\mathrm{HLS}} L(\nu))^{d/s}\left(1 + \frac{d}{d+s}\,\frac{\delta\,\varepsilon_*}{\Lambda_N^{\mathrm{HLS}}}\right)} > 0.
$$

### 1(b). Conditional zero-hidden-constant 1D specialization ($d = 1$, $0 < s < 1$)

Let $\rho_N$ be any 1D optimizer normalized by translation and dilation to $\operatorname{supp}\rho_N \subset [-R, R]$ with $R = \frac{1}{2}$ (so $\operatorname{diam}(\operatorname{supp}\rho_N) \le 1$), and suppose $\widetilde{M} \ge \|\rho_N\|_\infty$ (scale-invariantly, $\operatorname{diam}(\operatorname{supp}\rho_N)\,\|\rho_N\|_\infty \le \widetilde{M}$, with $\widetilde{M} > N$ strictly for every non-box density). By Colombo–De Pascale–Di Marino (2015), the unique symmetric optimal plan is induced by the quantile map $X_j = Q(j+U)$, $0 \le j < N$, $U \sim \mathrm{Unif}(0,1)$. Since $\rho_N \le \widetilde{M}$, we have $Q(j+u) - Q(j+v) \ge (u-v)/\widetilde{M}$ for $0 \le v < u \le 1$.

Fix $\Delta > w > 0$ and $h > 2R + 2w = 1 + 2w$, and let $\nu_0, \nu_1$ be smooth mollifications (width $\eta \downarrow 0^+$) of uniform densities on $[R+\Delta-w, R+\Delta+w]$ and $[R+\Delta+h-w, R+\Delta+h+w]$, with $\nu = \frac{1}{2}(\nu_0+\nu_1)$. Then $L(\nu_\eta) \to (4w)^{-s}$ as $\eta \downarrow 0^+$. Note the factor $\frac{1}{2}$ in $\widetilde{H}(X) = \frac{1}{2}\sum_{j=0}^{N-1} [\mathbb{E}_{\nu_0}((y_0'-X_j)^{-s}) - \mathbb{E}_{\nu_1}((y_1'-X_j)^{-s})]$. For every $x \in [-R,R]$, $y_0' \in [R+\Delta-w, R+\Delta+w]$, and $y_1' \in [R+\Delta+h-w, R+\Delta+h+w]$:

$$
\frac{\partial}{\partial x}\!\left[(y_0'-x)^{-s} - (y_1'-x)^{-s}\right] \ge \kappa := s\left[(2R+\Delta+w)^{-s-1} - (\Delta+h-w)^{-s-1}\right] > 0.
$$

Therefore, for $u > v$, $\widetilde{H}(u) - \widetilde{H}(v) \ge \frac{1}{2} N \kappa (u-v)/\widetilde{M}$, so

$$
\mathrm{Var}_{P_N}(\widetilde{H}) = \frac{1}{2}\iint_{[0,1]^2} (\widetilde{H}(u)-\widetilde{H}(v))^2\,du\,dv \ge \frac{N^2 \kappa^2}{48\,\widetilde{M}^2}.
$$

Moreover, $0 < \widetilde{H}(X) \le \frac{1}{2} B_{\mathrm{full}}$ with $B_{\mathrm{full}} = N[(\Delta-w)^{-s} - (2R+\Delta+h+w)^{-s}]$, so $|f(X)| \le \frac{1}{2} B_{\mathrm{full}}$, allowing $t = 2/B_{\mathrm{full}}$ and giving $\delta = \frac{N^2 \kappa^2}{24\,\widetilde{M}^2 B_{\mathrm{full}}}$. Using $L(\rho_N) \le \widetilde{M}^s N$ and $\Lambda_N \le \Lambda_N^{\mathrm{HLS}}(s,1)$, taking $\eta \downarrow 0^+$ and $R_{\mathrm{far}} \to \infty$ gives

$$
\Lambda_{N+1}(s,1) - \Lambda_N(s,1) \ge \frac{\varepsilon_* \delta - \Lambda_N^{\mathrm{HLS}} (4w)^{-s} \varepsilon_*^{1+s}}{\widetilde{M}^s N + (4w)^{-s} \varepsilon_*^{1+s}} > 0, \qquad
\varepsilon_* = \min\!\left\{1,\;\left(\frac{\delta}{(1+s)\Lambda_N^{\mathrm{HLS}}(4w)^{-s}}\right)^{1/s}\right\}.
$$

This **conditional parametric formula** contains zero hidden constants and holds over any normalized 1D optimizer satisfying the assumed bound $\operatorname{diam}(\operatorname{supp}\rho_N)\,\|\rho_N\|_\infty \le \widetilde{M}$ ($\widetilde{M} > N$), scaling as $\widetilde{M}^{-(2 + 2/s + s)}$ at large $\widetilde{M}$ (exponent $-6.5$ at $s=1/2$, verified by `scripts/prove_theorem_1.py` in the asymptotic regime $\widetilde{M} \in \{10^4, 2\times 10^4\}$). **No numerical lower bound on $\Lambda_{N+1}-\Lambda_N$ is claimed here**, because obtaining an *a priori* optimizer-independent upper bound on $\widetilde{M}_N$ (and, in general $d$, on $\delta/L(\nu)^{d/(d+s)}$) remains strictly **open**.

---

## Theorem 2 — Normalization equivalence, weak-$L^p$ mass escape, and divergence of moments

### 2(a). Exact equivalence of normalizations

For $f_N(x) = a_N^d \rho_N(b_N + a_N x)/N$ ($p = 1 + s/d$), we have $\int f_N = 1$ and $\int f_N^p = a_N^s N^{-p} L(\rho_N)$. Setting $\int f_N^p = 1$ uniquely determines

$$
a_N = \left(\frac{N^p}{L(\rho_N)}\right)^{1/s} = \left(\frac{N}{\bar{\rho}_N}\right)^{1/d}, \qquad \bar{\rho}_N := \left(\frac{L(\rho_N)}{N}\right)^{d/s}.
$$

Defining the bulk-density rescaling $\tilde{\rho}_N(z) := \bar{\rho}_N^{-1}\rho_N(b_N + \bar{\rho}_N^{-1/d} z)$ yields $\int \tilde{\rho}_N = \int \tilde{\rho}_N^p = N$ and the exact identity $f_N(x) = \tilde{\rho}_N(N^{1/d} x)$.

### 2(b). Weak-$L^p$ mass-escape dichotomy

For any $\lambda \in (0,1)$, pick disjoint nonnegative unit-mass densities $g, h \in L^1 \cap L^p(\mathbb{R}^d)$ with $\|g\|_p^p = (1-\lambda)^{-p}$ and $\|h\|_p^p = 1$, and set $f_n(x) = (1-\lambda)g(x) + \lambda R_n^{-d} h(x/R_n)$ with $R_n \to \infty$. Then $\|f_n\|_1 = 1$, $\|f_n\|_p^p = 1 + \lambda^p R_n^{-s} \to 1$, yet $f_n \rightharpoonup (1-\lambda)g$ weakly in $L^p(\mathbb{R}^d)$ with surviving mass $1 - \lambda < 1$. Thus $\|f_N\|_1 = \|f_N\|_p = 1$ preserves unit mass under weak-$L^p$ convergence if and only if $\{f_N\}$ is also $L^1$-tight.

### 2(c). Divergence of moments for the formal 1D candidate profile $\phi_*$

For the formal 1D candidate profile $\phi_*(Q_*(u)) = \sin(\pi u)^{2/s}$ obtained in Formal Asymptotic Derivation 3(c), $Q_*'(u) = \sin(\pi u)^{-2/s}$ gives as $u \to 0^+$:

$$
|Q_*(u)| \sim C_s\,u^{-(2-s)/s} \implies u \sim C_s'|y|^{-s/(2-s)} \implies \phi_*(y) \sim C_s''|y|^{-2/(2-s)}.
$$

Hence $\int_{\mathbb{R}} |y|^\alpha \phi_*(y)\,dy < \infty$ if and only if $\alpha < \frac{s}{2-s}$. Because $0 < s < 1$ implies $0 < \frac{s}{2-s} < 1$, **both the first absolute moment ($\alpha=1$) and variance ($\alpha=2$) diverge for $\phi_*$ for every $0 < s < 1$**. Consequently, if a rescaled sequence converges to $\phi_*$, mean/variance centering and scaling cannot survive the limit, making median centering $b_N = Q_N(N/2)$ paired with $L^p$ length normalization $\int f_N^p = 1$ (or quantile-space $H^1(0,1)$ convergence of $h_N(u) = (\rho_N(Q_N(Nu))/\|\rho_N\|_\infty)^{s/2}$) a natural candidate. Because convergence $\rho_N \to \phi_*$ is **not** proved, this observation does **not** force median centering for the true fixed-$N$ optimizers $\rho_N$. In peak-1 normalization ($\phi_*(0) = 1$), $I_1 = 1$ and $I_p = \int_0^1 \sin^2(\pi u)\,du = \frac{1}{2}$ for all $s \in (0,1)$, so the bulk-to-peak ratio of $\phi_*$ is $\bar{\rho}_*/\rho_{\max} = 2^{-1/s}$ (equal to $1/4$ at $s=1/2$). At $s=1/2$, $Q_*(u) = -\frac{1}{\pi}(\cot(\pi u) + \frac{1}{3}\cot^3(\pi u))$ gives exact half-IQR $Q_*(3/4) = \frac{4}{3\pi}$.

---

## Theorem 3 — Proved 1D UEG linear-response stability, proved $H_0^1$ lemma, and formal Dirichlet–Poincaré derivation

### 3(a). Exact 1-periodic universality and linear-response Hessian

For any $1$-periodic density $\rho \ge 0$ in 1D with mean $\int_0^1 \rho = 1$, its quantile satisfies $Q(t+1) = Q(t) + 1$ identically, so the Colombo–De Pascale–Di Marino optimal plan places particles at rigid unit spacing $X_j - X_i = Q(j+u) - Q(i+u) = j - i$, independent of $\rho$. The pair cost per unit cell is identically $\zeta(s)$ (for $0<s<1$, $\zeta(s)<0$), and the excess indirect energy per cell is $\frac{1}{2}\sum_{n\neq 0} \widehat{K}_s(2\pi n)|\hat{\rho}(n)|^2$, with $\widehat{K}_s(k) = 2\Gamma(1-s)\sin(\frac{\pi s}{2})|k|^{s-1}$.

For a general-wavelength perturbation $\rho(x) = 1 + \varepsilon\cos(kx)$ ($k > 0$), $Q(t) = t - \frac{\varepsilon}{k}\sin(kt) + O(\varepsilon^2)$, and the second-order variation of $\mathcal{G}(\rho) - (-\zeta(s))L(\rho)$ per unit length is $\frac{\varepsilon^2}{4} H_s(k)$ (any $O(\varepsilon^2)$ term in $Q(t)$ drops out by periodicity!), where

$$
H_s(k) = 2\Gamma(1-s)\sin\!\left(\frac{\pi s}{2}\right) k^{s-1} - \frac{2s(s+1)}{k^2}\bigl[\zeta(s+2) - \mathrm{Re}\,\mathrm{Li}_{s+2}(e^{ik})\bigr] + s(s+1)\zeta(s).
$$

As $k \to 0^+$, the Euler–Maclaurin expansion of $\sum_{m=1}^\infty (1-\cos(km))m^{-s-2}$ yields $\frac{\Gamma(1-s)\sin(\pi s/2)}{s(s+1)}k^{s+1} + \frac{k^2}{2}\zeta(s) - \frac{k^4}{24}\zeta(s-2) + \cdots$, cancelling **both** $O(k^{s-1})$ and $O(k^0)$ identically and leaving

$$
H_s(k) = \frac{s(s+1)}{12}\,\zeta(s-2)\,k^2 + O(k^4) < 0 \qquad (\forall\,0<s<1),
$$

since $\zeta(z) < 0$ on $(-2, -1)$. For $k > k_0(s) := \bigl(\frac{2\Gamma(1-s)\sin(\pi s/2)}{s(s+1)|\zeta(s)|}\bigr)^{1/(1-s)}$, the nonnegativity $\zeta(s+2) - \mathrm{Re}\,\mathrm{Li}_{s+2}(e^{ik}) \ge 0$ guarantees $H_s(k) < 0$ analytically.

### 3(b). Elementary proof of $H_s(2\pi n) < 0$ for all $n \ge 1$ and $0 < s < 1$

At $k = 2\pi n$ ($n \in \mathbb{Z}_{\ge 1}$), the pair-cost sum vanishes identically and the Riemann functional equation yields

$$
H_s(2\pi n) = (-\zeta(s))\!\left(\frac{n^{s-1}}{-\zeta(1-s)} - s(s+1)\right).
$$

For any $t \in (0,1)$, Euler–Maclaurin summation followed by integration by parts with $F(x) = \int_1^x (\{u\}-\frac{1}{2})\,du = \frac{1}{2}(\{x\}^2 - \{x\}) \in [-\frac{1}{8}, 0]$ gives

$$
-\zeta(t) = \frac{1}{1-t} - \frac{1}{2} + t(t+1)\int_1^\infty \frac{\{x\}^2 - \{x\}}{2x^{t+2}}\,dx \ge \frac{1}{1-t} - \frac{1}{2} - \frac{t}{8} = \frac{1}{(1-t)(2-t)} + \frac{t(2+t)}{8(2-t)} > \frac{1}{(1-t)(2-t)}.
$$

Setting $t = 1 - s \in (0,1)$ gives $\frac{1}{-\zeta(1-s)} < s(s+1)$, hence $H_s(2\pi n) \le H_s(2\pi) < 0$ for every integer $n \ge 1$ and every $0 < s < 1$ (since $-\zeta(s) > 0$ and $n^{s-1} \le 1$). By Fourier orthogonality, the constant 1D UEG $\rho \equiv 1$ is a **strict second-order local maximizer** in all of $L^2(\mathbb{T})$ for every $0 < s < 1$.

### 3(c). Proved $H_0^1(0,1)$ Dirichlet–Poincaré lemma and formal asymptotic derivation of $\phi_*$ and $A_*(s)$

*Status separation:* The midpoint-gap identity below is exact, and the variational Dirichlet–Poincaré inequality (3c-var) is proved for $h \in H_0^1(0,1)$. In contrast, the derivation of the candidate profile $\phi_*$ and coefficient $A_*(s)$ in (3c-asymp) is strictly a **formal asymptotic derivation** — the Dirichlet boundary condition $h(0)=h(1)=0$, a uniform bound on the finite-$N$ oscillatory Hurwitz-zeta remainder, and convergence $\rho_N \to \phi_*$ are **not** proved.

**Exact midpoint-gap identity.** For any 1D density $\rho_N$ of mass $N$ with quantile $Q_N$, changing variables to midpoint $m = (u+v)/2$ and gap $k = v - u$ yields the exact identity

$$
\mathcal{G}_N(\rho_N) = \int_0^N \left[\int_0^{2\min(m,N-m)} F_m(k)\,dk - \sum_{\substack{k \in \mathbb{Z}_{\ge 1}\\ k \le 2\min(m,N-m)}} F_m(k)\right] dm, \qquad F_m(k) := \bigl(Q_N(m+k/2)-Q_N(m-k/2)\bigr)^{-s}.
$$

**Proved variational lemma (3c-var).** For any positive density $\phi$ with mass $1$ and quantile $Q:(0,1)\to\mathbb{R}$, set $g(u) = \phi(Q(u))$ and $h(u) := g(u)^{s/2}$. Define $J[\phi] := \int_{\mathbb{R}} (\phi'(y))^2 \phi(y)^{s-3}\,dy / \int_{\mathbb{R}} \phi(y)^{1+s}\,dy$. Changing variables to $u = M(y) \in (0,1)$ gives

$$
J[\phi] = \frac{\int_0^1 (g'(u))^2 g(u)^{s-2}\,du}{\int_0^1 g(u)^s\,du} = \frac{4}{s^2}\,\frac{\int_0^1 (h'(u))^2\,du}{\int_0^1 h(u)^2\,du}.
$$

Assuming $h \in H_0^1(0,1)$, the **Dirichlet–Poincaré inequality** proves

$$
J[\phi] \ge J_*(s) := \frac{4\pi^2}{s^2},
$$

with **unique** equality (up to translation and dilation) at $h_*(u) = \sin(\pi u)$, i.e., $\phi_*(Q_*(u)) = \sin(\pi u)^{2/s}$, $Q_*(u) = \int_{1/2}^u \sin(\pi t)^{-2/s}\,dt$. (Notice also $h \in H_0^1(0,1) \implies h(u) \le \|h'\|_2 \sqrt{u} \implies \int_0^{1/2} h(u)^{-2/s}\,du = +\infty$ for all $0<s<1$, so any profile with $h \in H_0^1(0,1)$ is necessarily supported on all of $\mathbb{R}$, unlike the compactly supported fixed-$N$ optimizers.)

**Formal asymptotic derivation (3c-asymp).** Formally expanding $Q_N(m+k/2) - Q_N(m-k/2) = k q(m) + \frac{k^3}{24} q''(m) + \cdots$ for a slowly varying profile $\rho_N(x) = \phi(x/N)$ ($\int \phi = 1$), integrating by parts in mass coordinates, dropping endpoint/oscillatory remainders, and changing back to $y = x/N$ gives the formal bulk gradient expansion

$$
\mathcal{G}_N(\rho_N) \approx -\zeta(s)L(\rho_N) - \frac{c_H(s)}{N}\int_{\mathbb{R}} \frac{(\phi'(y))^2}{\phi(y)^{3-s}}\,dy + (\text{remainder}), \qquad c_H(s) := \frac{s(s+1)}{24}\,|\zeta(s-2)| > 0,
$$

matching the long-wavelength Hessian limit $H_s(k) = -2 c_H(s) k^2 + O(k^4)$. Formally imposing the Dirichlet boundary condition $h(0)=h(1)=0$ (motivated heuristically by the $O(1/N)$ surface penalty of a nonzero flat-box edge in Theorem 4) and substituting (3c-var) produces the formal candidate profile $\phi_*$ and formal $O(N^{-2})$ coefficient

$$
A_*(s) := c_H(s) J_*(s) = \frac{\pi^2(s+1)}{6s}\,|\zeta(s-2)|,
$$

with exact analytic limits $\lim_{s\to 0^+} A_*(s) = \frac{\zeta(3)}{24}$ (via $\zeta'(-2) = -\frac{\zeta(3)}{4\pi^2}$) and $\lim_{s\to 1^-} A_*(s) = \frac{\pi^2}{36}$ (via $\zeta(-1) = -\frac{1}{12}$).

*Honest scoping:* At fixed $m = N/2$ for $s=1/2$, the upper endpoint $k = N$ produces a Hurwitz/Riemann zeta boundary term $-\frac{(3\pi^4)^s}{2^{4s}}\zeta(-3s) N^{-4s} = +0.108913/N^2$ whose fractional-part average $\int_0^1 \zeta(-3s, \theta)\,d\theta = 0$ vanishes. Proving (i) the Dirichlet boundary condition $h(0)=h(1)=0$ for rescaled limits, (ii) a rigorous uniform bound on the oscillatory finite-$N$ remainder so that $\limsup_{N\to\infty} N^2(-\zeta(s) - \Lambda_N(s,1)) \le A_*(s)$ becomes a theorem, and (iii) convergence $\rho_N \to \phi_*$ all remain strictly **open**.

---

## Theorem 4 — 1D flat-box Euler–Maclaurin expansion, ion-sphere gap, and 3D benchmarks

For the uniform 1D box $\mathbf{1}_{[0,N]}$, $\frac{1}{2}D(\mathbf{1}_{[0,N]}) = \frac{N^{2-s}}{(1-s)(2-s)}$ and $\mathcal{W}_N(\mathbf{1}_{[0,N]}) = \sum_{k=1}^{N-1}(N-k)k^{-s} = N H_{N-1}^{(s)} - H_{N-1}^{(s-1)}$. Applying Euler–Maclaurin cancels both $O(N^{2-s})$ and $O(N^{1-s})$ identically and yields the exact asymptotic series

$$
\frac{\mathcal{G}_N(\mathbf{1}_{[0,N]})}{N} = -\zeta(s) + \frac{\zeta(s-1)}{N} + \sum_{k=1}^\infty \frac{B_{2k}}{(2k)!}(2k-1)(s)_{2k-2}\,N^{-(2k-1+s)} = -\zeta(s) + \frac{\zeta(s-1)}{N} + \frac{1}{12 N^{1+s}} - \frac{s(s+1)}{240 N^{3+s}} + \cdots.
$$

Thus the sharp box suffers an $O(N^{-1})$ surface penalty $|\zeta(s-1)|/N$, strictly worse than the smooth $O(N^{-2})$ profiles of Theorem 3. By analogy with Pálsson (`arXiv:2612.12980v1`) in 3D, the 1D unit-cell ("ion-sphere") constant $C_0(s,1) = \frac{2^s(2-s)-1}{(1-s)(2-s)}$ lies strictly above $-\zeta(s)$ for all $0<s<1$. All tested non-perturbative 1-periodic profiles (cosines $1+a\cos(2\pi x)$ up to $a=1$, and square waves of duty cycle $w \in [0.1, 0.9]$ with rigorous tail bounds) lie strictly below $-\zeta(s)$; whether $c_{\mathrm{LO}}(s,1) = -\zeta(s)$ holds globally remains **open**.

---

## Verified numerical summary & convergence tables

All symbolic assertions (`SymPy 1.14.0`), 80-dps interval calculations (`python-flint 0.9.0` Arb / `mpmath 1.4.1`), zero-warning ISO C++17 cross-checks (`g++ -std=c++17 -O2 -Wall -Wextra -Werror`), and warm-started multi-level 1D variational sweeps (`scripts/exp_1d_refine.py`, `80.44s`) ran on Perlmutter Slurm compute nodes (jobs `64200088` and `64210414`, both `COMPLETED 0:0`, empty stderr; initial exploratory runs `64171995` in `dbgPackB` `64173461` and `64183701` in `dbgPackF` `64184260`).

### Table 1 — Sharp HLS upper bounds (unconditional; small-$\widetilde{M}$ 1D `gap_lb` rows removed)

| $(d,s)$ | $C_{\mathrm{HLS}}(s,d)$ | $\Lambda_1^{\mathrm{HLS}} = \frac{1}{2}C_{\mathrm{HLS}}$ | Gaussian $/ C_{\mathrm{HLS}}$ |
| :--- | :--- | :--- | :--- |
| $(1, 0.20)$ | `1.4723836413` | `0.7361918206` | `0.97767` |
| $(1, 0.50)$ | `2.9586751192` | `1.4793375596` | `0.96038` |
| $(1, 0.80)$ | `9.0060606785` | `4.5030303392` | `0.97004` |
| $(2, 1.00)$ | `3.5449077018` | `1.7724538509` | `0.96480` |
| $(3, 1.00)$ | `2.2940107035` | `1.1470053518` | `0.97246` |
| $(3, 2.00)$ | `7.3038721194` | `3.6519360597` | `0.96779` |

**No numerical 1D `gap_lb` lower bounds on $\Lambda_{N+1}-\Lambda_N$ are tabulated or claimed.** All earlier numerical rows assuming $\widetilde{M} = N$ (removed in Revision 1) and $\widetilde{M} \in \{2N, 4N, 10N\}$ or $(N=1, \widetilde{M}=5)$ (removed in Revision 2, `#issuecomment-8217137861`) have been deleted: our own discrete quasi-optimizers at $s = 1/2$ (`Table 4b`, `data/opt_1d_slurm.json`) already give peak-1 support lengths $\operatorname{diam}(\operatorname{supp}\rho_N)\|\rho_N\|_\infty \approx 4.526, 20.304, 57.820, 132.070, 1375.630$ for $N = 1, 2, 3, 4, 8$, and review `#issuecomment-8217137861` notes that solving the continuum $N=1, s=1/2$ Euler–Lagrange equation gives $\approx 7.8$. Thus those small-$\widetilde{M}$ assumptions fail (aside from $N=1, \widetilde{M}=10$, which still lacks an *a priori* proof), so those numbers were not lower bounds on the increments. Theorem 1(b) is retained solely as a **conditional parametric formula** with exact large-$\widetilde{M}$ scaling exponent $2 + 2/s + s = 6.5$ at $s = 1/2$ (verified between $\widetilde{M} = 10^4$ and $2\times 10^4$ at $N = 2, s = 1/2$ in `data/results_t1.json`, where synthetic evaluations at $\widetilde{M} \in \{10^3, 10^4\}$ exist solely as algebraic Python/Arb/C++17 regression checks, not increment bounds).

### Table 2 — Formal Dirichlet–Poincaré constant $A_*(s)$ and $\phi_*$ normalization diagnostics

| $s$ | $-\zeta(s)$ | $J_*(s) = 4\pi^2/s^2$ | $J_{\mathrm{Lor}}/J_*$ | $A_*(s)$ | $\alpha_{\max} = \frac{s}{2-s}$ | $\bar{\rho}_*/\rho_{\max} = 2^{-1/s}$ |
| :--- | :--- | :--- | :--- | :--- | :--- | :--- |
| `0.10` | `0.6030375198` | `3947.841760` | `1.1619063` | `0.0613026071` | `0.05263158` | `0.00097656` |
| `0.20` | `0.7339209248` | `986.9604401` | `1.1194677` | `0.0742483901` | `0.11111111` | `0.03125000` |
| `0.35` | `1.0105112244` | `322.2727967` | `1.0721077` | `0.0973864831` | `0.21212121` | `0.13801112` |
| `0.50` | `1.4603545088` | `157.9136704` | `1.0395084` | `0.1257644303` | `0.33333333` | `0.25000000` |
| `0.65` | `2.3059901085` | `93.44004166` | `1.0181102` | `0.1604476405` | `0.48148148` | `0.34425236` |
| `0.80` | `4.4375384158` | `61.68502750` | `1.0055785` | `0.2027775903` | `0.66666667` | `0.42044821` |
| `0.95` | `19.426437196` | `43.74339900` | `1.0003311` | `0.2544732770` | `0.90476190` | `0.48208792` |

Exact limits verified to $< 5 \times 10^{-13}$ at $s=10^{-12}$ and $1-10^{-12}$: $\lim_{s\to 0^+} A_*(s) = \zeta(3)/24 = 0.0500857042983164\ldots$ and $\lim_{s\to 1^-} A_*(s) = \pi^2/36 = 0.2741556778080377\ldots$. At $s=1/2$, $Q_*(3/4) = 4/(3\pi)$ agrees with `mpmath.quad` to `5.036e-20`.

### Table 3 — Singularity-free `sin(pi*u)^4` evaluation at $s = 1/2$ (`A_*(1/2) = 0.1257644304`)

| $N$ | $\frac{1}{2}D(\rho_N)$ | $\mathcal{W}_N(\rho_N)$ | Quotient | $N^2(-\zeta(1/2) - \text{Quot.})$ |
| :--- | :--- | :--- | :--- | :--- |
| `2` | `1.8466592276522` | `0.4270479686850` | `1.4196112589672` | `0.1629729994` |
| `4` | `5.2231410496543` | `2.3211929772111` | `1.4509740362216` | `0.1500875614` |
| `8` | `14.7732738212175` | `8.9405658573809` | `1.4581769909592` | `0.1393611424` |
| `16` | `41.7851283972344` | `30.1064501463935` | `1.4598347813551` | `0.1330502283` |
| `32` | `118.1861905697401` | `94.8225523245098` | `1.4602273903269` | `0.1301693263` |

*(At $N = 48$ and $64$ in `data/opt_1d_slurm.json`, float64 cancellation in $D/2 - \mathcal{W}_N$ and $A_s(w)-A_s(u)$ near $u \to 1^-$ causes a slight numerical upturn to `0.130264` and `0.131800`.)*

### Table 4 — Mesh-converged 1D discrete variational lower bounds (`Theorem 5`, `scripts/exp_1d_refine.py`, 55 mesh runs across 26 `(s, N)` pairs)

*Labeling note:* Every number below is a **finite-resolution variational lower bound** (discrete piecewise-constant quantile-space quasi-optimizer with exact analytic Hartree integral and `n_gl=16`-checked pair cost), **NOT** a proven global continuum optimizer or a proof that $\rho_N \to \phi_*$. Every `(s, N)` pair uses $\ge 2$ warm-started mesh levels, and `max |Q(n_gl=16) - Q(n_gl=8)| <= 2.26e-13` across all 55 mesh runs (`<= 8.88e-16` for all `s=0.50` finest runs).

| $s$ | $N_{\max}$ | $M_{\mathrm{fine}}$ | $\Lambda_{N_{\max}}^{\mathrm{lower}}$ | $-\zeta(s)$ | $h_N$ $L^2$-dist ($N=1 \to N_{\max}$) | $L/(N\rho_{\max}^{1+s})$ at $N_{\max}$ | $\operatorname{supp}$ length (peak 1) |
| :--- | :--- | :--- | :--- | :--- | :--- | :--- | :--- |
| `0.20` | `8` | `18` | `0.7330254685` | `0.7339209249` | `0.34516 -> 0.17654` | `0.63595` | `15639.343` |
| `0.35` | `8` | `18` | `1.0091030829` | `1.0105112244` | `0.28862 -> 0.09658` | `0.56617` | `3827.038` |
| `0.50` | `16` | `44` | `1.4598865089` | `1.4603545088` | `0.24692 -> 0.03125` | `0.51922` | `18765.451` |
| `0.65` | `12` | `22` | `2.3048532876` | `2.3059901085` | `0.21573 -> 0.02854` | `0.51750` | `1590.838` |
| `0.80` | `12` | `22` | `4.4360776805` | `4.4375384159` | `0.18952 -> 0.02110` | `0.51286` | `651.492` |

**Table 4b — Mesh convergence and strict superiority over continuum $\sin(\pi u)^4$ at $s = 0.50$ (`data/results_t5.json`):**

| $N$ | $M$ levels | $\Lambda_{\mathrm{prev}} \to \Lambda_{\mathrm{fine}}$ | $\Delta\Lambda_{\mathrm{last}}$ | $\sin^4$ trial | $\Lambda_{\mathrm{fine}} - \sin^4$ | $\mathrm{gap}\cdot N^2$ | $h_{L^2}$ | $L/N$ | `|gl16-gl8|` |
| :--- | :--- | :--- | :--- | :--- | :--- | :--- | :--- | :--- | :--- |
| `1` | `[32, 48]` | `1.4072345578 -> 1.4089165174` | `+1.682e-3` | — | — | `0.051438` | `0.24692` | `0.72525` | `0.00e+00` |
| `2` | `[24, 36]` | `1.4403455660 -> 1.4412520417` | `+9.065e-4` | `1.4196112590` | **`+2.164e-2`** | `0.076410` | `0.17772` | `0.63800` | `4.44e-16` |
| `3` | `[24, 36]` | `1.4499329231 -> 1.4503994842` | `+4.666e-4` | `1.4430380482` | **`+7.361e-3`** | `0.089595` | `0.13984` | `0.60348` | `0.00e+00` |
| `4` | `[20, 32]` | `1.4537546514 -> 1.4541761432` | `+4.215e-4` | `1.4509740362` | **`+3.202e-3`** | `0.098854` | `0.11241` | `0.57865` | `2.22e-16` |
| `6` | `[20, 32]` | `1.4571362994 -> 1.4573411151` | `+2.048e-4` | `1.4563761842` | **`+9.649e-4`** | `0.108482` | `0.07989` | `0.55308` | `0.00e+00` |
| `8` | `[20, 28, 36]` | `1.4585508992 -> 1.4585936013` | `+4.270e-5` | `1.4581769910` | **`+4.166e-4`** | `0.112698` | `0.06160` | `0.53976` | `6.66e-16` |
| `12` | `[18, 28, 36]` | `1.4595128580 -> 1.4595325096` | `+1.965e-5` | `1.4594155757` | **`+1.169e-4`** | `0.118368` | `0.04174` | `0.52613` | `4.44e-16` |
| `16` | `[20, 32, 44]` | `1.4598759282 -> 1.4598865089` | `+1.058e-5` | `1.4598347814` | **`+5.173e-5`** | `0.119808` | `0.03125` | `0.51922` | `8.88e-16` |

Unit increments of the discrete lower bounds at $s = 1/2$ compared to formal $A_*(1/2)(N^{-2} - (N+1)^{-2})$: `N=1->2` gives `0.0323355243` (`0.3428x`), `N=2->3` gives `0.0091474425` (`0.5237x`), and `N=3->4` gives `0.0037766591` (`0.6178x`). Note that because the finite-resolution discrete bounds converge from below, residual discretization error at `N=12, 16` is on the order of $1\text{–}2 \times 10^{-5}$ (`delta_h_L2_last <= 3.4e-4`, `delta_L/N_last <= 2.6e-4`).

### Independent cross-check, audit, and gates

- **ISO C++17 (`-std=c++17 -O2 -Wall -Wextra -Werror`, 20 checks):** max relative error `T1=9.14e-16`, `T2=0.00e+00`, `T3=2.05e-10`, `T4=2.59e-15`.
- **Dynamic PDF audit (`data/audit_report.json`):** `10` `checked_by_calculation` entries (`4` flagged: `AUD-03` 4-decimal rounding `1.45080` masking Pálsson's `4.84e-23` drop below $C_0 = 1.45079276$, `AUD-04` `arXiv:2612.19596v2` tightening exchange bound to $C_1 + 2.3\times 10^{-5} = 1.091840$ vs secondary `1.0935`, `AUD-05` LLS22 abstract `1.58` vs body `1.5765`, `AUD-09` HLS upper-bound looseness `+5.05%` above $\Lambda_1(1,3)$), `0` hardcoded booleans, `12` `manual_reading_only` entries.
- **Tamper & hygiene gates:** `34/34` adversarial tamper tests rejected (including `-O` and `PYTHONOPTIMIZE=1` exit `2`, SHA-256 single-byte mutation, `TMP-33` rejecting flat-box `M_tilde <= N`, and `TMP-34` rejecting any `s=0.50` value below $\sin^4$), `manifest.json` (`28` files), `PYC_COUNT=0`, `LEAK_HITS=0`, `FORBIDDEN_EXT=0`, balanced math delimiters.
