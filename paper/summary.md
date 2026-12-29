# Exact-Rational Two-Sided Certified Subcritical Pattern-Onset and Global Stability Thresholds for 1D Swift-Hohenberg Equations (SH35 and SH23)

**Author:** Wayde Lyle (Independent, Isle of Man)

## 1. Problem Formulation and Main Results

Consider the one-dimensional generalized Swift-Hohenberg equation

$$u_t = r u - (1 + \partial_{xx})^2 u + G(u),$$

with either the cubic-quintic nonlinearity (`SH35`) $G(u) = b u^3 - u^5$ or the quadratic-cubic nonlinearity (`SH23`) $G(u) = \nu u^2 - u^3$, where $p \in \{b, \nu\} > 0$ is the subcritical nonlinearity parameter and $r \in \mathbb{R}$ is the bifurcation parameter.

Steady states $u = u(x)$ satisfy the fourth-order translation-invariant ordinary differential equation

$$u'''' + 2 u'' + (1 - r) u - G(u) = 0, \qquad \text{equivalently} \qquad u'''' = -2 u'' + (r - 1) u + G(u).$$

When $p > 0$, the trivial branch $u \equiv 0$ loses linear stability at $r = 0$, but nontrivial periodic and localized spatial patterns bifurcate subcritically and persist down to a fold threshold $r_* < 0$. The elementary pointwise identity gives nonexistence only for $r < -p^2/4$, and even the sharpest pure $L^2$ energy-stability method fails strictly below the actual pattern-onset threshold.

This work establishes **exact-rational, two-sided certified enclosures** of the first parameter value $r_*$ at which any nonzero bounded steady state appears on $\mathbb{R}$, across five benchmark cases (`SH35` at $b = 2, 3$ and `SH23` at $\nu = 1.6, 1.8, 2.0$).

| Case | Elementary bound $-p^2/4$ | Best pure $L^2$ energy bound (numerical) | Certified nonexistence $r \le r_{\text{cert}}$ | Proved periodic state $r_{\text{exist}} = \bar{r} \pm 2^{-60}$ | Certified gap | Intervals / Gram blocks | Min $LDL^T$ pivot | $L^2$ growth at $r_{\text{cert}}$ |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| `SH35`, $b = 2$ | $-1.00$ | $-0.900480$ | **$-0.8990127097$** | $-0.8990126096536174 \pm 8.67 \times 10^{-19}$ | $1.00 \times 10^{-7}$ | 21 / 168 | $2.46 \times 10^{-5}$ | $+8.840 \times 10^{-4}$ |
| `SH35`, $b = 3$ | $-2.25$ | $-2.027445$ | **$-2.0200018249$** | $-2.0200008248989461 \pm 8.67 \times 10^{-19}$ | $1.00 \times 10^{-6}$ | 18 / 144 | $2.51 \times 10^{-4}$ | $+6.763 \times 10^{-3}$ |
| `SH23`, $\nu = 1.6$ | $-0.64$ | $-0.252148$ | **$-0.2431911799$** | $-0.2431910798956706 \pm 8.67 \times 10^{-19}$ | $1.00 \times 10^{-7}$ | 22 / 88 | $1.09 \times 10^{-5}$ | $+2.051 \times 10^{-3}$ |
| `SH23`, $\nu = 1.8$ | $-0.81$ | $-0.383424$ | **$-0.3746116215$** | $-0.3746106214528672 \pm 8.67 \times 10^{-19}$ | $1.00 \times 10^{-6}$ | 19 / 76 | $2.40 \times 10^{-3}$ | $+2.665 \times 10^{-3}$ |
| `SH23`, $\nu = 2.0$ | $-1.00$ | $-0.538819$ | **$-0.5300348757$** | $-0.5300338757088465 \pm 8.67 \times 10^{-19}$ | $1.00 \times 10^{-6}$ | 19 / 76 | $1.73 \times 10^{-3}$ | $+3.370 \times 10^{-3}$ |

Across all five cases, the exact certificates total **99 affine $r$-subintervals** and **552 strictly positive-definite rational Gram blocks**, with **0 monomial residuals** in exact `fractions.Fraction` arithmetic.

### Theorem 1 (Certified Two-Sided Pattern-Onset and Global Stability Thresholds)

For each of the five parameter rows above:

1. **Whole-line nonexistence ($r \le r_{\text{cert}}$):** For every $r \le r_{\text{cert}}$, the trivial state $u \equiv 0$ is the unique bounded steady state $u \in L^\infty(\mathbb{R})$ of the steady fourth-order ODE. In particular, there exist no nonzero periodic, localized (homoclinic), front (heteroclinic), quasiperiodic, or chaotic bounded steady profiles of any wavelength.
2. **Global asymptotic stability on every periodic torus:** For every $r \le r_{\text{cert}}$ and every spatial period $L > 0$, every solution of the time-dependent PDE on the periodic torus $\mathbb{T}_L = \mathbb{R} / (L \mathbb{Z})$ converges to $0$ as $t \to \infty$, i.e., $\omega(u_0) = \{0\}$.
3. **Strict beating of all $L^2$ energy-stability bounds:** At $r = r_{\text{cert}}$, there exists an explicit rational periodic cosine trial profile $u_{\text{trial}}$ on which the instantaneous $L^2$ energy growth rate satisfies
   $$\frac{1}{2} \frac{d}{dt} \langle u^2 \rangle \Big|_{u = u_{\text{trial}},\, r = r_{\text{cert}}} > 0.$$
   Hence no argument relying solely on monotone $L^2$-norm decay can certify stability up to $r_{\text{cert}}$.
4. **Validated periodic existence ($r_{\text{exist}}$):** Within $2^{-60} \approx 8.67 \times 10^{-19}$ of $\bar{r}$ (lying $1.00 \times 10^{-7}$ to $1.00 \times 10^{-6}$ strictly above $r_{\text{cert}}$), there exists a smooth, nonconstant, even $2\pi/k$-periodic steady state. Consequently, both whole-line nonexistence and global convergence to $0$ on $\mathbb{T}_{2\pi/k}$ fail at $r = r_{\text{exist}}$.

### Corollary 2 (Dispersive Kawahara Solitary-Wave Nonexistence)

Travelling-wave solutions $u(x, t) = U(x - c t)$ of the fifth-order dispersive Kawahara-type equation

$$u_t + \partial_x\bigl(u_{xxxx} + 2 u_{xx} - G(u)\bigr) = 0$$

that decay to $0$ as $|x - c t| \to \infty$ integrate once with zero integration constant to

$$U'''' + 2 U'' - c U - G(U) = 0,$$

which is identical to the steady Swift-Hohenberg ODE under the parameter correspondence $c = r - 1$. Therefore, for each of the five nonlinearities $G(u)$, there exists **no nonzero decaying solitary wave** for any wave speed

$$c \le r_{\text{cert}} - 1.$$

For instance, for the cubic-quintic Kawahara equation with $G(u) = 2 u^3 - u^5$, no nonzero decaying solitary wave exists for any wave speed $c \le -1.8990127097$; for $G(u) = 3 u^3 - u^5$, none exists for $c \le -3.0200018249$; and for the quadratic-cubic equation with $\nu = 1.6, 1.8, 2.0$, none exists for $c \le -1.2431911799, -1.3746116215, -1.5300348757$, respectively.

---

## 2. Analytic Proof Architecture and Explicit Lemmas

Write the steady ODE as a first-order polynomial vector field on phase space $X = (u, u', u'', u''') \in \mathbb{R}^4$:

$$X' = f_r(X) := \bigl(u',\; u'',\; u''',\; -2 u'' + (r - 1) u + G(u)\bigr).$$

For a polynomial auxiliary function $V : \mathbb{R}^4 \to \mathbb{R}$ with $V(0) = 0$, denote its Lie derivative along the steady ODE by

$$\mathcal{L}_r(V)(X) := \nabla V(X) \cdot f_r(X).$$

### Lemma A ($L^\infty$ Boundedness Implies $W^{4,\infty}$ Boundedness)

**Statement.** Let $r \in \mathbb{R}$ and $p > 0$. If $u \in L^\infty(\mathbb{R})$ is a bounded solution of $u'''' = -2 u'' + (r - 1) u + G(u)$ on $\mathbb{R}$, then $u \in W^{4,\infty}(\mathbb{R})$; in particular, the phase-space orbit $X(x) = (u(x), u'(x), u''(x), u'''(x))$ is uniformly bounded in $\mathbb{R}^4$ for all $x \in \mathbb{R}$.

**Proof.** By standard local elliptic bootstrapping for the linear principal part $\partial_x^4$, every bounded distributional solution is $C^\infty(\mathbb{R})$. Let $M_0 := \|u\|_{L^\infty(\mathbb{R})} < \infty$. Because $G$ is a polynomial, $F(u) := (r - 1) u + G(u)$ satisfies

$$\|F(u)\|_{L^\infty(\mathbb{R})} \le C_0(M_0, r, p) < \infty,$$

and the ODE immediately gives

$$\|u''''\|_{L^\infty(\mathbb{R})} \le 2 \|u''\|_{L^\infty(\mathbb{R})} + C_0.$$

By the Landau-Kolmogorov interpolation inequality on $\mathbb{R}$ (equivalently, local Ehrling interpolation applied uniformly over unit intervals $[x - 1, x + 1]$ and taking the supremum over $x \in \mathbb{R}$), there exist universal constants $C_{4,j} > 0$ ($j = 1, 2, 3$) such that for every $u \in W^{4,\infty}$ on a half-line or whole line,

$$\|u^{(j)}\|_{L^\infty} \le C_{4,j} \|u\|_{L^\infty}^{1 - j/4} \|u''''\|_{L^\infty}^{j/4}.$$

(To avoid assuming $\|u''''\|_{L^\infty} < \infty$ a priori, apply the local Ehrling inequality on each interval $I_x = [x - 1, x + 1]$ where $u \in C^\infty(I_x)$: for any $\varepsilon > 0$ there is $K_\varepsilon > 0$ independent of $x$ such that $\|u''\|_{L^\infty(I_x)} \le \varepsilon \|u''''\|_{L^\infty(I_x)} + K_\varepsilon \|u\|_{L^\infty(I_x)}$.) Substituting the ODE bound on $I_x$ gives

$$\|u''''\|_{L^\infty(I_x)} \le 2 \varepsilon \|u''''\|_{L^\infty(I_x)} + 2 K_\varepsilon M_0 + C_0.$$

Choosing $\varepsilon = 1/4$ absorbs the first term into the left-hand side:

$$\|u''''\|_{L^\infty(I_x)} \le 4 K_{1/4} M_0 + 2 C_0.$$

Since the right-hand side is independent of $x \in \mathbb{R}$, taking the supremum over $x \in \mathbb{R}$ yields $\|u''''\|_{L^\infty(\mathbb{R})} < \infty$. Applying the Landau-Kolmogorov inequality for $j = 1, 2, 3$ then gives $\|u^{(j)}\|_{L^\infty(\mathbb{R})} < \infty$ for all $j \in \{0, 1, 2, 3, 4\}$, so $u \in W^{4,\infty}(\mathbb{R})$ and $X(\mathbb{R})$ is bounded in $\mathbb{R}^4$. $\square$

### Lemma B (Coercive Auxiliary Dissipation Implies $X(x) \to 0$ and $u \equiv 0$)

**Statement.** Fix $r \in \mathbb{R}$ and suppose there exist a polynomial $V : \mathbb{R}^4 \to \mathbb{R}$ with $V(0) = 0$ and a constant $s > 0$ such that

$$\mathcal{L}_r(V)(X) - s u^2 = \sum_{k} z_k(X)^T Q_k z_k(X)$$

for monomial vectors $z_k(X)$ and positive-definite symmetric matrices $Q_k$. Then every bounded steady state $u \in L^\infty(\mathbb{R})$ satisfies $u \equiv 0$.

**Proof.** Let $u \in L^\infty(\mathbb{R})$ solve the steady ODE. By Lemma A, $u \in W^{4,\infty}(\mathbb{R})$, so $X(x)$ stays in a compact set $K \subset \mathbb{R}^4$ for all $x \in \mathbb{R}$. By continuity of the polynomial $V$, there exists $M_V := \sup_{X \in K} |V(X)| < \infty$.

Along the solution $X(x)$, the SOS identity implies

$$\frac{d}{dx} V(X(x)) = \mathcal{L}_r(V)(X(x)) \ge s u(x)^2 \ge 0 \qquad \forall x \in \mathbb{R}.$$

Integrating over $[-T, T]$ for any $T > 0$ gives

$$s \int_{-T}^{T} u(x)^2 \, dx \le V(X(T)) - V(X(-T)) \le 2 M_V.$$

Taking $T \to \infty$ shows $u \in L^2(\mathbb{R})$ with $\int_{-\infty}^{\infty} u(x)^2 \, dx \le 2 M_V / s < \infty$. Furthermore,

$$\left| \frac{d}{dx} \bigl(u(x)^2\bigr) \right| = 2 |u(x)| |u'(x)| \le 2 \|u\|_{L^\infty(\mathbb{R})} \|u'\|_{L^\infty(\mathbb{R})} < \infty,$$

so $x \mapsto u(x)^2$ is globally Lipschitz (hence uniformly continuous) and integrable on $\mathbb{R}$. By Barbalat's lemma, $\lim_{|x| \to \infty} u(x)^2 = 0$, hence $\lim_{|x| \to \infty} u(x) = 0$.

Next, apply the Landau-Kolmogorov interpolation inequality on the half-lines $I_R^+ = [R, \infty)$ and $I_R^- = (-\infty, -R]$ for $j = 1, 2, 3$:

$$\|u^{(j)}\|_{L^\infty(I_R^\pm)} \le C_{4,j} \|u\|_{L^\infty(I_R^\pm)}^{1 - j/4} \|u''''\|_{L^\infty(I_R^\pm)}^{j/4} \le C_{4,j} \|u\|_{L^\infty(I_R^\pm)}^{1 - j/4} \|u''''\|_{L^\infty(\mathbb{R})}^{j/4}.$$

Because $\|u''''\|_{L^\infty(\mathbb{R})} < \infty$ (Lemma A) and $\|u\|_{L^\infty(I_R^\pm)} \to 0$ as $R \to \infty$, we obtain $u^{(j)}(x) \to 0$ as $|x| \to \infty$ for $j = 1, 2, 3$. Hence $X(x) \to 0$ in $\mathbb{R}^4$ as $|x| \to \infty$.

By continuity of $V$ and $V(0) = 0$, it follows that $\lim_{x \to \pm\infty} V(X(x)) = 0$. Passing to the limit $T \to \infty$ in the integral inequality yields

$$0 \le s \int_{-\infty}^{\infty} u(x)^2 \, dx \le \lim_{T \to \infty} \bigl(V(X(T)) - V(X(-T))\bigr) = 0.$$

Since $s > 0$ and $u$ is continuous, $u(x) = 0$ for all $x \in \mathbb{R}$. $\square$

### Covering the Entire Half-Line $(-\infty, r_{\text{cert}}]$

1. **Affine convex combination across subintervals:** For any fixed polynomial $V$ and constant $s > 0$, the expression $\mathcal{L}_r(V)(X) - s u^2$ is **affine in $r$**. Therefore, if $\mathcal{L}_{r_{\text{lo}}}(V) - s u^2$ and $\mathcal{L}_{r_{\text{hi}}}(V) - s u^2$ both admit strictly positive-definite SOS Gram decompositions, then for every $r = (1 - \theta) r_{\text{lo}} + \theta r_{\text{hi}}$ with $\theta \in [0, 1]$, the convex combination of the two endpoint Gram decompositions certifies $\mathcal{L}_r(V) - s u^2 \ge 0$ on the entire closed interval $[r_{\text{lo}}, r_{\text{hi}}]$.
2. **Exact hand identity for $r < -p^2/4$:** Setting $V_{\text{elem}}(X) := -(u u''' - u' u'')$ gives
   $$\mathcal{L}_r(V_{\text{elem}})(X) = (u'' + u)^2 + \left(-r - \frac{p^2}{4}\right) u^2 + R(u),$$
   where $R(u) = u^2 (u^2 - b/2)^2 \ge 0$ for `SH35` and $R(u) = u^2 (u - \nu/2)^2 \ge 0$ for `SH23`. Hence Lemma B rules out all nonzero bounded steady states for every $r < -p^2/4$.
3. **Contiguous finite cover:** In every case, the certified subintervals $[r_{\text{lo}}^{(i)}, r_{\text{hi}}^{(i)}]$ start strictly below $-p^2/4$, overlap or touch ($r_{\text{lo}}^{(i)} \le r_{\text{hi}}^{(i-1)}$), and reach $r_{\text{cert}}$, covering the entire half-line $(-\infty, r_{\text{cert}}]$ without gaps.
4. **Global asymptotic stability on $\mathbb{T}_L$:** On any periodic torus $\mathbb{T}_L$, the Swift-Hohenberg PDE is an $L^2$ gradient flow of the coercive Lyapunov functional
   $$\mathcal{E}_r[u] = \int_0^L \left[\frac{1}{2} \bigl((1 + \partial_{xx}) u\bigr)^2 - \frac{r}{2} u^2 - \tilde{G}(u)\right] dx, \qquad \tilde{G}'(u) = G(u),$$
   with compact semiflow in $H^2_{\text{per}}(\mathbb{T}_L)$. Every $\omega$-limit set is nonempty, compact, connected, and consists exclusively of steady states. Since $u \equiv 0$ is the unique bounded steady state on $\mathbb{R}$ (hence on $\mathbb{T}_L$ for every $L > 0$), $\omega(u_0) = \{0\}$ for every initial datum $u_0$.

### Validated Existence via Exact-Rational Newton-Kantorovich (Radii Polynomial)

To enclose the threshold from above without fold degeneracy, we fix the spatial wavenumber $k > 0$ and the first cosine mode $c_1 \ne 0$, and solve for the parameter $r$ alongside the remaining even cosine Fourier coefficients $c_0, c_2, c_3, \dots$ of $u(x) = c_0 + 2 \sum_{n \ge 1} c_n \cos(n k x)$ in the weighted Banach space $X = \mathbb{R} \times \mathbb{R} \times \ell^1_{\ge 2}$ (with slot 1 storing $r$ and weights $w_X = (1, 1, 2, 2, \dots)$).

Given an exact rational approximate solution $\bar{x} = (\bar{c}_0, \bar{r}, \bar{c}_2, \dots, \bar{c}_K, 0, \dots)$ and an exact dyadic finite-dimensional approximate inverse $A$ of $DF(\bar{x})$ on modes $0 \le n \le M$ (extended diagonally by $\lambda_n^{-1} = ((1 - k^2 n^2)^2 - \bar{r})^{-1}$ for $n > M$), exact rational arithmetic computes rigorous upper bounds:

- $Y = \|A F(\bar{x})\|_X$ (exact, as $F_n(\bar{x}) = 0$ for $n > M$),
- $Z_1 \ge \|I - A DF(\bar{x})\|_{\mathcal{B}(X)}$ (finite columns plus analytic tail bound $\|G'(\bar{c})\|_{\ell^1} / \lambda_{M+1}$),
- $Z_2 \ge \|A\|_{\mathcal{B}(\ell^1, X)} \sup_{\|x - \bar{x}\|_X \le \rho} \|D^2 F(x)\|$.

Whenever $Y + Z_1 \rho + Z_2 \rho^2 < \rho$ and $Z_1 + Z_2 \rho < 1$, the Banach fixed-point theorem guarantees a unique true zero $x^* \in \overline{B}_X(\bar{x}, \rho)$ with $r^* \in [\bar{r} - \rho, \bar{r} + \rho]$, $\rho = 2^{-60} \approx 8.67 \times 10^{-19}$. Because $c_1 \ne 0$ is fixed, the solution is strictly nonconstant, and by elliptic regularity of the 1D fourth-order ODE it is $C^\infty$.

---

## 3. Independent Pure-Stdlib Verification Summary

Two completely independent, zero-dependency Python standard-library verifiers live in `verification/`:

1. `verification/verify.py`: verifies all polynomial identities in exact `fractions.Fraction`, verifies strict positive definiteness of every Gram block via **exact fraction-free Bareiss/Sylvester leading principal minors**, checks the Newton-Kantorovich contraction in exact rationals, checks the positive $L^2$ energy growth witness, and executes 25 built-in negative controls (`--selftest`, 5 per case).
2. `verification/clean_verify.py`: written independently from scratch; verifies all polynomial identities in exact `fractions.Fraction`, verifies strict positive definiteness of every Gram block via **exact rational $LDL^T$ factorization** (reporting the minimum diagonal pivot across all 552 blocks), checks the Newton-Kantorovich contraction with 120-bit exact rational upper rounding, performs an independent **70-digit `decimal.Decimal` off-grid PDE residual check** at 200 fresh random spatial points per case (residuals at most $2.6 \times 10^{-15}$ for `SH35` and $2.2 \times 10^{-25}$ for `SH23`), checks the positive $L^2$ growth witness, and executes **12 hostile negative controls** (6 distinct adversarial corruptions on both `SH35_b2` and `SH23_nu1p6`).

Both verifiers pass 100% under bare `/usr/bin/python3` with zero third-party packages.

---

## 4. Literature Context and References

1. **D. Goluskin and G. Fantuzzi** (2019), *Bounds on mean energy in the Kuramoto-Sivashinsky equation computed using semidefinite programming*, Nonlinearity 32(5), 1705-1730 (`arXiv:1802.08240`). Pioneered SDP/SOS auxiliary-functional bounds for fourth-order dissipative PDEs.
2. **A. Chernyavsky, J. J. Bramburger, G. Fantuzzi, and D. Goluskin** (2023), *Convex relaxations of integral variational problems: pointwise dual relaxation and sum-of-squares optimization*, SIAM J. Optim. 33(1), 481-512. Develops SOS dual relaxations for variational and differential-equation bounds.
3. **G. Fantuzzi and F. Fuentes** (2024), SOS auxiliary-functional methods for global stability and nonlinear bounds in partial differential equations.
4. **J. Parker** (2024), *Finding and ruling out periodic orbits with sum-of-squares programming*, `arXiv:2401.10649`. Closest methodological precursor for SOS auxiliary functions ruling out bounded orbits in nonlinear ODEs.
5. **L. A. Peletier and W. C. Troy** (2001), *Spatial Patterns: Higher Order Models in Physics and Mechanics*, Birkhauser. Classical monograph on fourth-order spatial ODEs, including Swift-Hohenberg and fifth-order Kawahara travelling waves.
6. **J. Burke and E. Knobloch** (2006), *Localized states in the generalized Swift-Hohenberg equation*, Phys. Rev. E 73, 056211; and **J. Burke and E. Knobloch** (2007), *Homoclinic snaking: structure and stability*, Chaos 17, 037102. Foundational bifurcation and snaking analysis of `SH23` and `SH35`.
7. **M. Czwornog and D. Wilczak** (2024), computer-assisted existence proofs for fourth-order Swift-Hohenberg-type equations (`arXiv:2409.03036`).
8. **M. Beck, J. Jaquette, and K. Pieper** (2025), computer-assisted analysis of coherent structures in Swift-Hohenberg equations (`arXiv:2510.24417`).
9. **M. Blanco and J.-P. Lessard**, validated existence and bifurcation proofs for Swift-Hohenberg pattern states (`arXiv:2608.15613`).
10. **M. Blanco**, computer-assisted continuation and validation of Swift-Hohenberg solutions (`arXiv:2612.26646`).
11. **L. C. F. Ferreira and E. Moreira dos Santos** (2014), hand-constructed auxiliary functions for fourth-order equations $u'''' + k u'' + f(u) = 0$ (`arXiv:1408.3436`).

---

## 5. Scope and Limitations

- The numerical fold locations themselves are straightforward to approximate; the contribution here is the **exact-rational proof of whole-line nonexistence** right up to within $10^{-7}$ to $10^{-6}$ of a simultaneously validated periodic steady state, strictly surpassing every $L^2$ energy-stability bound.
- Nothing is proved inside the remaining $10^{-7}$ to $10^{-6}$ gap, nor is it proved that the first bounded steady state to appear is uniquely the validated periodic fold.
- Results are established for five parameter values in one spatial dimension; no higher-dimensional claim is made.
- The column "Best pure $L^2$ energy bound (numerical)" is a floating-point benchmark; the rigorous claim that all $L^2$ energy-stability methods fail at $r = r_{\text{cert}}$ is proved in exact rational arithmetic via `trial_*.json`.
