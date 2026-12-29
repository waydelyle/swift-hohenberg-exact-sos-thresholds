# Exact-Rational Two-Sided Certified Thresholds for 1D Swift-Hohenberg Equations (SH35 and SH23)

Exact-rational sum-of-squares (SOS) nonexistence certificates, exact-rational Newton-Kantorovich existence proofs, exact $L^2$ energy-method counterexamples, and zero-dependency Python standard-library verifiers enclosing the subcritical pattern-onset and global stability thresholds of the one-dimensional Swift-Hohenberg equations:

$$u_t = r u - (1 + \partial_{xx})^2 u + G(u), \qquad G(u) = \begin{cases} b u^3 - u^5 & (\text{SH35}), \\ \nu u^2 - u^3 & (\text{SH23}). \end{cases}$$

![Two-sided certified thresholds for 1D Swift-Hohenberg equations](figures/threshold_certificates.png)

## Summary of Certified Thresholds

Every number in the certified columns below is verified in **100% pure Python standard-library exact rational arithmetic (`fractions.Fraction`)** plus **70-digit `decimal.Decimal`** off-grid checks, across **99 affine $r$-subintervals** and **552 strictly positive-definite Gram blocks** with **0 monomial residuals**.

| Case | Elementary bound $-p^2/4$ | Best pure $L^2$ energy (numerical) | Certified nonexistence $r \le r_{\text{cert}}$ | Proved periodic state $r_{\text{exist}} = \bar{r} \pm 2^{-60}$ | Gap | Intervals / Gram blocks | Min $LDL^T$ pivot | $L^2$ growth at $r_{\text{cert}}$ |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| `SH35`, $b = 2$ | $-1.00$ | $-0.900480$ | **$-0.8990127097$** | $-0.8990126096536174 \pm 8.67 \times 10^{-19}$ | $1.00 \times 10^{-7}$ | 21 / 168 | $2.46 \times 10^{-5}$ | $+8.840 \times 10^{-4}$ |
| `SH35`, $b = 3$ | $-2.25$ | $-2.027445$ | **$-2.0200018249$** | $-2.0200008248989461 \pm 8.67 \times 10^{-19}$ | $1.00 \times 10^{-6}$ | 18 / 144 | $2.51 \times 10^{-4}$ | $+6.763 \times 10^{-3}$ |
| `SH23`, $\nu = 1.6$ | $-0.64$ | $-0.252148$ | **$-0.2431911799$** | $-0.2431910798956706 \pm 8.67 \times 10^{-19}$ | $1.00 \times 10^{-7}$ | 22 / 88 | $1.09 \times 10^{-5}$ | $+2.051 \times 10^{-3}$ |
| `SH23`, $\nu = 1.8$ | $-0.81$ | $-0.383424$ | **$-0.3746116215$** | $-0.3746106214528672 \pm 8.67 \times 10^{-19}$ | $1.00 \times 10^{-6}$ | 19 / 76 | $2.40 \times 10^{-3}$ | $+2.665 \times 10^{-3}$ |
| `SH23`, $\nu = 2.0$ | $-1.00$ | $-0.538819$ | **$-0.5300348757$** | $-0.5300338757088465 \pm 8.67 \times 10^{-19}$ | $1.00 \times 10^{-6}$ | 19 / 76 | $1.73 \times 10^{-3}$ | $+3.370 \times 10^{-3}$ |

## What Is Proved

For each of the five cases:

1. **Whole-line nonexistence ($r \le r_{\text{cert}}$) and global stability:** No nonzero bounded steady state $u \in L^\infty(\mathbb{R})$ exists (ruling out periodic, localized, front, quasiperiodic, and chaotic profiles of any wavelength). By the gradient-flow structure and compactness of the PDE semiflow, every trajectory on every periodic torus $\mathbb{T}_L$ satisfies $\omega(u_0) = \{0\}$.
2. **Dispersive Kawahara solitary-wave corollary:** Travelling waves $u(x - c t)$ decaying to $0$ at infinity for the fifth-order dispersive Kawahara equation $u_t + \partial_x(u_{xxxx} + 2 u_{xx} - G(u)) = 0$ obey the same steady fourth-order ODE with $c = r - 1$. Consequently, no nonzero decaying solitary wave exists for any wave speed $c \le r_{\text{cert}} - 1$ (e.g., $c \le -1.8990127097$ for `SH35` at $b = 2$).
3. **Strict beating of all $L^2$ energy-stability bounds:** At $r = r_{\text{cert}}$, an explicit rational periodic trial profile satisfies $(1/2) \frac{d}{dt} \langle u^2 \rangle > 0$, proving rigorously that no pure $L^2$ energy-decay method can reach $r_{\text{cert}}$.
4. **Validated two-sided existence ($r_{\text{exist}} = \bar{r} \pm 2^{-60}$):** An exact-rational Newton-Kantorovich / radii-polynomial contraction in weighted Fourier $\ell^1$ proves a smooth nonconstant periodic steady state within $10^{-7}$ to $10^{-6}$ above $r_{\text{cert}}$.

## Key Analytic Lemmas

Writing $X(x) = (u(x), u'(x), u''(x), u'''(x))$ for solutions of $u'''' = -2 u'' + (r - 1) u + G(u)$, the passage from the exact-rational polynomial SOS identity $\mathcal{L}_r(V)(X) - s u^2 = \sum_k z_k(X)^T Q_k z_k(X)$ (with $V(0) = 0$, $s > 0$, and $Q_k \succ 0$) to whole-line nonexistence relies on two standard analytic lemmas (full proofs in [paper/summary.md](paper/summary.md)):

- **Lemma A ($u \in L^\infty(\mathbb{R}) \implies u \in W^{4,\infty}(\mathbb{R})$):** Applying local Ehrling / Landau-Kolmogorov interpolation on every unit interval $I_x = [x - 1, x + 1]$ gives $\|u''\|_{L^\infty(I_x)} \le \varepsilon \|u''''\|_{L^\infty(I_x)} + K_\varepsilon \|u\|_{L^\infty(I_x)}$. Combining with the ODE bound $\|u''''\|_{L^\infty(I_x)} \le 2 \|u''\|_{L^\infty(I_x)} + C_0$ at $\varepsilon = 1/4$ bounds $\|u''''\|_{L^\infty(\mathbb{R})}$ uniformly in $x$, and Landau-Kolmogorov interpolation $\|u^{(j)}\|_{L^\infty} \le C_{4,j} \|u\|_{L^\infty}^{1-j/4} \|u''''\|_{L^\infty}^{j/4}$ ($j = 1, 2, 3$) yields $u \in W^{4,\infty}(\mathbb{R})$.
- **Lemma B ($V(X)' \ge s u^2$ with bounded $X \implies u \equiv 0$):** Boundedness of $X(\mathbb{R})$ (Lemma A) bounds $|V(X(x))| \le M_V$, so integrating $V(X)' \ge s u^2$ over $[-T, T]$ yields $u \in L^2(\mathbb{R})$. Because $(u^2)' = 2 u u'$ is uniformly bounded, Barbalat's lemma gives $u(x) \to 0$ as $|x| \to \infty$. Applying Landau-Kolmogorov interpolation on the half-lines $[R, \infty)$ and $(-\infty, -R]$ drives $u'(x), u''(x), u'''(x) \to 0$, so $X(x) \to 0$ and $V(X(x)) \to V(0) = 0$ as $|x| \to \infty$. Letting $T \to \infty$ in $s \int_{-T}^T u^2 \, dx \le V(X(T)) - V(X(-T))$ forces $\int_{\mathbb{R}} u^2 \, dx = 0$, hence $u \equiv 0$.

## Quick Start: Zero-Dependency Exact Verification

Requires only Python 3 standard library (zero external packages):

```bash
# Primary verifier (exact Fraction identities + exact Bareiss/Sylvester PD + 25 negative controls)
python3 verification/verify.py --selftest

# Independent clean-room verifier (exact Fraction identities + exact LDL^T PD + 70-digit Decimal + 12 hostile negative controls)
python3 verification/clean_verify.py

# Verify file integrity checksums
shasum -a 256 -c SHA256SUMS
```

To regenerate the overview figure (optional; requires `numpy` and `matplotlib`):

```bash
python3 figures/make_figure.py
```

## Repository Structure

```text
.
├── README.md                              # Overview, certified table, lemmas, and quick start
├── LICENSE                                # MIT License
├── .zenodo.json                           # Zenodo dataset metadata
├── SHA256SUMS                             # SHA-256 integrity manifest for all tracked files
├── paper/
│   └── summary.md                         # Full mathematical note, explicit lemmas, and references
├── certificates/
│   ├── cert_{SH35_b2,SH35_b3,SH23_nu1p6,SH23_nu1p8,SH23_nu2}.json   # Exact SOS nonexistence covers
│   ├── exist_{SH35_b2,SH35_b3,SH23_nu1p6,SH23_nu1p8,SH23_nu2}.json  # Exact NK periodic existence CAPs
│   └── trial_{SH35_b2,SH35_b3,SH23_nu1p6,SH23_nu1p8,SH23_nu2}.json  # Exact L^2 energy growth witnesses
├── verification/
│   ├── verify.py                          # Standalone pure-stdlib verifier (Bareiss/Sylvester PD)
│   └── clean_verify.py                    # Independent pure-stdlib verifier (LDL^T + 70-digit Decimal)
└── figures/
    ├── threshold_certificates.png         # Publication overview figure
    └── make_figure.py                     # Reproducible figure script
```

## Selected References

- D. Goluskin and G. Fantuzzi (2019), *Bounds on mean energy in the Kuramoto-Sivashinsky equation computed using semidefinite programming*, Nonlinearity 32(5), 1705-1730 (`arXiv:1802.08240`).
- A. Chernyavsky, J. J. Bramburger, G. Fantuzzi, and D. Goluskin (2023), *Convex relaxations of integral variational problems: pointwise dual relaxation and sum-of-squares optimization*, SIAM J. Optim. 33(1), 481-512.
- G. Fantuzzi and F. Fuentes (2024), sum-of-squares auxiliary-functional methods for global stability in PDEs.
- J. Parker (2024), *Finding and ruling out periodic orbits with sum-of-squares programming* (`arXiv:2401.10649`).
- L. A. Peletier and W. C. Troy (2001), *Spatial Patterns: Higher Order Models in Physics and Mechanics*, Birkhauser.
- J. Burke and E. Knobloch (2006), Phys. Rev. E 73, 056211; (2007), Chaos 17, 037102.
- M. Czwornog and D. Wilczak (2024), `arXiv:2409.03036`.
- M. Beck, J. Jaquette, and K. Pieper (2025), `arXiv:2510.24417`.
- M. Blanco and J.-P. Lessard, `arXiv:2608.15613`.
- M. Blanco, `arXiv:2612.26646`.

## License

Released under the [MIT License](LICENSE).
