# PC-90425: Persistence of the Radial-Orbit Instability of Generalized Polytropes All the Way to Isotropy

## Problem Addressed

This package resolves the linear stability problem **PC-90425** for the three-dimensional gravitational Vlasov--Poisson steady states
$$f_0(x,v) = C(s)\, L^{-s} (-E)_+, \qquad q = 1, \quad 0 < s < 1,$$
with $E = \frac{1}{2}|v|^2 + U_0(|x|)$ and $L = |x \times v|$, asking whether exponentially growing modes persist all the way to isotropy ($s \downarrow 0$) or stabilize below a positive critical threshold $s_c > 0$, determining the exact $s \downarrow 0$ growth-rate asymptotics, and resolving the function-space well-posedness caveat.

## Main Results

1. **Sharp Functional-Space Well-Posedness Dichotomy (Theorem 1.1).**
   Across the weighted Hilbert scale $Y_a = L^2(\Omega, W^{-1} L^a\,\mathrm{d}x\,\mathrm{d}v)$ ($W = |\partial_E f_0|$):
   - For $0 \le a \le s$ (including the unweighted Antonov space $X = Y_0$), no non-zero exponentially growing mode exists for any $s \in (0, 1)$, even distributionally ($s_c = 1$ in $X = Y_0$), while radial perturbations in $X_{\mathrm{rad}}$ are uniformly Lyapunov-stable.
   - For $s < a < 2 - s$, the linearized Vlasov--Poisson operator $\mathcal{L}_a = -\mathcal{T} + \mathcal{K}$ generates a strongly continuous group $G_a(t)$ on $Y_a$ whose eigenvalues with $\operatorname{Re}\lambda > 0$ are rigorously equivalent to both distributional $L^1(\Omega)$ eigenmodes with $U_{\hat g} \in \dot H^1(\mathbb{R}^3)$ and zeros $1 \in \sigma(K_{s,\ell}(\lambda))$ of the exact action-angle dispersion relation.

2. **Persistence All the Way to Isotropy (Theorem 1.2).**
   On the canonical well-posed scale $Y_a$ ($s < a < 2 - s$) and equivalently for the exact action-angle dispersion relation, the radial-orbit instability persists for every $s \in (0, 1)$ ($s_c = 0$): the quadrupole sector $\ell = 2$ has infinitely many real growing modes $\lambda_1(s) \ge \lambda_2(s) \ge \dots > 0$ with $\lambda_n(s) \to 0$, and smooth compactly supported perturbations $g_0 \in C_c^\infty(\Omega) \subset X \cap Y_a$ generate exponentially growing gravitational fields under $G_a(t)$.

3. **Certified Explicit $\ell = 2$ Growing Modes at Finite $s$ (Theorem 1.3; Check 1 and Check 4).**
   Strictly outward-rounded interval arithmetic certifies explicit real $\ell = 2$ growing modes at five anisotropy milestones:
   - $s = 2/3$: $\lambda_* \in (10^{-5},\, 0.431819)$, ratio $\ge 45.9166$
   - $s = 1/3$: $\lambda_* \in (10^{-6},\, 0.182079)$, ratio $\ge 4.6375$
   - $s = 0.15$: $\lambda_* \in (10^{-8},\, 0.095292)$, ratio $\ge 1.8739$
   - $s = 0.10$: $\lambda_* \in (10^{-10},\, 0.067933)$, ratio $\ge 1.8085$
   - $s = 0.05$: $\lambda_* \in (10^{-18},\, 0.036761)$, ratio $\ge 2.5792$

4. **Sharp $s \downarrow 0$ Exponential Law, Complex Exclusion, $\ell = 2$ Uniqueness, and Slow-Mode Separation (Theorem 1.4; Check 2 and Check 3).**
   - Along the real axis and in every proper sector $|\arg\lambda| \le \theta_0 < \pi/2$ across all harmonic degrees $\ell \ge 0$,
     $$\gamma_{\mathrm{real}}(s) = \gamma_{\theta_0}(s) = \exp\!\left(-\frac{c_* + o(1)}{s}\right), \qquad c_* = \ln\!\left(1 + \frac{1}{\Lambda_2}\right).$$
     No growing mode exists for $\ell = 0$ (any $s \in (0,1)$); no real or sectoral growing mode exists for $\ell = 1$ or odd $\ell \ge 3$ for small $s > 0$; across the full right half-plane $\operatorname{Re}\lambda > 0$, every complex growing mode ($\ell \ge 1$) satisfies $\operatorname{Re}\lambda = O(s^{1/3})$ globally, $O_R(\sqrt{s})$ on $|\operatorname{Im}\lambda| \le R$, and $O_{\theta_0}(s)$ in $|\arg\lambda| \le \theta_0 < \pi/2$.
   - In $\ell = 2$, the entire low-frequency right half-annulus $\operatorname{Re}\lambda > 0$, $e^{-d/s} \le |\lambda| \le d_0/\sqrt{2}$ ($d < c_*$) is unconditionally excluded for small $s > 0$ with no restriction on $\arg\lambda \in (-\pi/2, \pi/2)$.
   - Machine-certified enclosures establish $\ell = 2$ uniqueness, two-sided bounds on $\Lambda_2$ and $c_*$, and strict separation from the slow-mode approximation:
     - $\Lambda_4 \le 3.792720$, $\Lambda_{\ge 6} \le 2.655028$
     - $\Lambda_2 \in [4.129276,\, 5.870663]$, $c_* \in [0.157293,\, 0.216862]$
     - $\Lambda_2^{\mathrm{slow}} \in [3.477095,\, 4.025128]$, $c_*^{\mathrm{slow}} \in [0.221894,\, 0.252777]$
     - $\Lambda_2 \ge 4.129276 > 3.792720 \ge \Lambda_4 > 2.655028 \ge \Lambda_{\ge 6}$
     - $c_*^{\mathrm{slow}} \ge 0.221894 > 0.216862 \ge c_*$ (exceeds $c_*$ by at least $2.32\%$).

## Scope Note

The tangential high-frequency complex regime $\operatorname{Re}\lambda = \alpha \downarrow 0$ with $|\operatorname{Im}\lambda| \ge d_0/\sqrt{2}$ ($\alpha / |\operatorname{Im}\lambda| \to 0$) is not excluded unconditionally; ruling out complex modes there as $s \downarrow 0$ is equivalent to ruling out embedded neutral oscillatory non-radial modes of the isotropic $q = 1$ polytrope (Remark 1.5).

## Files

- `PC90425.tex`: Complete LaTeX source of the proof and computer-assisted certification methodology.
- `PC90425.pdf`: Compiled 26-page PDF (`pdflatex`, 3 passes, zero warnings and zero bad boxes).
- `check.py`: Self-contained, zero-dependency Python 3 verification script using strictly outward-rounded IEEE-754 interval arithmetic (`math.nextafter`), pure-Taylor certified transcendentals, 34-digit directed-rounding `Decimal` constants, and exact rational checks over `fractions.Fraction`.
- `checks.txt`: Deterministic verification output reproduced identically on CPython 3.9 and CPython 3.12+.
- `SHA256SUMS`: SHA-256 checksums for all deliverable files.

## Offline Reproduction

Verify file integrity, reproduce the deterministic verification log byte-for-byte, and optionally recompile the paper:

```bash
shasum -a 256 -c SHA256SUMS
python3 -B -W error check.py | diff -u checks.txt -
pdflatex -interaction=nonstopmode -halt-on-error PC90425.tex
pdflatex -interaction=nonstopmode -halt-on-error PC90425.tex
pdflatex -interaction=nonstopmode -halt-on-error PC90425.tex
```
