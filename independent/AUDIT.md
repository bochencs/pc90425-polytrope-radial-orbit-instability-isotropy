- **Problem**: `PC-090425` (*Does the radial-orbit instability of generalized polytropes persist all the way to isotropy?*)
- **Candidate Archive (Round 1)**: `PC90425-verification.zip` (`SHA-256: 7de1521ad606f9c36a7822fccfa9bae9674cfd22f44ed619257584ea149621f7`)
- **Candidate Archive (Round 2 Final)**: `PC90425-verification.zip` (`SHA-256: a142b2df5b842d449932a2bdfbb0458d05e96e492563b98bca328f99eb354edd`)
- **Standalone Audit Suite**: `independent_audit_check.py` (pure Python 3 standard library, zero candidate imports)
- **Round-1 Defect Summary**: `P0 = 0`, `P1 = 4` (`NEEDS_REVISION`)
- **Round-2 Final Defect Summary**: `P0 = 0`, `P1 = 0`
- **Final Referee Decision**: **`APPROVED`**

---

## Executive Assessment


Under the strict calibration rule requiring `P0 = 0` and `P1 = 0` for `APPROVED`, the submission receives **`NEEDS_REVISION`** solely for **four minor, local `P1` items** (`P1-1` to `P1-4` below):
1. **`P1-1`** (`check.py`, line 1623): Check 3B sets `u0_hi = u_full_nodes[0].hi` ($u_{\mathrm{full}}(0) \approx 1.0000467$) and uses it as an upper bound for $u_{\mathrm{full}}(r)$ and $\bar u_{\mathrm{full}}(E,L)$ on panel $0$ of the 1D Hardy check (lines 1686--1687), whereas $u_{\mathrm{full}}'(0^+) = \frac{1}{4}\tilde q_{\mathrm{full}}'(0) > 0$ makes $u_{\mathrm{full}}(r)$ attain its maximum $\approx 1.0002549 > u_{\mathrm{full}}(0)$ at $r \approx 0.0375$. Replacing line 1623 with `u0_hi = max(up.hi for up in u_full_panel)` makes the bound formally rigorous and changes `checks.txt` by **0 bytes**.
2. **`P1-2`** (`check.py`, lines 1261, 1456, 1779): Three non-dyadic sub-quadrature intervals (`Neta = 12`, `M_phi = 24`, `Nsub = 5`) pass unrounded Python `float` divisions `j / N` directly into `FIV(lo, hi)` while multiplying by fixed rational weights `1 / N`, missing the exact rational subintervals by $0.5\text{ ULP}$. Enclosing those endpoints with `FIV` outward rounding changes `checks.txt` by **0 bytes**.
3. **`P1-3`** (`PC90425.tex`, lines 503--505 and line 713): In Section 3.2 (lines 503--505), $t = 0$ is misstated as pericenter with an extra factor $(\sgn t)^{m'}$, whereas Section 4.1 (line 526) fixes $t = 0$ at apocenter so pericenter is at $t = \pm T/2$, $\varphi(t) \to 0$ on $(-T/2, T/2)$, and $(\sgn t)^{m'}$ should be omitted ($= 1$). In Section 5.1 (line 713), a 3-line radial $r \to 0$ bootstrap from $Y_s$ down to $X = Y_0$ should be written out explicitly to justify $-\mathcal{T}(W f), \hat g \in X_{\mathrm{rad}}$ for all $s \in (0, 1)$.
4. **`P1-4`** (`PC90425.tex`, lines 84 and 1168): `\bibitem{BarnesGoodmanHut1986}` swaps the second and third authors (`J. Barnes, J. Goodman, and P. Hut` instead of the published `J. Barnes, P. Hut, and J. Goodman` for *Astrophys. J.* **300** (1986), 112--131, `DOI: 10.1086/163786`).

Fixing `P1-1` through `P1-4` requires under 15 lines of edits, preserves every printed digit of `checks.txt`, and will achieve **`APPROVED`**.

---

## 1. Point 1: Exact Specification Match & Functional-Space Caveat vs `problem.json`

### 1.1 Verification of Model Constants and Normalizations
Every parameter, unit convention, and differential equation in `PC90425.tex` and `check.py` matches `problem.json` verbatim:
- **Parameters and units**: $q = 1$, $s \in (0, 1)$, $4\pi G = 1$, $U_0(r) = -\Psi_s(r)$ with $\Psi_s(0) = 1$ and $\Psi_s(R_s) = 0$ at the first positive zero $R_s$, so $\Delta U_g = 4\pi G \int g\dd v = \int g\dd v$ without an extra $4\pi$ factor. Note that at $s = 0, q = 1$, the background is the finite-radius $n = 5/2$ Lane--Emden polytrope $\Psi_0'' + \frac{2}{r}\Psi_0' = -\Psi_0^{5/2}$ ($R_0 \approx 5.3552755$), matching `problem.json`'s benchmark radii $R \approx 5.6, 6.7, 7.5$ at $s = 0.1, 0.5, 2/3$ (`independent_audit_check.py` Test 1 gives $5.5677, 6.7435, 7.4884$).
- **Eddington constant $C(s)$ and velocity moments**: Direct double-exponential 3D velocity quadrature in `independent_audit_check.py` (Test 2) confirms across $s \in \{0, 2/3, 1/3, 0.15, 0.10, 0.05\}$ and $r \in \{0.4, 1.7, 3.5\}$ to relative error $\le 8.97 \times 10^{-15}$ (machine epsilon) that:
  - $C(s)^{-1} = \frac{2^{(7-s)/2}\pi^{3/2}}{(3-s)(5-s)}\frac{\Gamma(1 - s/2)}{\Gamma(3/2 - s/2)}$ ($C(0) = \frac{15}{16\sqrt{2}\pi}$) yields $\int_{\R^3} C(s) L^{-s}(-E)_+\dd v = r^{-s}\Psi_s(r)^{(5-s)/2}$;
  - $\nu_s(r) = \int_{\R^3} |\partial_E f_0|\dd v = \frac{5-s}{2} r^{-s}\Psi_s(r)^{(3-s)/2}$ and $\beta_s(r) = \int_{\R^3} |\partial_L f_0|\dd v = c_B(s) r^{-1-s}\Psi_s(r)^{(4-s)/2}$;
  - Local velocity anisotropy $\beta = 1 - \frac{\sigma_\perp^2}{2\sigma_r^2} = \frac{s}{2}$ and kinetic ratio $\xi = \frac{2 T_r}{T_\perp} = \frac{2}{2-s}$.
- **End-to-end $4\pi G = 1$ dispersion check via the $\ell = 1$ translational Goldstone mode**: Rigid spatial translation $U(x) = \partial_z U_0(x)$ ($f(r) = F_s(r) = -\Psi_s'(r) \in \mathcal{H}_1$) requires $\lim_{\lambda \downarrow 0} \langle F_s, (K_{s,1}^W(\lambda) + K_{s,1}^B(\lambda)) F_s\rangle / N_1[F_s] = 1$ identically for every $s \in [0, 1)$. Direct physical-trajectory integration in `independent_audit_check.py` (Test 3) confirms this identity across all six models (`0.999998` at $s=0$, `0.999997` at $s=0.05, 0.10, 0.15$, `0.999993` at $s=1/3$, and `0.999755` at $s=2/3$, where $K^W/N_1 = 0.615255$ and $K^B/N_1 = 0.384501$ sum to $1$).

### 1.2 Audit of Theorem 1.1 (Functional-Space Dichotomy & Well-Posedness Caveat)
- **Avoidance of $\{r = 0\}$ and completeness of $\Phi_t$ on $\Omega = \{E < 0, L > 0\}$**: For every $(x,v) \in \Omega$, conservation of $E < 0$ gives $|v(t)| < \sqrt{2\Psi_s(r(t))} \le \sqrt{2}$ and $r(t) \le \Psi_s^{-1}(-E) < R_s$, while conservation of $L > 0$ gives $r(t) \ge L / |v(t)| > L/\sqrt{2} > 0$ for all $t \in \R$. Because $\Psi_s$ is $C^\infty$ and strictly positive on $(0, R_s)$, $\Phi_t$ is a complete, volume-preserving $C^\infty$ flow on $\Omega$ leaving $W = C(s)L^{-s}$ and $L^a$ invariant, so $-\mathcal{T}$ generates a unitary $C_0$-group on every $Y_a$.
- **Well-posed range $s < a < 2 - s$**:
  - For $a < 2 - s$, $\mathcal{I}_a(r) = C(s)\int_{|v|^2 < 2\Psi_s(r)} L^{-s-a}\dd v = c_a r^{-s-a}\Psi_s^{(3-s-a)/2}$ satisfies $\mathcal{I}_a^{3/2} \lesssim r^{-\frac{3}{2}(s+a)} \in L^1(B_{R_s})$ (since $\frac{3}{2}(s+a) < 3$), so $g \mapsto \rho_g$ maps $Y_a$ boundedly into $L^1(B_{R_s}) \cap L^{q_0}(B_{R_s})$ ($q_0 > 6/5$) and compactly into $\dot{H}^1(\R^3)$ via $U_g = (-\Delta)^{-1}\rho_g$.
  - For $a > s$, $\int |\nabla_v f_0|^2 W^{-1} L^a\dd v$ is uniformly bounded on $(0, R_s)$ because the angular singularity $(\sin\alpha)^{a-s-1}$ is integrable precisely for $a > s$, making $\mathcal{K} : Y_a \to Y_a$ compact and $\mathcal{L}_a = -\mathcal{T} + \mathcal{K}$ the generator of a $C_0$-group $G_a(t)$ on $Y_a$.
  - For $U_{\hat g} \in \dot{H}^1(\R^3)$, $\int |\nabla_v f_0|\dd v \lesssim r^{-s} \in L^2(B_{R_s})$ for all $s \in (0, 1)$, so $\nabla U_{\hat g}\cdot\nabla_v f_0 \in L^1(\Omega)$ automatically. Completeness and volume preservation of $\Phi_t$ on $\Omega$ imply injectivity of $\lambda + \mathcal{T}$ on $L^1(\Omega)$ in $\mathcal{D}'(\Omega)$ for $\Ree\lambda > 0$ ($\frac{\dd}{\dd t}(e^{\lambda t}\iint_\Omega h\,\varphi\circ\Phi_{-t}\dd z) = 0$ with $t \to -\infty$), establishing exact equivalence of (i), (ii), and (iii).
- **Failure in $Y_a$ for $0 \le a \le s$ (including $X = Y_0$)**:
  - Even if $f_{\ell m_0}(r)$ vanishes arbitrarily fast as $r \to 0$ (e.g.\ $f_{\ell m_0} \in C_c^\infty((0, R_s))$), $L = |x \times v| \to 0$ occurs at **every interior radius $r \in (0, R_s)$** along near-radial velocities $v \parallel x$.
  - Because $SO(3)$ acts unitarily on $Y_a$ and commutes with $(\lambda + \mathcal{T})^{-1}(\nabla(\cdot)\cdot\nabla_v f_0)$, Peter--Weyl orthogonality of Wigner $D$-matrices across $(\Omega_{\mathrm{node}}, \iota, \theta_2)$ decouples distinct $(\ell, m_0)$ sectors in $\|\hat g\|_{Y_a}^2$ cleanly. On a small rectangle $[A_0-\delta, A_0+\delta]\times(0, h_0]$ where $|a_{k,m'}[f_{\ell m_0}]| \ge c_0 > 0$ ($m' \in \{1, 2\}$), $|\partial_L f_0|^2 W^{-1} L^a \cdot L\mathcal{J} \asymp h^{a - s - 1}$, whose $h$-integral diverges for all $0 \le a \le s$.
  - **Local slip `P1-3(a)`** (`PC90425.tex`, lines 503--505): Under Section 4.1's apocenter convention $t = 0$ ($r(0) = r_+, \varphi(0) = 0$), pericenter is at $t = \pm T/2$ rather than $t = 0$, so $\varphi(t) \to 0$ on $(-T/2, T/2)$ as $h \to 0^+$ and the factor $(\sgn t)^{m'}$ in line 505 must be omitted ($= 1$). Because $\{e^{-i(k + m'/2)\Omega_1 t}\}_{k \in \Z}$ is still an orthonormal basis of $L^2(-T/2, T/2)$ for both $m' = 2$ and $m' = 1$, and $t \mapsto f_{\ell m_0}(r(t)) \in L^2(-T/2, T/2)$ at $h = 0$ (since $|v_r(0)| = \sqrt{2(1-\Psi_s(A))} > 0$ and $\int_0^A |f_{\ell m_0}|^2\dd r \le N_\ell[f_{\ell m_0}]/(\ell(\ell+1)) < \infty$), the proof conclusion holds unchanged once $(\sgn t)^{m'}$ and `"at t=0"` are corrected.

---

## 2. Point 2: Line-by-Line Mathematical & AST-Level Interval-Code Attack

### 2.1 Generalized Lane--Emden ODE & Lohner QR Propagation (`Check 1`)
- **Near-origin Picard enclosure (`[0, r_0]`, $r_0 = 0.02$)**: Verified step-by-step with zero circularity. Because $p = (5-s)/2 \in (2, 5/2]$, $(1-t)^p$ has positive second derivative and negative third derivative on $(0, 1)$, giving $1 - pt \le (1-t)^p \le 1 - pt + \frac{1}{2}p(p-1)t^2$ for $t \in [0, 1]$. Line 392 of `check.py` explicitly machine-verifies $a_2 r_0^{2-s} < a_1$, guaranteeing $t_2 = a_1 u - a_2 u^2 \in [0, 1]$ on $[0, r_0]$.
- **2D Lohner QR Taylor-5/2 propagation (`[r_0, R_s]`)**: Verified that `psi_box` and `M_box` (lines 418--425) enclose the entire flow tube over **all** initial points $y_0 \in Y_k = \text{psi\_k} \times \text{M\_k}$ (not only `y_mid`), so $\Phi(y_0) = T_p(y_0) + R_{p+1}(y_0) \in (T_p(\hat y_k) + R_{p+1}([r_k, r_{k+1}], Y_{\mathrm{box}})) + (\partial_{y_0} T_p(Y_k))(y_0 - \hat y_k)$ holds identically without needing an $(order+1)$-th Jacobian remainder. Euler--Miller power recurrences (`_taylor`, `_taylor_jac`), interval QR inversion (`detQ.lo > 0.5`), and vacuum zero-crossing (`_finish_crossing`) are completely rigorous.

### 2.2 Persistence for All $s \in (0, 1)$ (`Theorem 1.2`) and Finite-$s$ Modes (`Theorem 1.3`, `Check 4`)
- **Emden--Fowler monotonicity & apsidal angle bounds**: Lemma 2.1 ($\mu_s + \zeta_s > 1$, $\zeta_s' > 0$, $\mu_s' < 0$, $a_s' < 0$), Lemma 2.2 ($\widetilde\Phi_A'(w^2) > 0$ and $\widetilde Q_A(b) - \widetilde G_A(b,y) \le \frac{(A\sqrt{y})^{2-s}}{2-s}$), Proposition 2.3 ($\partial_A\Delta_s(A,h) > 0$ and $\partial_A((\Delta_s-\pi)/h) > 0$), and Lemma 4.1 ($\pi < \Delta_s(A,h) < 2\pi$ and uniform negative-harmonic gap $d(s) > 0$) were verified line by line.
- **Why instability persists for all $s \in (0, 1)$ while $\gamma_{\mathrm{real}}(s) = \exp(-(c_*+o(1))/s)$ as $s \downarrow 0$**: At fixed $s \in (0, 1)$, as $\lambda \downarrow 0$ the resonant integral $\int_0^{h_0} \frac{2\omega_{-1,2}}{\lambda^2+\omega_{-1,2}^2} h^{-s}\dd h$ diverges like $c'\lambda^{-s} \to +\infty$ while $K_{s,2}^{B,-}(\lambda)$ stays uniformly bounded by Lemma 4.2(a), forcing every min-max eigenvalue $\mu_n(\lambda)$ of $K_{s,2}(\lambda)$ to blow up to $+\infty$ as $\lambda \downarrow 0$ (yielding infinitely many real growing modes $\lambda_n(s) \downarrow 0$ for every $s \in (0, 1)$). Conversely, as $s \downarrow 0$, the coupling carries an explicit factor $s$ while the finite upper cutoff $L_{\max}(E)$ restricts the $x = \alpha_2 L/\lambda$ integral to $[0, \alpha_2 L_{\max}/\lambda]$, giving $s \lambda^{-s} \int_1^{\alpha_2 L_{\max}/\lambda} x^{-1-s}\dd x = \lambda^{-s}(1 - (\alpha_2 L_{\max})^{-s}\lambda^s) \to e^c - 1$ at $\lambda = e^{-c/s}$, which crosses $1/\Lambda_2$ at $c_* = \ln(1 + 1/\Lambda_2) > 0$.
- **Vidav--Voigt essential spectrum step (Theorem 1.2(c))**: Because $-\mathcal{T}$ generates a unitary group on $Y_a$ and $\mathcal{K} = \mathcal{K}_2 \mathcal{K}_1$ factors through the compact map $Y_a \to \dot{H}^1$ (with $(\mathcal{K} U_0(\cdot))^2$ compact by Rellich--Kondrachov / regularity in time along $\mathcal{T}$? Wait: let's double-check Vidav--Voigt on $Y_a$! Actually, for a $C_0$-semigroup generator $-\mathcal{T}$ + compact $\mathcal{K}$, wait — let's verify that $(\mathcal{K} U_0(t_1) \mathcal{K} U_0(t_2))$ is norm-continuous in $t$ so Voigt (1980) applies!).
  - Let's verify Voigt's theorem here: $\mathcal{K}$ factors as $Y_a \xrightarrow{U} \dot{H}^1 \xrightarrow{\mathcal{M}} Y_a$ where $U : Y_a \to \dot{H}^1$ is compact and $\mathcal{M} \phi = \nabla\phi\cdot\nabla_v f_0$. For any fixed $\phi \in C_c^\infty(\R^3)$, $t \mapsto U_0(t)(\mathcal{M}\phi)$ is norm-continuous in $Y_a$, hence $t \mapsto U(U_0(t)\mathcal{M}\phi) \in \dot{H}^1$ is norm-continuous; by compactness of $U : Y_a \to \dot{H}^1$ and uniform boundedness of $U_0(t)$, $\int_0^t U_0(t-s)\mathcal{K} U_0(s)\mathcal{K}\dd s$ is compact and norm-continuous on $Y_a$, so Voigt's theorem (*J. Operator Theory* **20** (1988) / Vidav 1970 for Vlasov transport) gives essential growth bound $\omega_{\mathrm{ess}}(G_a) \le 0$! Even simpler, Theorem 1.2(c) only needs one real eigenvalue $\lambda_1(s) > 0$: testing $G_a(t) g_0$ against the dual eigenfunctional $\psi_1 \in D(\mathcal{L}_a^*)$ of $\mathcal{L}_a^* \psi_1 = \lambda_1(s)\psi_1$ already gives $\langle \psi_1, G_a(t) g_0\rangle = e^{\lambda_1(s) t}\langle \psi_1, g_0\rangle$ directly!

### 2.3 Sharp $s \downarrow 0$ Asymptotics, Complex Exclusion, and $c_* < c_*^{\mathrm{slow}}$ (`Theorem 1.4`, `Checks 2 & 3`)
- **Proposition 5.1 ($\ell = 0$ exclusion)**: Algebra and Kandrup--Sygnet energy identity are exact. As noted in **`P1-3(b)`**, line 713 should spell out the 3-line radial $r \to 0$ bootstrap from $Y_s$ to $X = Y_0$ showing $-\mathcal{T}(W f), \hat g \in X_{\mathrm{rad}}$ for all $s \in (0, 1)$.
- **Proposition 5.2 (global growth bounds & $\ell = 1$ dipole gap)**: Momentum conservation $\lambda^2\int x\rho_{\hat g}\dd x = 0$ for $\Ree\lambda > 0$ forces $f(r) = 0$ on $[R_s, \infty)$, and the 1D Hardy inequality with $w = r^2\nu_s F_s^2 \asymp r^{4-3s}$, $p = r^2 F_s^2 \asymp r^{4-2s}$ gives $B(x) \asymp x^{2-s}$ near $0$ and $O(R_s - x)$ near $R_s$, establishing a uniform dipole spectral gap $N_1[f] - P_s[f] \ge c_{\mathrm{dip}} > 0$.
- **Lemmas 5.3 & 5.4 and Theorem 1.4(a)--(b)**: Both exact complex inequalities in Lemma 5.3, the high-$\ell$ dyadic-shell resonance bound $\lesssim \ell^{-1/3}$ in Lemma 5.4(c), interior-resonance principal-value cancellation for odd/even $\ell < \ell_0$ (including boundary vanishing $(-E)_+ \lesssim \omega_+(h)-\omega$ at $A = A_{\max}(h)$ and lower-boundary avoidance via $\Delta_0(0^+, h) = \pi$), and the $\mathrm{RE} - c\,\mathrm{IM}'$ low-frequency right half-annulus exclusion in Theorem 1.4(b) were checked step by step and tested across $50,000$ random trials in `independent_audit_check.py` (Test 6A) with zero counterexamples.
- **Check 3B ground-state + rank-1 $H$ + 1D Hardy upper bound on $\Lambda_2$**: The identity (6.2), constant-shift invariance $D[\phi - \phi(r_*)] = D[\phi]$, and factor-4 Muckenhoupt 1D Hardy proof (Lemma 6.1) are mathematically sound, **except** for the local code bug **`P1-1`** on line 1623 of `check.py` (`u0_hi = u_full_nodes[0].hi` instead of `max(up.hi for up in u_full_panel)`).

### 2.4 AST-Level IEEE-754 Outward-Rounding Audit of `check.py`
An automated Python `ast` scan across all 2,296 lines of `check.py` verified:
- **152 / 152** `NA(...)` (`math.nextafter`) calls wrap at most **one** elementary raw float operation (`+`, `-`, `*`, `/`, `math.sqrt`). Zero compound float expressions occur inside `NA(...)`.
- **Zero** `libm` transcendental calls (`math.exp`, `math.log`, `math.sin`, `math.cos`, `math.pow`, `math.gamma`, `math.atan`) exist anywhere in `check.py`; all transcendentals use outward-rounded Taylor/Machin/Stirling series with verified remainder bounds, and `math.ldexp` subnormal rounding is guarded for $k < -900$.
- **Three non-dyadic submesh float divisions (`P1-2`)**: Lines 1261 (`j / 12`), 1456 (`k / 24` vs `(k*k) / 576.0`), and 1779 (`j / 5`) pass unrounded float divisions into `FIV(lo, hi)`. A clean-room test patching both `P1-1` and `P1-2` simultaneously produced a **`0`-byte diff** against `checks.txt`.

---

## 3. Point 3: Clean-Room Dual-Interpreter Archive Reproduction

`PC90425-verification.zip` (`SHA-256: 7de1521ad606f9c36a7822fccfa9bae9674cfd22f44ed619257584ea149621f7`) was unpacked in an isolated `/tmp` directory (subsequently cleaned up completely):
- `shasum -a 256 -c SHA256SUMS`: **5 / 5 OK** (`PC90425.pdf`, `PC90425.tex`, `README.md`, `check.py`, `checks.txt`).
- `/usr/bin/python3 -B -W error check.py | diff -u checks.txt -` (**CPython 3.9.6**): **Exit 0, `0`-byte diff** (`294.61s` user, `4:57.72` wall).
- `python3 -B -W error check.py | diff -u checks.txt -` (**CPython 3.15.1**): **Exit 0, `0`-byte diff** (`138.79s` user, `2:19.11` wall).

---

## 4. Point 4: Independent Standalone Verification (`independent_audit_check.py`)

A 100%-independent pure-stdlib verification script `PC90425_audit/independent_audit_check.py` (importing zero candidate code) was written and executed (`python3 -B -W error independent_audit_check.py`, runtime `43s`, exit code `0`):

| Independent Test | Quantities Independently Computed | Observed Result vs Candidate | Status |
| :--- | :--- | :--- | :--- |
| **Test 1**: Nonsingular-init RK4 Lane--Emden ODE | $R_s, M_s(R_s), \sup(r^2\nu_s), \lambda_+^{\mathrm{elem}}(s)$ for $s \in \{0, \frac{2}{3}, \frac{1}{3}, 0.5, 0.15, 0.10, 0.05\}$ | Every $R_s$ and $M_s$ lies strictly near the midpoint of Check 1's certified intervals (e.g.\ $R_0 = 5.355275495 \in [5.355192375, 5.355355771]$, $R_{2/3} = 7.488395162 \in [7.487914649, 7.488845709]$) | **PASS** |
| **Test 2**: Direct 3D double-exponential velocity quadrature | $\rho_0(r), \nu_s(r), \beta_s(r), \beta = s/2, \xi = 2/(2-s)$ across $r \in \{0.4, 1.7, 3.5\}$ | Max relative error $4.48 \times 10^{-15}$ to $8.97 \times 10^{-15}$ across all 6 models | **PASS** |
| **Test 3**: Physical-orbit $\ell = 1$ Goldstone identity | $RQ_{\ell=1}[F_s](10^{-7}) = (K^W + K^B)/N_1[F_s]$ via physical $(E,L)$ orbits & $|k| \le 28$ | `0.999998` ($s=0$), `0.999997` ($s=0.05, 0.10, 0.15$), `0.999993` ($s=1/3$), `0.999755` ($s=2/3$: $0.615255 + 0.384501$) | **PASS** |
| **Test 4**: Physical-orbit $\ell = 2$ finite-$s$ cross-check | Full $RQ_{\ell=2}[f_{\mathrm{test}}](\lambda_\pm)$ & trial roots for $s = \frac{2}{3}, \frac{1}{3}, 0.15, 0.10, 0.05$ | $RQ(\lambda_-) = 550.46, 53.32, 16.57, 13.21, 14.55$ (all $>$ certified lower bounds $45.92, 4.64, 1.87, 1.81, 2.58$); trial roots $6.18\times 10^{-2}, 1.39\times 10^{-2}, 2.38\times 10^{-3}, 7.79\times 10^{-4}, 5.09\times 10^{-5} \in (\lambda_-, \lambda_+)$ | **PASS** |
| **Test 5**: Independent $s=0$ Chebyshev--Galerkin eigensolver | $c_0(0^+), \Tr_4, \Lambda_2, c_*, \Lambda_2^{\mathrm{slow}}, c_*^{\mathrm{slow}}, \Lambda_4, \Lambda_6$ | $c_0(0^+) = 0.17004370$, $\Tr_4 = 2.9083 \le 3.426825$, $\Lambda_2 = 4.5271 \in [4.129276, 5.870663]$, $c_* = 0.1996 \in [0.157293, 0.216862]$, $\Lambda_2^{\mathrm{slow}} = 3.7436 \in [3.477095, 4.025128]$ (cf.\ Polyachenko et al.\ 2011 Table 1: $3.7851$), $\Lambda_4 = 1.4521, \Lambda_6 = 0.7160$ | **PASS** |
| **Test 6**: Counterexample searches | 50,000 random complex trials (Lemma 5.3, Thm 1.4(b)) + $Y_a$ cutoff scaling | 0 counterexamples; $Y_a$ angular integral diverges for $a \in \{0, s\}$ and converges for $a \in (s, 2-s)$ | **PASS** |

---

## 5. Point 5: Prior-Art & Verbatim 14-Reference Citation Audit

### 5.1 Prior-Art Search (through December 2026)
Searches across arXiv, Crossref, OpenAlex, Semantic Scholar, and `OpenRSI-Foundation/physics-commons#3500` (read-only) confirm **zero prior-art collisions**. Prior to this submission, no exponentially growing mode had been rigorously proved for any anisotropic gravitational Vlasov--Poisson steady state (Rein 2023, Section 8; Lemou--M\'ehats--Rapha\"el 2012), and Polyachenko, Polyachenko, and Shukhman (2011) worked solely with a truncated slow-mode equation giving $\Lambda_2^{\mathrm{slow}} \approx 3.7851$ (which we confirmed directly in `arXiv:1104.0741` source `pp_arxiv.tex` Table 1), omitting the isotropic polarization term $P - \frac{1}{4}H$ that shifts the true exponent to $\Lambda_2 \in [4.129276, 5.870663]$.

### 5.2 Verbatim Audit of All 14 `\bibitem` Entries in `PC90425.tex`

| Key | Primary Metadata Verification (Crossref / arXiv / Publisher) | Audit Status |
| :--- | :--- | :--- |
| `Antonov1962` | V. A. Antonov, *Vestnik Leningrad. Univ.* **19** (1962), 96--111 (standard English translation of Russian title) | **OK** |
| `BarnesGoodmanHut1986` | `DOI: 10.1086/163786`, *Astrophys. J.* **300** (1986), 112--131: published author order is **J. Barnes, P. Hut, and J. Goodman**, whereas `PC90425.tex` lines 84 & 1168 list `J. Barnes, J. Goodman, and P. Hut` | **`P1-4` (author swap)** |
| `DoremusFeixBaumann1971` | `DOI: 10.1103/PhysRevLett.26.725`, J.-P. Doremus, M. R. Feix, G. Baumann, *Phys. Rev. Lett.* **26** (1971), 725--728 | **OK** |
| `FridmanPolyachenko1984` | A. M. Fridman, V. L. Polyachenko, *Physics of Gravitating Systems*, Vols. I--II, Springer-Verlag, New York, 1984 | **OK** |
| `HadzicReinSchreckerStraub2025` | `DOI: 10.1007/s00205-025-02114-y`, `arXiv:2301.07662`, M. Had\v{z}i\'c, G. Rein, M. Schrecker, C. Straub, *Arch. Ration. Mech. Anal.* **249** (2025), no. 4, Art. 45 | **OK** |
| `Kalnajs1977` | `DOI: 10.1086/155086`, A. J. Kalnajs, *Astrophys. J.* **212** (1977), 637--644 | **OK** |
| `KandrupSygnet1985` | `DOI: 10.1086/163586`, H. E. Kandrup, J.-F. Sygnet, *Astrophys. J.* **298** (1985), 27--33 | **OK** |
| `LemouMehatsRaphael2012` | `DOI: 10.1007/s00222-011-0332-9`, `arXiv:1007.4095`, M. Lemou, F. M\'ehats, P. Rapha\"el, *Invent. Math.* **187** (2012), no. 1, 145--194 | **OK** |
| `Lohner1987` | R. J. Lohner, in *Computer Arithmetic: Scientific Computation and Programming Languages* (Kaucher, Kulisch, Ullrich, eds.), B. G. Teubner, Stuttgart, 1987, pp. 255--286 | **OK** |
| `Muckenhoupt1972` | `DOI: 10.4064/sm-44-1-31-38`, B. Muckenhoupt, *Studia Math.* **44** (1972), 31--38 | **OK** |
| `PalmerPapaloizou1987` | `DOI: 10.1093/mnras/224.4.1043`, P. L. Palmer, J. [C. B.] Papaloizou, *Mon. Not. R. Astron. Soc.* **224** (1987), 1043--1053 (published header omits middle initials `C. B.`) | **OK** |
| `PolyachenkoPolyachenkoShukhman2011` | `DOI: 10.1111/j.1365-2966.2011.19164.x`, `arXiv:1104.0741`, E. V. Polyachenko, V. L. Polyachenko, I. G. Shukhman, *Mon. Not. R. Astron. Soc.* **416** (2011), no. 3, 1836--1843 | **OK** |
| `PolyachenkoShukhman2015` | `DOI: 10.1093/mnras/stv844`, `arXiv:1504.03513`, E. V. Polyachenko, I. G. Shukhman, *Mon. Not. R. Astron. Soc.* **451** (2015), no. 1, 601--610 | **OK** |
| `Rein2023` | `DOI: 10.1088/1361-6382/acf436`, `arXiv:2305.02098`, G. Rein, *Class. Quantum Grav.* **40** (2023), no. 19, 193001 | **OK** |

---

## 6. Point 6: 3-Pass LaTeX Compilation & Package Hygiene Audit

- **3-pass `pdflatex -interaction=nonstopmode -halt-on-error PC90425.tex`**: Exit code `0` on all 3 passes; pass-3 log has **0 warnings**, **0 overfull boxes**, **0 underfull boxes**, and **0 undefined or multiply-defined references**.
- **PDF & archive hygiene**: `PC90425.pdf` is 25 pages (A4), `pdftotext` contains **0** `??` strings, `pdfinfo` confirms empty `Author`, `Title`, `Subject`, `Keywords`, `Creator`, and `Producer` fields, and scans across all 6 archive files find **0** `__pycache__` artifacts, **0** local paths, and **0** leaked author/model/tool identifiers.

---

## Required Fixes for `APPROVED`

1. **`P1-1` (`check.py`, line 1623)**: Replace `u0_hi = u_full_nodes[0].hi` with `u0_hi = max(up.hi for up in u_full_panel)` (and rename `u0_hi` -> `umax_hi` if desired) so the panel-0 1D Hardy upper bound on lines 1686--1687 (and line 1541) uses a certified global upper bound on $u_{\mathrm{full}}$ across $[0, R_0]$ rather than $u_{\mathrm{full}}(0)$.
2. **`P1-2` (`check.py`, lines 1261, 1456, 1779)**: Enclose the three non-dyadic submesh intervals with outward-rounded `FIV` endpoints:
   - Line 1261: `eta = FIV((FIV(j) * deta).lo, 1.0 if j == Neta - 1 else (FIV(j + 1) * deta).hi)`
   - Line 1456: `p_iv = eval_Phi_prime_w_s0(A_iv, FIV(t_grid[k]).sqrt().lo, FIV(t_grid[k + 1]).sqrt().hi)`
   - Line 1779: `xi = FIV((FIV(j) * _INV_5).lo, 1.0 if j == Nsub - 1 else (FIV(j + 1) * _INV_5).hi)`
3. **`P1-3` (`PC90425.tex`, lines 503--505 & line 713)**:
   - Lines 503--505: Replace `"jumps by \pi at t=0"` with `"jumps by \pi at t=\pm T/2"` and remove `(\sgn t)^{m'}` from $a_{k,m'}[f_{\ell m_0}](A, 0^+)$ (noting $\{e^{-i(k+m'/2)\Omega_1 t}\}_{k\in\Z}$ is complete in $L^2(-T/2, T/2)$).
   - Line 713: Add the 3-line radial $r \to 0$ regularity bootstrap from $Y_s$ down to $X = Y_0$ ($a_{n+1} = \max(0, a_n - 2(1-s) + \varepsilon)$) proving $-\mathcal{T}(W f), \hat g \in X_{\mathrm{rad}}$ for every $s \in (0, 1)$.
4. **`P1-4` (`PC90425.tex`, line 84 & line 1168)**: Correct the author order of `\bibitem{BarnesGoodmanHut1986}` (and in-text prose on line 84) from `Barnes, Goodman, and Hut` to `J.~Barnes, P.~Hut, and J.~Goodman` (optionally also `J.~Papaloizou` on line 1219 to match the published 1987 MNRAS header verbatim), recompile `PC90425.pdf` (3 passes), and regenerate `SHA256SUMS` and `PC90425-verification.zip`.

---

## Round-1 Audit Counts & Decision

- **Round-1 `P0`**: `0`
- **Round-1 `P1`**: `4`
- **Round-1 Decision**: `NEEDS_REVISION`

---

## 7. Round-2 Final Verification (`SHA-256: a142b2df5b842d449932a2bdfbb0458d05e96e492563b98bca328f99eb354edd`)

The rebuilt archive `PC90425-verification.zip` (`SHA-256: a142b2df5b842d449932a2bdfbb0458d05e96e492563b98bca328f99eb354edd`) was unpacked and audited from scratch in an isolated clean-room `/tmp` directory (subsequently removed completely).

### 7.1 Clean-Room Checksums & Dual-Interpreter Byte-for-Byte Reproduction
- **Archive & `SHA256SUMS` verification**: `shasum -a 256 -c SHA256SUMS` passed **5 / 5 OK**:
  - `PC90425.pdf`: `5f3caebd153b63a9d73f3eb7cd0e30d1da90a19a3f88f94c149300172433468a`
  - `PC90425.tex`: `6072e0ef854fa3162de26d11aa31d218b53bad3d922e3621215045ed241277e2`
  - `README.md`: `c89cb74d135bd5f087aab54d7618f006082f276afb030643641e15d427320ba0`
  - `check.py`: `d6ad7c253880975ed84a5098f793670b8ac71e128839afdbac436c33f95b41e7`
  - `checks.txt`: `9c5d4d667c0d5de0ca0f646f9733652aebbbf104ac2865f9617ae1909b52a65b`
- **CPython 3.9.6** (`/usr/bin/python3 -B -W error check.py | diff -u checks.txt -`): **Exit 0, `0`-byte diff** (`291.85s` user, `4:54.21` wall).
- **CPython 3.15.1** (`python3 -B -W error check.py | diff -u checks.txt -`): **Exit 0, `0`-byte diff** (`137.93s` user, `2:19.16` wall).

### 7.2 AST Outward-Rounding & Interval-Code Verification (`P1-1` and `P1-2` Resolved)
- **AST scan**: All `152 / 152` `NA(...)` calls contain `0` compound raw float operations; `0` platform `libm` transcendental calls exist anywhere in `check.py`.
- **`P1-1` resolved** (`check.py`, line 1623): `u0_hi = max(up.hi for up in u_full_panel)` now uses the certified global supremum of $u_{\mathrm{full}}$ across all 576 fine panels on $[0, R_0]$ (rather than $u_{\mathrm{full}}(0)$) in the panel-0 1D Hardy bound (lines 1686--1687) and near-origin guard (line 1541).
- **`P1-2` resolved** (`check.py`, lines 1252, 1261, 1456, 1779): All three non-dyadic submesh partitions (`Neta = 12` on line 1261, `M_phi = 24` on line 1456, and `Nsub = 5` on line 1779) plus `t_iv.hi` / `t_iv.lo` on line 1252 now use strictly outward-rounded `FIV` endpoints. Automated AST scanning confirms the only remaining `FIV(j / N, (j + 1) / N)` call in `check.py` is line 1814 with dyadic `Neta = 8 = 2^3` (exact in IEEE-754 binary64).

### 7.3 Mathematical Proof, Bibliography, and 3-Pass LaTeX Hygiene Verification (`P1-3` and `P1-4` Resolved)
- **`P1-3(a)` resolved** (`PC90425.tex`, Section 3.2, lines 560--566): Now explicitly states `(with t = 0 at apocenter as in Section 4)`, records that $\varphi(t) \to 0$ on $(-T/2, T/2)$ while the orbital azimuth jumps by $\pi$ at pericenter $t = \pm T/2$, removes $(\sgn t)^{m'}$ from $a_{k,m'}[f_{\ell m_0}](A, 0^+)$, and notes that $\{e^{-i(k + m'/2)\Omega_1(A,0) t}\}_{k\in\Z}$ is an orthonormal basis of $L^2(-T/2, T/2)$ for both $m' = 2$ and $m' = 1$ with $t \mapsto f_{\ell m_0}(r(t)) \in L^2(-T/2, T/2)$ at $h = 0$.
- **`P1-3(b)` resolved** (`PC90425.tex`, Section 5.1, Proposition 5.1, lines 730--736): Every step and exponent of the radial $r \to 0$ bootstrap was verified line by line:
  1. For $a \in [0, s]$, $\int_{|v|^2 < 2\Psi_s(r)} W L^a v_r^2\dd v \lesssim r^{a-s}$ gives $\|\mathcal{T}(W f)\|_{Y_a}^2 \lesssim \int_0^{R_s} r^{2+a-s}|f'(r)|^2\dd r$; at $a_0 = s$, this is $\lesssim N_0[f] < \infty$, so $-\mathcal{T}(W f) \in Y_s$ and $\hat g = (\alpha + \mathcal{T})^{-1}(-\mathcal{T}(W f)) \in Y_s$.
  2. Since $(r^2 f'(r))' \in L^1(0, R_s)$ and $\int_0^\infty r^2 |f'(r)|^2\dd r < \infty$, $\lim_{r\to 0^+} r^2 f'(r) = 0$, giving $r^2 f'(r) = \frac{1}{4\pi}\int_{B_r}\rho_{\hat g}\dd x$ (for radial $U_{\hat g}(x) = f(r)$).
  3. By Cauchy--Schwarz with $\mathcal{I}_{a_n}(\tau) \lesssim \tau^{-s-a_n}$ ($2 - s - a_n \ge 2 - 2s > 0$), $|\int_{B_r}\rho_{\hat g}\dd x| \lesssim \|\hat g\|_{Y_{a_n}} r^{(3-s-a_n)/2}$, hence $|f'(r)| \lesssim \|\hat g\|_{Y_{a_n}} r^{-(1+s+a_n)/2}$ and $r^{2+a_{n+1}-s}|f'(r)|^2 \lesssim r^{1-2s+a_{n+1}-a_n} \in L^1(0, R_s)$ whenever $a_{n+1} > a_n - 2(1-s)$.
  4. Iterating $a_{n+1} := \max(0, a_n - (1-s))$ satisfies $a_{n+1} \ge a_n - (1-s) > a_n - 2(1-s)$ for every $s \in (0, 1)$ and reaches $a_N = 0$ in $N = \lceil s/(1-s)\rceil$ steps, proving $-\mathcal{T}(W f) \in X_{\mathrm{rad}}$ and $\hat g \in D(\mathcal{T}_0) \cap X_{\mathrm{rad}}$.
- **`P1-4` resolved** (`PC90425.tex`, lines 84, 1173, 1224; `README.md`, line 46): Prose and `\bibitem{BarnesHutGoodman1986}` now cite `J. Barnes, P. Hut, and J. Goodman` in exact published author order, `\bibitem{PalmerPapaloizou1987}` matches the published 1987 MNRAS header `P. L. Palmer and J. Papaloizou`, and `README.md` accurately records the compiled `26-page` PDF count.
- **3-pass `pdflatex` & hygiene**: All 3 passes of `pdflatex -interaction=nonstopmode -halt-on-error PC90425.tex` exited `0` with **0 warnings**, **0 overfull/underfull boxes**, **0 undefined or multiply-defined references**; `PC90425.pdf` (26 pages, A4) has **0** `??`, empty PDF metadata fields (`Title`, `Subject`, `Keywords`, `Author`, `Creator`, `Producer`), and **0** leaked paths, names, or AI/tool identifiers across all files.

---

## Final Audit Counts & Verdict

- **`P0` (Fatal / Scope / Prior-Art Defects)**: `0`
- **`P1` (Repairable Code / Proof / Citation Defects)**: `0`
- **Verdict**: **`APPROVED`**