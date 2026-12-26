# PC-12170 (Partial Result): Exact Valley Degeneracy, Radiation-Era Quadrature Bias, O(3) Bounce Breakdown, and LISA Forecast Audit for the Two-Higgs-Doublet Proxy Transition

## 1. Scope and Open-Problem Status

**Problem:** `PC-12170` (*Nonperturbative LISA forecasts for the two-Higgs-doublet transition*, `PC-012170`, tier `research_frontier`, no checking program).

**Claim:** **Partial result** — exact mathematical analysis, complete forensic audit of all `32,768` archived synthetic realizations across 4 production shards (`archive/results_0.json.gz`–`archive/results_3.json.gz`), repaired C++ solver (`solve_fixed.cpp.gz`), converged 2D geodesic and 1D/2D $O(3)$ spherical-bounce computations, and exact-convention gravitational-wave comparisons to published nonperturbative 3D-lattice two-Higgs-doublet model (2HDM) benchmarks.

**What remains open:** This work does **not** solve the full open problem `PC-12170`. It does not construct a controlled two-loop 4D-to-3D dimensionally reduced effective field theory (EFT) retaining the second Higgs doublet at large quartic couplings, perform continuum- and infinite-volume-extrapolated 3D lattice Monte Carlo simulations of the equilibrium transition or real-time bubble nucleation rate (including functional determinants), include gauge fields, Goldstone/angular/CP-violating/charged scalar modes, or solve coupled scalar–fluid bubble-wall hydrodynamics in a physical 2HDM.

### Gap Matrix Against the Full Problem Statement

| Problem requirement (`PC-12170`) | Archived `archive/solve.cpp` | This submission (`proof.md` + `solve_fixed.cpp.gz`) | Status |
| :--- | :--- | :--- | :--- |
| Controlled 4D→3D DR matching retaining the second doublet | None (synthetic 2-scalar potential) | Literature grounding (`arXiv:1802.05056`, `arXiv:2205.08815`, `arXiv:1904.01329`) and mismatch quantification | **Open** |
| Nonperturbative equilibrium thermodynamics ($T_c$, $L$, $\sigma$) | Synthetic draws $L = 0.18 e^{0.15 G}$, $B = 0.08 e^{0.10 G}$ | Exact 2D geodesic $\sigma_{\mathrm{2D}}$ + BM1/BM2 lattice comparison (`arXiv:1904.01329` Tables 3–4) | **Open** (proxy analyzed) |
| Nonperturbative bubble nucleation rate & determinant | Thin-wall $T^4 e^{-S_3/T}$, coarse Riemann sum (`kmax=2000`) | Adaptive GL8 solver, exact bias laws, Langer prefactor ablation, 1D/2D $O(3)$ bounce shooting | **Partial** (semiclassical proxy) |
| Gauge, angular, CP, and charged-scalar dynamics | Omitted (two real radial coordinates $(h,s)$) | Explicitly excluded and disclosed | **Open** |
| Exact transition parameters ($\alpha$, $\beta/H_*$, $T_n$, $T_p$) and LISA reach | $\alpha_L = L/\rho_r$, $\beta/H_n$ at $T_n$, $T_{30}$ (`c=0.3`), no GW calculation | $\alpha_L$ vs $\alpha_{\mathrm{bag}}$ vs $\alpha_\theta^{\mathrm{lin}}$, $\beta/H_p$ at $T_p$ ($I=0.34$), Caprini et al. (2020) Eqs. (29)/(32) sound-wave template estimates without turbulence | **Partial** (proxy + BM1/BM2) |

---

## 2. Archived System Definition

In `archive/solve.cpp` (lines 39–74, `PC = 12170`, `two = true`, `sing = false`), each realization `(case, rep)` with `case` $\in \{0,\dots,7\}$, $a = \mathrm{case} \bmod 4$, $b = \lfloor \mathrm{case}/4 \rfloor$, and `rep` $\in \{0,\dots,4095\}$ uses:

- Coupling $c = 0.2 + 0.3 a \in \{0.2, 0.5, 0.8, 1.1\}$ and barrier modifier $\eta = 0.15\, b \in \{0, 0.15\}$.
- Independent standard normal draws $G_1, G_2 \sim \mathcal{N}(0, 1)$ from `std::mt19937_64(1000003 * 12170 + rep)` (shared across all 8 cases — common random numbers, CRN):
  $$L = 0.18 \exp(0.15\, G_1), \qquad B = 0.08 \exp(0.10\, G_2).$$
- Degenerate two-field potential on $(h, s) \in [0, 1] \times \mathbb{R}$ with $\beta_v = 0.6$, $\kappa_s = 0.1$, and $f(h) = h(1-h)$:
  $$V(h, s; B, \eta, c) = B f(h)^2\bigl(1 + \eta(1 + c h)\bigr) + c(s - \beta_v h^2)^2 + \kappa_s s^2(s - \beta_v)^2.$$
- Planar surface tension functional $\sigma[s] = \int_0^1 \sqrt{2 V(h, s(h))\,(1 + s'(h)^2)}\, dh$, minimized in `archive/solve.cpp` over the 41 discrete quadratic paths $s_\alpha(h) = \beta_v h + \alpha h(1-h)$, $\alpha \in \{-1.00, -0.95, \dots, +1.00\}$, using $n = 512$ midpoint nodes.
- Thin-wall bounce action with $T_c = 1$, $\Delta p(T) = L(1 - T)$, $H(T) = H_0 T^2$ ($H_0 = 10^{-16}$, corresponding to $T_c \approx 73.56\;\mathrm{GeV}$ at $g_* = 100$ and $M_{\mathrm{Pl}} = 1.2209 \times 10^{19}\;\mathrm{GeV}$), and rate $\Gamma(T) = T^4 e^{-S_3/T}$:
  $$\frac{S_3(T)}{T} = \frac{16\pi \sigma^3}{3 T \Delta p(T)^2}, \qquad \frac{\Gamma(T)}{H(T)^4} = \frac{1}{H_0^4 T^4}\exp\!\left(-\frac{S_3(T)}{T}\right).$$
- Cooling grid $T_i = 1 - i\,\Delta T$, $i = 1,\dots,k_{\max}$ ($k_{\max} = 2000$, $\Delta T = 3 \times 10^{-4}$, ending at $T = 0.4$), accumulating $J$ and moments $M_0,\dots,M_3$ with $v_w(T) = \Delta p / \sqrt{0.1^2 + \Delta p^2}$, converted fraction $c(T) = 1 - \exp(-\frac{4\pi}{3} M_3)$, nucleation temperature $T_n$ at first $J \ge 1$, and $T_{30}$ at first $c \ge 0.3$. Output vectors `lnRate` and `converted` record 50 samples spaced by $\Delta T_{\mathrm{out}} = 0.012$ ($T = 0.988, 0.976, \dots, 0.400$).

---

## 3. Theorem 1 — Exact Valley-Decoupling Degeneracy and $1/c$ Geodesic Asymptotics

**Statement.** *For the two-field potential $V(h, s; B, \eta, c)$ with $B > 0$, $c > 0$, $\beta_v = 0.6$, $\kappa_s = 0.1$, and $\eta \in \{0, 0.15\}$:*

1. *(Exact discrete degeneracy.)* *Along the constrained family $s_\alpha(h) = \beta_v h + \alpha h(1-h)$, the locking displacement equals*
   $$s_\alpha(h) - \beta_v h^2 = (\alpha + \beta_v)\, h(1-h).$$
   *Consequently, at $\alpha = -\beta_v = -0.6$, the locking term $c(s - \beta_v h^2)^2$ vanishes identically. For $\eta = 0$ (`b = 0`), $\sigma[s_{-0.6}] = \sigma_{\mathrm{valley}}(B)$ is strictly independent of $c$, where*
   $$\sigma_{\mathrm{valley}}(B) = \int_0^1 h(1-h)\sqrt{2\bigl(B + \kappa_s \beta_v^4 h^2(1+h)^2\bigr)(1 + 4\beta_v^2 h^2)}\, dh.$$
   *In particular, whenever $B$ lies below the tie threshold $B_{\mathrm{tie}}(c, \eta)$ at which $\sigma[s_{-0.55}] = \sigma[s_{-0.60}]$, the discrete solver locks onto $\alpha^* = -0.60$ and exhibits zero sensitivity to $c$ when $\eta = 0$.*

2. *(Universal lower bound.)* *For every $B > 0$, $c \ge 0$, $\eta \ge 0$, and every absolutely continuous curve $\gamma$ joining $(0,0)$ to $(1, \beta_v)$,*
   $$\sigma_{\mathrm{2D}}(B, \eta, c) = \inf_\gamma \int_\gamma \sqrt{2 V(h, s)}\, d\ell \;\ge\; \frac{\sqrt{2 B}}{6}.$$

3. *(Strict corner cutting and exact $1/c$ upper bound; equality numerically supported.)* *For $\eta = 0$ and every finite $c > 0$, $\sigma_{\mathrm{2D}}(B, 0, c) < \sigma_{\mathrm{valley}}(B)$, and as $c \to \infty$ there is a rigorous upper bound*
   $$\sigma_{\mathrm{2D}}(B, 0, c) \;\le\; \sigma_{\mathrm{valley}}(B) - \frac{K(B)}{c} + \mathcal{O}(c^{-2}),$$
   *where, setting $s_0(h) = \beta_v h^2$, $g_0(h) = 1 + 4\beta_v^2 h^2$, $V_0(h) = (B + \kappa_s \beta_v^4 h^2(1+h)^2)h^2(1-h)^2$, $V_1(h) = 2\kappa_s s_0(s_0 - \beta_v)(2s_0 - \beta_v)$, $A(h) = \sqrt{g_0/(2V_0)}$, and*
   $$F(h) = V_1(h) A(h) - \frac{d}{dh}\!\left(s_0'(h)\sqrt{\frac{2 V_0(h)}{g_0(h)}}\right),$$
   *the exact positive coefficient is*
   $$K(B) = \int_0^1 \frac{F(h)^2}{4 A(h)}\, dh > 0,$$
   *attained along the explicit S-shaped test curve $s_0(h) + \delta^*(h)$ with $\delta^*(h) = -\frac{F(h)}{2 c A(h)}$, which vanishes as $\mathcal{O}(h^2/c)$ at $h \to 0^+$ and $\mathcal{O}((1-h)/c)$ at $h \to 1^-$ (no boundary layer). The matching equality $\sigma_{\mathrm{2D}}(B, 0, c) = \sigma_{\mathrm{valley}}(B) - K(B)/c + \mathcal{O}(c^{-2})$ is **numerically supported** (see below) but its matching lower bound is **not** proved here.*

**Proof.**
1. Direct algebraic substitution yields $s_\alpha(h) - \beta_v h^2 = \beta_v h(1-h) + \alpha h(1-h) = (\alpha + \beta_v)h(1-h)$. At $\alpha = -0.6$, $s_0(h) = \beta_v h^2$, $s_0'(h) = 2\beta_v h$, and $s_0(h) - \beta_v = -\beta_v(1-h)(1+h)$, so $s_0^2(s_0-\beta_v)^2 = \beta_v^4 h^4(1-h)^2(1+h)^2 = \beta_v^4 h^2(1+h)^2 f(h)^2$. Factoring $f(h)^2$ out of $V(h, s_0(h))$ gives $\sigma_{\mathrm{valley}}(B)$, which contains no $c$.
2. Because $\eta, c, \kappa_s \ge 0$, $V(h, s) \ge B h^2(1-h)^2$ everywhere, and for any curve $\gamma(t) = (h(t), s(t))$ connecting $h=0$ to $h=1$, $d\ell = \sqrt{\dot h^2 + \dot s^2}\, dt \ge |\dot h|\, dt$. Thus $\int_\gamma \sqrt{2V}\, d\ell \ge \int_0^1 \sqrt{2B}\, h(1-h)\, dh = \sqrt{2B}/6$.
3. Consider the explicit test graph $s_\epsilon(h) = s_0(h) + \epsilon\,\delta^*(h)$ with $\delta^*(h) = -F(h)/(2 c A(h))$ ($\epsilon > 0$). For fixed $B, \beta_v, \kappa_s > 0$, $V_0(h) = \Theta(h^2(1-h)^2)$, $A(h) = \Theta(h^{-1}(1-h)^{-1})$, $V_1(h) = \mathcal{O}(h^2(1-h))$, and $s_0'(h)\sqrt{2V_0/g_0} = \Theta(h^2(1-h))$, so $F(h) = \mathcal{O}(h)$ as $h \to 0^+$ and $F(1) = 2\beta_v\sqrt{2(B + 4\kappa_s\beta_v^4)/(1+4\beta_v^2)} > 0$. Hence $\delta^*(h) = \mathcal{O}(h^2/c)$ as $h \to 0^+$, $\delta^*(h) = \mathcal{O}((1-h)/c)$ as $h \to 1^-$, $\delta^*(0) = \delta^*(1) = 0$, and $(\delta^*)'(h) = \mathcal{O}(1/c)$ uniformly on $[0, 1]$. Consequently, the dimensionless perturbations $V_1\delta^*/V_0 = \mathcal{O}(1/c)$, $c(\delta^*)^2/V_0 = \mathcal{O}(1/c)$, and $(2s_0'\delta^*' + (\delta^*')^2)/g_0 = \mathcal{O}(1/c)$ are **uniformly small** on $(0, 1)$ as $c \to \infty$ (with the $\kappa_s$-quartic terms in $V - V_0$ of order $\mathcal{O}((\delta^*)^2) = \mathcal{O}(c^{-2})$). Expanding $\mathcal{L}(h, \epsilon\delta^*, \epsilon\delta^*') = \sqrt{2(V_0 + V_1\epsilon\delta^* + c\epsilon^2(\delta^*)^2 + \mathcal{O}(\epsilon^2(\delta^*)^2))(g_0 + 2s_0'\epsilon\delta^*' + \epsilon^2(\delta^*')^2)}$ uniformly on $(0, 1)$ and integrating $s_0'\sqrt{2V_0/g_0}\,\delta^*'$ by parts yields (at $\epsilon = 1$)
   $$\sigma_{\mathrm{2D}}(B, 0, c) \;\le\; \sigma[s_0 + \delta^*] = \sigma_{\mathrm{valley}}(B) + \int_0^1 \bigl[F(h)\delta^*(h) + c A(h)\delta^*(h)^2\bigr]\, dh + \mathcal{O}(c^{-2}) = \sigma_{\mathrm{valley}}(B) - \frac{K(B)}{c} + \mathcal{O}(c^{-2}).$$
   For any fixed finite $c > 0$, choosing $0 < \epsilon \ll 1$ keeps the same expansion uniform on $(0, 1)$ with leading variation $-\frac{2\epsilon K(B)}{c} + \mathcal{O}(\epsilon^2) < 0$ (since $F(1) > 0 \implies K(B) > 0$), proving strict corner cutting $\sigma_{\mathrm{2D}}(B, 0, c) < \sigma_{\mathrm{valley}}(B)$ for all $c > 0$. *(Scope note: an earlier draft also asserted a matching lower bound $\sigma_{\mathrm{2D}} \ge \sigma_{\mathrm{valley}} - K(B)/c - \mathcal{O}(c^{-2})$ by expanding $\mathcal{L} - \mathcal{L}_0$ quadratically in $\delta$. That lower-bound step is **retracted**: it assumed minimizers stay close to $s_0$ as a graph, including near both endpoints, and the quadratic term is not a global lower bound when $\delta$ is finite. We therefore claim only the rigorous upper bound above, with the equality supported numerically by the $c$-sweep below.)* Note also that $F(h)$ changes sign on $(0,1)$ (at $B = 0.08$: $F(0.2) = -0.103610$, $F(0.5) = -0.045787$, $F(0.8) = +0.083298$, $F(0.99) = +0.130277$), so the test curve $s_0 + \delta^*$ is S-shaped ($\delta^* > 0$ on the left, $\delta^* < 0$ on the right) and cannot be captured by any single-signed quadratic mode $\alpha h(1-h)$. $\square$

**Numerical verification (`data/fixed_results.json`, `verify.py`):**
- At $B = 0.08$: $\sigma_{\mathrm{valley}} = 0.084908525693$, $K(0.08) = 8.743383060 \times 10^{-5}$.
- Pure 1D control ($\beta_v = \kappa_s = \eta = c = 0$): $\sigma_{\mathrm{2D}} = 0.066666666666$ vs exact $\sqrt{0.16}/6 = 1/15$ (`abs_err = 1.034e-12`).
- Geodesic resolution ladder at $c = 0.2, \eta = 0$: `sigma_2D = 0.0845673386` (`128, 12`) $\to$ `0.0845671821` (`256, 24`) $\to$ `0.0845671600` (`512, 36`) $\to$ `0.0845671516` (`1024, 60`) $\to$ `0.0845671501` (`2048, 80`).
- Asymptotic $c(\sigma_{\mathrm{valley}} - \sigma_{\mathrm{2D}})$ convergence to $K(0.08) = 8.743383 \times 10^{-5}$: `6.8274e-5` ($c=0.2$), `7.8102e-5` ($c=0.5$), `8.1231e-5` ($c=0.8$), `8.2782e-5` ($c=1.1$), `8.4772e-5` ($c=2$), `8.6335e-5` ($c=5$), `8.6878e-5` ($c=10$), `8.7155e-5` ($c=20$), `8.7322e-5` ($c=50$), `8.7378e-5` ($c=100$), `8.7406e-5` ($c=200$), `8.7423e-5` ($c=500$), **`8.7428e-5` ($c=1000$, relative error `6.4e-5`)**.
- Exact discrete tie thresholds $B_{\mathrm{tie}}(c, \eta)$ on the $n=512$ grid:
  - $\eta = 0$: `case 0` ($c=0.2$): `0.089709` (`531/4096` switch to `-0.55`); `case 1` ($0.5$): `0.207048` (`0/4096`); `case 2` ($0.8$): `0.326923` (`0/4096`); `case 3` ($1.1$): `0.447420` (`0/4096`).
  - $\eta = 0.15$: `case 4` ($c=0.2$): `0.076637` (`2690/4096` switch to `-0.55`); `case 5` ($0.5$): `0.171585` (`0/4096`); `case 6` ($0.8$): `0.262933` (`0/4096`); `case 7` ($1.1$): `0.349523` (`0/4096`).
- Because `max B` in the 4,096-draw ensemble is far below `0.1716`, `cases 1, 2, 3` are **bit-for-bit identical** across all 4,096 realizations (scalars and all 100 vector entries; `max_diff = 0.0`). In contrast, the true 2D geodesic tension strictly increases with $c$ (`case 0`: $-0.404\%$, `case 1`: $-0.186\%$, `case 2`: $-0.121\%$, `case 3`: $-0.090\%$ relative to `archive/solve.cpp`).

---

## 4. Theorem 2 — Radiation-Era Nucleation Identities, Laplace Asymptotics, and Exact Riemann Quadrature Bias Laws

**Statement.** *Assume constant relativistic degrees of freedom $g_*$, radiation-dominated expansion $a(T) \propto T^{-1}$ and $H(T) = H_0 T^2$, $T_c = 1$, and thin-wall action $S(T) \equiv S_3(T)/T = A / [T(1-T)^2]$ with $A = 16\pi\sigma^3/(3 L^2) > 0$.*

1. *(Exact FRW integrals and rate derivative.)* *Using $dt = -dT / (T H(T))$, the Hubble-volume nucleation integral and Guth–Weinberg false-vacuum exponent are exactly*
   $$J(T) = \int_T^1 \frac{dT'}{T'} \frac{\Gamma(T')}{H(T')^4}, \qquad I(T) = \frac{4\pi}{3}\int_T^1 \frac{\Gamma(T')}{H(T')^4}\, T'^2\, dT'\left(\int_T^{T'} \frac{v_w(T'')}{T''^2}\, dT''\right)^3.$$
   *Thus the $T'^2$ and $T''^{-2}$ factors in `archive/solve.cpp` (lines 64–65) are exact for constant $g_*$. For $\Gamma = T^4 e^{-S(T)}$,*
   $$\kappa(T) \equiv \frac{\beta(T)}{H(T)} = -T\frac{d\ln\Gamma}{dT} = S(T)\!\left(\frac{2T}{1-T} - 1\right) - 4,$$
   *which vanishes at a unique temperature $T_{\mathrm{peak}} \in (1/3, 1)$ where $\ln\Gamma(T)$ attains its maximum (note $S(T)$ itself is minimized at $T = 1/3$). Including the standard fluctuation prefactor $(S/(2\pi))^{3/2}$ adds $-\frac{3}{2}(\frac{2T}{1-T} - 1)$ at fixed $T$ (and shifts $T_n$ upward, changing the self-consistent $\beta/H_n$ by $\sim +4.1\%$ in `PC-12170`).*

2. *(Laplace asymptotics and $T_p$ vs $T_{30}$.)* *For $\kappa(T) \gg 1$,*
   $$J(T) = \frac{\Gamma(T)/H(T)^4}{\kappa(T)}\bigl[1 + \mathcal{O}(\kappa^{-1})\bigr], \qquad I(T) = 8\pi\!\left(\frac{v_w(T)}{\kappa(T)}\right)^3 J(T)\bigl[1 + \mathcal{O}(\kappa^{-1})\bigr].$$
   *Comparing `archive/solve.cpp`'s threshold $c(T_{30}) = 0.3 \iff I(T_{30}) = -\ln 0.7 \approx 0.356675$ with standard 3D overlapping-sphere percolation $I(T_p) = 0.34 \iff c(T_p) \approx 0.288228$ yields the exact asymptotic temperature offset*
   $$T_p - T_{30} \simeq \frac{T_{30}}{\kappa(T_{30})}\ln\!\left(\frac{-\ln 0.7}{0.34}\right) \approx 0.047899\,\frac{T_{30}}{\kappa(T_{30})}.$$

3. *(Exact closed-form Riemann-sum bias and Euler–Maclaurin superconvergence.)* *On a uniform grid of step $\Delta T$ with dimensionless step parameter $\xi = \kappa \Delta T / T_0 > 0$, approximating an exponentially rising rate $\propto e^{\kappa(T_0 - T)/T_0}$ via `archive/solve.cpp`'s right-endpoint sum for $J$ and explicit-Euler lagged sum for $M_3$ yields the exact asymptotic discrete-to-continuous ratios:*
   $$r_J(\xi) \equiv \frac{J_{\mathrm{disc}}}{J_{\mathrm{exact}}} = \frac{\xi}{1 - e^{-\xi}}, \qquad r_{M_3}(\xi) \equiv \frac{I_{\mathrm{disc}}}{I_{\mathrm{exact}}} = \frac{\xi^4 e^{-\xi}(1 + 4e^{-\xi} + e^{-2\xi})}{6(1 - e^{-\xi})^4}.$$
   *Near $\xi = 0$, $r_J(\xi) = 1 + \frac{\xi}{2} + \frac{\xi^2}{12} + \dots$ exhibits $\mathcal{O}(\xi)$ bias, whereas $r_{M_3}(\xi)$ is superconvergent through $\mathcal{O}(\xi^3)$:*
   $$r_{M_3}(\xi) = 1 + \frac{\xi^4}{720} - \frac{\xi^6}{3024} + \frac{\xi^8}{34560} + \mathcal{O}(\xi^9).$$
   *Consequently, `J` suffers an upward nucleation-temperature bias $\Delta T_n^{\mathrm{bias}} = \frac{T_n}{\kappa}\ln r_J(\xi)$ (partially offset at $k_{\max} = 2000$ by the downward grid-rounding offset $-\Delta T/2$, leaving a $\pm\Delta T/2$ sawtooth), whereas $M_3$ stays accurate within $< 1\%$ up to $\xi \approx 3$ before collapsing exponentially for $\xi \gtrsim 5$ (e.g. `small` mode `kmax=100`, where $r_{M_3}(18.7) = 1.48 \times 10^{-4}$).*

**Proof.**
1. With $a(T)/a(T') = T'/T$, the physical radius of a bubble nucleated at $T'$ measured at $T$ is $R_{\mathrm{phys}}(T; T') = a(T)\int_{t'}^{t} \frac{v_w}{a}\, dt'' = \frac{1}{H_0 T}\int_T^{T'} \frac{v_w(T'')}{T''^2}\, dT''$, and the diluted bubble density factor is $(a(T')/a(T))^3 dt' = (T/T')^3 \frac{dT'}{H_0 T'^3}$. Multiplying $\frac{4\pi}{3} \Gamma(T') (T/T')^3 R_{\mathrm{phys}}^3 \frac{dT'}{H_0 T'^3}$ cancels $T^3$ and produces $\frac{4\pi}{3}\int_T^1 \frac{\Gamma(T')}{H_0^4 T'^6}\, dT' (\int_T^{T'} \frac{v_w}{T''^2}\, dT'')^3$. Substituting $\Gamma/H^4 = \Gamma/(H_0^4 T'^8)$ gives the exact factor $T'^2$. Differentiating $S(T) = A/[T(1-T)^2]$ gives $S'(T) = A(3T-1)/[T^2(1-T)^3]$, so $-T(4/T - S'(T)) = S(T)(2T/(1-T) - 1) - 4$ (symbolic `sympy` residual `0`). Adding $\frac{3}{2}\ln(S/(2\pi))$ shifts $-T\frac{d\ln\Gamma}{dT}$ by $-\frac{3}{2} T S'/S = -\frac{3}{2}(2T/(1-T)-1)$ (symbolic `sympy` residual `0`).
2. Writing $u = (T' - T)/T \ge 0$ and expanding $\ln(\Gamma(T')/H(T')^4) = \ln(\Gamma(T)/H(T)^4) - \kappa u + \mathcal{O}(u^2)$ yields $J \simeq \frac{\Gamma}{H^4}\int_0^\infty e^{-\kappa u}\, du = \frac{\Gamma/H^4}{\kappa}$ and $I \simeq \frac{4\pi}{3}\frac{\Gamma}{H^4} T^2 \int_0^\infty e^{-\kappa u} (v_w u / T)^3 T\, du = \frac{4\pi}{3}\frac{6 v_w^3}{\kappa^4}\frac{\Gamma}{H^4} = 8\pi (v_w/\kappa)^3 J$. Setting $I(T_p)/I(T_{30}) = 0.34/(-\ln 0.7)$ and taking logarithms gives the exact offset.
3. On a uniform step $\Delta u = \xi/\kappa$, the right-endpoint sum is $\sum_{m=0}^{\infty} e^{-m\xi}\,\Delta u = \frac{\Delta u}{1 - e^{-\xi}}$ versus $\int_0^\infty e^{-\kappa u}\, du = \kappa^{-1}$, giving $r_J(\xi) = \xi/(1 - e^{-\xi})$. For $M_3$, `archive/solve.cpp` advances $M_1, M_2, M_3$ *before* adding the current step to $M_0$, so a bubble nucleated $m$ steps earlier has radius $m x$ ($m = 0,1,2,\dots$); summing $\sum_{m=0}^\infty m^3 e^{-m\xi} = e^{-\xi}(1 + 4e^{-\xi} + e^{-2\xi})/(1 - e^{-\xi})^4$ (the third Eulerian polynomial $A_3(e^{-\xi})$ divided by $(1 - e^{-\xi})^4$) and dividing by $\int_0^\infty u^3 e^{-\xi u}\, du = 6/\xi^4$ yields $r_{M_3}(\xi)$. Expanding in `sympy` yields $1 + \xi^4/720 - \xi^6/3024 + \xi^8/34560 + \mathcal{O}(\xi^9)$. $\square$

**Numerical verification (`data/fixed_results.json`, `verify.py`):**
- Analytic constant-$\kappa$ control matches both $r_J(\xi)$ and $r_{M_3}(\xi)$ to 11–12 digits across $\xi \in \{0.2, 0.5, 1.0, 1.676, 3.0, 5.0, 10.0\}$ (e.g. $\xi = 1.676$: `rJ = 2.06180738792`, `rM3 = 1.00516236275`; $\xi = 10.0$: `rJ = 10.0004540199`, `rM3 = 0.07569403586`).
- Step-size convergence ladder (`case 0, rep 0`): adaptive Gauss–Legendre exact solution gives `Tn = 0.937632590807`, `T30 = 0.930486745807`, `Tp = 0.930501045963`, `T1e = 0.930176795563`, `betaH_Tn = 4045.3114`, `betaH_Tp = 2909.9331`. At `kmax = 100` (`small`-like step), `Tn = 0.934` (`-3.633e-3` error), `T30 = 0.922` (`-8.487e-3` error, `rM3 = 0.000148`). At `kmax = 512000`, `Tn = 0.9376328125` (`+2.217e-7` error) and `T30 = 0.9304867188` (`-2.706e-8` error).
- Ensemble mean `dTn_quad = Tn_fix - Tn_orig` in `case 0`: `+1.97e-5` (range `[-1.34e-4, +1.77e-4]`), matching the cancellation of `dt/2 = +1.50e-4` minus mean upward bias `1.29e-4`.
- Ensemble mean `Tp - T30`: `+1.15e-5` (`case 0`) to `+1.31e-5` (`case 7`); at `case 0, rep 0`, `Tp - T30 = 1.4300e-5` agrees with leading-order $0.047899\, T_{30}/\kappa(T_p) = 1.5310\times 10^{-5}$ to `6.6%` and with the next-order slope $\kappa_{\mathrm{eff}} = \kappa + 4T\,\partial_T\ln\kappa - 3T\,\partial_T\ln v_w \approx \kappa + \frac{15T}{1-T}$ (`1.4327e-5`) to **`0.19%`**.
- In `archive/results_0.json.gz`, `case 0, rep 0`'s `lnRate` peaks at `T = 0.496` (`-6.837185`, dropping to `-7.193347` at `T = 0.400`), confirming the $\beta/H = 0$ turnover lies well above $T = 1/3$.

---

## 5. Section 5 (Theorem 3, Conditional) — Thin-Wall Breakdown Scaling (Special Case of Adams 1993) and Conditional 2D $O(3)$ Bounce

> **Model-dependence caveat:** `archive/solve.cpp` defines only the degenerate potential $V(h, s; B, \eta, c)$ at $T = T_c$ together with a scalar pressure difference $\Delta p = L(1 - T)$ fed into the thin-wall formula. It does **not** specify an off-coexistence finite-$T$ potential interpolation $V_T(h, s) = V(h, s) - \Delta p\, p(h)$. Accordingly, all quantitative thin-wall-breakdown comparisons below — including the `+31.2%` action, $T_n$, and $\beta/H_n$ shifts reported for the cubic-Hermite interpolant $p_3(h) = h^2(3 - 2h)$ — are **conditional on the added pressure term $-\Delta p\, p(h)$** and are **not** intrinsic defects of `archive/solve.cpp`. Alternative interpolants satisfying the same critical-point conditions $p(0)=0, p(1)=1, p'(0)=p'(1)=0$ yield materially different $S_3^{2\mathrm{D}}/S_3^{\mathrm{TW}}$ (including values $>1$, reversing the sign of the thin-wall error; see sensitivity check below).

**Statement (special case of Adams 1993, `arXiv:hep-ph/9302321`).** *Consider the smooth tilted double-well potential preserving exact critical points at $h = 0$ (false vacuum, $V_T = 0$) and $h = 1$ (true vacuum, $V_T = -\Delta p$) under the cubic-Hermite choice $p_3(h) = h^2(3 - 2h)$:*
$$V_T^{(1\mathrm{D})}(h) = B h^2(1-h)^2 - \Delta p\, h^2(3 - 2h), \qquad 0 < \Delta p < \Delta p_{\mathrm{sp}} \equiv \frac{B}{3}.$$
1. *(Exact wall-to-radius ratio and spinodal.)* *The barrier peak sits at $h_{\mathrm{top}} = \frac{1}{2}(1 - u)$, where $u \equiv \Delta p / \Delta p_{\mathrm{sp}} = 3\Delta p / B \in (0, 1)$. At degeneracy, the kink scale is $\ell_w = 1/\sqrt{2B}$ and $\sigma_0 = \sqrt{2B}/6$, so the thin-wall radius $R_c = 2\sigma_0/\Delta p$ obeys the exact identity*
   $$\varepsilon_{\mathrm{TW}} \equiv \frac{\ell_w}{R_c} = \frac{u}{2} = \frac{3\Delta p}{2B}.$$
2. *(Reparameterization of Adams 1993's one-parameter quartic family.)* *Under $\rho = \sqrt{2B}\, r$, the rescaled potential $\tilde V(h; u) = \frac{1-u}{2} h^2 - (1 - \frac{u}{3}) h^3 + \frac{1}{2} h^4$ is a single-field quartic potential of the form analyzed in general by **F. C. Adams, Phys. Rev. D 48, 2800 (1993) (`arXiv:hep-ph/9302321`, Eqs. (3.1)–(3.19))** with $\lambda = 1/2$, $a = 1 - u/3$, $b = (1-u)/2$, and exact parameter mapping*
   $$\delta(u) = \frac{8\lambda b}{a^2} = \frac{18(1 - u)}{(3 - u)^2} \in (0, 2)$$
   *($\delta \to 2$ at the thin-wall limit $u \to 0^+$; $\delta \to 0$ at the spinodal $u \to 1^-$). Defining $\Phi(u) \equiv S_3^{\mathrm{exact}}(B, \Delta p) / S_3^{\mathrm{TW}}(B, \Delta p)$ with $S_3^{\mathrm{TW}}\sqrt{2B} = \frac{8\pi}{9 u^2}$, $\Phi(u)$ is therefore a special case/reparameterization of Adams's reduced ratio $\mathcal{R}_3(\delta)$ (Eq. (3.17)), obeying*
   $$\Phi(u) = \frac{(3 - u)^5}{27(3 + u)^2}\,\mathcal{R}_3\!\left(\frac{18(1 - u)}{(3 - u)^2}\right),$$
   *where the prefactor accounts for defining $S_3^{\mathrm{TW}}$ using the exact degenerate surface tension at $u=0$ versus Adams's leading-$(2-\delta)$ expansion $\mathcal{B}_{TW3}(\delta) = \frac{16\sqrt{2}}{81}(2-\delta)^{-2}$ (Eq. (3.16)). In particular, $\lim_{u \to 0^+} \Phi(u) = 1$, and as $u \to 1^-$ the exact cubic spinodal scaling is*
   $$S_3^{\mathrm{exact}}\sqrt{2B} \;\sim\; I_3\,\frac{(1-u)^{3/2}}{(3 - u)^2},$$
   *where $I_3 = \frac{4\pi}{3}\int_0^\infty \rho^2 \phi'(\rho)^2\, d\rho$ is the exact $O(3)$ bounce action for $V_{\mathrm{cubic}}(\phi) = \frac{1}{2}\phi^2 - \frac{1}{3}\phi^3$ (and $I_3^{\mathrm{half}} = \frac{4}{9} I_3$ for $\frac{1}{2}\phi^2 - \frac{1}{2}\phi^3$).*

**Proof / Derivation.**
Differentiating gives $\partial_h V_T^{(1\mathrm{D})} = 2h(1-h)[B(1-2h) - 3\Delta p]$, which vanishes at $h=0, 1$ and $h_{\mathrm{top}} = \frac{1}{2}(1-u)$, proving $\Delta p_{\mathrm{sp}} = B/3$. Since $\sigma_0\sqrt{2B} = B/3 = \Delta p_{\mathrm{sp}}$, $\ell_w/R_c = \Delta p / (2\sigma_0\sqrt{2B}) = u/2$. Dividing $V_T^{(1\mathrm{D})}$ by $2B$ yields $\tilde V(h; u) = \frac{1}{2}h^2(1-h)^2 - \frac{u}{6}h^2(3-2h) = \frac{1-u}{2}h^2 - (1 - u/3)h^3 + \frac{1}{2}h^4$, with $\tilde\sigma_0 = \int_0^1 h(1-h)\,dh = 1/6$ and $\Delta\tilde p = u/6$, so $\tilde S_3^{\mathrm{TW}} = 16\pi(1/6)^3 / (3(u/6)^2) = 8\pi/(9u^2)$. Matching to Adams (1993) Eq. (3.1) ($\lambda=1/2, a=(3-u)/3, b=(1-u)/2$) yields $\delta = 8\lambda b/a^2 = 18(1-u)/(3-u)^2$ and $2 - \delta = 2u(3+u)/(3-u)^2$. Substituting into Adams Eqs. (3.15)–(3.16) gives $S_{E3,\mathrm{TW}}^{\mathrm{Adams}}(u) = \frac{\pi a}{2\lambda^{3/2}}\frac{16\sqrt{2}}{81}(2-\delta)^{-2} = \frac{8\pi}{243 u^2}\frac{(3-u)^5}{(3+u)^2}$, whose ratio to $\tilde S_3^{\mathrm{TW}}$ is $\frac{(3-u)^5}{27(3+u)^2}$, giving the exact identity relating $\Phi(u)$ and $\mathcal{R}_3(\delta)$. As $u \to 1^-$, rescaling $h = \frac{1-u}{3-u}\phi$ and $\tilde\rho = \sqrt{1-u}\,\rho$ maps $\tilde V$ to $\frac{(1-u)^3}{(3-u)^2}(\frac{1}{2}\phi^2 - \frac{1}{3}\phi^3) + \mathcal{O}((1-u)^4)$, yielding the $(1-u)^{3/2}/(3-u)^2$ law. By Derrick's 3D virial identity, $S_3 = \frac{2}{3} T_{\mathrm{kin}} = \frac{4\pi}{3}\int_0^\infty \rho^2 h'(\rho)^2\, d\rho$. $\square$

**Numerical verification (`data/fixed_results.json`, `verify.py`):**
- **Direct check against Adams (1993) Eq. (3.18):** Converting all 15 computed $\Phi(u)$ values to $\mathcal{R}_3(\delta(u)) = \frac{27(3+u)^2}{(3-u)^5}\Phi(u)$ and comparing against Adams's polynomial fit $\mathcal{R}_3^{\mathrm{fit}}(\delta) = \sqrt{\delta/2}(8.2938\,\delta - 5.5330\,\delta^2 + 0.8180\,\delta^3)$ gives **`max |R3_exact - R3_fit| = 0.031486`** (attained at $u = 0.60, \delta = 1.25$), directly matching Adams's stated bound `< 0.033`.
- Pure cubic constant: $I_3 = 43.6602$ (`solve_fixed.cpp` RK4: `43.660237`, independent `scipy.integrate.solve_ivp` DOP853 cross-check: `43.663606`, relative difference `7.7e-5`; half-norm $\frac{4}{9} I_3 \approx 19.406$; Adams's Eq. (3.18) fit gives spinodal coefficient `11.58` vs exact $I_3/4 = 10.92$).
- 1D curve under $p_3(h)$ (`long double` RK4 shooting, Derrick virial error $\le 3.82 \times 10^{-10}$ across all 15 points): `Phi(0.10) = 0.990294`, `Phi(0.15) = 0.978067`, `Phi(0.20) = 0.960768`, `Phi(0.25) = 0.938196`, `Phi(0.30) = 0.910070`, **`Phi(0.3375) = 0.885111`**, `Phi(0.40) = 0.835626`, `Phi(0.50) = 0.734239`, `Phi(0.60) = 0.604355`, `Phi(0.70) = 0.448820`, `Phi(0.80) = 0.277346`, `Phi(0.90) = 0.110492`, `Phi(0.95) = 0.041354`, `Phi(0.98) = 0.010816`, `Phi(0.99) = 0.003866`. The ratio $S_3\sqrt{2B} (3-u)^2/(1-u)^{3/2}$ converges monotonically downward: `2723.9` ($u=0.10$) $\to$ `144.98` ($u=0.50$) $\to$ `48.10` ($u=0.95$) $\to$ `45.37` ($u=0.98$) $\to$ `44.51` ($u=0.99$) $\to$ `43.66`.
- **Conditional coupled 2D $O(3)$ bounce at nominal `PC-12170` parameters ($B = 0.08, L = 0.18$) under $p_3(h) = h^2(3 - 2h)$:** At the thin-wall nucleation point (`Tn_tw_2d = 0.95136`, $u = 0.3283$, $\Delta p = 0.00875448$), adding $-\Delta p\, p_3(h)$ gives $S_3^{2\mathrm{D}} = 100.775$ versus thin-wall $S_3^{\mathrm{TW}} = 132.219$ — a **`+31.2%` thin-wall overestimate** (`S3_2D / S3_TW = 0.76219`, shift $\Delta(S_3/T) = -33.05$, i.e. **`2.26e14x` in $\Gamma(T_n)$**). Self-consistently under $p_3(h)$, the 2D $O(3)$ nucleation point shifts to `Tn_2d_o3 = 0.95673` (`+0.00537`) with `betaH_2d_o3 = 7044.1` (**`+31.4%`** above thin-wall `5359.3`). Across `cases 0..3`, `Tn_2d_o3` decreases monotonically with coupling (`0.95673`, `0.95668`, `0.95666`, `0.95666`) and `betaH_2d_o3` increases (`7044.1`, `7062.5`, `7067.9`, `7070.5`), while the 1D-only bounce under $p_3(h)$ (dropping $s$) overpredicts `Tn_1d_o3 = 0.96701` (`betaH = 8397.3`).
- **Interpolant-choice sensitivity test (`B = 0.08, L = 0.18, T = 0.951363985404`, `solve_bounce_2d` with `n_path = 200, dr = 0.04`):** Testing four smooth interpolants $p(h)$ sharing identical critical points $p(0)=0, p(1)=1, p'(0)=p'(1)=0$ and identical $\Delta p = 0.00875448$ ($S_3^{\mathrm{TW}} = 132.219$):

| Interpolant $p(h)$ | $S_3^{2\mathrm{D}}$ | $S_3^{2\mathrm{D}} / S_3^{\mathrm{TW}}$ | Virial error | Max PDE res. (`h` / `s`) |
| :--- | :---: | :---: | :---: | :---: |
| $3h^2 - 2h^3$ (cubic Hermite) | `100.775` | **`0.762187`** | `1.08e-5` | `7.20e-3` / `9.42e-3` |
| $6h^5 - 15h^4 + 10h^3$ (quintic) | `107.003` | **`0.809289`** | `5.08e-6` | `7.61e-3` / `1.05e-2` |
| $2h^2 - h^4$ | `120.099` | **`0.908334`** | `5.81e-6` | `7.41e-3` / `9.11e-3` |
| $4h^3 - 3h^4$ | `160.915` | **`1.217037`** | `1.76e-6` | `8.28e-3` / `9.33e-3` |

  Because even the **sign** of $S_3^{2\mathrm{D}}/S_3^{\mathrm{TW}} - 1$ reverses between `0.762` ($p_3$) and `1.217` ($4h^3-3h^4$), the thin-wall-breakdown shifts must be interpreted strictly as **conditional on the added term $-\Delta p\, p(h)$**, not as findings about `archive/solve.cpp` itself.
- *Disclosed residual:* The 2D path-deformation solver (`n_path = 200, dr = 0.04`) achieves Derrick virial error `6.92e-6` to `1.23e-5` and finite-difference PDE residuals `6.99e-3` to `7.85e-3` (`h`) and `9.33e-3` to `9.75e-3` (`s`). These are accurate enough to establish the ~24% action overestimate robustly, though not 12-digit PDE solutions.

---

## 6. Theorem 4 — Exact Thermodynamic Conventions, Sound-Wave Template Estimates (Without Turbulence), and Literature Comparison

**Statement.** *Under the standard Caprini et al. (2020, `arXiv:1910.13125`) conventions with trace anomaly $\theta = (e - 3p)/4$, enthalpy $w_+ = \frac{4}{3}\rho_r(T)$, and $\alpha_\theta \equiv \frac{4}{3}\frac{\Delta\theta(T)}{w_+(T)} = \frac{\Delta\theta(T)}{\rho_r(T)}$:*

1. *(Exact $\alpha$ convention factors.)* *Let $\alpha_L(T) = L / \rho_r(T)$ denote the quantity printed by `archive/solve.cpp` (line 68), where $\rho_r(T) = \frac{\pi^2}{30} g_* T^4$.*
   - *In the bag model ($p_+ = \frac{1}{3}a_+ T^4 - \epsilon$, $p_- = \frac{1}{3}a_- T^4$, $L = 4\epsilon$), $\Delta\theta = \epsilon = L/4$, so $\alpha_{\mathrm{bag}}(T) = \frac{1}{4}\alpha_L(T)$ (`archive/solve.cpp` inflates $\alpha$ by exactly $4\times$).*
   - *If the literal linear pressure law $\Delta p(T) = p_- - p_+ = L(1 - T/T_c)$ is treated as an exact free-energy difference, then $\Delta s = s_+ - s_- = L/T_c$, $\Delta e = e_+ - e_- = \Delta p + T\Delta s = L$, and $p_+ - p_- = -L(1 - T/T_c)$, yielding*
     $$\Delta\theta^{\mathrm{lin}}(T) = \frac{1}{4}\bigl(\Delta e - 3(p_+ - p_-)\bigr) = \frac{L}{4}\!\left(4 - \frac{3T}{T_c}\right), \qquad \alpha_\theta^{\mathrm{lin}}(T) = \frac{4 - 3T/T_c}{4}\,\alpha_L(T),$$
     *which equals $\alpha_{\mathrm{bag}}$ at $T = T_c$ and exceeds it by $+15\%$ at $T = 0.95 T_c$ (while remaining $3.48\times$ smaller than $\alpha_L$).*

2. *(Sound-wave GW template estimates without turbulence, and shock suppression.)* *Following `arXiv:1910.13125` Eqs. (6), (10), (20), (29)–(32) with $c_s = 1/\sqrt{3}$, $R_* = (8\pi)^{1/3}\max(v_w, c_s)/\beta$, $F_{\mathrm{gw},0} = 3.57 \times 10^{-5}(100/g_*)^{1/3}$, $\tilde\Omega_{\mathrm{gw}} \sim 10^{-2}$, $z_p \approx 10$, and the subsonic deflagration efficiency $\kappa_A(v_w, \alpha) \simeq v_w^{6/5}\frac{6.9\alpha}{1.36 - 0.037\sqrt{\alpha} + \alpha}$ of Espinosa et al. (2010, `arXiv:1004.4187`), $K = \kappa_A \alpha/(1+\alpha)$, shock formation completes within one Hubble time whenever $\tau_{\mathrm{sh}} H_* = H_* R_* / \sqrt{3K/4} < 1$, reducing the acoustic GW peak from Eq. (29) ($K^2 H_* R_*/c_s$) to Eq. (32) ($K^{3/2}(H_* R_*/\sqrt{c_s})^2$). **Important caveat:** These are **sound-wave-only template estimates without turbulence**, **not** total GW upper bounds. As `arXiv:1910.13125` states, omitting turbulence is a conservative choice and MHD turbulence may contribute a non-negligible additional signal whenever $\tau_{\mathrm{sh}} H_* < 1$ (which holds for `98.56%–98.78%` of realizations below).*

**Proof.** Direct thermodynamic differentiation of $f = -p$, $s = -\partial_T f$, $e = f + Ts$, and $\theta = (e-3p)/4$ (verified symbolically with `sympy` to residual `0`). The acoustic GW scaling and shock-time criterion follow directly from `arXiv:1910.13125` Eqs. (20), (29)–(32). $\square$

### Full 32,768-Realization Ensemble Summary (Means over 4,096 CRN Draws per Case)

| Case | $(c, \eta)$ | `path=-0.55` | $\sigma_{\mathrm{orig}}$ | $\sigma_{\mathrm{2D}}$ ($\Delta\%$) | $T_n^{\mathrm{orig}}$ | $T_n^{\mathrm{2D}}$ | $T_n^{\mathrm{Langer}}$ | $T_p^{\mathrm{2D}}$ | $\beta/H_n^{\mathrm{orig}}$ | $\beta/H_p^{\mathrm{fix}}$ | $\alpha_L$ | $\alpha_{\mathrm{bag}}$ | $\Omega_{\mathrm{sh}}^{\mathrm{bag}}$ | $f_p$ [Hz] | $\tau_{\mathrm{sh}} H_*<1$ |
| :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| 0 | (0.2, 0.00) | 531 | 0.085024 | 0.084678 (-0.404%) | 0.950214 | 0.950546 | 0.951375 | 0.944716 | 5317.2 | 3790.2 | 0.00675 | 0.00169 | `7.84e-23` | 0.0555 | 4046/4096 |
| 1 | (0.5, 0.00) | 0 | 0.085026 | 0.084866 (-0.186%) | 0.950213 | 0.950376 | 0.951208 | 0.944532 | 5317.2 | 3790.1 | 0.00675 | 0.00169 | `7.96e-23` | 0.0553 | 4046/4096 |
| 2 | (0.8, 0.00) | 0 | 0.085026 | 0.084922 (-0.121%) | 0.950213 | 0.950326 | 0.951159 | 0.944477 | 5317.2 | 3790.1 | 0.00675 | 0.00169 | `8.00e-23` | 0.0552 | 4046/4096 |
| 3 | (1.1, 0.00) | 0 | 0.085026 | 0.084949 (-0.090%) | 0.950213 | 0.950302 | 0.951135 | 0.944450 | 5317.2 | 3790.1 | 0.00675 | 0.00169 | `8.02e-23` | 0.0552 | 4046/4096 |
| 4 | (0.2, 0.15) | 2690 | 0.090950 | 0.090490 (-0.503%) | 0.944784 | 0.945234 | 0.946154 | 0.938932 | 4759.5 | 3416.9 | 0.00690 | 0.00173 | `1.24e-22` | 0.0498 | 4038/4096 |
| 5 | (0.5, 0.15) | 0 | 0.091766 | 0.091536 (-0.249%) | 0.944017 | 0.944256 | 0.945193 | 0.937868 | 4689.2 | 3370.0 | 0.00693 | 0.00173 | `1.35e-22` | 0.0489 | 4037/4096 |
| 6 | (0.8, 0.15) | 0 | 0.092557 | 0.092400 (-0.168%) | 0.943276 | 0.943442 | 0.944393 | 0.936983 | 4624.0 | 3325.4 | 0.00695 | 0.00174 | `1.44e-22` | 0.0481 | 4037/4096 |
| 7 | (1.1, 0.15) | 0 | 0.093342 | 0.093220 (-0.129%) | 0.942535 | 0.942667 | 0.943632 | 0.936141 | 4560.1 | 3282.0 | 0.00697 | 0.00174 | `1.53e-22` | 0.0474 | 4037/4096 |

Key consequences across all `32,768` realizations (`fail_fix = fail_2d = fail_langer = 0`):
- Using $\alpha_L$ without shock suppression gives `Om_un_L = 4.36e-20` (`case 0`) vs sound-wave bag+shock estimate `Om_sh_bag = 7.84e-23` (**`556x` larger**), and this sound-wave-only template estimate sits **~8–10 orders of magnitude below** LISA's peak sensitivity ($\sim 10^{-12}$); note this excludes any potential MHD-turbulence contribution when $\tau_{\mathrm{sh}} H_* < 1$.
- Shock suppression ($\tau_{\mathrm{sh}} H_* < 1$) occurs in **`98.56%–98.78%`** of realizations (`4037–4046/4096`).
- Evaluating $\beta/H_*$ at percolation $T_p$ rather than $T_n$ lowers it by **`28.0%–28.8%`** (`5324 -> 3790` in `case 0`).
- Including the Langer fluctuation prefactor raises $T_n$ by `+8.29e-4` to `+9.64e-4` and raises the self-consistent $\beta/H_n$ by **`+4.15%`** (`5359 -> 5582` in `case 0`).
- Note that `87.26%` (`28,592/32,768`) of the archived 50-point `converted` arrays jump from `<= 0.01` to `>= 0.99` with **zero** intermediate points because $\Delta T_{\mathrm{out}} = 0.012$ exceeds the entire transition width ($T_n - T_{30} \approx 0.0060$); the remaining `4,176/32,768` contain exactly 1 intermediate point.

### Comparison to Nonperturbative 3D-Lattice 2HDM Benchmarks (`arXiv:1904.01329`, Tables 3–4)

Kainulainen et al. (2019, `arXiv:1904.01329`) performed 3D-EFT lattice simulations at two phenomenologically allowed 2HDM benchmarks (`BM1`: $M_H=66\;\mathrm{GeV}, M_A=M_{H^\pm}=300\;\mathrm{GeV}, \mu=0$; `BM2`: $M_H=150\;\mathrm{GeV}, M_A=M_{H^\pm}=350\;\mathrm{GeV}, \mu=80\;\mathrm{GeV}, \lambda_3 \sim 4$):

| Quantity | Toy `case 0` (`solve.cpp` mean) | BM1 Lattice (`g_* = 106.75`) | BM2 Lattice (`g_* = 106.75`) |
| :--- | :---: | :---: | :---: |
| $T_c$ [GeV] | 73.56 (from $H_0=10^{-16}$) | $116.4021 \pm 0.0047$ | $112.4540 \pm 0.0145$ |
| $L/T_c^4$ | 0.182 (synthetic) | $0.603 \pm 0.023$ | $0.807 \pm 0.051$ |
| $\sigma/T_c^3$ | 0.0850 (synthetic) | $0.0270 \pm 0.0013$ | $0.0204 \pm 0.0045$ |
| $\sigma^3/(T_c L^2)$ | `1.897e-2` (at $L=0.18$) | `5.413e-5` (**350.4x smaller**) | `1.304e-5` (**1,455.2x smaller**) |
| Thin-wall $T_n/T_c$ | 0.9502 | 0.997437 | 0.998741 |
| Thin-wall $T_p/T_c$ | 0.9444 | 0.997019 | 0.998519 |
| Thin-wall $\beta/H_p$ (Langer, $\pm 1\sigma$) | 3,790 | 67,373 `[60,727, 74,883]` | 132,418 `[93,837, 199,637]` |
| $\alpha_{\mathrm{bag}}$ | 0.00169 | 0.00434 | 0.00577 |
| $\Omega_{\mathrm{sh}}^{\mathrm{bag}}$ ($v_w=0.1$ / $0.5$) | `7.84e-23` (at $v_w=0.088$) | `3.86e-24` / `6.10e-23` | `2.34e-24` / `3.70e-23` |
| $f_p$ [Hz] ($v_w=0.1$ / $0.5$) | 0.0555 | 1.215 / 1.300 | 2.311 / 2.476 |
| $\tau_{\mathrm{sh}} H_*$ ($v_w=0.1$) | 0.565 | 0.0118 | 0.0045 |

Table 4 of `arXiv:1904.01329` further demonstrates why perturbative 2HDM LISA forecasts fail at large scalar couplings: for BM2, 1-loop Arnold–Espinosa resummation overpredicts $T_c$ by `+44.5%` ($162.5$ vs $112.5\;\mathrm{GeV}$) and underpredicts $L/T_c^4$ by **`4.04x`** ($0.20$ vs $0.81$); 1-loop Parwani overpredicts $T_c$ by `+26.8%` and underpredicts $L/T_c^4$ by `-64.1%`; even 2-loop 3D EFT is off by `-6.7%` in $T_c$ and `-24.4%` in $L/T_c^4$. Subsequent literature confirms that weak quartics produce only a smooth crossover (`arXiv:2507.07759`), that resummation schemes (Partial Dressing, Parwani, Arnold–Espinosa) differ dramatically in 2HDM GW forecasts (`arXiv:2504.02024`, `arXiv:2611.26417` — up to $\sim 10^9\times$ in peak amplitude in non-conformal benchmarks), that collider–GW synergy analyses still flag strong-coupling caveats (`arXiv:2608.23679` Sec. 4.6), and that quantitative nucleation validation requires proper thermalization and matching of Langer's metastable state (`arXiv:2404.01876`, `arXiv:2505.22732`).

---

## 7. Forensic Audit of `archive/solve.cpp` and All 32,768 Realizations

1. **Exact reproduction:** `solve_fixed.cpp --dump-orig` reproduces all `32,768` archived records across all 8 scalar observables with `max_abs_diff = 0.0` (`data/orig_parity_check.json`). Pure Python 3 stdlib `verify.py` independently reproduces all 8 cases at `rep = 0` (scalars + 50-point `lnRate` and `converted` arrays) to `< 1e-5`.
2. **Defect 1 (Valley-decoupling degeneracy):** At $\alpha = -0.60$, `coupling*(s - 0.6*h^2)^2` vanishes identically, collapsing `cases 1, 2, 3` (`c = 0.5, 0.8, 1.1`) to exact equality (`max_diff = 0.0` across all 4,096 reps and all 100 vector elements).
3. **Defect 2 (Constrained quadratic family vs 2D geodesic):** Omitting S-shaped corner cutting overestimates $\sigma$ by `+0.090%` to `+0.503%` (shifting $T_n$ down by up to `-4.30e-4`).
4. **Defect 3 (Coarse Riemann quadrature & grid quantization):** At `kmax = 2000`, $\xi = \kappa\Delta T/T_n \in [0.926, 2.898]$ gives a `2.07x` mean (`3.07x` max) right-Riemann overestimate in $J$, partially cancelled by downward grid rounding ($-\Delta T/2 = -1.5\times 10^{-4}$), leaving a `[-1.38e-4, +1.77e-4]` sawtooth in $T_n$. Meanwhile, `M_3` benefits from $\mathcal{O}(\xi^4)$ Euler–Maclaurin superconvergence at `kmax=2000` but collapses in `small` mode (`rM3 = 1.48e-4`).
5. **Defect 4 (Conditional thin-wall sensitivity, not an intrinsic defect of `archive/solve.cpp`):** `archive/solve.cpp` does not define an off-coexistence finite-$T$ potential $V_T(h,s) = V(h,s) - \Delta p\, p(h)$. Conditional on adding the cubic-Hermite term $-\Delta p\, h^2(3-2h)$, the thin-wall formula overestimates the coupled 2D $O(3)$ bounce action by ~22%–24.5% (`ratio = 0.755–0.778`, i.e., thin-wall is `+28.5%–32.4%` above 2D $O(3)$), shifting $T_n$ by `+0.0054` and $\beta/H_n$ by `+31.4%`. Because other interpolants $p(h)$ with identical critical points and $\Delta p$ shift $S_3^{2\mathrm{D}}/S_3^{\mathrm{TW}}$ strongly (even exceeding `1`, see Sec. 5), these shifts are conditional on the chosen $p(h)$ rather than a property of the archived proxy alone.
6. **Defect 5 (Unresolved output sampling):** `87.26%` (`28,592/32,768`) of `converted` arrays contain zero points in $(0.01, 0.99)$, and `12.74%` (`4,176/32,768`) contain only one.
7. **Defect 6 ($\alpha$ convention, missing GW/shock suppression, CRN, missing prefactor):** $\alpha_L = 4\alpha_{\mathrm{bag}}$; shock suppression holds in `98.6%–98.8%` of realizations; all 8 cases share identical CRN draws (`max_L_spread = 8.77e-9`); the Langer prefactor is omitted; `terminalProxy = dp/hypot(0.1, dp)` is a phenomenological proxy rather than a hydrodynamic solution.
8. **What was *not* buggy:** `archive/solve.cpp`'s FRW powers ($T'^2$ in $M_0$ and $T''^{-2}$ in $x$), `betaOverH` formula for constant $(\sigma, L)$ without fluctuation prefactor, and `J` temperature Jacobian are mathematically exact under constant $g_*$. Also `c = 0.3` (`T30`) differs negligibly from $I = 0.34$ (`Tp - T30 ~ 1.2e-5`).

---

## 8. Disclosed Approximations, Limitations, and Sources

- **Synthetic proxy vs 2HDM:** All calculations analyze the `PC-12170` two-real-scalar proxy potential (and thin-wall extrapolation of `arXiv:1904.01329` BM1/BM2); they do not include 4D→3D matching, gauge fields, or lattice Monte Carlo data.
- **Discretization residuals disclosed:** `part3` uses `n_quad=96, n_modes=16, gtol=1e-9` and adaptive GL8 `rtol=1e-9`; `part4` 2D bounce uses `n_path=200, dr=0.04` (virial error `~1e-5`, PDE residual `~7e-3`–`1e-2`); `cubic_I3` agrees between RK4 (`43.6602`) and DOP853 (`43.6636`) to `7.7e-5`.
- **Self-corrected development bug:** An earlier draft of `solve_fixed.cpp` omitted `-4 log(T)` from `ln(Gamma/H^4)` in `solve_nucleation_generic`, which was caught immediately by the `kmax = 512000` ladder control (`5.91e-5` residual in `Tn`) and fixed prior to the final run (`2.22e-7` residual at `kmax = 512000`; `0.0` exact parity on all 32,768 archived records).
- **LISA sensitivity caveat:** Comparing `Omega_sh ~ 1e-22` to LISA's nominal $\sim 10^{-12}$ band is an order-of-magnitude benchmark (no full LISA SNR integral, foreground subtraction, or template matching as in `arXiv:2403.03723` is computed, nor is it needed at 10 orders of magnitude below threshold).

### Primary Sources Opened and Verified

1. C. Caprini et al., *Detecting gravitational waves from cosmological phase transitions with LISA: an update*, *JCAP* **03** (2020) 024, [doi:10.1088/1475-7516/2020/03/024](https://doi.org/10.1088/1475-7516/2020/03/024), [arXiv:1910.13125](https://arxiv.org/abs/1910.13125).
2. G. Catumba et al., *Lattice investigation of custodial two-Higgs-doublet model at weak quartic couplings*, *JHEP* **10** (2025) 214, [doi:10.1007/JHEP10(2025)214](https://doi.org/10.1007/JHEP10(2025)214), [arXiv:2507.07759](https://arxiv.org/abs/2507.07759).
3. P. Bittar, S. Roy, and C. E. M. Wagner, *Self Consistent Thermal Resummation: A Case Study of the Phase Transition in 2HDM*, *JHEP* **12** (2025) 021, [doi:10.1007/JHEP12(2025)021](https://doi.org/10.1007/JHEP12(2025)021), [arXiv:2504.02024](https://arxiv.org/abs/2504.02024).
4. S. Moretti, A. Pousette, and C. Tasillo, *When the HL-LHC is blind, LISA is deaf (but not vice versa): 2HDM collider-cosmology synergies* (2026), [arXiv:2608.23679](https://arxiv.org/abs/2608.23679).
5. Y.-B. Zhao, J.-W. Li, and Z.-W. Wang, *Thermal Resummation Effects on Electroweak Phase Transitions and Gravitational Waves in Conformal and Non-Conformal 2HDMs* (2026), [arXiv:2611.26417](https://arxiv.org/abs/2611.26417).
6. K. Kainulainen, V. Keus, L. Niemi, K. Rummukainen, T. V. I. Tenkanen, and V. Vaskonen, *On the validity of perturbative studies of the electroweak phase transition in the Two Higgs Doublet model*, *JHEP* **06** (2019) 075, [doi:10.1007/JHEP06(2019)075](https://doi.org/10.1007/JHEP06(2019)075), [arXiv:1904.01329](https://arxiv.org/abs/1904.01329).
7. T. Gorda, A. Helset, L. Niemi, T. V. I. Tenkanen, and D. J. Weir, *Three-dimensional effective theories for the two Higgs doublet model at high temperature*, *JHEP* **02** (2019) 081, [doi:10.1007/JHEP02(2019)081](https://doi.org/10.1007/JHEP02(2019)081), [arXiv:1802.05056](https://arxiv.org/abs/1802.05056).
8. J. O. Andersen et al., *Nonperturbative Analysis of the Electroweak Phase Transition in the Two Higgs Doublet Model*, *Phys. Rev. Lett.* **121**, 191802 (2018), [doi:10.1103/PhysRevLett.121.191802](https://doi.org/10.1103/PhysRevLett.121.191802), [arXiv:1711.09849](https://arxiv.org/abs/1711.09849).
9. O. Gould and J. Hirvonen, *Effective field theory approach to thermal bubble nucleation*, *Phys. Rev. D* **104**, 096015 (2021), [doi:10.1103/PhysRevD.104.096015](https://doi.org/10.1103/PhysRevD.104.096015), [arXiv:2108.04377](https://arxiv.org/abs/2108.04377).
10. J. Hirvonen, J. Löfgren, M. J. Ramsey-Musolf, P. Schicho, and T. V. I. Tenkanen, *Computing the gauge-invariant bubble nucleation rate in finite temperature effective field theory*, *JHEP* **07** (2022) 135, [doi:10.1007/JHEP07(2022)135](https://doi.org/10.1007/JHEP07(2022)135), [arXiv:2112.08912](https://arxiv.org/abs/2112.08912).
11. O. Gould, S. Güyer, and K. Rummukainen, *First-order electroweak phase transitions: a nonperturbative update*, *Phys. Rev. D* **106**, 114507 (2022), [doi:10.1103/PhysRevD.106.114507](https://doi.org/10.1103/PhysRevD.106.114507), [arXiv:2205.07238](https://arxiv.org/abs/2205.07238).
12. A. Ekstedt, P. Schicho, and T. V. I. Tenkanen, *DRalgo: a package for effective field theory approach for thermal phase transitions*, *Comput. Phys. Commun.* **288**, 108725 (2023), [doi:10.1016/j.cpc.2023.108725](https://doi.org/10.1016/j.cpc.2023.108725), [arXiv:2205.08815](https://arxiv.org/abs/2205.08815).
13. A. Ekstedt, O. Gould, and J. Hirvonen, *BubbleDet: A Python package to compute functional determinants for bubble nucleation*, *JHEP* **12** (2023) 056, [doi:10.1007/JHEP12(2023)056](https://doi.org/10.1007/JHEP12(2023)056), [arXiv:2308.15652](https://arxiv.org/abs/2308.15652).
14. P. Athron, C. Balázs, A. Fowlie, L. Morris, and L. Wu, *Cosmological phase transitions: from perturbative particle physics to gravitational waves*, *Prog. Part. Nucl. Phys.* **135**, 104094 (2024), [doi:10.1016/j.ppnp.2023.104094](https://doi.org/10.1016/j.ppnp.2023.104094), [arXiv:2305.02357](https://arxiv.org/abs/2305.02357).
15. O. Gould, A. Kormu, and D. J. Weir, *A nonperturbative test of nucleation calculations for strong phase transitions*, *Phys. Rev. D* **111**, L051901 (2025), [doi:10.1103/PhysRevD.111.L051901](https://doi.org/10.1103/PhysRevD.111.L051901), [arXiv:2404.01876](https://arxiv.org/abs/2404.01876).
16. J. Hirvonen and O. Gould, *Langer's nucleation rate reproduced on the lattice* (2025), [arXiv:2505.22732](https://arxiv.org/abs/2505.22732).
17. C. Caprini et al., *Gravitational waves from first-order phase transitions in LISA: reconstruction pipeline and physics interpretation*, *JCAP* **10** (2024) 020, [doi:10.1088/1475-7516/2024/10/020](https://doi.org/10.1088/1475-7516/2024/10/020), [arXiv:2403.03723](https://arxiv.org/abs/2403.03723).
18. J. Ellis, M. Lewicki, and J. M. No, *On the Maximal Strength of a First-Order Electroweak Phase Transition and its Gravitational Wave Signal*, *JCAP* **04** (2019) 003, [doi:10.1088/1475-7516/2019/04/003](https://doi.org/10.1088/1475-7516/2019/04/003), [arXiv:1809.08242](https://arxiv.org/abs/1809.08242).
19. J. Ellis, M. Lewicki, J. M. No, and V. Vaskonen, *Gravitational wave energy budget in strongly supercooled phase transitions*, *JCAP* **06** (2019) 024, [doi:10.1088/1475-7516/2019/06/024](https://doi.org/10.1088/1475-7516/2019/06/024), [arXiv:1903.09642](https://arxiv.org/abs/1903.09642).
20. J. R. Espinosa, T. Konstandin, J. M. No, and G. Servant, *Energy Budget of Cosmological First-order Phase Transitions*, *JCAP* **06** (2010) 028, [doi:10.1088/1475-7516/2010/06/028](https://doi.org/10.1088/1475-7516/2010/06/028), [arXiv:1004.4187](https://arxiv.org/abs/1004.4187).
21. A. D. Linde, *Decay of the false vacuum at finite temperature*, *Nucl. Phys. B* **216**, 421–445 (1983), [doi:10.1016/0550-3213(83)90293-6](https://doi.org/10.1016/0550-3213(83)90293-6).
22. A. H. Guth and E. J. Weinberg, *Cosmological consequences of a first-order phase transition in the SU(5) grand unified model*, *Phys. Rev. D* **23**, 876–885 (1981), [doi:10.1103/PhysRevD.23.876](https://doi.org/10.1103/PhysRevD.23.876).
23. F. C. Adams, *General solutions for tunneling of scalar fields with quartic potentials*, *Phys. Rev. D* **48**, 2800 (1993), [doi:10.1103/PhysRevD.48.2800](https://doi.org/10.1103/PhysRevD.48.2800), [arXiv:hep-ph/9302321](https://arxiv.org/abs/hep-ph/9302321).
