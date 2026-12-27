# Finite-Temperature Unified Hadron-Quark Crossover Equation of State: Exact Stability Theorems, 80-Digit Lattice/QHC Certifications, Convex $(n_B, T, Y_e)$ Solver, and Primary-Source Audits

**Problem:** PC-003733 (*Finite-temperature unified hadron-quark crossover equation of state for binary neutron-star mergers*, `nuclear`, `partially_resolved`)  
**Classification:** Strictly `partial result` (PC-003733 remains open; no 3+1D GRHD BNS merger simulation, neutrino transport, nonlinear GW waveform extraction, hyperons, CFL meson condensation, or microscopic finite-$T$ nuclear-pasta/NSE crust is performed; cold $s/n_B = 0$ uses a matched 2-piece analytic polytropic crust below $n_{\rm cc} = 0.60\,n_0$).

---

## 1. Executive Summary & Relation to Earlier Open Submissions

Open issues [#8614](https://github.com/OpenRSI-Foundation/physics-commons/issues/8614) (`Schuture`) and [#8846](https://github.com/OpenRSI-Foundation/physics-commons/issues/8846) (`TianyuCodings`) both build phenomenological log-sum-exp finite-$T$ crossover EOS tables (`Togashi` or `RMF` + thermal pions joined to color-superconducting NJL quark matter) and report hot nonrotating TOV sequences. Notably, they disagree on the sign of $M_{\max}(s/n_B = 2) - M_{\max}(0)$ (non-monotonic rise then fall in `#8614`; monotonic decrease in `#8846`), `#8614` exhibits a $C_V < 0$ edge point, and `#8846` worked offline without opening any primary arXiv papers.

This partial result advances PC-003733 along four complementary, rigorously verified fronts:

1. **Exact SymPy thermodynamic, convexity, causality, $\Gamma_{\rm th}$, lattice-QCD, and tidal/GW-scaling proofs (`src/thermo_crossover_proofs.py` $\to$ `data/thermo_proofs_results.json`):** Theorems 1–4 explain structurally why grand-canonical log-sum-exp ($\gamma > 0$) preserves convexity unconditionally, why QHC-like pressure-bump stiffening ($\gamma < 0$) obeys a sharp Schur-complement stability threshold, why canonical Helmholtz log-sum-exp necessarily breaks either $C_V > 0$ or $\chi_{BB} > 0$, why deconfinement and falling BCS gaps drive $\Gamma_{\rm th} < 1$ and $P_{\rm th} < 0$, why ray-wise 4D $T'$-expansions carry a Maxwell curl obstruction, and why low-density LSE pressure leakage imposes a lower bound on $\gamma$ (Corollary 1d).
2. **80-digit outward-rounded `python-flint` (Arb/ACB) certifications (`src/arb_eos_certify.py` $\to$ `data/arb_eos_certifications.json`):** Audits Wuppertal–Budapest 2014 (`1309.5258`, `anc/WB-EoS.dat`), HotQCD 2014 (`1407.6387`, `tab_fin.tex`), chiral crossover lines (`1812.08235`, `2002.02821`), Parotto et al. BEST 3D Ising constants (`1805.05249`), the `2102.06660` dimensional witness, exact BCS thermal pressure integrals and `2512.16720` $T^*/s(T^*)$ constants, and `2610.18103` KAN $\Gamma_{\rm th}$ fit bounds.
3. **Zero-dependency ISO C++17 convex grand-canonical $(n_B, T, Y_e)$ crossover EOS & hot-TOV solver (`src/crossover_eos_tov.cpp`, revision-1 `v9` $\to$ `data/crossover_eos_results.json`):** Nonlinear $\sigma\omega\rho\text{-}\omega\rho$ RMF + thermal pions joined via grand-canonical softmax ($\gamma = 0.30\,\mathrm{fm}^3\,\mathrm{MeV}^{-1}$) to 3-flavor vector-repulsive bagged quarks ($B^{1/4} = 170\,\mathrm{MeV}$, $G_V = 4.5\times 10^{-6}\,\mathrm{MeV}^{-2}$, unpaired baseline; BCS 2SC $H_D = 3.8\times 10^{-6}\,\mathrm{MeV}^{-2}$ tested separately in the melting check and at $T = 20\,\mathrm{MeV}$). Achieves $1015/1015$ converged ($\max \text{rel err} = 9.85\times 10^{-11}$), stable & causal points ($C_V > 0$, $\chi_{BB} > 0$, $\det H_2 > 0$, $0.0277 \le c_s^2 \le 0.6838$), `max_maxwell_rel_err_fd = 0.00110`, $461/461$ strictly converged TOV EOS rows ($\max \text{rel } n_B \text{ err} = 9.20\times 10^{-11}$, strictly monotone $P, \varepsilon, w_Q$ on every sequence), genuine hadronic-to-quark crossover ($w_Q = 6.16\times 10^{-4}$ at $n_0$ where $P_Q = -21.9\,\mathrm{MeV}\,\mathrm{fm}^{-3}$, rising monotonically to $w_Q^c = 0.539\text{--}0.997$ across $s/n_B = 0\text{--}4$), cold $M_{\max} = 2.0151\,M_\odot$, **monotonically decreasing** $M_{\max}(s/n_B)$ (`2.0151 -> 1.8719` $M_\odot$), negative $P_{\rm th}$ down to $-196.4\,\mathrm{MeV}\,\mathrm{fm}^{-3}$ ($\Gamma_{\rm th} \in [-0.841, 1.812]$), an exact mirror-flip numerical witness of Theorem 1b, and 12 complete (non-placeholder) ad hoc $\Gamma_{\rm th}$ comparison rows.
4. **Verbatim primary-source errata & consistency audit ledger (`data/errata_ledger.json`, validated by `src/literature_audit.py`):** 12 verified findings (`E1`–`E12`: 3 major, 3 moderate, 6 minor) across opened open-access arXiv LaTeX sources, plus 7 verified-consistent continuum table and equation audits.

---

## 2. Exact Theorems (SymPy-Certified)

All algebraic identities below are verified identically (`residual == 0`) in `src/thermo_crossover_proofs.py` (`sympy 1.14.0`).

### Theorem 1 — Grand-Canonical Log-Sum-Exp Crossover, QHC Bump Obstruction, & Canonical Saddle Obstruction

Let $P_H(T, \mu_B, \mu_Q)$ and $P_Q(T, \mu_B, \mu_Q)$ be $C^2$ convex grand-canonical pressures (so $\nabla^2 P_{H,Q} \succ 0$), and define for $\gamma \neq 0$:

$$
P_\gamma(T, \mu_B, \mu_Q) = \frac{1}{\gamma} \ln\!\left(e^{\gamma P_H} + e^{\gamma P_Q}\right), \qquad w_Q = \frac{e^{\gamma P_Q}}{e^{\gamma P_H} + e^{\gamma P_Q}}, \qquad w_H = 1 - w_Q.
$$

Then:

1. **Exact gradient & Maxwell symmetry:** $(s, n_B, n_Q) = \nabla P_\gamma = w_H \nabla P_H + w_Q \nabla P_Q$, and $\partial_a \partial_b P_\gamma = \partial_b \partial_a P_\gamma$ identically.
2. **Exact rank-1 Hessian update:** With $\mathbf{d} = \nabla P_Q - \nabla P_H$ and $\bar{H}_P = w_H H_{P_H} + w_Q H_{P_Q}$,
   $$
   H_{P_\gamma} = \bar{H}_P + \gamma w_H w_Q \, \mathbf{d}\mathbf{d}^T, \qquad \frac{\det H_{P_\gamma}}{\det \bar{H}_P} = 1 + \gamma w_H w_Q \, \mathbf{d}^T \bar{H}_P^{-1} \mathbf{d}.
   $$
3. **Corollary 1a ($\gamma > 0$, Maxwell-regularizing crossover):** $H_{P_\gamma} \succ 0$ unconditionally for all $\gamma > 0$, guaranteeing $C_V > 0$, $\chi_{BB} > 0$, $\chi_{QQ} > 0$, and $\det H > 0$ wherever $H_{P_H}, H_{P_Q} \succ 0$.
4. **Corollary 1b ($\gamma < 0$, QHC-like pressure-bump stiffening):** Local thermodynamic stability holds **if and only if**
   $$
   |\gamma| w_H w_Q \, \mathbf{d}^T \bar{H}_P^{-1} \mathbf{d} < 1.
   $$
   Violating this Schur-complement bound forces $\det H_{P_\gamma} < 0$ (spinodal instability / negative $C_V$ or $\chi_{BB}$).
5. **Maxwell-limit sound speed:** Along coexistence ($P_H = P_Q$) as $\gamma \to +\infty$, with $w = Ts + \mu_B n_B$ and $\mathbf{d} = (d_s, d_n)^T$,
   $$
   c_{s,\infty}^2 = \frac{(n_B d_s - s d_n)^2}{w \left(d_n^2 \bar{h}_{TT} - 2 d_n d_s \bar{h}_{TB} + d_s^2 \bar{h}_{BB}\right)},
   $$
   which vanishes identically at $T = 0$ ($s = d_s = 0$) and at any Clausius–Clapeyron tangent point ($s_Q / n_Q = s_H / n_H$).
6. **Corollary 1c (Canonical Helmholtz saddle obstruction):** In canonical variables $(T, n_B)$, the Helmholtz free-energy density $f$ is concave in $T$ ($f_{TT} < 0$) and convex in $n_B$ ($f_{nn} > 0$). Scalar log-sum-exp $f_\gamma = -\gamma^{-1}\ln(e^{-\gamma f_H} + e^{-\gamma f_Q})$ adds $-\gamma v_H v_Q (\partial_a f_Q - \partial_a f_H)^2$ to **both** $f_{TT}$ and $f_{nn}$: hence $\gamma > 0$ breaks convexity in $n_B$ ($\chi_{BB} < 0$ risk), while $\gamma < 0$ breaks concavity in $T$ ($C_V < 0$ risk).
7. **Corollary 1d (Low-density pressure-leakage floor):** At low density where $P_H > P_Q$ and $P_H > 0$, the softmax potential adds $\Delta P_{\rm leak} = \gamma^{-1} \ln(1 + e^{-\gamma(P_H - P_Q)}) \approx \gamma^{-1} e^{-\gamma(P_H - P_Q)}$ (and $\ln(2)/\gamma$ at equality). Suppressing outer-core/crust pressure contamination below $\epsilon_P P_H$ requires $\gamma(P_H - P_Q) \gtrsim \ln[1/(\gamma P_H \epsilon_P)]$. Empirically, increasing $\gamma$ from $0.055$ (`v6`, leakage floor $\ln(2)/0.055 = 12.6\,\mathrm{MeV}\,\mathrm{fm}^{-3}$) to $0.22\,\mathrm{fm}^3\,\mathrm{MeV}^{-1}$ (`v8`) eliminated spurious inflation of $R_{1.4}$ and $M_{\max}$.

### Theorem 2 — Exact $\Gamma_{\rm th}(n_B, T, Y_e)$, Negative-$P_{\rm th}$ Criterion, & BCS Asymptotics

1. **3D Schur complement for $C_V$:** Writing $H_3 = \nabla^2 P(T, \mu_B, \mu_Q)$ with number-susceptibility block $\chi$ and mixed vector $\mathbf{c}_T = (\chi_{TB}, \chi_{TQ})^T$,
   $$
   C_V = T \left(\chi_{TT} - \mathbf{c}_T^T \chi^{-1} \mathbf{c}_T\right) = T \frac{\det H_3}{\det \chi} > 0, \qquad \left(\frac{\partial P}{\partial T}\right)_{n_B, n_Q} = s - \mathbf{n}^T \chi^{-1} \mathbf{c}_T.
   $$
2. **Exact negative-$P_{\rm th}$ criterion at fixed $(n_B, Y_e)$:**
   $$
   \left(\frac{\partial P}{\partial T}\right)_{n_B, Y_e} = -n_B^2 \left(\frac{\partial (s/n_B)}{\partial n_B}\right)_{T, Y_e}.
   $$
   Hence thermal pressure softens ($\Gamma_{\rm th} < 1$, and eventually $P_{\rm th} < 0$) whenever entropy per baryon **increases** with baryon density across deconfinement or gap-reduction windows.
3. **Exact degenerate Landau Fermi-liquid limit (fixed $Y_i = \rho_i / \rho_b$):**
   For single species, $\Gamma_{\rm th}(n_B, T\to 0) = \frac{5}{3} - \frac{n_B}{m_L^*} \frac{dm_L^*}{dn_B}$. For multi-species mixtures with level-density weights $a_i = (\pi^2/2) m_{L_i}^* / p_{Fi}^2$,
   $$
   \Gamma_{\rm th} = 1 + \frac{2}{3} \frac{\sum_i a_i \rho_i Q_i}{\sum_i a_i \rho_i}, \qquad Q_i = 1 - \frac{3}{2} \frac{\rho_b}{m_{L_i}^*} \left.\frac{\partial m_{L_i}^*}{\partial \rho_b}\right|_{Y_i}.
   $$
   For ultrarelativistic electrons ($m_{L_e}^* = p_{Fe} \propto \rho_b^{1/3}$), this yields $\Gamma_{\rm th} = 4/3$. Replacing $\rho_b$ with $\rho_i$ (as in `arXiv:2610.18103` L594, `E4`) yields $\frac{5}{3} - \frac{1}{2}\frac{n_B}{m^*}\frac{dm^*}{dn_B}$ in SNM ($Y_n = Y_p = 1/2$) and $\frac{5}{3} - \frac{Y_e}{3}$ for ultrarelativistic electrons.
4. **Exact BCS color-superconducting low-$T$ limit ($T \ll \Delta(n_B)$):** From $P_{\rm BCS} = C \bar\mu^2 T^{3/2} \Delta^{1/2} e^{-\Delta/T}$,
   $$
   \lim_{T\to 0^+} \left[1 + \frac{(\partial P_{\rm BCS}/\partial T)_{n_B}}{(\partial \varepsilon_{\rm BCS}/\partial T)_{n_B}}\right] = 1 + \frac{n_B}{\Delta} \frac{d\Delta}{dn_B}.
   $$
   Rising $\Delta(n_B)$ boosts $\Gamma_{\rm th}$ above $5/3$, while falling $\Delta(n_B)$ drives $\Gamma_{\rm th} < 1$ (and $< 0$ when $d\ln\Delta/d\ln n_B < -1$).
5. **Exact adiabatic sound speed & conformal invariance:** In 2D $(T, \mu_B)$ variables,
   $$
   c_s^2 = \frac{n_B^2 h_{TT} - 2 n_B s h_{TB} + s^2 h_{BB}}{(Ts + \mu_B n_B)(h_{TT} h_{BB} - h_{TB}^2)},
   $$
   which reduces identically to $c_s^2 = 1/3$ for any conformally invariant pressure $P = T^4 F(\mu_B/T)$.

### Theorem 3 — Lattice-QCD Taylor/$T'$-Expansions, Curl Obstruction, BEST 3D Ising, & SB Limits

1. **Inverted $T'$-expansion (`2102.06660`):** From $T'(T, \hat\mu_B) = T(1 + \kappa_2^{BB}\hat\mu_B^2 + \kappa_4^{BB}\hat\mu_B^4)$ matching $\chi_1^B/\hat\mu_B = \chi_2^B(T')$,
   $$
   \kappa_2^{BB}(T) = \frac{\chi_4^B(T)}{6 T {\chi_2^B}'(T)}, \qquad \kappa_4^{BB}(T) = \frac{3 {\chi_2^B}'(T)^2 \chi_6^B(T) - 5 {\chi_2^B}''(T) \chi_4^B(T)^2}{360\, \mathbf{T}\, {\chi_2^B}'(T)^3}.
   $$
   Omitting $T$ in the denominator (`2102.06660` L535, `E1`) gives $\kappa_4^{\rm pub}/\kappa_4^{\rm exact} = T$.
2. **4D directional $T'$-expansion (`2504.01881`):** All 15 terms of $X_4^{\theta,\varphi}$ and $\lambda_2^{\theta,\varphi} = [X_4 - (\overline{X}_4/\overline{X}_2) X_2] / (6 T X_2')$ verify identically.
3. **Exact Maxwell curl obstruction:** Applying ray-wise rescaling $n_B = \mu_B(a_B + d_B(l_B\mu_B^2 + l_Q\mu_Q^2))$, $n_Q = \mu_Q(a_Q + d_Q(l_B\mu_B^2 + l_Q\mu_Q^2))$ yields nonzero curl $\partial_{\mu_B} n_Q - \partial_{\mu_Q} n_B = -2\mu_B\mu_Q(d_B l_Q - d_Q l_B)$ unless $d_B l_Q = d_Q l_B$; similarly radial vector fields $(X_1^{\theta,\varphi}/r)\boldsymbol{\mu}$ have nonzero curl generically. Exact Maxwell consistency requires integrating $X_1^{\theta,\varphi}$ radially to a single scalar potential $p(T, \boldsymbol{\mu})$.
4. **BEST 3D Ising parametric ODE (`1805.05249`):** $g(\theta) = c_0 + c_1(1-\theta^2) + c_2(1-\theta^2)^2 + c_3(1-\theta^2)^3$ satisfies the scaling ODE identically (`residual == 0`), and $\alpha_1 = \arctan(2\kappa\mu_{BC}/T_0)$ matches $dT_c/d\mu_B|_{\mu_{BC}}$.
5. **Exact $N_c = 3, N_f = 3$ Stefan–Boltzmann limits:** $p_{\rm id}/T^4 = 95\pi^2/180$, $\chi_2^B = 1/3$, $\chi_4^B = 2/(9\pi^2)$, $\chi_2^Q = 2/3$, $\chi_{11}^{BQ} = 0$, $\chi_{11}^{BS} = -1/3$.

### Theorem 4 — QHC Quintic Hermite Interpolation, Hinderer $k_2$, & GW $f_2$ Scaling

1. **QHC quintic uniqueness & midpoint obstruction:** Matching $(P, P', P'')$ at $\mu_L, \mu_U$ yields Hermite determinant $-4(L-U)^9$ (unique iff $U \neq L$). However, positive endpoint curvatures do not guarantee interior convexity: $(L, U, p_L, n_L, \chi_L, p_U, n_U, \chi_U) = (0, 1, 0, 1, 1, 1/10, 1, 1)$ gives $P''(1/2) = -1/2 < 0$.
2. **Hinderer (2008) $k_2$ formula (`2510.23750` L320–323):** Denominator coefficients of $C^0\dots C^4$ vanish identically, and the $C^5$ ratio reproduces the exact Newtonian Love number $k_2 = (2 - y)/(2y + 6)$.
3. **Dynamical GW frequency scaling:** From $f_2 \sim \sqrt{M/R^3}$, $d(\ln f_2)/d(\ln R) = -3/2$ at fixed mass $M$.

---

## 3. 80-Digit Arb/ACB Certifications (`data/arb_eos_certifications.json`)

Computed at `ctx.dps = 80` with `python-flint 0.9.0` (`acb.integral` outward-rounded balls):

- **WB 2014 (`1309.5258`, Eq. `fit_function`, $t = T/200\,\mathrm{MeV}$):** Across $T \in \{110, 140, 150, 155, 200, 250, 300, 400, 500\}\,\mathrm{MeV}$, $\max z = 0.9306$ against `anc/WB-EoS.dat`; exact speed-of-sound dip $c_{s,\min}^2 = 0.14232796$ at $T_{\min} = 139.42\,\mathrm{MeV}$.
- **HotQCD 2014 (`1407.6387`, Eq. `eosfit`, $p_{\rm id} = 95\pi^2/180 = 5.208957878352717$):** Across $T \in \{130, 145, 150, 155, 200, 250, 300, 350, 400\}\,\mathrm{MeV}$, $\max |\Delta p / p| = 0.00765$ and $\max |\Delta c_s^2| = 0.00726$ vs `tab_fin.tex`; exact dip $c_{s,\min}^2 = 0.14432402$ at $T_{\min} = 147.40\,\mathrm{MeV}$.
- **Chiral crossover lines $T_c(\mu_B)$ (implicit root with propagated error):**
  - HotQCD 2019 (`1812.08235`): $T_c(100, 200, 300\,\mathrm{MeV}) = 155.73 \pm 1.53$, $153.30 \pm 2.68$, $148.87 \pm 11.95\,\mathrm{MeV}$.
  - WB 2020 (`2002.02821`): $T_c(100, 200, 300\,\mathrm{MeV}) = 157.01 \pm 0.62$, $153.77 \pm 0.86$, $147.07 \pm 2.68\,\mathrm{MeV}$.
- **BEST 3D Ising (`1805.05249`):** $\theta_0 = 1.153694438119473519037867566$ (published `1.154`), $c_0 = 0.0424369$, $c_1 = 0.3213285$, $c_2 = -1.2037533$, $c_3 = -0.0012603$.
- **`2102.06660` dimensional witness ($T = 145\,\mathrm{MeV}$, $\kappa_4^{\rm true} = 3\times 10^{-4}$):** $\kappa_4^{\rm exact} = 0.0003000000000000000$ (error $\le 5.12\times 10^{-83}$) vs $\kappa_4^{\rm pub} = 0.0435$ (ratio `145.0000000000000`).
- **BCS & `2512.16720` thermal integrals:**
  - $T_c^{\rm BCS}/\Delta_0 = e^\gamma/\pi = 0.56693295865554876555787517240442$; CFL $2^{+1/3} e^\gamma/\pi = 0.7142907684893057$ vs inverted $2^{-1/3} e^\gamma/\pi = 0.4499749874826309$.
  - Relative error of `2512.16720` Eq. (`paired_single`) Laplace formula vs exact Arb integral $J(y) = 2\int_0^\infty \ln(1 + e^{-\sqrt{x^2+y^2}})\,dx$: `26.1%` ($y=1$), `14.8%` ($y=2$), `10.4%` ($y=3$), `6.63%` ($y=5$), `4.33%` ($y=8$), `2.96%` ($y=12$).
  - Inflection-point audit (`tau* = T*/Tc`, `dP/dtau` at `T*`): 2SC ($T_c = 0.57\Delta_3$) gives $\tau^* = 0.903860$ (pub `0.9039`), $dP^\Delta/dT|_{T^*} = 6.42482\,T_c = 7.10820\,T^*$ (pub `8.944 * T*`, ratio `1.2583`). CFL ($T_c = 2^{+1/3}\cdot 0.57\Delta_3$) gives $\tau^* = 0.886352$ (pub `0.8889`), $dP^\Delta/dT|_{T^*} = 12.09260\,T_c = 13.64312\,T^*$ (pub `12.09 * T*`); using $2^{-1/3}$ yields $\tau^* = 0.941802$.
- **`2610.18103` KAN $\Gamma_{\rm th}$ fit bounds ($0.08 \le \rho_b \le 1.0\,\mathrm{fm}^{-3}$, $5 \le T \le 100\,\mathrm{MeV}$, $0 \le \beta \le 1$):** Set 1 $\in [1.4565, 1.8790]$; Set 2 $\in [1.5077, 1.8165]$ (strictly inside $(1, 2)$, purely hadronic).

---

## 4. Certified C++17 $(n_B, T, Y_e)$ Crossover EOS & Hot-TOV Results (`v9`, `data/crossover_eos_results.json`)

> **Revision-1 Erratum to Earlier `v8` Solver Output:** Review correctly caught three defects in the initial `v8` submission (`B^{1/4} = 156 MeV`, `G_V = 6.5e-6`, `H_D = 3.8e-6`, `gamma = 0.22`): (i) `solve_beta_eq` lacked a convergence check and silently missed targets at `0.5, 0.6, 0.7 n_0` (solving to `0.09, 0.98, 1.00 n_0` across the RMF liquid-gas / BCS Clogston discontinuity) and near `6.4-6.7 n_0` and `s/nB = 1`; (ii) `w_Q` was already `0.15` at `n_0` (where `P_Q < 0`), rose to `0.39` near `2.5 n_0`, and fell to `0.33` near `5 n_0` because `n_{B,Q} < n_{B,H}` there; (iii) all 12 `adhoc_gamma_th_comparison` rows emitted `0` placeholders for `R_16`, `M_th_BBJ`, and `df2/f2`. Re-running the original `v8` parameters on converged rows `n_B >= 0.80 n_0` only (`old_v8_postfix_diagnostic` in JSON) collapses cold `R_14` from `13.256` to `11.447 km` for **both** 2SC (`M_max = 2.1425`) and unpaired (`M_max = 2.1427`) — **eliminating the spurious `+2.024 km` 2SC shift completely** — and raises `s/nB = 1` `R_14` to `11.680 km` (reversing the spurious drop). Accordingly, the `v8` non-monotonic `M_max(s/nB)` claim, `+2.02 km` 2SC shift claim, quark-core claim for `v8`, and "massive overprediction" ad hoc claim are all **withdrawn** and replaced by the strictly converged, monotonic `v9` results below.

Parameters (`src/crossover_eos_tov.cpp`, compiled with `g++ -O2 -std=c++17 -Wall -Wextra`, zero warnings, zero external libraries):
- Hadronic RMF: $(g_\sigma/m_\sigma)^2 = 10.35\,\mathrm{fm}^2$, $(g_\omega/m_\omega)^2 = 5.65\,\mathrm{fm}^2$, $(g_\rho/m_\rho)^2 = 4.65\,\mathrm{fm}^2$, $b_\sigma = 0.00380$, $c_\sigma = 0.00260$, $\Lambda_v = 0.040$, plus neutral thermal $\pi^{+,0,-}$ bath ($\mu_\pi = 0$). Saturation properties: $n_0 = 0.163\,\mathrm{fm}^{-3}$, $E/A = -18.64\,\mathrm{MeV}$, $K_0 = 328.4\,\mathrm{MeV}$, $J_{\rm sym} = 31.09\,\mathrm{MeV}$, $M^*/M_N = 0.7343$.
- Quark sector (`v9` baseline: 3-flavor $u, d, s$, $N_c = 3$, $m_u = m_d = 5.5\,\mathrm{MeV}$, $m_s = 115\,\mathrm{MeV}$): $B^{1/4} = 170\,\mathrm{MeV}$ ($B = 108.8\,\mathrm{MeV}\,\mathrm{fm}^{-3}$), $G_V = 4.5\times 10^{-6}\,\mathrm{MeV}^{-2}$, Polyakov-suppressed thermal gluons, **unpaired baseline** ($H_D = 0$) in TOV tables to avoid the sharp $T = 0.5\,\mathrm{MeV}$ first-order Clogston–Chandrasekhar discontinuity in `solve_beta_eq`. Standalone BCS 2SC melting check ($H_D = 3.8\times 10^{-6}\,\mathrm{MeV}^{-2}$, $\Lambda_D = 620\,\mathrm{MeV}$, $\bar\mu^* = 450\,\mathrm{MeV}$): $\Delta_0 = 104.24\,\mathrm{MeV}$, $T_c = 56.18\,\mathrm{MeV}$, $T_c/\Delta_0 = 0.5389$ (vs weak-coupling $0.5669$), plus a converged finite-$T$ ($T = 20\,\mathrm{MeV}, Y_e = 0.30$) 2SC ablation profile (note: comparing $H_D > 0$ at $T = 20\,\mathrm{MeV}$ against the unpaired $H_D = 0$ cold cache yields $\varepsilon_{\rm th} < 0$ at $7.55\text{--}8.05\,n_0$ because pairing lowers the ground-state energy, so $\Gamma_{\rm th}$ is emitted as `null` there).
- Crossover: grand-canonical log-sum-exp with $\gamma = 0.30\,\mathrm{fm}^3\,\mathrm{MeV}^{-1}$. All first/second derivatives are analytic via the envelope + implicit-function theorem Schur complement (exact panel splits at $p_F$, $p_F \pm 10T$, and mismatch Fermi momenta).
- **Crust / low-density treatment:** Cold $s/n_B = 0$ (`T = 0.5 MeV`) integrates the uniform core EOS for $n_B \in [0.60, 8.00]\,n_0$ (above the uniform RMF liquid-gas transition) and attaches a thermodynamically exact matched 2-piece analytic cold polytropic crust below $n_{\rm cc} = 0.60\,n_0$ ($\Gamma_{\rm inner} = 1.28$ for $n_{\rm drip} = 2.6\times 10^{-4}\,\mathrm{fm}^{-3} \le n_B < n_{\rm cc}$; $\Gamma_{\rm outer} = 4/3$ down to $n_{\min} = 10^{-7}\,\mathrm{fm}^{-3}$, $P_{\rm surf} = 8.11\times 10^{-11}\,\mathrm{MeV}\,\mathrm{fm}^{-3}$). Cold core-only results (no crust, $P_{\rm surf} = 0.00560\,\mathrm{MeV}\,\mathrm{fm}^{-3}$) are reported alongside for exact transparency. Hot isentropic sequences ($s/n_B = 1, 2, 3, 4$, trapped $Y_L = 0.35, s/n_B = 2$) use the uniform microscopic EOS directly with **no** cold crust (`n_min = 0.50, 0.30, 0.20, 0.10, 0.80 n_0`, respectively, with $P_{\rm surf} = 0.01\,P(n_{\min})$).

### Grid Certification, Strict Convergence Checks, & Theorem 1b Verification

- **1,015-point grid** ($n_B/n_0 \in [1.05, 8.05]$ step $0.25$, strictly above RMF SNM saturation $1.019\,n_0$; $T \in \{0.5, 10, 20, 40, 60, 80, 100\}\,\mathrm{MeV}$; $Y_e \in \{0.05, 0.15, 0.30, 0.45, 0.55\}$):
  - Converged (`rel_err < 1e-9`): **1015/1015** (`max_rel_err = 9.85e-11`, hard-abort enforced)
  - $C_V > 0$: **1015/1015**; $\chi_{BB} > 0$: **1015/1015**; $\det H_2 > 0$: **1015/1015**
  - $0 < c_s^2 \le 1$: **1015/1015** ($c_s^2 \in [0.02765, 0.68384]$)
  - Independent centered FD Maxwell check (25 points): `max_maxwell_rel_err_fd = 0.00110` (`max_sym = 0.00102`).
  - Thermal response: $\Gamma_{\rm th} \in [-0.8410, 1.8122]$ (`Gamma_th_min` at $8.05\,n_0, 20\,\mathrm{MeV}, Y_e = 0.55$; `Gamma_th_max` at $1.55\,n_0, 10\,\mathrm{MeV}, Y_e = 0.30$), with `262` strictly negative-$P_{\rm th}$ points (min $P_{\rm th} = -196.42\,\mathrm{MeV}\,\mathrm{fm}^{-3}$ at $8.05\,n_0, 60\,\mathrm{MeV}, Y_e = 0.55$ where deconfinement shifts $w_Q$ from $0.044$ cold to $0.999$ hot).
- **TOV EOS table & step convergence (`461` rows, hard-abort enforced):** `max_rel_nB_err = 9.20e-11`, `max_rel_Q_err = 9.84e-11`, `max_rel_YL_err = 8.88e-11`, `max_abs_sb_err = 9.91e-6`, `all_monotone_P = true`, `all_monotone_eps = true`, `all_monotone_wQ = true`. Production RK4 step `dr = 0.005 km` vs `0.0025 km` yields `|dR_14| = 0.000251 km` and `|dM_max| = 9.12e-9 M_sun` (vs `dr = 0.010 km`: `|dR_14| = 0.000031 km`).
- **Theorem 1b Schur-complement test ($T = 40\,\mathrm{MeV}$, $\mu_Q = -60\,\mathrm{MeV}$, $\mu_{B,\rm coex} = 1439.87\,\mathrm{MeV}$, $\gamma_{\rm crit} = -0.062085\,\mathrm{fm}^3\,\mathrm{MeV}^{-1}$):**
  - Subcritical ($0.7\gamma_{\rm crit}$): $\det H_2 = +1.32081\times 10^{-5} > 0$.
  - Supercritical ($1.3\gamma_{\rm crit}$): $\det H_2 = -1.32081\times 10^{-5} < 0$.

### Cold $\beta$-Equilibrated Monotonic Crossover Profile (`cold_beta_eq_wQ_profile`)

| $n_B/n_0$ | $P_H$ [$\mathrm{MeV}\,\mathrm{fm}^{-3}$] | $P_Q$ [$\mathrm{MeV}\,\mathrm{fm}^{-3}$] | $P$ [$\mathrm{MeV}\,\mathrm{fm}^{-3}$] | $w_Q$ | $Y_e$ |
| :---: | :---: | :---: | :---: | :---: | :---: |
| 0.6 | 0.512 | $-33.07$ | 0.560 | $4.21\times 10^{-5}$ | 0.0248 |
| 1.0 | 2.778 | $-21.86$ | 2.972 | $6.16\times 10^{-4}$ | 0.0440 |
| 1.5 | 9.424 | $-4.91$ | 9.907 | 0.0134 | 0.0612 |
| 2.0 | 21.24 | $+12.61$ | 21.99 | 0.0699 | 0.0516 |
| 2.5 | 40.67 | $+34.68$ | 41.62 | 0.1422 | 0.0372 |
| 3.0 | 69.39 | $+64.85$ | 70.53 | 0.2038 | 0.0271 |
| 4.0 | 152.3 | $+149.3$ | 153.7 | 0.2907 | 0.0153 |
| 5.0 | 260.5 | $+258.7$ | 262.2 | 0.3644 | 0.0079 |
| 6.0 | 384.2 | $+383.5$ | 386.3 | 0.4504 | 0.0036 |
| 6.5 | 448.5 | $+448.5$ | 450.8 | 0.5031 | 0.0022 |
| 7.0 | 512.4 | $+513.3$ | 515.2 | 0.5642 | 0.0012 |
| 7.5 | 574.6 | $+576.4$ | 577.9 | 0.6348 | 0.0006 |
| 8.0 | 633.6 | $+636.7$ | 637.8 | 0.7156 | 0.0002 |

Low-density matter ($n_B \le n_0$) is $> 99.9\%$ hadronic ($w_Q = 6.16\times 10^{-4}$ at $n_0$ despite $P_Q < 0$), $P_Q$ turns positive before $w_Q$ reaches $0.03$, and $w_Q$ rises **strictly monotonically** through $0.50$ near $6.5\,n_0$ to $0.716$ at $8\,n_0$ (and up to $1.000$ on the hot isentropes).

### Hot Isentropic TOV Sequences ($\beta$-eq, Unpaired `v9` Baseline) & Ablations

| Sequence | $n_{\min}/n_0$ | $M_{\max}$ [$M_\odot$] | $R_{1.4}$ [km] | $R_{1.6}$ [km] | $R_{M_{\max}}$ [km] | $n_B^c/n_0$ | $T_c$ [MeV] | $w_Q(n_0)$ | $w_Q^c$ | $M_{\rm th}^{\rm BBJ}$ [$M_\odot$] |
| :--- | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| $s/n_B = 0$ (matched crust) | $6.25\times 10^{-7}$ | 2.0151 | 12.487 | 12.301 | 10.898 | 6.8 | 0.5 | $6.16\times 10^{-4}$ | 0.539 | 3.038 |
| $s/n_B = 0$ (core only, no crust) | 0.60 | 2.0149 | 11.796 | 11.754 | — | — | 0.5 | $6.16\times 10^{-4}$ | 0.539 | 2.956 |
| $s/n_B = 1$ (uniform mic.) | 0.50 | 2.0067 | 12.063 | 11.969 | 10.759 | 6.7 | 19.7 | $1.04\times 10^{-3}$ | 0.578 | 2.985 |
| $s/n_B = 2$ (uniform mic.) | 0.30 | 1.9788 | 13.123 | 12.777 | 11.148 | 6.5 | 35.6 | $3.57\times 10^{-3}$ | 0.694 | 3.078 |
| $s/n_B = 3$ (uniform mic.) | 0.20 | 1.9314 | 15.754 | 14.498 | 11.830 | 6.4 | 46.9 | 0.0161 | 0.874 | 3.227 |
| $s/n_B = 4$ (uniform mic.) | 0.10 | 1.8719 | 29.689 | 18.819 | 13.044 | 6.2 | 57.5 | 0.0524 | 0.997 | 3.464 |
| Trapped $Y_L = 0.35$, $s/n_B = 2$ | 0.80 | 2.0767 | 13.284 | 13.115 | — | — | 40.5 | $1.62\times 10^{-5}$ | 0.295 | 3.192 |

Key revised physics findings:
- **Monotonically decreasing $M_{\max}(s/n_B)$:** Decreases strictly from $2.0151$ ($s=0$) to $2.0067$ ($s=1$), $1.9788$ ($s=2$), $1.9314$ ($s=3$), and $1.8719\,M_\odot$ ($s=4$) as the genuinely quark-dominated core grows monotonically from $w_Q^c = 0.539$ to $0.997$. This agrees qualitatively with `#8846` and **reverses** our withdrawn `v8` claim of a peak at $s/n_B = 2$.
- **Crust vs thermal expansion in $R_{1.4}$:** Apples-to-apples without a cold crust, $R_{1.4}$ **increases monotonically** with entropy: $11.796$ ($s=0$ core) $\to 12.063$ ($s=1$) $\to 13.123$ ($s=2$) $\to 15.754$ ($s=3$) $\to 29.689\,\mathrm{km}$ ($s=4$). Adding the matched cold analytic crust to $s=0$ contributes $+0.691\,\mathrm{km}$ ($R_{1.4} = 12.487\,\mathrm{km}$, $M_{\max}$ shifts by $+0.0002\,M_\odot$).
- **Finite-$T$ 2SC ablation (no cold-star shift claimed):** Because $H_D = 3.8\times 10^{-6}\,\mathrm{MeV}^{-2}$ produces a first-order Clogston jump at $T = 0.5\,\mathrm{MeV}$, no cold-star 2SC $\Delta R_{1.4}$ claim is made. On the smooth $Y_e = 0.30, T = 20\,\mathrm{MeV}$ slice, 2SC turns on above $3.55\,n_0$ ($\Delta = 54.3 \to 106.5\,\mathrm{MeV}$ across $4.05\text{--}8.05\,n_0$), shifting $P_{\rm th}$ from $-14.2$ (unpaired) to $-39.8\,\mathrm{MeV}\,\mathrm{fm}^{-3}$ at $8.05\,n_0$.

### Complete 12-Row Ad Hoc $\Gamma_{\rm th}$ Supplement Comparison (Zero Placeholders)

Cold baseline (`cold_core` + matched 2-piece analytic cold crust down to $10^{-7}\,\mathrm{fm}^{-3}$) supplemented by $\varepsilon_{\rm th}(n_B) = K_{\rm th} n_B^{\Gamma_{\rm th}}$, $P_{\rm th} = (\Gamma_{\rm th} - 1)\varepsilon_{\rm th}$, matched to $\varepsilon_{\rm hot}(n_{\rm match}) - \varepsilon_{\rm cold}(n_{\rm match})$. Every row has $M_{\min} \in [0.30, 0.88]\,M_\odot < 1.6\,M_\odot$ and genuine non-zero $R_{1.6}$ and $M_{\rm th}^{\rm BBJ}$ (note the caveat that the microscopic $s=2, 3$ tables truncate at $P_{\rm surf} \approx 0.004\,\mathrm{MeV}\,\mathrm{fm}^{-3}$ without a low-density crust whereas the supplemented cold baseline extends to $P_{\rm surf} \approx 10^{-10}\,\mathrm{MeV}\,\mathrm{fm}^{-3}$):

| $s/n_B$ | $n_{\rm match}/n_0$ | $\Gamma_{\rm th}$ | $M_{\max}$ [$M_\odot$] | $R_{1.6}$ [km] | $M_{\rm th}^{\rm BBJ}$ [$M_\odot$] | $\Delta M_{\max}$ (mic $-$ ad hoc) | $\Delta M_{\rm th}$ (mic $-$ ad hoc) | $\Delta f_2/f_2$ proxy ($1.6\,M_\odot$) |
| :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| 2 | 1.5 | 1.50 | 2.0414 | 14.140 | 3.289 | $-0.0625$ | $-0.2115$ | $+0.1446$ |
| 2 | 1.5 | 1.75 | 2.1119 | 14.651 | 3.405 | $-0.1331$ | $-0.3277$ | $+0.1919$ |
| 2 | 1.5 | 2.00 | 2.2065 | 15.109 | 3.536 | $-0.2276$ | $-0.4579$ | $+0.2316$ |
| 2 | 3.0 | 1.50 | 2.0383 | 13.906 | 3.260 | $-0.0594$ | $-0.1826$ | $+0.1218$ |
| 2 | 3.0 | 1.75 | 2.0875 | 13.982 | 3.309 | $-0.1086$ | $-0.2310$ | $+0.1293$ |
| 2 | 3.0 | 2.00 | 2.1385 | 13.992 | 3.349 | $-0.1597$ | $-0.2716$ | $+0.1303$ |
| 3 | 1.5 | 1.50 | 2.0832 | 17.814 | 3.661 | $-0.1518$ | $-0.4341$ | $+0.2792$ |
| 3 | 1.5 | 1.75 | 2.2400 | 19.150 | 3.936 | $-0.3087$ | $-0.7094$ | $+0.3644$ |
| 3 | 1.5 | 2.00 | 2.4281 | 19.463 | 4.166 | $-0.4967$ | $-0.9392$ | $+0.3826$ |
| 3 | 3.0 | 1.50 | 2.0700 | 16.519 | 3.545 | $-0.1386$ | $-0.3187$ | $+0.1835$ |
| 3 | 3.0 | 1.75 | 2.1711 | 16.519 | 3.648 | $-0.2397$ | $-0.4211$ | $+0.1835$ |
| 3 | 3.0 | 2.00 | 2.2678 | 16.221 | 3.709 | $-0.3364$ | $-0.4824$ | $+0.1593$ |

Compared against the microscopic `v9` crossover EOS, constant-$\Gamma_{\rm th}$ supplements systematically **overpredict** $M_{\max}$ by $0.059\text{--}0.497\,M_\odot$ and $M_{\rm th}^{\rm BBJ}$ by $0.183\text{--}0.939\,M_\odot$ (modest at $s/n_B = 2, \Gamma_{\rm th} = 1.50$, growing substantial at $s/n_B = 3, \Gamma_{\rm th} = 2.00$ matched at $1.5\,n_0$) — substantially milder than the withdrawn buggy `v8` claim of $M_{\max} = 2.665\text{--}4.037\,M_\odot$.

---

## 5. Primary-Source Errata Ledger (`data/errata_ledger.json`, `12/12` Verified)

| ID | arXiv | File:Line | Severity | Defect Summary & Correction |
| :--- | :--- | :--- | :--- | :--- |
| `E1` | `2102.06660` | `eos_resum_v8.tex:535` | **major** | $\kappa_4^{BB}(T)$ omits $T$ in denominator (`360 (\chi_2^{B'})^3` $\to$ `360 T (\chi_2^{B'})^3`); ratio `pub/exact = T` (`145x` at $T=145\,\mathrm{MeV}$). |
| `E2` | `2512.16720` | `main.tex:457` | **major** | CFL $T_c^{\rm 2SC\to NQM}$ writes $2^{-1/3} T_c^{\rm BCS}$ instead of $2^{+1/3} T_c^{\rm BCS}$; explains $\sim 10\,\mathrm{MeV}$ underprediction in App. `Delta_t`. |
| `E3` | `2512.16720` | `main.tex:486-487` | **major** | Linear extrapolation writes `8.944 T*` (2SC; exact `7.1082 T* = 6.4248 T_c`, `+25.8%` jump) and `12.09 T*` (CFL; exact `13.6431 T* = 12.0926 T_c`, `-11.4%` jump). |
| `E4` | `2610.18103` | `mT_qmf.tex:594` | moderate | Multi-species $Q_i$ writes $\rho_i dm_{L_i}^*/d\rho_b$ instead of $\rho_b (\partial m_{L_i}^*/\partial \rho_b)|_{Y_i}$; missing $1/Y_i$ contradicts L600 in SNM and shifts electrons from $4/3$ to $5/3 - Y_e/3$. |
| `E5` | `2512.16720` | `main.tex:354` | moderate | Writes `+\frac{1}{24}(\partial^3 s/\partial T^4) T^3` instead of `+\frac{1}{24}(\partial^3 s/\partial T^3) T^4`. |
| `E6` | `2512.16720` | `main.tex:337` | moderate | Defines $\tilde c_i = \partial^i(P/T^4)/\partial(T/\mu_B)^i|_{T=0}$ without subtracting singular $P(0,\mu_B)/T^4$. |
| `E7` | `1309.5258` | `eos_16.tex:515` | minor | Uses $t$ in Eq. (`fit_function`) without defining $t = T/(200\,\mathrm{MeV})$ in text. |
| `E8` | `1805.05249` | `replacement.tex:198` | minor | Writes $h = (\partial F/\partial M)_h$ instead of $(\partial F/\partial M)_r$ (ODE and $c_0\text{--}c_3$ remain exact). |
| `E9` | `2512.16720` | `main.tex:343` | minor | Missing `+` before `\frac{1}{24} c_4(\mu_B) T^4`. |
| `E10` | `2512.16720` | `main.tex:494` | minor | Prose writes $c_n = \partial P/\partial T$ instead of $\partial^n P/\partial T^n$. |
| `E11` | `2512.16720` | `main.tex:1020,1024` | minor | Writes $\partial s^2/\partial T^2$ and $\partial s^3/\partial T^3$ instead of $\partial^2 s/\partial T^2, \partial^3 s/\partial T^3$. |
| `E12` | `2512.16720` | `main.tex:935,479` | minor | Spelling `"isopsin-symmetric"` and CFL $\tau^* = 0.8889$ vs exact `0.8864` (`2^{1/3}\cdot 0.57`) / `0.8871` (`2^{1/3}e^\gamma/\pi$). |

**Verified-OK audits (not errata):** `1309.5258/anc/WB-EoS.dat` (62 rows, $\max z(\varepsilon-3p=I)=0.541\sigma$, $\max z(\varepsilon+p=s)=0.216\sigma$); `1407.6387/tab_fin.tex` (55 rows, $\max|\varepsilon-3p-I|=0.0080$, $\max|\varepsilon+p-s|=0.0090$, $\max|s/C_V-c_s^2|=0.00081$); `1407.6387` $p_{\rm id}=95\pi^2/180$; `1805.05249` $g(\theta)$ ODE & $\alpha_1$; `2504.01881` all 15 quartic $X_4^{\theta,\varphi}$ coefficients; `2510.23750` Hinderer $k_2$ formula; `2512.16720` Eq. (`paired_single`) & (`result_mismatch`) Laplace asymptotics.

---

## 6. Limitations & What Remains Open

1. **No 3+1D GRHD merger simulations or GW spectra:** `M_th_BBJ` and $\Delta f_2 / f_2 = -\frac{3}{2}\Delta R/R$ are semi-analytic TOV proxies only; nonlinear shock heating, differential rotation, neutrino transport, and GW phase evolution remain open.
2. **Analytic cold crust only; no hyperons, meson condensates, or CFL phase in the C++17 solver:** Cold $s/n_B = 0$ uses a thermodynamically exact matched 2-piece analytic polytropic crust ($\Gamma_{\rm inner} = 1.28$, $\Gamma_{\rm outer} = 4/3$) below $0.60\,n_0$, while hot $s/n_B \ge 1$ sequences integrate the uniform microscopic EOS directly down to $n_{\min}$ without a crust; adding a microscopic finite-$T$ nuclear statistical equilibrium / pasta crust, pion/kaon condensation, and 3-flavor CFL pairing remains open. Also, the `v9` baseline TOV tables are unpaired ($H_D = 0$) to avoid the sharp $T = 0.5\,\mathrm{MeV}$ Clogston jump; a full mixed-phase Clogston construction remains open.
3. **Model dependence:** Crossover parameters $(B^{1/4}, G_V, H_D, \gamma)$ are phenomenological; RMF saturation $E/A = -18.64\,\mathrm{MeV}$ and $K_0 = 328.4\,\mathrm{MeV}$ are slightly overbound/stiff relative to empirical nuclear saturation ($E/A \approx -16\,\mathrm{MeV}$, $K_0 \approx 240\,\mathrm{MeV}$).
4. **No copyrighted redistribution:** No arXiv tarballs or `.tex` source files are included in this repository.

---

## 7. Primary Sources Opened

1. Baym, Hatsuda, Kojo, Powell, Song & Takatsuka (2018), *Rep. Prog. Phys.* 81, 056902 — `arXiv:1707.04966`
2. Baym, Furusawa, Hatsuda, Kojo & Togashi (2019), *ApJ* 885, 42 — `arXiv:1903.08963`
3. Kojo, Baym & Hatsuda (2022), *ApJ* 934, 46 — `arXiv:2111.11919`
4. Huang et al. (2022), *PRL* 129, 181101 — `arXiv:2203.04528`
5. Borsányi et al. (2014), *PLB* 730, 99 — `arXiv:1309.5258` (+ `anc/WB-EoS.dat`)
6. Bazavov et al. / HotQCD (2014), *PRD* 90, 094503 — `arXiv:1407.6387` (+ `tab_fin.tex`)
7. Bazavov et al. / HotQCD (2019), *PLB* 795, 15 — `arXiv:1812.08235`
8. Borsányi et al. (2020), *PRL* 125, 052001 — `arXiv:2002.02821`
9. Borsányi et al. (2021), *PRL* 126, 232001 — `arXiv:2102.06660`
10. Parotto et al. (2020), *PRC* 101, 034901 — `arXiv:1805.05249`
11. Gholami, Hofmann & Buballa (2025), *PRD* 111, 014006 — `arXiv:2408.06704`
12. Fujimoto, Fukushima, Hotokezaka & Kyutoku (2024) — `arXiv:2408.10298`
13. Abuali, Borsányi et al. (2025) — `arXiv:2504.01881`
14. Zhu & Li (2025), *Study of Neutron Star Properties under the Two-Flavor Quark NJL Model* — `arXiv:2510.23750`
15. Gholami, Hofmann, Mroczek & Noronha-Hostler (2025) — `arXiv:2512.16720`
16. Grundler & Li (2026) — `arXiv:2602.06696`
17. Sun, Mathews & Kedia (2026) — `arXiv:2609.16330`
18. Han, Sun, Zhu & Li (2026) — `arXiv:2610.18103`
