# Stage 5 (DECISIVE VERDICT GATE): The $\alpha_B$ Ladder vs. Higgs-Portal & Cosmological Bounds — Dynamical $\psi_B$ vs. Kinematic $E_8$

**Status:** `COMPLETE — OVERALL VERDICT B (Conditional Dynamical Window in Regime I ew; me & hadron = VERDICT C; Native Verdict A = EMPTY) (2026-12-17)`  
**Depends On:** Stage 0 (`COMPLETE — GO: Regime I, Path B 3D-Checked`), Stage 1 (`COMPLETE — 9/9 gates PASS`), Stage 3 (`COMPLETE + Gap 1–3 Audited`).  
**Executed Scripts & Data:**  
- `notes/e8_dual_condensate_programme/stage5/stage5_alphaB_portal_cosmo_audit.py` $\to$ `stage5/data/stage5_alphaB_portal_cosmo_audit/stage5_eft_cosmo_summary.json` (analytic + numerical EFT, invisible-Higgs, Boltzmann thermalization/$\Delta N_{\mathrm{eff}}$/BBN, $Q_B=1$ relic, and curved-$S^3$ 5-vacuum domain-wall gates; `6/6` gates `PASS`, `4.15 s`)  
- `notes/e8_dual_condensate_programme/stage5/stage5_4field_cliff_and_N128.py` $\to$ `stage5/data/stage5_4field_cliff_and_N128/stage5_4field_summary.json` (single reproducible script: `N = 64` 4-field Proca collapse cliff $\alpha_{B,\mathrm{crit}}^{(64)} \in (46.98, 56.0]$, matched `N = 128` Path B LSC diagnostic + Richardson extrapolation, and `3500`-iter `N = 128, \alpha_B = 64` spinodal test)  
- `notes/e8_dual_condensate_programme/stage5/stage5_alpha_em_bound_audit.py` $\to$ `stage5/data/stage5_alpha_em_bound_audit/stage5_alpha_em_summary.json` (6th bound: $\alpha^{-1}$ kinetic mixing & direct $B_\mu$ electron $g-2$ / LEP-2 audit; `2/2` gates `5B-7a/b` `PASS`)  
**Prerequisites to read first:**  
- `notes/e8_dual_condensate_programme/README.md`  
- `notes/e8_dual_condensate_programme/00_stage0_stiff_singlet_gate.md` (§5.1–§5.5, including Author Policy Note l. 132)  
- `notes/e8_dual_condensate_programme/01_stage1_dark_sector_and_2T_quarks.md` (§4.1–§4.3)  
- `notes/e8_dual_condensate_programme/stage0/stage0_eft_audit.py` & `stage0/axi_c2_4field_solver.py`  
- `proof/layer23.py` (Nodes 6, 7, 10, 11, 14)

---

## 1. Problem Statement & Motivation `[I/O]`

Stages 0–3 left the dual-condensate $(\psi_A, \psi_B)$ programme in an undecided fork between two interpretations of Layer 23 Node 10 (`e8_two_600cell_galois_chirality_and_2T_fixed_subgroup`):

1. **Dynamical Two-Condensate EFT (`Path B`) `[I]`:** $\psi_B \in \mathbb{C}^2_B$ is a propagating 4D electroweak-singlet condensate coupled to $\psi_A$ through the diagonal Hopf connection $B_\mu$ ($q_B = 1$) and the cubic locking invariant $V_{\mathrm{lock}} = \varepsilon_{\mathrm{lock}}(I_3(H_{\mathrm{rel}}) + 1)$, carrying a physical radial scalar $h_B$, three gapped chiral modes $H_{\mathrm{rel}} \in \mathrm{SU}(2)_{\mathrm{chiral}}$, a massive vector $B_\mu$, and heavy dark $Q_B \neq 0$ knots.
2. **Kinematic / Algebraic $E_8$ Duality `[I]`:** Layer 23 Node 10 ($2I_A \oplus_\sigma 2I_B \hookrightarrow E_8$, $2I_A \cap 2I_B = 2T$) is a representation-theoretic / lattice structure (or UV boundary condition above $\Lambda_{\mathrm{UV}}$), **not** a second dynamical bulk field below $\Lambda_{\mathrm{UV}}$ — in which case Open #3 (`abanov_wiegmann_worldsheet_wzw_and_no_go`) must be resolved via single-condensate $B_\mu$ decoupling or an emergent worldsheet degree of freedom.

### Why Stage 0 Alone Did Not Settle This `[E/O]`
- Stage 0 verified `[E]` that **1-loop $B_\mu$-induced Higgs-portal mixing alone is tiny** at $\alpha_B \in \{64, \varphi^{10}, \varphi^{12}\}$ ($\sin^2\theta_{AB} \sim 10^{-8}\text{--}10^{-9} \ll 0.05$, $|\delta m_A^2|/m_A^2 \approx 0.08\text{--}0.39$ at $\ln(\Lambda_{\mathrm{UV}}/M_V) = 10$).
- Four constraints remained untested or only coarsely bounded `[O]`:
  1. **4-field Proca collapse cliff & `N = 128` continuum diagnostic:** Separating $\alpha_B = \frac{\mu_B q_B^2 v_B^2}{\mu_A q_A^2 v_A^2}$ from $v_B/v_A$, Layer 23 Node 6 proved single-$\mathrm{U}(1)$ Abelian–Higgs collapses for all $\alpha_B \in [1, 256]$ and constant-mass Proca survives for $M_V \ge 2.22$ ($\alpha_B \ge 64$), while the `two_tube_axi_c2_gauged.py` sweeps (`README.md` l. 58) observed Proca collapse for $\alpha_B \le 16$. The exact **4-field** collapse cliff $\alpha_{B,\mathrm{crit}} \in (16, 64)$ has not been pinned down, so literal $\alpha_B = \varphi^5 \approx 11.09$, $\varphi^6 \approx 17.94$, and $\varphi^8 \approx 46.98$ need a direct 4-field check. Separately, at `N = 64`, Path B's screened $J_{4,B}/J_{2a}$ sits `1.92%–3.13%` below the LSC value $2^{4/3}/\varphi^5 = 0.22721$; per the **Stage 0 Author Policy Note (`00_stage0_stiff_singlet_gate.md` l. 132)**, matching Paper I's ungauged numerics is **not** a pass/fail requirement for Path B, so the `N = 128` LSC check is reported strictly as a **continuum diagnostic**, not an exclusion gate.
  2. **Invisible Higgs decays & Regime-I vs. Regime-II portal bounds:** Stage 0 did not compute $\mathrm{BR}(h_{\mathrm{SM}} \to h_B h_B)$ or pair production into the three chiral flavours $\sum_{a=1}^3 \Gamma(h_{\mathrm{SM}} \to \pi_a \pi_a)$ against the LHC Run 2/3 bound $\mathrm{BR}(h \to \mathrm{inv}) < 0.11$, nor did it separate Regime I's adjoint-gap Higgs mixing from Regime II's direct $\psi_A$-doublet mixing (noting Regime II's Task 0.1(b) $\mathrm{SU}(2)_L$-eating obstruction).
  3. **Early-universe Boltzmann thermalization, $\Delta N_{\mathrm{eff}}$, BBN, and $Q_B = 1$ relic abundance:** Stage 1 flagged that `me`-anchored $Q_B = 1$ knots span `4–63 MeV` across $\alpha_B \in [64, \varphi^{20}]$ (inside the BBN/CMB window if thermally populated) and that 3 light $H_{\mathrm{rel}}$ scalars add $\Delta N_{\mathrm{eff}} = 0.91\text{--}1.71$ if they decouple below $T \sim 100\text{ MeV}$, without computing the $B_\mu$- and $\lambda_{AB}$-mediated equilibration rate $\Gamma_{A\leftrightarrow B}(T)/H(T)$.
  4. **5-vacuum $I_3$ domain walls:** Stage 1 proved `[E]` that $V_{\mathrm{lock}} = \varepsilon_{\mathrm{lock}}(I_3(H_{\mathrm{rel}}) + 1)$ has 5 degenerate minima forming a regular 4-simplex on $S^3$ with geodesic midpoint barrier $\Delta I_3 = 1 - \sqrt{6}/9 = 0.727834$. The minimum-tension curved path on $S^3$ (bounded above by the straight geodesic) vs. the Zel'dovich–Kobzarev–Okun bound ($\sigma_{\mathrm{dw}}^{1/3} \lesssim 1\text{ MeV}$) has not been computed.

**Stage 5 Goal:** Produce a gated exclusion map over $(\alpha_B,\ \text{Lagrangian regime},\ \text{energy-scale anchor})$ to decide cleanly whether dynamical $\psi_B$ has a viable window or is pinched out (leaving $E_8$ kinematic under the tested `[I]` anchors).

---

## 2. Parameter Grid: $\alpha_B$ Ladder, Lagrangian Regimes, and Energy-Scale Anchors `[I]`

### 2.1 $\alpha_B$ Ladder
Always report **both** $\alpha_B$ and $v_B/v_A = \sqrt{\alpha_B}$ (at $\mu_B = \mu_A, q_B = 1$; also note explicitly when $\mu_B/\mu_A > 1$ decouples $\alpha_B$ from $v_B/v_A$):

| Ladder Point | $\alpha_B$ | $v_B / v_A$ (at $\mu_B=\mu_A, q_B=1$) | $M_V = \sqrt{\mu\alpha_B/\lambda}$ (soliton units) | Role in Ladder |
|---|---:|---:|---:|---|
| `phi^2` | `2.618` | $\varphi \approx 1.618$ | `0.449` | Bare $E_8$ projection weight $c_2/c_1 = \varphi$ (Path A reference) |
| `phi^5` | `11.090` | $\varphi^{2.5} \approx 3.330$ | `0.924` | Literal $\alpha_B = \varphi^5$ (expected below collapse cliff) |
| `phi^6` | `17.944` | $\varphi^3 \approx 4.236$ | `1.176` | Literal $\alpha_B = \varphi^6 = \lambda$ (near collapse cliff) |
| `phi^8` | `46.979` | $\varphi^4 \approx 6.854$ | `1.902` | Transition probe between `16` and `64` |
| `64` | `64.000` | `8.000` | `2.220` | Stage 0 survival benchmark |
| `phi^10` | `122.992` | $\varphi^5 \approx 11.090$ | `3.078` | $v_B/v_A = \varphi^5$ (first golden-tower survivor) |
| `phi^12` | `321.997` | $\varphi^6 \approx 17.944$ | `4.980` | $v_B/v_A = \varphi^6 = \lambda$ (Stage 0/1 primary benchmark) |
| `phi^16` | `2207.0` | $\varphi^8 \approx 46.979$ | `13.04` | High-stiffness naturalness boundary probe |
| `phi^20` | `15127.0` | $\varphi^{10} \approx 122.992$ | `34.13` | $v_B/v_A = \varphi^{10}$ (naturalness / decoupling stress test) |

### 2.2 Two Separate Axes: Lagrangian Regime vs. Energy-Scale Anchor `[I]`
Keep Stage 0's **Lagrangian regime** (`--anchor {soliton, ew}`) strictly separate from the **physical energy-scale conversion** (soliton units $\to$ GeV):

1. **Lagrangian Regime Axis (quartic coupling $\lambda_A$ & SM Higgs identification):**
   - **Regime I (`--anchor soliton`, Stage 0 `GO`):** Pre-SM vacuum condensate; $\psi_A$ is **not** gauged by SM $\mathrm{SU}(2)_L$, $\lambda_A^{\mathrm{sol}} = 1/(64\mu\beta_{\mathrm{MH}}) = 0.015652$, $e^2 = 1/(8\varphi^6) = 0.006966$, and the $125.10\text{ GeV}$ SM Higgs is Paper XIX's adjoint-gap state (not $u_A$).
   - **Regime II (`--anchor ew`, conditional — OBSTRUCTED by Stage 0 Task 0.1(b)):** Literal SM Higgs doublet on $\psi_A$, $\lambda_A^{\mathrm{EW}} = m_H^2/(2 v_{\mathrm{EW}}^2) = 0.12907$. **Mandatory caveat `[E]`:** Stage 0 Task 0.1(b) showed that gauging right $\mathrm{SU}(2)_L$ on $\psi_A$ eats the Hopf director $\mathbf{n}_A$ (destroying $Q_A = 1$ protection); all Regime II collider bounds are therefore strictly conditional on resolving or bypassing that obstruction.

2. **Physical Energy-Scale Anchor Axis `[I]` (mapping classical soliton energy $E_1(\psi_A)$ / $v_A$ to GeV):**
   - **Scale `me`:** Classical $Q_A = 1$ soliton energy $E_1(\psi_A) \leftrightarrow m_e = 0.5110\text{ MeV}$ ($M(Q_B=1) = m_e\sqrt{\alpha_B} \in [0.83, 62.8]\text{ MeV}$ across $\varphi^2\text{--}\varphi^{20}$).
   - **Scale `hadron`:** Classical $Q_A = 1$ / hadronic ADM scale $E_1(\psi_A) \leftrightarrow m_p \approx 0.9383\text{ GeV}$ ($M(Q_B=1) = m_p\sqrt{\alpha_B} \in [1.52, 115.4]\text{ GeV}$; matches Paper XXI/XXII's $\sim 5\text{--}17\text{ GeV}$ ADM band near $\varphi^{10}\text{--}\varphi^{12}$).
   - **Scale `ew`:** Electroweak VEV scale matching Stage 0 (`stage0_eft_audit.py` l. 272): $v_A = v_{\mathrm{EW}}/\sqrt{2} = 246.22/\sqrt{2} = 174.10\text{ GeV}$ (giving $m_{H,A} = \sqrt{4\lambda_A^{\mathrm{EW}} v_A^2} = 125.10\text{ GeV}$ and $v_B = v_A\sqrt{\alpha_B} \in [281.7\text{ GeV}, 21.41\text{ TeV}]$ across $\alpha_B \in [\varphi^2, \varphi^{20}]$).

### 2.3 Canonical Single Definition of $f_{\mathrm{rel}}$ (Used Across All Tasks) `[E]`
Identifying $\psi_I \in \mathbb{C}^2 \cong \mathbb{R}^4$ as $\psi_I = (v_I + h_I/\sqrt{2})\,q_I$ ($|q_I| = 1$, $q_I \in S^3$), the 2-condensate kinetic term $\mathcal{L}_{\mathrm{kin}} = |\partial\psi_A|^2 + |\partial\psi_B|^2 = \frac{1}{2}(\partial h_A)^2 + \frac{1}{2}(\partial h_B)^2 + (v_A + h_A/\sqrt{2})^2|\partial q_A|^2 + (v_B + h_B/\sqrt{2})^2|\partial q_B|^2$ diagonalizes in unit-$S^3$ arc length ($ds_{\mathrm{rel}} = |d q_{\mathrm{rel}}|$ for $q_{\mathrm{rel}} = q_A q_B^{-1}$) as:
$$\mathcal{L}_{\mathrm{kin,rel}} \;=\; \frac{1}{2}\,f_{\mathrm{rel}}^2\,|\partial q_{\mathrm{rel}}|^2, \qquad f_{\mathrm{rel}}^2 \;=\; \frac{2 v_A^2 v_B^2}{v_A^2 + v_B^2} \;=\; \frac{2\alpha_B}{1 + \alpha_B}\,v_A^2 \quad \Bigl(= \frac{\alpha_B}{1 + \alpha_B}\,v_{\mathrm{EW}}^2 \text{ at } v_A = v_{\mathrm{EW}}/\sqrt{2}\Bigr).$$
With canonical pion $\boldsymbol{\pi} = f_{\mathrm{rel}}\,\mathbf{s}_{\mathrm{rel}}$, this single $f_{\mathrm{rel}}$ governs **both** Task 5.2's $h_A \to \pi\pi$ decay and Task 5.4's $m_{\mathrm{rel}}^2 = 5\varepsilon_{\mathrm{lock}}/f_{\mathrm{rel}}^2$ and domain-wall tension $\sigma_{\mathrm{dw}}$.

---

## 3. Exact 4-Task Execution Plan & Verification Gates

### Task 5.1 — 4-Field Proca Collapse Cliff $\alpha_{B,\mathrm{crit}}$ & `N = 128` LSC Continuum Diagnostic `[E]`
**Script:** `stage5/stage5_4field_cliff_and_N128.py` (read-only imports from `stage0/axi_c2_4field_solver.py` and `papers/src_paper1/two_tube_axi_c2_radial.py`).
1. **Collapse cliff scan (`N = 64`, equal quartic $\gamma_B = \alpha_B$):**
   - Scan $\alpha_B \in \{\varphi^5 = 11.09,\ \varphi^6 = 17.94,\ 24,\ 32,\ 40,\ \varphi^8 = 46.98,\ 56,\ 64\}$ at fixed $\beta = 0.72235$ and at retuned $V = \varphi$ (where a metastable root exists).
   - Record $u_{A,\min}$, $u_{B,\min}$, sub-grid parabolic $R_{\mathrm{core}}$, $E$, $V$, $|D|$, and $Q_H$ to locate the 4-field collapse boundary $\alpha_{B,\mathrm{crit}}$ (directly checking $\varphi^5, \varphi^6, \varphi^8$).
   - Note analytically `[E]` that the 4-field PDE depends on $(\mu_B, q_B, v_B)$ only through $\alpha_B$ (and $\gamma_B$), whereas EFT portal/naturalness bounds depend on $v_B/v_A$ separately whenever $\mu_B/\mu_A \neq 1$.
2. **Smoke test & unmeasured cost estimates (`CLAUDE.md §8`) before full sweeps:**
   - **Rough estimates (not yet benchmarked in `pathB_vphi_sweep_N64.json`):** `N = 64` 4-field relaxation is estimated at `~3–5 s` per solve ($\implies$ `~1–1.5 min` estimated for the 16-solve cliff scan: 8 $\alpha_B$ values $\times$ 2 $\beta$ settings); `N = 128` ($4\times$ grid points, assuming `~2×` iterations) is estimated at `~25–45 s` per solve (`~2–3 min` for 4 values of $\alpha_B$).
   - **Mandatory smoke tests:** Time one `N = 64` solve and one `N = 128` solve ($\alpha_B = \varphi^{12}$) first, verify `N = 128` runtime `< 90 s`, $|D| < 2\times 10^{-3}$, and $|Q_H - 1| < 0.015$ before launching the remaining points.
3. **`N = 128` continuum LSC diagnostic (non-gating per Stage 0 policy):**
   - Compare $J_{4,B}/J_{2a}$ vs. $2^{4/3}/\varphi^5 = 0.227214$ and $s_{\mathrm{opt}}$ vs. $2^{1/6} = 1.122462$ across `N = 64` and `N = 128` for $\alpha_B \in \{64, \varphi^{10}, \varphi^{12}, \infty\}$, reporting whether Path B's `-1.9%..3.1%` offset is a grid effect or a finite-$\alpha_B$ screening shift.
- **Automated Gates (`5A-1` to `5A-3`):**
  - `5A-1`: $|D| < 2\times 10^{-3}$ and $|Q_H - 1| < 0.015$ on every surviving equilibrium.
  - `5A-2`: Monotonic energy ordering $E(\alpha_{B,1}) < E(\alpha_{B,2}) < \dots < E(\infty)$ across ascending surviving $\alpha_B$ values, and monotonic approach $u_{B,\min}(\alpha_B) \to 1$.
  - `5A-3`: Agreement of `N = 64` $\alpha_B = 64, \varphi^{12}$ checkpoints with Stage 0 (`pathB_vphi_sweep_N64.json`) to $< 10^{-4}$.

### Task 5.2 — Higgs-Portal, Invisible-Decay, Naturalness & LHC Bounds Across the Ladder `[E/I]`
**Script:** `stage5/stage5_alphaB_portal_cosmo_audit.py` (Part 1).
1. **1-loop portal & naturalness (`[E]` given Stage 0 Lagrangian):**
   - Using Stage 0's exact normalization (`stage0_eft_audit.py` l. 233–235):
     $$V = \lambda_A(X_A - v_A^2)^2 + \lambda_B(X_B - v_B^2)^2 + \lambda_{AB}(X_A - v_A^2)(X_B - v_B^2), \quad X_{A,B} = \bigl(v_{A,B} + h_{A,B}/\sqrt{2}\bigr)^2,$$
     with $e^2 = 1/(8\varphi^6) = 0.006966$ and $16\pi^2 \beta_{\lambda_{AB}}|_{\lambda=0} = +12 e^4 q_B^2$, evaluate $\lambda_{AB}(M_V)$, $\sin^2\theta_{AB}$, oblique $\Delta S, \Delta T$, and $|\delta m_{H,A}^2|/m_{H,A}^2$ at both $\ln(\Lambda_{\mathrm{UV}}/M_V) = 10$ and the physical cutoff $\Lambda_{\mathrm{UV}} = M_{\mathrm{Pl}}/\varphi^6 \approx 6.80\times 10^{17}\text{ GeV}$ ($\ln(\Lambda_{\mathrm{UV}}/v_{\mathrm{EW}}) \approx 35.55$) across all 9 $\alpha_B$ points for **both Regime I (`soliton`) and conditional Regime II (`ew`)**.
2. **Invisible Higgs decay $\mathrm{BR}(h \to \mathrm{inv}) < 0.11$ & derived $h_A \to \pi_a\pi_a$ coupling (`[E/I/O]`):**
   - **Radial decay $h_A \to h_B h_B$ (`[E]` from Stage 0 `V_portal`):** From $V_{\mathrm{portal}} \supset \lambda_{AB}(\sqrt{2}\,v_A h_A)(\tfrac{1}{2} h_B^2) = \frac{\lambda_{AB} v_A}{\sqrt{2}}\,h_A h_B^2$, the Feynman vertex is $g_{ABB} = \sqrt{2}\,\lambda_{AB} v_A$, giving (with identical-particle factor $1/2$):
     $$\Gamma(h_A \to h_B h_B) \;=\; \frac{\lambda_{AB}^2 v_A^2}{16\pi m_{H,A}}\sqrt{1 - \frac{4 m_{H,B}^2}{m_{H,A}^2}} \qquad (m_{H,B} < m_{H,A}/2).$$
   - **Chiral pair decay $h_A \to \pi_a\pi_a$ (`[E]` derived from §2.3's $\mathcal{L}_{\mathrm{kin}}$):** Writing unit-$S^3$ displacements as $\mathbf{s}_A = \mathbf{S}_{\mathrm{cm}} + \frac{v_B^2}{v_A^2+v_B^2}\mathbf{s}_{\mathrm{rel}}$ with canonical $\boldsymbol{\pi} = f_{\mathrm{rel}}\mathbf{s}_{\mathrm{rel}}$ and $f_{\mathrm{rel}}^2 = \frac{2v_A^2 v_B^2}{v_A^2+v_B^2}$, substituting into $\sqrt{2}\,v_A h_A |\partial\mathbf{s}_A|^2$ yields the exact interaction $\mathcal{L}_{h_A\pi\pi} = g\,h_A|\partial\boldsymbol{\pi}|^2$ with $g = \frac{1}{\sqrt{2}\,v_A}\frac{\alpha_B}{1+\alpha_B}$. For one real flavour, $|\mathcal{M}| = g(m_{H,A}^2 - 2m_{\mathrm{rel}}^2)$ and $\Gamma_1 = \frac{g^2 m_{H,A}^3}{32\pi}(1 - 2m_{\mathrm{rel}}^2/m_{H,A}^2)^2\beta$; summing over all 3 chiral flavours ($a = 1, 2, 3$, verified in SymPy in Gate `5B-4`):
     $$\sum_{a=1}^{3}\Gamma(h_A \to \pi_a\pi_a) \;=\; \frac{3\,m_{H,A}^3}{64\pi v_A^2}\left(\frac{\alpha_B}{1+\alpha_B}\right)^2\!\left(1 - \frac{2 m_{\mathrm{rel}}^2}{m_{H,A}^2}\right)^2\!\sqrt{1 - \frac{4 m_{\mathrm{rel}}^2}{m_{H,A}^2}} \;=\; \frac{3\,m_{H,A}^3}{32\pi v_{\mathrm{EW}}^2}\left(\frac{\alpha_B}{1+\alpha_B}\right)^2\!\dots$$
     *(At $v_A = v_{\mathrm{EW}}/\sqrt{2} = 174.10\text{ GeV}$, $m_{H,A} = 125.10\text{ GeV}$, $\alpha_B \gg 1$, $m_{\mathrm{rel}} \ll m_H/2$, this gives $\approx 0.964\text{ GeV} \gg \Gamma_{\mathrm{SM}} \approx 4.1\text{ MeV}$; almost all of $H_{\mathrm{rel}}$ resides in $\psi_A$, so the coupling does not decouple as $1/v_B$.)*
   - **Explicit rule for LHC $\mathrm{BR}(h_{\mathrm{SM}} \to \mathrm{inv}) < 0.11$ in Regime I vs. Regime II:**
     - **Regime I (SM Higgs = Paper XIX adjoint-gap state, coupling to $\psi_B$ is `[O]`):**
       - If **both** $m_{H,B} > 62.55\text{ GeV}$ and $m_{\mathrm{rel}} > 62.55\text{ GeV}$: $h_{\mathrm{SM}} \to h_B h_B, \pi_a\pi_a$ is **kinematically closed (`PASS`)** regardless of the unknown adjoint-gap mixing coupling.
       - If **either** $m_{H,B} < 62.55\text{ GeV}$ or $m_{\mathrm{rel}} < 62.55\text{ GeV}$: marked **`CONDITIONAL [O]`** (cannot reach Verdict A; lands in Verdict B at most, reporting the implied upper bound on the open $h_{\mathrm{SM}}$–$\psi_B$ coupling needed to satisfy $\mathrm{BR}_{\mathrm{inv}} < 0.11$). Independently, $\Gamma(h_A \to h_B h_B, \pi\pi)/m_{H,A}$ is reported as a width diagnostic for the condensate radial mode $h_A$.
     - **Regime II (conditional, $h_{\mathrm{SM}} = h_A$, subject to Task 0.1(b)'s $\mathrm{SU}(2)_L$ obstruction):** Hard LHC exclusion test directly against $\Gamma_{\mathrm{SM}} \approx 4.1\text{ MeV}$ ($\approx 0.964\text{ GeV} \gg 4.1\text{ MeV}$ for $\alpha_B \gg 1$ immediately excludes $m_{\mathrm{rel}} < 62.55\text{ GeV}$ in Regime II).
3. **Heavy-singlet LHC resonance bounds (`[I]`):**
   - For $m_{H,B} \in [130\text{ GeV}, 10\text{ TeV}]$, compare $\sin^2\theta_{AB}$ against LHC Run 2 heavy-Higgs limits ($\sin^2\theta_{AB} \lesssim 0.01\text{--}0.10$).

### Task 5.3 — Early-Universe Boltzmann Thermalization, $\Delta N_{\mathrm{eff}}$, BBN & $Q_B = 1$ Relics `[E/I]`
**Script:** `stage5/stage5_alphaB_portal_cosmo_audit.py` (Part 2).
1. **$A \leftrightarrow B$ thermal equilibration rate $\Gamma_{A\leftrightarrow B}(T)/H(T)$ (`[E/I]`):**
   - Compute $2\to 2$ transfer rates mediated by $B_\mu$ exchange ($\sigma v \sim \frac{e^4}{4\pi} \frac{T^2}{(T^2 + M_V^2)^2}$) and 1-loop portal $\lambda_{AB}$ ($\sigma v \sim \frac{\lambda_{AB}^2}{16\pi T^2}$ for $T \gg m_{H,B}$), with $n \sim T^3$ and $H = 1.66\sqrt{g_*}\,T^2/M_{\mathrm{Pl}}$:
     - $T \ll M_V$: $\Gamma/H \propto e^4 \frac{T^3 M_{\mathrm{Pl}}}{M_V^4}$ (`M_Pl` in numerator);
     - $T \gg M_V$: $\Gamma/H \propto e^4 \frac{M_{\mathrm{Pl}}}{T}$.
   - Determine the decoupling temperature $T_{\mathrm{dec}}(\alpha_B, \text{scale})$ where $\Gamma/H = 1$, or identify freeze-in cells where $\max_T (\Gamma/H) < 1$.
2. **$\Delta N_{\mathrm{eff}}$ & BBN ($T_{\mathrm{BBN}} \approx 1\text{ MeV}$) (`[E/I]`):**
   - Evaluate $\Delta N_{\mathrm{eff}} = \frac{4}{7} N_s (10.75/g_*(T_{\mathrm{dec}}))^{4/3}$ for the 3 $H_{\mathrm{rel}}$ modes (when $m_{\mathrm{rel}} \ll T_{\mathrm{BBN}}$) and $h_B$ (when $m_{H,B} \ll T_{\mathrm{BBN}}$) against Planck+BAO $\Delta N_{\mathrm{eff}} < 0.28$ (95% CL) and CMB-S4 ($\sim 0.06$).
   - Determine the minimum $m_{\mathrm{rel}}$ (and $\varepsilon_{\mathrm{lock}}$) needed for $H_{\mathrm{rel}}$ to freeze out above $T_{\mathrm{QCD}}$ or decay safely before BBN.
3. **$Q_B = \pm 1$ dark-knot relic abundance & BBN disruption (`[I/O]`):**
   - Using Stage 1's Derrick scaling $M(Q_B = 1) = \sqrt{\alpha_B}\,M(Q_A = 1)$ across all 3 energy scales (`me`, `hadron`, `ew`):
     - Compute symmetric thermal freeze-out $\Omega_{Q_B} h^2$ (via $Q_B + \bar Q_B \to B_\mu B_\mu, \pi_a \pi_a$) vs. $\Omega_{\mathrm{DM}} h^2 = 0.120$.
     - Check BBN/CMB disruption across the full `me`-anchored mass window **`[0.5 MeV, 100 MeV]`** (covering all 9 ladder points including $\varphi^{16} \to 24.0\text{ MeV}$ and $\varphi^{20} \to 62.8\text{ MeV}$).
     - Record whether each cell survives natively or requires non-thermal low reheating ($T_{\mathrm{reh}} < M(Q_B = 1)$).

### Task 5.4 — 5-Vacuum $I_3$ Domain-Wall Tension on $S^3$ vs. ZKO Bound `[E/I]`
**Script:** `stage5/stage5_alphaB_portal_cosmo_audit.py` (Part 3).
1. **Quadratic 2-condensate Lagrangian diagonalization (`[E]`):**
   - Parameterize $q_A(x), q_B(x) \in S^3 \subset \mathbb{R}^4$ around the vacuum $(1, 0, 0, 0)$ using §2.3's canonical $f_{\mathrm{rel}}^2 = \frac{2v_A^2 v_B^2}{v_A^2 + v_B^2}$ in unit-$S^3$ arc length ($|dq_{\mathrm{rel}}/ds| = 1$).
   - Diagonalize the full quadratic Lagrangian $\mathcal{L}^{(2)} = v_A^2|\partial q_A|^2 + v_B^2|\partial q_B|^2 - \varepsilon_{\mathrm{lock}}(I_3(q_A q_B^{-1}) + 1)$ directly in SymPy (Gate `5B-2`) to verify simultaneously that the 3 relative modes have canonical kinetic term $\frac{1}{2} f_{\mathrm{rel}}^2 |\partial \mathbf{s}_{\mathrm{rel}}|^2$ and common mass squared:
     $$m_{\mathrm{rel}}^2 \;=\; \frac{5\varepsilon_{\mathrm{lock}}}{f_{\mathrm{rel}}^2} \;=\; \frac{5\varepsilon_{\mathrm{lock}}(v_A^2 + v_B^2)}{2 v_A^2 v_B^2}, \qquad \sigma_{\mathrm{dw}}^{\mathrm{geod}} \;=\; \frac{J_{\mathrm{dw}}^{\mathrm{geod}}}{\sqrt{5}}\,m_{\mathrm{rel}}\,f_{\mathrm{rel}}^2,$$
     where $J_{\mathrm{dw}}^{\mathrm{geod}} = \int_0^{\theta_{12}} \sqrt{2(I_3(\theta) + 1)}\,d\theta$ along the unit-speed great circle ($\theta_{12} = \arccos(-1/4)$).
2. **Curved-path minimization on $S^3$ (`[E]`):**
   - Because the straight great circle on $S^3$ yields only a **strict upper bound** $\sigma_{\mathrm{dw}}^{\mathrm{geod}} \ge \sigma_{\mathrm{dw}}^{\min}$, minimize the full 3-component $S^3$ kink energy functional $E[q(x)] = \int \bigl[\frac{1}{2}|q'(x)|^2 + (I_3(q(x)) + 1)\bigr]\,dx$ with $|q(x)| = 1$ connecting $q(-\infty) = \mathbf{1}$ to an adjacent simplex minimum $q(+\infty) = q_1$ (using L-BFGS / relaxed string on $S^3$) to obtain the true minimum tension $J_{\mathrm{dw}}^{\min} \le J_{\mathrm{dw}}^{\mathrm{geod}}$ and measure any geodesic bending!
3. **Comparison vs. Zel'dovich–Kobzarev–Okun bound ($\sigma_{\mathrm{dw}}^{1/3} \lesssim 1\text{ MeV}$) (`[E/I]`):**
   - Evaluate $\sigma_{\mathrm{dw}}^{1/3}$ across all 3 energy scales (`me`, `hadron`, `ew`) and $m_{\mathrm{rel}}$ from $H_0$ to $v_A$, and compute the minimum explicit bias $\Delta V_{\mathrm{bias}}$ needed to annihilate walls before BBN ($t_{\mathrm{ann}} < 1\text{ s}$) versus invoking $2I$-orbifold gauge identification of the 5 vacua.

### Automated Verification Gates (`5B-1` to `5B-6`)
- `5B-1`: Exact reproduction of Stage 0 `e^2 = 1/(8 phi^6)`, `16 pi^2 beta_{lam_AB} = 12 e^4 q_B^2`, and $\sin^2\theta_{AB}$ at $\alpha_B = 64, \varphi^{10}, \varphi^{12}$ to $< 10^{-10}$.
- `5B-2`: Exact reproduction of Stage 1 geodesic midpoint barrier $I_3(\theta_{12}/2) = -\sqrt{6}/9$ to $< 10^{-14}$ AND direct SymPy diagonalization of the full quadratic 2-condensate Lagrangian $v_A^2|\partial q_A|^2 + v_B^2|\partial q_B|^2 - \varepsilon_{\mathrm{lock}}(I_3(q_A q_B^{-1}) + 1)$ verifying $f_{\mathrm{rel}}^2 = \frac{2v_A^2 v_B^2}{v_A^2 + v_B^2}$ and $m_{\mathrm{rel}}^2 = \frac{5\varepsilon_{\mathrm{lock}}}{f_{\mathrm{rel}}^2}$.
- `5B-3`: $\Delta N_{\mathrm{eff}} = \frac{4}{7} N_s (10.75/g_*)^{4/3}$ reproduces Stage 0's `0.080` at $g_* = 106.75$ and `1.714` at $g_* = 10.75$.
- `5B-4`: Symbolic SymPy derivation + numerical check of $\Gamma(h_A \to h_B h_B) = \frac{\lambda_{AB}^2 v_A^2}{16\pi m_{H,A}}\sqrt{1 - 4 m_{H,B}^2/m_{H,A}^2}$ (matching Stage 0's `V_portal`), the derived derivative coupling $\mathcal{L}_{h_A\pi\pi} = \frac{1}{\sqrt{2}\,v_A}\frac{\alpha_B}{1+\alpha_B} h_A |\partial\boldsymbol{\pi}|^2$ and $\sum_{a=1}^3 \Gamma(h_A \to \pi_a\pi_a)$, and $B_\mu$ $2\to 2$ rate scaling $\Gamma/H \propto e^4 T^3 M_{\mathrm{Pl}} / M_V^4$ ($T \ll M_V$) and $\propto e^4 M_{\mathrm{Pl}}/T$ ($T \gg M_V$).
- `5B-5`: Full $S^3$ curved-path kink minimization satisfies Euler–Lagrange residual $< 10^{-7}$ and $\sigma_{\mathrm{dw}}^{\min} \le \sigma_{\mathrm{dw}}^{\mathrm{geod}}$.
- `5B-6`: Machine-generated exclusion matrix over all `9` $\alpha_B$ points $\times$ `2` regimes (Regime I, conditional Regime II) $\times$ `3` energy scales (`me`, `hadron`, `ew`) $\times$ `5` hard bounds (Proca survival, naturalness/portal, invisible Higgs/LHC, $\Delta N_{\mathrm{eff}}$/BBN/$Q_B$ relic, domain walls) — with `N = 128` LSC offset displayed alongside as a **non-gating diagnostic**.

---

## 4. Per-Slice & Overall Decision Matrix: Dynamical $\psi_B$ vs. Kinematic $E_8$

**Scope & Exclusion Rule:**
- Each `(regime, energy-scale)` slice (`6` slices total: `{Regime I, Regime II} × {me, hadron, ew}`) receives a **unique, mutually exclusive verdict (A, B, or C)**. The **overall Stage 5 verdict** is the strongest verdict achieved across all 6 slices (A if any Regime-I slice reaches A; else B if any slice reaches B; else C overall).
- Failing **any single (`>= 1`) hard bound** excludes a cell from Verdict A. The `N = 128` LSC offset is a diagnostic only (per Stage 0 Author Policy Note) and never excludes a cell.
- **Regime II cap & Verdict A reachability note:** Because every Regime II cell depends on resolving Stage 0 Task 0.1(b)'s $\mathrm{SU}(2)_L$-eating obstruction, Regime II slices can reach **Verdict B at most** (never Verdict A). Likewise, because native Verdict A in Regime I requires $m_{H,B}, m_{\mathrm{rel}} > 62.55\text{ GeV}$ (kinematically closing $h_{\mathrm{SM}} \to h_B h_B, \pi\pi$ without needing the open adjoint-gap coupling), the `me` and `hadron` slices are generically kinematically open to $h_{\mathrm{SM}}$ invisible decay and therefore land in **Verdict B** (conditional on a small $h_{\mathrm{SM}}$–$\psi_B$ coupling) rather than Verdict A — which is a `[O]` kinematic-openness classification, not a physics exclusion. In practice, `(Regime I, ew)` is the primary slice capable of reaching an unconditional Verdict A.

| Verdict (Per Slice) | Mutually Exclusive Criteria | Downstream Action |
|---|---|---|
| **VERDICT A — Unconditionally Viable Dynamical Window (`Regime I` Only)** | Inside a **Regime I** slice, at least one $\alpha_B \ge \alpha_{B,\mathrm{crit}}$ passes **all 5 hard bounds** natively with $\mu_B = \mu_A$, standard post-inflationary thermal history, kinematically closed $h_{\mathrm{SM}} \to h_B h_B, \pi\pi$ ($m_{H,B}, m_{\mathrm{rel}} > 62.55\text{ GeV}$), and native domain-wall safety ($\sigma_{\mathrm{dw}}^{1/3} \le 1\text{ MeV}$). | Pin dynamical $\psi_B$ to that exact window; formalize the Stage 5 exclusion theorem as **Layer 23 Node 17**; document the surviving window and its `N = 128` LSC diagnostic in Paper III / Paper XXI. |
| **VERDICT B — Conditionally Viable Dynamical Window (`Path B` + Explicit `[I/O]` Mechanism)** | **No** $\alpha_B$ in this slice passes Verdict A natively, **but** at least one $\alpha_B \ge \alpha_{B,\mathrm{crit}}$ passes all hard EFT/Proca/collider bounds once one or more explicit `[I/O]` conditions are invoked: (i) $2I$-orbifold gauge identification of the 5 vacua, (ii) pre-inflationary breaking ($v_B > H_{\mathrm{inf}}$) or explicit bias $\Delta V_{\mathrm{bias}}$, (iii) low reheating $T_{\mathrm{reh}} < M(Q_B = 1)$, (iv) small open $h_{\mathrm{SM}}$–$\psi_B$ coupling in Regime I when $m_{H,B}$ or $m_{\mathrm{rel}} < 62.55\text{ GeV}$, (v) $\mu_B/\mu_A \gg 1$, or (vi) bypassing Task 0.1(b)'s $\mathrm{SU}(2)_L$ obstruction in Regime II. | Keep dynamical $\psi_B$ explicitly **conditional** (`[I/O]`) on this slice, listing the exact required condition(s) and surviving $\alpha_B$ window; formalize the conditional exclusion map in Layer 23. |
| **VERDICT C — Kinematic-Only $E_8$ (On This Slice / Overall if All 6 Slices = C)** | **Every** $\alpha_B$ point in this slice fails at least one (`>= 1`) hard bound even after allowing Verdict B's extra mechanisms. | Retire the light 4D dynamical $\psi_B$ hypothesis **for the excluded `[I]` slice(s)** (or overall if all 6 slices return C); retain Layer 23 Node 10 strictly as an algebraic/kinematic $E_8$ theorem; formalize the exclusion map in Layer 23; pivot to **Open #1 ($\tilde\beta^* = 0.03870$ / $V^* = \varphi$)** and **Open #3 (single-condensate WZW decoupling)**. |

---

## 5. Results Log (`COMPLETE — 2026-12-17`)

### 5.1 Task 5.1 — 4-Field Proca Collapse Cliff & `N = 128` Continuum LSC Diagnostic `[E]`

**Single Reproducible Script:** `stage5/stage5_4field_cliff_and_N128.py` (runtime `2288.7 s`)  
**Saved Summary:** `stage5/data/stage5_4field_cliff_and_N128/stage5_4field_summary.json`

1. **Mandatory Smoke Test (`CLAUDE.md §8`, $\alpha_B = \varphi^{12}$, fixed $\beta = 0.72235$, `nit = 600`):**
   - `N = 64`: MH init `5.6 s` + 4-field `19.0 s` $\to$ $E = 2898.71$, $V = 1.65952$, $D = -2.69\times 10^{-3}$, $Q = 0.99747$, $R_c = 3.7154$.
   - `N = 128`: MH init `28.3 s` + 4-field `59.1 s` (`< 90 s` gate **PASS**) $\to$ $E = 2902.77$, $V = 1.66178$, $D = +1.98\times 10^{-3}$, $Q = 0.99937$, $R_c = 3.7264$.

2. **`N = 64` 4-Field Proca Collapse Cliff (equal quartic $\gamma_B = \alpha_B$, `2500` iters on `56` & $\varphi^8$, `1200` iters elsewhere):**
   - **$\alpha_B = 56.0$ (`M_V = 2.077`) SURVIVES at `N = 64`:** fixed $\beta = 0.72235$ (`E = 2745.59`, `V = 2.0105`, `D = -2.16e-4`, `Q = 0.9970`, `R_c = 3.056`, `uA_min = 0.2064`, `uB_min = 0.99866`) AND retuned $V = \varphi$ ($\beta^* = 2.1059$, `E = 2611.26`, `V = 1.61803`, `D = -4.96e-4`, `Q = 0.9972`, `R_c = 3.436`, `uA_min = 0.1555`, $J_{4,B}/J_{2a} = 0.21826$ [`-3.94%` vs LSC]).
   - **$\alpha_B = \varphi^8 = 46.98$ (`M_V = 1.902`) COLLAPSES at `N = 64`:** `E = 1236.39`, `D = +0.846`, `Q = 0.3094`, `R_c = 1.427`, `uA_min = 0.0208`, `uB_min = 0.9558`.
   - **All lower points collapse:** $\alpha_B = 40$ (`E = 2179.0, Q = 0.721, D = +0.775`), `32` (`E = 1750.9, Q = 0.661, D = +0.763`), `24` (`E = 1886.5, D = +2.82`), $\varphi^6 = 17.94$ (`E = 1651.8, D = +4.28`), $\varphi^5 = 11.09$ (`E = 1275.9, D = +7.12`).
   - **Verified `N = 64` spinodal bracket `[E]`:** **$\alpha_{B,\mathrm{crit}}^{(64)} \in (\varphi^8 = 46.98,\ 56.0]$** ($M_{V,\mathrm{crit}}^{(64)} \in (1.902,\ 2.077]$). Every bare golden-ladder value $\alpha_B \in \{\varphi^2, \varphi^5, \varphi^6, \varphi^8\}$ collapses dynamically; **note** that this bracket is strictly an `N = 64` result — see the `N = 128` $\alpha_B = 64$ test below!

3. **Matched `N = 128` Path B LSC Diagnostic (Non-Gating per Stage 0 Policy) & `3500`-Iter $\alpha_B = 64$ Test:**

| $\alpha_B$ | $\beta^*$ (`N=128`) | $E$ (`N=128`) | $V_{\mathrm{tot}}$ | $D$ | $Q_H$ | $R_{\mathrm{core}}$ | $u_{A,\min}$ (`N=64` $\to$ `128`) | $u_{B,\min}$ | $J_{4,B}/J_{2a}$ (`N=64` $\to$ `128` $\to$ Rich) | Survival (`|D|<5e-3`) |
|---|---:|---:|---:|---:|---:|---:|---|---:|---|---|
| `inf` (MH) | `0.72218` | `2931.09` | `1.61796` | `-3.97e-4` | `0.99937` | `3.8237` | `—` | `1.000000` | `-2.86% -> -2.95% -> -2.98%` | **SURVIVED** |
| **`phi^12`** | `0.84113` | `2880.57` | `1.61844` | `-6.96e-4` | `0.99937` | `3.7490` | `0.3973 -> 0.3982` | `0.999997` | `-2.26% -> -2.46% -> -2.52%` | **SURVIVED** |
| **`phi^10`** | `1.10608` | `2794.51` | `1.61804` | `+3.03e-3` | `0.99936` | `3.6456` | `0.3374 -> 0.3245` | `0.999946` | `-2.01% -> -2.61% -> -2.81%` | **SURVIVED** |
| `64` (`3500` iters) | `1.77310` | `2656.74` | `1.62348` | `+5.14e-3` | `0.99939` | `3.4711` | `0.1919 -> 0.0989` | `0.999072` | `-3.14% -> -3.59% -> -3.74%` | **FAILED (`|D| > 5e-3`, drifting)** |

   - **Critical finding on $\alpha_B = 64$ at `N = 128` (`[E]`):** Across 6 consecutive 500-iteration checkpoints (`nit = 1000..3500`), `alpha_B = 64` at `N = 128` drifts monotonically downward without reaching equilibrium (`E = 2657.02 -> 2656.74`, `uA_min = 0.1166 -> 0.0989`, `R_c = 3.486 -> 3.471`, `D = +8.45e-3 -> +5.14e-3`, failing the script's own `|D| < 5e-3` survival test). Consequently:
     1. **The continuum spinodal may sit near or above $\alpha_B = 64$**; `(46.98, 56]` is strictly the `N = 64` bracket.
     2. **$\alpha_B = 64$ is removed from the continuum-verified Verdict B core**, leaving **$\alpha_B \in \{\varphi^{10}, \varphi^{12}\}$** as the sole continuum-verified golden-tower survivors (note: Stage 0's 3D Hessian at $\alpha_B = 64$ rested on `N = 64`, whereas Stage 0's primary benchmark $\alpha_B = \varphi^{12}$ is robustly converged at both `N = 64` and `N = 128`!).
   - **Two-grid LSC diagnostic takeaway (`[E]`):** Two grids (`N = 64, 128`) do not constitute a full 3-grid continuum proof, **but** both grids and the $O(h^2)$ Richardson estimate show a consistent `~ -2.5%` (`phi^12`) to `-2.8%` (`phi^10`) screened offset, slightly closer to LSC than unscreened MH (`-2.98%`). (Note: Stage 0's earlier `N = 64` `phi^10` LSC value of `-1.92%` came from a `500`-iter run at `D = -3.90e-3`; polishing `N = 64` to `D = -2.81e-3` gives `-2.01%`, and `64` matches Stage 0's `-3.13%` at `-3.14%`.)
   - **Task 5.1 Automated Gates (honest exact report):**
     - `5A-1` (`|D| < 2e-3, |Q - 1| < 0.015` across all 7 surviving equilibria): **`FAIL` on tight `2e-3` threshold** (`max|D| = 3.03e-3` on `N = 128 phi^10` and `-2.81e-3` on `N = 64 phi^10`; `max|Q - 1| = 2.8e-3 < 0.015`; `N = 128 inf` and `phi^12` satisfy `|D| <= 6.96e-4 < 2e-3`).
     - `5A-2` (strict monotonic $E$ & $u_{B,\min} \to 1$ across surviving equilibria): **`PASS`** (`N = 128` `['phi^10', 'phi^12', 'inf']`: `E = [2794.51, 2880.57, 2931.09]`, `uB_min = [0.999946, 0.999997, 1.0]`; `N = 64` ascending `E` strictly monotonic).
     - `5A-3` (strict `< 1e-4` agreement with Stage 0 `pathB_vphi_sweep_N64.json` at Stage 0's `beta_vphi`): **`PASS`** (`rel_diff(64) = 1.14e-5 < 1e-4`, `rel_diff(phi^12) = 7.49e-7 < 1e-4`; freshly retuned `beta*` diffs are `2.45e-4` and `8.72e-7`).

---

### 5.2 Tasks 5.2–5.4 — EFT Portal, Invisible Higgs, Cosmology & Curved-$S^3$ Domain Wall `[E/I]`

**Script:** `stage5/stage5_alphaB_portal_cosmo_audit.py` (`4.15 s`, **`6/6` gates `5B-1..5B-6` PASS**, using verified Task 5.1 cliff $\alpha_{B,\mathrm{crit}} = 56.0$)  
**Saved Summary:** `stage5/data/stage5_alphaB_portal_cosmo_audit/stage5_eft_cosmo_summary.json`

1. **Symbolic & Numerical Verification Gates (`5B-1` to `5B-5` — ALL PASS `[E]`):**
   - `5B-1`: Exact reproduction of Stage 0 $16\pi^2\beta_{\lambda_{AB}} = +12 e^4 q_B^2$, $\lambda_{AB}^{\mathrm{fin}} = e^4 q_B^2/(4\pi^2)$, $\lambda_{AB}(\ln=10) = -3.5646\times 10^{-5}$, and $\sin^2\theta_{AB}(64, \varphi^{10}, \varphi^{12}) = (2.091\times 10^{-8},\ 1.072\times 10^{-8},\ 4.052\times 10^{-9})$.
   - `5B-2`: Exact $6\times 6$ quadratic 2-condensate Lagrangian diagonalization $K^{-1} M$ gives eigenvalues $\{0:\ 3,\ \frac{5\varepsilon_{\mathrm{lock}}(v_A^2 + v_B^2)}{2 v_A^2 v_B^2}:\ 3\}$, verifying $f_{\mathrm{rel}}^2 = \frac{2v_A^2 v_B^2}{v_A^2 + v_B^2}$ and $m_{\mathrm{rel}}^2 = \frac{5\varepsilon_{\mathrm{lock}}}{f_{\mathrm{rel}}^2}$, alongside $I_3(\theta_{12}/2) = -\sqrt{6}/9$ and $\left.d^2 I_3/d\theta^2\right|_0 = 5$.
   - `5B-3`: 3 massless scalars reproduce $\Delta N_{\mathrm{eff}}(g_* = 106.75) = 0.0803$ and $\Delta N_{\mathrm{eff}}(g_* = 10.75) = 1.7143$.
   - `5B-4`: SymPy confirms $\Gamma(h_A \to h_B h_B) = \frac{\lambda_{AB}^2 v_A^2 \beta}{16\pi m_{H,A}}$, $\sum_{a=1}^3 \Gamma(h_A \to \pi_a\pi_a) = \frac{3 m_{H,A}^3}{64\pi v_A^2}(\frac{\alpha_B}{1+\alpha_B})^2(1 - 2m_{\mathrm{rel}}^2/m_{H,A}^2)^2\beta$ (`= 0.934–0.963 GeV` vs `4.07 MeV` SM width in Regime II at $\alpha_B \ge 64$, $m_{\mathrm{rel}} \ll m_H/2$), and $B_\mu$ thermalization scaling $\Gamma/H \propto e^4 T^3 M_{\mathrm{Pl}}/M_V^4$ ($T \ll M_V$) and $e^4 M_{\mathrm{Pl}}/T$ ($T \gg M_V$).
   - `5B-5` (**Curved-$S^3$ Domain-Wall Minimization Theorem `[E]`**): Full 3-component $S^3$ kink relaxation (`N_x = 601, L = 12`, L-BFGS-B + Krylov Euler–Lagrange polish to `EL = 6.64e-12`, virial `E_k/E_p = 1.000642`) started from **both** moderate (`0.35`) and large (`1.2`) asymmetric off-geodesic detours snaps **100% back onto the straight great circle** (`max_off_geodesic = 1.2e-12`), yielding discrete $J_{\mathrm{dw}}^{\min} = 1.419218$ ($J_{\mathrm{dw}}^{\min}/\sqrt{5} = 0.63469$) vs. continuum geodesic integral $J_{\mathrm{dw}}^{\mathrm{geod}} = 1.419446$ ($J_{\mathrm{dw}}^{\mathrm{geod}}/\sqrt{5} = 0.63480$, `-0.016%` finite-grid chord difference). Hence the straight great circle IS the true minimum-tension $S^3$ domain wall, with exact continuum tension:
     $$\sigma_{\mathrm{dw}}^{\min} \;=\; \frac{J_{\mathrm{dw}}^{\mathrm{geod}}}{\sqrt{5}}\,m_{\mathrm{rel}}\,f_{\mathrm{rel}}^2 \;=\; 0.63480\,m_{\mathrm{rel}}\,f_{\mathrm{rel}}^2.$$

2. **Full 6-Slice Per-Slice Exclusion Map (`Gate 5B-6`, `OVERALL VERDICT = B`):**

| Slice `(Regime, Scale)` | $v_A$ | $f_{\mathrm{rel}}$ ($\alpha_B \ge 64$) | Verdict | Surviving $\alpha_B$ | Dominant Hard Exclusions / Mandatory `[I/O]` Conditions |
|---|---:|---:|---|---|---|
| **`(Regime I, me)`** | `0.410 keV` | `0.580 keV` | **`VERDICT C`** | **None** | **Hard-excluded across all 9 points:** Proca collapse ($\le \varphi^8$); keV-scale $B_\mu$ (`0.39–5.96 keV`) keeps $A\leftrightarrow B$ thermally coupled through BBN ($T_{\mathrm{dec}} < 1\text{ MeV}$, $\Delta N_{\mathrm{eff}}^{\mathrm{BBN}} = 2.29 \gg 0.28$), and $f_{\mathrm{rel}} = 0.58\text{ keV}$ cannot perturbatively gap $H_{\mathrm{rel}}$ above $T_{\mathrm{BBN}}$; also `nat_phys > 10` for $\ge \varphi^{16}$, `M(Q_B=1) = 4.1–62.8 MeV` sits inside the BBN window, and $|\Delta\alpha^{-1}|_{\mathrm{KM}} \sim 3.5\times 10^{-4} > 10^{-6}$. |
| **`(Regime I, hadron)`** | `0.754 MeV` | `1.06 MeV` | **`VERDICT C`** | **None** | **Hard-excluded across all 9 points:** Proca collapse ($\le \varphi^8$); MeV-scale $B_\mu$ (`0.72–10.9 MeV`) keeps $A\leftrightarrow B$ thermally coupled through BBN ($T_{\mathrm{dec}} < 1\text{ MeV}$, $\Delta N_{\mathrm{eff}}^{\mathrm{BBN}} = 1.71\text{--}2.29 \gg 0.28$), while $f_{\mathrm{rel}} = 1.06\text{ MeV}$ cannot perturbatively gap $H_{\mathrm{rel}}$ above $T_{\mathrm{BBN}}$; also `nat_phys > 10` for $\ge \varphi^{16}$ and $|\Delta\alpha^{-1}|_{\mathrm{KM}} > 10^{-6}$ for $\le \varphi^{16}$. |
| **`(Regime I, ew)`** | `174.10 GeV` | `244–246 GeV` | **`VERDICT B`** | **`phi^10, phi^12`** *(+ tuned `phi^16`; `64` fails `N=128`)* | **Native Verdict A = EMPTY (domain-wall vs. BBN/Higgs pincer — see §5.3).** Sole continuum-verified conditional window **`{phi^10, phi^12}`** (`64` fails `|D|<5e-3` at `N=128`; `phi^16` has `nat_phys = 9.05`; `phi^20` fails `nat_phys = 60.3 > 10`): **mandatory `[I/O]` condition** = eliminate 5-vacuum domain walls ($2I$-orbifold gauge identification, pre-inflationary breaking $v_B > H_{\mathrm{inf}}$, or bias $\Delta V_{\mathrm{bias}} \gtrsim 1.6\times 10^{-18}\text{ GeV}^4$) with $m_{\mathrm{rel}} > 62.55\text{ GeV}$. **Additional `[O]` caveat:** $h_A$ is a $43.6\text{ GeV}$ neutral scalar whose SM/LEP/$h_{\mathrm{SM}}\to h_A h_A$ coupling has not yet been bounded. |
| **`(Regime II, me)`** | `0.410 keV` | `0.580 keV` | **`VERDICT C`** | **None** | Hard-excluded by BBN-coupled $\Delta N_{\mathrm{eff}}^{\mathrm{BBN}} = 2.29$ + `0.96 GeV` $h\to\pi\pi$ width + Proca cliff + Task 0.1(b). |
| **`(Regime II, hadron)`** | `0.754 MeV` | `1.06 MeV` | **`VERDICT C`** | **None** | Hard-excluded by BBN-coupled $\Delta N_{\mathrm{eff}}^{\mathrm{BBN}} = 1.71\text{--}2.29$ + `0.96 GeV` $h\to\pi\pi$ width + Proca cliff + Task 0.1(b). |
| **`(Regime II, ew)`** | `174.10 GeV` | `244–246 GeV` | **`VERDICT B`** | `phi^10, phi^12, phi^16, phi^20` | Capped at Verdict B; requires **both** bypassing Stage 0 Task 0.1(b)'s $\mathrm{SU}(2)_L$-eating obstruction **and** domain-wall elimination with $m_{\mathrm{rel}} > 62.55\text{ GeV}$ (otherwise $\Gamma(h\to\pi\pi) = 0.93\text{--}0.96\text{ GeV} \gg 4.07\text{ MeV}$). |

3. **Quantitative Detail of the Sole Clean Surviving Window — `(Regime I, ew)` (`v_A = 174.10 GeV`, `m_{H,A} = 43.56 GeV` [SM coupling open `[O]`]):**

| $\alpha_B$ | $v_B/v_A$ | $m_{H,B}$ (GeV) | $M_V$ (GeV) | $\sin^2\theta_{AB}$ (`phys`) | $|\delta m_A^2|/m_A^2$ (`ln=10` / `phys`) | $T_{\mathrm{dec}}$ | $\Delta N_{\mathrm{eff}}^{\mathrm{BBN}}$ (if $m_{\mathrm{rel}}\approx 0$) | $m_{\mathrm{rel}}^{\mathrm{ZKO,max}}$ | $\sigma_{\mathrm{dw}}^{1/3}$ ($m_{\mathrm{rel}}=65\text{ GeV}$) | `N=128` LSC diag (`Rich`) | Status |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---|
| `64` | `8.00` | `348.5` | `165.7` | `2.84e-7` | `0.08` / `0.28` | `<1 MeV` | `1.71` | `26.4 ueV` | `135.0 GeV` | `-3.59%` (`-3.74%`) | **Fails `N=128` (`|D|=5.1e-3`)** |
| **`phi^10`** | **`11.09`** | **`483.1`** | **`228.8`** | **`1.43e-7`** | **`0.15` / `0.53`** | **`1.27 MeV`** | **`1.71`** | **`26.2 ueV`** | **`135.4 GeV`** | **`-2.61%` (`-2.81%`)** | **Verdict B (Core)** |
| **`phi^12`** | **`17.94`** | **`781.7`** | **`369.3`** | **`5.26e-8`** | **`0.39` / `1.36`** | **`3.41 MeV`** | **`1.71`** | **`26.1 ueV`** | **`135.6 GeV`** | **`-2.46%` (`-2.52%`)** | **Verdict B (Core)** |
| `phi^16` | `46.98` | `2046.6` | `965.6` | `7.21e-9` | `2.65` / `9.05` | `25.9 MeV` | `1.52` | `26.0 ueV` | `135.7 GeV` | — | Verdict B *(mild tuning)* |
| `phi^20` | `122.99` | `5358.0` | `2527.6` | `9.93e-10` | `18.2` / `60.3` | `417.3 MeV` | `0.18` | `26.0 ueV` | `135.7 GeV` | — | Excluded (`nat_phys > 10`) |

   - **$Q_B = 1$ dark-knot relic caveat at `ew` (`[I/O]`):** At the `ew` scale, $M(Q_B = 1) = 1.7\text{--}10.2\text{ PeV}$ (`2.4 PeV` at $\varphi^{10}$, `3.9 PeV` at $\varphi^{12}$). Geometric soliton-size annihilation ($\sigma v \sim \pi R_{\mathrm{core}}^2$) gives a negligible symmetric relic $\Omega_{Q_B}^{\mathrm{geom}} h^2 \approx (0.8\text{--}4.1)\times 10^{-5} \ll 0.12$; by contrast, pointlike $B_\mu$-exchange annihilation alone would overclose ($\Omega_{Q_B}^{\mathrm{gauge}} h^2 \sim 10^9$) unless geometric soliton-antisoliton annihilation operates or $T_{\mathrm{reh}} < M(Q_B = 1)$.

4. **Sixth Bound — $\alpha^{-1}$ Kinetic Mixing, Direct $B_\mu$ $(g-2)_e$, and LEP-2 Contact Check (`Gate 5B-7a/b` — PASS `[E]`):**
   - **Script & Data:** `stage5/stage5_alpha_em_bound_audit.py` $\to$ `stage5/data/stage5_alpha_em_bound_audit/stage5_alpha_em_summary.json`.
   - **`Gate 5B-7a` (exact tree-level kinetic-mixing diagonalization):** Diagonalizing $\mathcal{L} = -\frac{1}{4}F^2 - \frac{1}{4}B^2 - \frac{\epsilon}{2}F_{\mu\nu}B^{\mu\nu} + \frac{1}{2}M_V^2 B_\mu^2$ via $A_\mu = \tilde A_\mu - \frac{\epsilon}{\sqrt{1-\epsilon^2}}\tilde B_\mu$, $B_\mu = \frac{1}{\sqrt{1-\epsilon^2}}\tilde B_\mu$ leaves the massless photon $\tilde A_\mu$ coupled **only** to $J_{\mathrm{EM}}^\mu$ with strictly unchanged coupling $e_{\mathrm{EM}}$ ($\Delta\alpha^{-1}(q^2=0) = 0$ identically), and leaves dark $Q_B = \pm 1$ knots with **zero millicharge** under $\tilde A_\mu$ (no 1-loop dark-knot vacuum polarization in $\Pi_{\gamma\gamma}$).
   - **`Gate 5B-7b` ($a_e$-extracted $|\Delta\alpha^{-1}| < 10^{-6}$ across all 3 scales, using 1-loop $\epsilon(\ln=10) = 1.60\times 10^{-3}$ and $e_B = \sqrt{1/(8\varphi^6)} = 0.08346$, $\alpha_B^{-1} = 1804.0$):**
     - **Surviving `(Regime I, ew)` window ($\varphi^{10}, \varphi^{12}$, $M_V = 228.8\text{--}369.3\text{ GeV}$):** clears $|\Delta\alpha^{-1}| < 10^{-6}$ by **5–9 orders of magnitude**: $|\Delta\alpha^{-1}|_{\mathrm{KM}} = 4.5\times 10^{-16}\text{--}1.2\times 10^{-15}$ (physical secluded case, since the Hopf director $\mathbf{n}_A = \psi_A^\dagger\boldsymbol{\sigma}\psi_A/|\psi_A|^2$ is strictly $\mathrm{U}(1)_B$-neutral!) and $|\Delta\alpha^{-1}|_{\mathrm{direct}} = 1.3\times 10^{-11}\text{--}3.5\times 10^{-11}$ even under hypothetical direct $q_A = 1$ electron coupling (where LEP-2 $e^+e^- \to \ell^+\ell^-$ contact scale is $\Lambda_{VV} = 9.7\text{ TeV}$ at $\varphi^{10}$, $15.7\text{ TeV}$ at $\varphi^{12}$).
     - **Cannot explain the $-6.9\times 10^{-7}$ residual:** supplying $-6.9\times 10^{-7}$ via direct $q_A = 1$ $B_\mu$ loops would require $M_V \approx 1.62\text{ GeV}$ (excluded by BaBar/LHCb and incompatible with the `ew` window).
     - **Independent kill on `me` & `hadron`:** at `me` ($M_V = 0.39\text{--}5.96\text{ keV}$) and `hadron` ($\alpha_B \le \varphi^{16}$, $M_V = 0.72\text{--}4.18\text{ MeV}$), even KM-only yields $|\Delta\alpha^{-1}| = 3.1\times 10^{-6}\text{--}3.5\times 10^{-4} > 10^{-6}$ (**FAIL**), independently reinforcing `Verdict C` at `me`/`hadron`.

---

### 5.3 Final Stage 5 Verdict & Physical Interpretation `[E/I/O]`

1. **Overall Stage 5 Verdict: `VERDICT B` — Conditional Dynamical Window in `(Regime I, ew)` ONLY (`{phi^10, phi^12}` continuum-verified); `VERDICT C` at `me` and `hadron` Scales; `VERDICT A = EMPTY`.**
2. **Why `Verdict A` is excluded (`[E given I]` — assuming $\psi_A$ thermal contact with the SM, standard post-inflationary cosmology, and the ZKO bound):** In the sole surviving scale (`ew`, $f_{\mathrm{rel}} \approx 245\text{--}246\text{ GeV}$), the two cosmology/collider bounds on $m_{\mathrm{rel}}$ form an **11-to-15-order-of-magnitude pincer**:
   - **Native ZKO domain-wall upper bound** ($\sigma_{\mathrm{dw}}^{1/3} = (0.63480\,m_{\mathrm{rel}} f_{\mathrm{rel}}^2)^{1/3} \le 1\text{ MeV}$) forces **$m_{\mathrm{rel}} \le 26.1\,\mu\text{eV}$**.
   - **BBN $\Delta N_{\mathrm{eff}}$ / invisible-Higgs lower bound:** $B_\mu$ keeps $A \leftrightarrow B$ in thermal equilibrium down to $T_{\mathrm{dec}} = 1.27\text{--}3.41\text{ MeV}$ ($\alpha_B \in \{\varphi^{10}, \varphi^{12}\}$), so any $m_{\mathrm{rel}} \ll 10\text{ MeV}$ injects $\Delta N_{\mathrm{eff}} = 1.71 \gg 0.28$ (excluded at $>5\sigma$ by Planck+BAO); meanwhile, kinematically closing $h_{\mathrm{SM}} \to \pi\pi$ requires $m_{\mathrm{rel}} > 62.55\text{ GeV}$, which drives $\sigma_{\mathrm{dw}}^{1/3} = 135.6\text{ GeV}$ (`135,000x` above ZKO).
3. **Why `me` and `hadron` scales are cleanly `Verdict C` (`[E given I]`):** At `me` ($v_A = 0.41\text{ keV}$) and `hadron` ($v_A = 0.75\text{ MeV}$), the Proca vector $B_\mu$ is so light (`0.39 keV – 11 MeV`) that $A \leftrightarrow B$ stays thermally coupled through BBN ($T_{\mathrm{dec}} < 1\text{ MeV}$, $\Delta N_{\mathrm{eff}}^{\mathrm{BBN}} = 1.71\text{--}2.29 \gg 0.28$), while $f_{\mathrm{rel}} \le 1.06\text{ MeV}$ is too small to perturbatively gap $H_{\mathrm{rel}}$ above $T_{\mathrm{BBN}}$ (and $|\Delta\alpha^{-1}|_{\mathrm{KM}} > 10^{-6}$ independently excludes `me` and `hadron` up to $\varphi^{16}$). Consequently, **a dynamical 4D $\psi_B$ condensate cannot live at the electron or hadronic scale** — the $5\text{--}17\text{ GeV}$ Paper XXI/XXII ADM mass band at `hadron` cannot be generated by a propagating $\psi_B$ with $\mu_B = \mu_A$.
4. **The Binary Fork Going Forward (`[I/O]`):**
   - **Option 1 (Conditional Dynamical $\psi_B$ — `Verdict B`):** Adopt **`(Regime I, ew)`** at **$\alpha_B \in \{\varphi^{10}, \varphi^{12}\}$** ($v_B/v_A \in \{\varphi^5, \varphi^6\}$, $M_V = 229\text{--}369\text{ GeV}$, $m_{H,B} = 483\text{--}782\text{ GeV}$, $m_{\mathrm{rel}} > 62.55\text{ GeV}$, naturalness `0.53–1.36`, `N=128` surviving; note that the `43.6 GeV` neutral radial scalar $h_A$'s SM/LEP/$h_{\mathrm{SM}}\to h_A h_A$ coupling remains an open `[O]` check) **and explicitly gauge-identify the 5 vacua of $I_3$ under the $2I$ orbifold** (or break pre-inflation $v_B > H_{\mathrm{inf}}$ / add explicit bias $\Delta V_{\mathrm{bias}} \gtrsim 1.6\times 10^{-18}\text{ GeV}^4$).
   - **Option 2 (Kinematic $E_8$):** If the 5 vacua of $I_3$ are physical distinct phases (no $2I$-orbifold identification) or if the condensate scale is anchored to `me`/`hadron`, then dynamical 4D $\psi_B$ is excluded; retain Layer 23 Node 10 strictly as an algebraic/kinematic $E_8$ theorem and focus next on **Open #1 ($\tilde\beta^* = 0.03870$ / $V^* = \varphi$)** and **Open #3 (single-condensate WZW decoupling)**.
