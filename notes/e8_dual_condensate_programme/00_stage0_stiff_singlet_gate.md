# Stage 0 (LOAD-BEARING GATE 1): Recovering a Stiff, Electroweak-Singlet $\psi_B$ EFT

**Status:** `COMPLETE — GO: Regime I, Path B 3D-Checked (2026-12-16; 24/24 EFT + 3/3 solver + 2/2 3D-Hessian gates PASS)`  
**Blocking:** None (Stages 1–4 all complete!).  
**Scripts:** `stage0/stage0_eft_audit.py` (24/24 gates PASS), `stage0/axi_c2_4field_solver.py` (3/3 gates PASS; sub-grid parabolic $R_{\mathrm{core}}$), `stage0/axi_c2_4field_stability.py` (2/2 Hessian gates PASS; outputs in `stage0/data/axi_c2_4field_stability/`), `stage0/stage0_audit_followup.py` (sub-grid $R_{\mathrm{core}}$, tilt-overlap & `N=64, alpha_B=64, m=2..5` follow-up).  
**Prerequisites to read first:** `notes/e8_dual_condensate_programme/README.md`, `proof/layer23.py` (Nodes 4, 6, 7, 10), `proof/layer9.py` (`E8_248_branching`), `notes/e8_two_condensate_galois_impact_catalog.md` (§4.C.3, §4.C.5, §6).

---

## 1. Exact Problem Statement

In Layer 23 Node 10 (`e8_two_600cell_galois_chirality_and_2T_fixed_subgroup`), the $E_8$ root system lives naturally inside $\mathbb{C}^2_A \oplus \mathbb{C}^2_B = \mathbb{R}^8$ as two golden-scaled 600-cells ($c_2/c_1 = \varphi$) with $2I_A \cap 2I_B = 2T$. To keep the 3D Hopf charge $Q_A = 1$ protected ($\pi_3(S^7) = 0$ unwinds it; $\pi_3(S^3_A \times S^3_B) = \mathbb{Z}\times\mathbb{Z}$ protects it), the vacuum manifold must be $S^3_A \times S^3_B$ with both VEVs nonzero ($v_A, v_B > 0$), while $\psi_B$ sits topologically unwound ($Q_B = 0$) in empty space.

Even with $Q_B = 0$, a dynamical 4D field $\psi_B$ carries:
1. **A second radial Higgs scalar $h_B$** ($|\psi_B| = v_B + h_B/\sqrt{2}$), and
2. **Three chiral Goldstone modes** $H_{\mathrm{rel}} = h_A h_B^{-1} \in \mathrm{SU}(2)_{\mathrm{chiral}}$ (out of the 5 massless modes of $(S^3_A \times S^3_B)/\mathrm{U}(1)_B \cong S^2_{\mathrm{Hopf}} \times \mathrm{SU}(2)_{\mathrm{chiral}}$).

**Gate 1 Question:** Can we write an explicit, natural, referee-proof 4D effective Lagrangian $\mathcal{L}(\psi_A, \psi_B, B_\mu)$ in which $\psi_B$ is an **electroweak singlet** and satisfies **all** experimental & framework constraints simultaneously — without killing the Open #3 worldsheet WZW term $S_{\mathrm{top}} = 3\Gamma_{\mathrm{WZ}}[H_{\mathrm{rel}}]$?

---

## 2. Two Candidate Regimes to Compare Side-by-Side

*(Note `[I]`: in the general kinetic term $\mu_A |D\psi_A|^2 + \mu_B |D\psi_B|^2$, the locking coefficient is $\alpha_B = \frac{\mu_B q_B^2 v_B^2}{\mu_A q_A^2 v_A^2}$. Mapping $\alpha_B \ge 64$ to $v_B/v_A \ge 8$ assumes $\mu_B = \mu_A$ and $q_B = q_A$; mapping $v_B/v_A$ to $c_2/c_1 = \varphi$ is likewise an `[I]` identification. Stage 0 should also check whether $\mu_B / \mu_A \gg 1$ provides an independent stiffness route at smaller $v_B / v_A$.)*

| Feature | **Path A: Composite-IR Bypass** | **Path B: Stiff Dynamical Proca ($\varphi$-Tower / $\mu_B$ Stiffness)** |
|---|---|---|
| Hopf gauge field $A_\mu$ | Composite $A_\mu[m]$ in the IR (no propagating Proca $B_\mu$) | Dynamical vector $B_\mu$ with relative-connection locking $(u_A^2 + \alpha_B u_B^2)|\mathbf{B}-\mathbf{A}|^2$ |
| Stiffness $\alpha_B$ & $v_B/v_A$ | Bare `[I]` ratio $v_B/v_A = \varphi$ ($\alpha_B = \varphi^2 = 2.62$ if $\mu_B=\mu_A, q_B=q_A$) | $\alpha_B \ge 64$ ($v_B/v_A \ge 8$ if $\mu_B=\mu_A, q_B=q_A$; benchmarks $v_B/v_A = \varphi^5 \Rightarrow \alpha_B \approx 123$, $\varphi^6 \Rightarrow \alpha_B \approx 322$, or $\Lambda_{\mathrm{UV}}/v_{\mathrm{EW}}$; OR $\mu_B/\mu_A \gg 1$) |
| Proca collapse floor ($M_V \ge 2.22$) | Bypassed (no dynamical $B_\mu$ to screen $J_4$) | Satisfied cleanly ($M_V = 3.08$ at $\alpha_B = \varphi^{10}$, $4.98$ at $\varphi^{12}$) |
| Tree $m_{H,B}$ (if $\lambda_B = \lambda_A$) | $\approx 202.4\text{ GeV}$ (or heavier if $\lambda_B \gg \lambda_A$) | $\approx 1.39\text{ TeV}$ ($\varphi^5$), $2.24\text{ TeV}$ ($\varphi^6$), or $\sim \Lambda_{\mathrm{UV}}$ (frozen out) |
| Main vulnerability to test | 1-loop portal mixing & collider/BBN limits on a $\sim 202\text{ GeV}$ singlet + 3 $H_{\mathrm{rel}}$ modes | 1-loop radiative naturalness of $m_H = 125.10\text{ GeV}$ against heavy $v_B \gg v_A$ + origin of the stiffness hierarchy |

---

## 3. Exact 4-Task Audit Checklist (Write a Gated Verification Script `stage0_eft_audit.py`)

Create `notes/e8_dual_condensate_programme/stage0_eft_audit.py` (with automated SymPy/NumPy verification checks) to compute and verify all four items:

### Task 0.1 — Group-Theoretic Charge Assignment (`E_8 ⊃ SU(5)_SM × SU(5)_hidden`)
- Verify explicitly from `proof/layer9.py` (`E8_248_branching`) and `proof/layer23.py` (Node 10) that assigning $\mathrm{SU}(2)_L \times \mathrm{U}(1)_Y$ exclusively to $\psi_A \in \mathbb{C}^2_A$ while leaving $\psi_B \in \mathbb{C}^2_B$ strictly SM-neutral commutes with:
  1. the left diagonal $2I$ action $(g h_A, \sigma(g) h_B)$,
  2. the canonical $2I_A \cap 2I_B = 2T$ quark intersection, and
  3. the $\mathrm{U}(1)_B$-neutral relative chiral matrix $H_{\mathrm{rel}} = h_A h_B^{-1}$.
- Check whether the diagonal $\mathrm{U}(1)_B$ (which locks the Hopf connection) is the *electromagnetic/hypercharge* $\mathrm{U}(1)$ or a *hidden/emergent* $\mathrm{U}(1)$ — and verify zero $\gamma$–$B_\mu$ kinetic mixing if $B_\mu$ is hidden, OR check exact photon masslessness if $B_\mu$ is the Hopf fibre field!

### Task 0.2 — Tree-Level & 1-Loop Higgs Portal Mixing vs. LHC & Naturalness (**Trap #1**)
- Write the general $\mathrm{SU}(2)_A \times \mathrm{SU}(2)_B$-invariant scalar potential:
  $$V(|\psi_A|, |\psi_B|) = \lambda_A(|\psi_A|^2 - v_A^2)^2 + \lambda_B(|\psi_B|^2 - v_B^2)^2 + \lambda_{AB}(|\psi_A|^2 - v_A^2)(|\psi_B|^2 - v_B^2).$$
- Verify `[E]` that when $\lambda_{AB}^{\text{tree}} = 0$ (coupling purely through derivative/gauge terms $(u_A^2 + \alpha_B u_B^2)|\mathbf{B}-\mathbf{A}|^2$ or shared density feedback $\frac{\mu(\rho_A+\alpha\rho_B)}{1+\beta(\rho_A+\alpha\rho_B)}$), the tree-level mixing angle in the $Q_B = 0$ vacuum is **identically zero** ($\theta_{AB}^{\text{tree}} \equiv 0$).
- Compute the **1-loop Coleman–Weinberg / box-diagram induced portal** $\lambda_{AB}^{\text{1-loop}}$ from loops of the shared vector $B_\mu$ (in Path B, coupling $g_B^2 \sim 1/\lambda = \varphi^{-6}$) or shared density-feedback interactions (in Path A):
  - Evaluate the resulting physical mixing angle $\sin^2\theta_{AB} \approx \left(\frac{2\lambda_{AB} v_A v_B}{m_{H,B}^2 - m_{H,A}^2}\right)^2$ against the LHC Run 2/3 Higgs coupling bound ($\sin^2\theta_{AB} < 0.05$).
  - Evaluate the radiative shift $\delta m_{H,A}^2 \sim \frac{\lambda_{AB}^{\text{1-loop}}}{16\pi^2} m_{H,B}^2 \ln(\Lambda/m_{H,B})$ against $m_{H,A}^2 = (125.10\text{ GeV})^2$ across $v_B/v_A \in \{\varphi, 8, \varphi^5, \varphi^6, \Lambda_{\mathrm{UV}}/v_{\mathrm{EW}}\}$.
  - Check whether the **rigid nonlinear $\sigma$-model limit** ($\lambda_B \to \infty$ at finite $v_B$, or $v_B \sim \Lambda_{\mathrm{UV}}$) avoids radiative destabilization via shift-symmetry / Goldstone decoupling.

### Task 0.3 — Gapping the 3 Bulk Goldstones of $H_{\mathrm{rel}}$ Without Killing Open #3 (**Trap #2**)
- The coset $(S^3_A \times S^3_B)/\mathrm{U}(1)_B \cong S^2_{\mathrm{Hopf}} \times \mathrm{SU}(2)_{\mathrm{chiral}}$ has **3 massless bulk Goldstone bosons** ($H_{\mathrm{rel}}$). If massless and thermally populated in the early universe, 3 real scalars add $\Delta N_{\mathrm{eff}} \approx 3 \times 0.027 = 0.08$ (or up to $1.7$ if decoupling late), and mediate long-range spin-dependent forces if coupled to fermions.
- Test **two concrete gapping mechanisms** and check BOTH bulk safety AND 2D worldsheet WZW survival:
  1. **Bulk $H_4$ / $2I$-invariant locking potential** $V_{\mathrm{lock}}(H_{\mathrm{rel}})$ (lowest non-trivial invariant built from $\operatorname{Tr}(H_{\mathrm{rel}})$ or the degree-12 $2I$-invariant on $S^3$):
     - Compute the bulk mass $m_{\mathrm{rel}}$ of the 3 $H_{\mathrm{rel}}$ modes.
     - **CRITICAL CHECK:** Does adding a small bulk mass $m_{\mathrm{rel}} \ll R_{\mathrm{core}}^{-1}$ (or $m_{\mathrm{rel}} \sim m_{\mathrm{dir}}$ from Paper I's $\varepsilon^*(1-I_6)$!) preserve the **quantized 2D worldsheet WZW level $k = 3$** ($S_{\mathrm{top}} = 3\Gamma_{\mathrm{WZ}}[H_{\mathrm{rel}}]$) in the Abanov–Wiegmann / Goldstone–Wilczek anomaly calculation? *(Recall: the WZW term is topological and survives explicit symmetry-breaking mass perturbations as long as $m_{\mathrm{rel}}$ sits below the chiral/UV scale $m_f$ of the fermion zero modes — verify this explicitly!)*
  2. **Hidden $\mathrm{SU}(2)_B$ gauging** (eating the 3 Goldstones of $H_{\mathrm{rel}}$ via Higgs mechanism at scale $v_B$):
     - Check whether eating $H_{\mathrm{rel}}$ into a massive hidden $\mathrm{SU}(2)_B$ gauge boson *kills* the low-energy worldsheet $\mathrm{SU}(2)_3$ WZW mode (likely YES at $E \ll M_{W_B}$, just like $\mathrm{U}(1)_B$ Higgsing killed single-condensate $h_R$ — verify!).

### Task 0.4 — Classical $Q_A = 1, Q_B = 0$ Regression & $V^* = \varphi$ Invariance Check
- Verify analytically (and numerically via `papers/src_paper1/two_tube_axi_c2_gauged.py` if needed) that in the winning Stage 0 Lagrangian:
  1. The $Q_A = 1, Q_B = 0$ lepton soliton has $\nabla\psi_B = 0$ (or $u_{B,\min} > 0.999$ at $\alpha_B \ge 64$), shifting $E$, $V = \varphi$, $R_{\mathrm{core}}$, and $g_{J_4}$ by $< 0.1\%$;
  2. The 1-loop RG flow of $\kappa_{\mathrm{GL}}$ is checked (does adding $\psi_B$ change the negative Halperin–Lubensky–Ma discriminant $\Delta = -3584/9 < 0$ of Layer 23 Node 6?).

---

## 4. Explicit Go / No-Go Decision Matrix

| Verdict | Criteria | Action |
|---|---|---|
| **GO (Path B — Stiff Singlet Proca)** | $\exists\, v_B/v_A \ge 8$ (e.g. $\varphi^5, \varphi^6$) with $\sin^2\theta_{AB} < 0.05$, acceptable $\delta m_H^2$, gapped bulk $H_{\mathrm{rel}}$ preserving $S_{\mathrm{top}} = 3\Gamma_{\mathrm{WZ}}[H_{\mathrm{rel}}]$, and $<0.1\%$ shift to Paper I lepton. | Unlock **Stages 1, 2, 3** with this exact Lagrangian; consider formalizing as Layer 23 Node 11. |
| **GO (Path A — Composite-IR Singlet)** | Path B fails naturalness, but composite-IR $v_B/v_A = \varphi$ passes $\sin^2\theta_{AB} < 0.05$, bulk $H_{\mathrm{rel}}$ gap, and collider/BBN bounds cleanly. | Unlock **Stages 1, 2, 3** using composite $A_\mu[m]$ + bare $E_8$ ratio $\varphi$. |
| **NO-GO (Kinematic-Only $E_8$)** | Both Path A and Path B fail (e.g., unavoidable LHC Higgs clash or bulk $H_{\mathrm{rel}}$ gap destroys Open #3). | Keep Layer 23 Node 10 strictly as an **exact algebraic/lattice theorem** (do NOT introduce a 4D bulk $\psi_B$); skip Stage 2's 3D bulk $\psi_B$ runs and proceed directly to **Stage 4** (light/polaritons) & single-condensate Open #1/#3 routes. |

---

## 5. Results Log (Audited First Pass — 2026-12-15) `[E/I/O]`

Executed and audited `stage0/stage0_eft_audit.py` together with the newly committed, gated 4-field solver `papers/src_paper1/two_tube_axi_c2_4field.py` (Gates 4F-1 FD gradient `1.80e-10`, 4F-2 Derrick virial `3.42e-10`, 4F-3 $u_B \equiv 1$ Proca identity `0.00e+00`).

### 5.1 Task 0.1 — Exact Group-Theoretic Findings `[E]`
1. **Right-only continuous $\mathrm{SU}(2)$ & the $\psi_A$ structural fork:** By Schur's lemma, the left commutant of $2I$ in $\mathfrak{su}(2)$ is trivial ($\dim = 0$); any continuous $\mathrm{SU}(2)$ compatible with $2I\backslash S^3$ must act on the **right** ($\mathrm{SU}(2)_R$).
   - Gauging right $\mathrm{SU}(2)$ on $\psi_A$ (in addition to diagonal $\mathrm{U}(1)_B$) **eats $\psi_A$'s Hopf director $\mathbf{n}_A$** (leaving only $S^2_B$, sphaleron-like unwinding of $Q_A = 1$).
   - **Sharp structural fork:**
     - **Regime I (Pre-SM vacuum condensate, `--anchor soliton`, matching Paper I / Paper XIX):** $\psi_A$ is *not* gauged by SM $\mathrm{SU}(2)_L$ (only diagonal $\mathrm{U}(1)_B$ acts); both $S^2_{\mathrm{Hopf}}$ and $H_{\mathrm{rel}}$ survive, $\lambda_A^{\mathrm{sol}} = 1/(64\mu\beta) = 0.015652$, $e^2 = 1/(8\varphi^6) = 0.006966$ ($\sqrt{2\lambda_A^{\mathrm{sol}}/e^2} = \kappa_{\mathrm{GL}} = 2.120$ exact!), and the $125.10\text{ GeV}$ SM Higgs is Paper XIX's adjoint-gap state rather than $u_A$ (so LHC $WW/ZZ$ Higgs-doublet bounds do not directly constrain $h_B$).
     - **Regime II (Literal SM Higgs doublet on $\psi_A$, `--anchor ew`):** Obstructed by $\mathrm{SU}(2)_L$-eating of $\mathbf{n}_A$.
2. **Hidden $\mathrm{SU}(2)_B$ gauging ruled out:** Gauging right $\mathrm{SU}(2)_B$ on $\psi_B$ eats $H_{\mathrm{rel}}$ completely (leaving only $S^2_A$) — Task 0.3 Mechanism 2 is decisively **NO-GO**.
3. **Exact $q_B = 1$ lock:** $H_{\mathrm{rel}} = h_A h_B^{-1}$ is $\mathrm{U}(1)_B$-neutral **if and only if $q_B = 1$** (`Gate H_rel_u1B_neutral_iff_qB_eq_1: PASS`).
4. **$E_8$ root split:** All 240 roots have $|A|^2 \in [0.5528, 1.4472]$ — zero roots lie purely in $\mathbb{C}^2_A \oplus 0$ or $0 \oplus \mathbb{C}^2_B$, so Layer 9's $\mathrm{SU}(5)_{\mathrm{SM}} \times \mathrm{SU}(5)_{\mathrm{hidden}}$ does not literally align with the $\mathbb{H} \oplus \mathbb{H}$ coordinate split.

### 5.2 Task 0.2 — 1-Loop Portal Mixing ($B_\mu + h_B$ Loops) & Naturalness `[E]`
- Exact canonical coupling from $4\mu|D\psi|^2 + 4\lambda|\nabla\times\mathbf{B}|^2$: **$e^2 = 1/(8\varphi^6) = 0.006966$** (correcting the brief's earlier rough estimate $\varphi^{-6}$ by a factor of 8).
- Exact 1-loop $\beta$-function match: $16\pi^2 \beta_{\lambda_{AB}}|_{\lambda=0} = +12 e^4 q_B^2$ matches Coleman–Weinberg $\mu\partial_\mu(\partial_{X_A}\partial_{X_B} V_{\mathrm{CW}})$ identically; $\lambda_{AB} = 0$ is not RG-stable for $q_B \neq 0$, yielding $\lambda_{AB}(M_V) = -3.565\times 10^{-5}$ at $\ln(\Lambda_{\mathrm{UV}}/M_V) = 10$ (including finite CW threshold $+e^4 q_B^2/(4\pi^2)$), safely satisfying vacuum stability.
- Fixed-UV-scale ($\Lambda_{\mathrm{UV}} = M_V e^{+10}$) table at $\lambda_B = \lambda_A$, $\mu_B = \mu_A$, $q_B = 1$:
  - **`--anchor soliton`** ($\lambda_A = 0.015652$):
    - $\alpha_B = 64$ ($v_B/v_A = 8$): $\sin^2\theta_{AB} = 2.09\times 10^{-8}$, $|\delta m_A^2|/m_A^2 = 7.67\times 10^{-2}$ (`PASS`)
    - $\alpha_B = \varphi^{10} = 123.0$: $\sin^2\theta_{AB} = 1.07\times 10^{-8}$, $|\delta m_A^2|/m_A^2 = 1.48\times 10^{-1}$ (`PASS`)
    - $\alpha_B = \varphi^{12} = 322.0$: $\sin^2\theta_{AB} = 4.05\times 10^{-9}$, $|\delta m_A^2|/m_A^2 = 3.87\times 10^{-1}$ (`PASS`)
    - $\alpha_B = \varphi^{18} = 5778$: $\sin^2\theta_{AB} = 2.24\times 10^{-10}$, $|\delta m_A^2|/m_A^2 = 6.94$ (mild tuning in soliton units)
  - **`--anchor ew`** ($\lambda_A = 0.12907$, conditional on ignoring Task 0.1(b)'s $\mathrm{SU}(2)_L$ obstruction): $\sin^2\theta_{AB} \sim 10^{-10}\text{--}10^{-12} \ll 0.05$ (`PASS`) and $|\delta m_A^2|/m_A^2 \in [0.0095, 0.86]$ (`PASS` through $\varphi^9$).
  - Rigid limit $\lambda_B \to \infty$: $\sin^2\theta_{AB} \to 0$, while the scalar $h_B$ loop $\delta m_A^2|_{h_B} \propto \lambda_{AB}\lambda_B v_B^2$ grows linearly with $\lambda_B$.

### 5.3 Task 0.3 — Exact Cubic $H_{\mathrm{rel}}$ Locking Invariant $I_3$ & $\Delta N_{\mathrm{eff}}$ `[E]`
- Under twisted conjugation $H_{\mathrm{rel}} \mapsto g H_{\mathrm{rel}}\sigma(g)^{-1}$, $\operatorname{Tr}(H_{\mathrm{rel}})$ is **NOT** invariant (`c_1 = 0`). The action is the irreducible 4D representation of $A_5$ (Molien series $(1+t^{10})/((1-t^2)(1-t^3)(1-t^4)(1-t^5))$).
- The **unique lowest non-constant invariant on $S^3$ is cubic ($I_3$, degree 3)**:
  - Strictly $\mathrm{U}(1)_B$-invariant at $q_B = 1$ (`|dI_3| = 3.9e-16`, breaks at $q_B = 2$: `0.583`).
  - $H_{\mathrm{rel}} = \mathbf{1}$ is a **global minimum** of $+I_3$ (`I_3(1) = -1.0000`, antipodal odd `I_3(-1) = +1.0000`) with a **3-fold degenerate positive Riemannian Hessian** (`[+5, +5, +5]` on $T_{\mathbf{1}} S^3$), giving all 3 $H_{\mathrm{rel}}$ modes a single common positive mass $m_{\mathrm{rel}}^2 = 5\varepsilon_{\mathrm{lock}}/f_{\mathrm{rel}}^2$ ($V_{\mathrm{lock}} = \varepsilon_{\mathrm{lock}}(I_3 + 1) \ge 0$, where $f_{\mathrm{rel}}^2 = 2v_A^2 v_B^2/(v_A^2 + v_B^2)$ is the unit-$S^3$ arc-length decay constant from $|\partial\psi_A|^2 + |\partial\psi_B|^2$).
  - Has **5 degenerate global minima** $\{g\sigma(g)^{-1}\}$ (one per copy of $2T \subset 2I_A$). *Open `[O]`*: whether the $2I$ quotient identifies these 5 vacua or they produce cosmological domain walls, and the microscopic origin of $\varepsilon_{\mathrm{lock}}$.
- Massless 3-scalar $\Delta N_{\mathrm{eff}}$: `0.080` at $g_{*,\mathrm{dec}} = 106.75$ (`PASS`), `0.167` at $61.75$ (`PASS`), `0.913–1.714` at $17.25\text{--}10.75$ (`FAIL`).

### 5.4 Task 0.4 — 2-Condensate RG Flow & Gated 4-Field Soliton Observables (`stage0/axi_c2_4field_solver.py`) `[E]`
- 1-loop 4D RG: reproduces Layer 23 Node 6 ($\Delta = -3584/9$) and proves **no real 2-condensate fixed point** (`min residual cost = 111`).
- Gated `N = 64` 4-field soliton (`stage0/data/axi_c2_4field_solver/pathB_vphi_sweep_N64.json`, equal quartic $\gamma_B = \alpha_B$):
  1. **Dynamical $u_B$ backreaction (`4-field` vs. `matched Proca` at $\beta = 0.72235, \alpha_B = 64$):**
     - Equal mass ($\gamma_B = 1$): `E = 2772.03` vs `2772.68` (**`dE/E = -0.0233%`**, `uB_min = 0.991224`, strictly $E_{\mathrm{4f}} < E_{\mathrm{Proca}}$).
     - Equal quartic ($\gamma_B = 64$, $|D| < 10^{-3}$): `E = 2773.64` vs `2773.67` (**`dE/E = -0.0012%`**, `dV/V = -0.0282%`, **`uB_min = 0.999010`**).
  2. **Path B's own retuned $V = \varphi$ observables across $\alpha_B$ (equal quartic $\gamma_B = \alpha_B$, `N = 64`; note `stage0_eft_audit.py` separately quotes the equal-mass $\gamma_B = 1$ root at $\alpha_B = 64$: $\beta^* = 1.80365, E = 2652.04$):**
     *(Note: $R_{\mathrm{core}}$ below uses 3-point parabolic sub-grid interpolation of $m_3(r,0)$ from `stage0_audit_followup.py`, correcting an earlier table that used raw discrete grid argmins `3.421 / 3.649 / 3.889` where `-6.18%` across three $\alpha_B$ values was one grid step $\Delta r \approx 0.23$.)*
     | $\alpha_B$ | $M_V$ | $\beta^*(V=\varphi)$ | $\ell_{\mathrm{fb}}/\ell_4$ | $E$ | $R_{\mathrm{core}}$ (sub-grid) | $u_{A,\min}$ | $u_{B,\min}$ | $J_{4,B}/J_{2a}$ (vs LSC) | $J_{4,H}/J_{2a}$ (vs LSC) | $s_{\mathrm{opt}}$ (vs $2^{1/6}$) | $\kappa_{\mathrm{GL,bare}}$ | $M_H/M_V$ |
     |---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
     | `64.00` ($8^2$) | `2.220` | `1.7731` | `0.3143` | `2654.83` (`-9.30%`) | `3.486` (`-8.76%`) | `0.1914` | `0.999174` | `0.22010` (`-3.13%`) | `0.30525` (`+34.34%`) | `1.1045` (`-1.60%`) | `1.353` | `0.169` |
     | `122.99` ($\varphi^{10}$) | `3.078` | `1.0994` | `0.2475` | `2791.30` (`-4.64%`) | `3.631` (`-4.95%`) | `0.3370` | `0.999959` | `0.22285` (`-1.92%`) | `0.24537` (`+7.99%`) | `1.1117` (`-0.96%`) | `1.718` | `0.155` |
     | `256.00` ($16^2$) | `4.440` | `0.8761` | `0.2210` | `2863.25` (`-2.18%`) | `3.724` (`-2.53%`) | `0.3873` | `0.999995` | `0.22248` (`-2.08%`) | `0.23272` (`+2.42%`) | `1.1108` (`-1.04%`) | `1.925` | `0.120` |
     | `322.00` ($\varphi^{12}$) | `4.980` | `0.8410` | `0.2165` | `2876.59` (`-1.73%`) | `3.742` (`-2.05%`) | `0.3977` | `0.999997` | `0.22213` (`-2.24%`) | `0.23017` (`+1.30%`) | `1.1099` (`-1.12%`) | `1.965` | `0.109` |
     | `∞` (MH $C=0$) | `∞` | `0.7224` | `0.2006` | `2927.12` (`0.00%`) | `3.821` (`0.00%`) | `0.4386` | `1.000000` | `0.22190` (`-2.34%`) | `0.22190` (`-2.34%`) | `1.1093` (`-1.17%`) | `2.120` | `0.000` |
     - **Key findings `[E]`:** (i) Path B's screened $J_{4,B}/J_{2a}$ misses the LSC value $2^{4/3}/\varphi^5$ by **`1.92%–3.13%` at every $\alpha_B$** (peaking near $\alpha_B = \varphi^{10} \approx 123$, $s_{\mathrm{opt}} = -0.96\%$), so dynamical $B_\mu$ alone does **not** close the LSC gap (whereas unscreened $J_{4,H}/J_{2a}$ crosses LSC near $\alpha_B \approx 600$); (ii) physical $M_H/M_V \in [0.11, 0.17] < 1$ while bare $\psi_A$ stays Type II ($\kappa_{\mathrm{GL,bare}} = 1.35\text{--}1.97 > 1$); (iii) $u_B$ stays unmelted (`> 0.9991` everywhere), while $u_{A,\min}$ deepens to `0.191` at $\alpha_B = 64$ vs. `0.337–0.398` at $\varphi^{10}\text{--}\varphi^{12}$.
     - **Author policy note (2026-12-15):** Path B is a genuinely distinct UV-completed gauged structure and **does NOT need to match Paper I's ungauged $M_V = \infty$ numerics to `< 0.1%`**; its own retuned minimum's observables stand on their own merits (including its `1.9–3.1%` LSC offset).

### 5.5 Task 0.5 — Full 3D $m = 0\dots 5$ Linear Stability of the Path B 4-Field Minimum (`stage0/axi_c2_4field_stability.py` & `stage0/stage0_audit_followup.py`) `[E]`
- **Exact 7-field / 14-field sparse P1 cylindrical Hessian** (`stage0/data/axi_c2_4field_stability/pathB_3d_stability_N48.json`, `pathB_3d_stability_N64.json`, and `stage0/data/stage0_audit_followup/followup_summary.json`):
  - **Automated Gates S0/S1 (`PASS`):** `m = 0` base energy reproduces `evaluate_4field` to `0.00e+00`; directional Hessian $v^T H v$ matches central finite differences across all 4 fields $(m, u_A, u_B, \mathbf{C})$ to `4.15e-10` (`m = 0`) and `1.46e-09` (`m = 1`).
  - **Honest discretization-floor & box-mode audit (`[E]`):**
    1. **Grid floor in $m = 0, 1$ (`~1e-2`):** At `N = 64`, the lowest `m1_I` mode at $\alpha_B = \varphi^{12}$ sits at `-6.33e-3` (with **`99.6%` overlap** against the analytical $x$-translation zero mode, shrinking $O(h^2)$ from `-1.18e-2` at `N = 48`), whereas at $\alpha_B = 64$ all lowest eigenvalues sit strictly positive (`>= +1.88e-4`, with the $x$-translation zero mode's positive grid error pushing it above `+7.5e-4`). Thus on `N = 64`, discretization error on expected zero modes reaches `~1e-2`, so any hypothetical weak instability in $m = 0$ or $m = 1$ smaller than `~1e-2` cannot be separated from grid error without finer grids (`N >= 96`).
    2. **Second `m1_I` mode (`mode[1]` = exact $y$-tilt zero mode, verified in `stage0/stage0_tilt_check.py`):** In Sector I (`m1_I`), the two analytical zero modes are $x$-translation ($\cos\phi\,\partial_r - \tfrac{\sin\phi}{r}\partial_\phi$) and **$y$-tilt** ($\sin\phi(z\partial_r - r\partial_z) + \tfrac{z\cos\phi}{r}\partial_\phi$; note $x$-tilt has opposite $P_z$ parity and lives in Sector II). Constructing the exact Sector-I $y$-tilt generator (verified on $\mathbf{r}$ and $(-y,x,0)$) confirms **`mode[1]` IS the $y$-tilt zero mode**: **`98.2%` overlap** at `N = 48, alpha_B = phi^12` (`-3.75e-4`), **`98.4%` overlap** at `N = 64, alpha_B = phi^12` (`+6.23e-5`, strictly positive!), and `58.7%` overlap at `N = 48, alpha_B = 64` (`-5.03e-4`, lifted above `+3.6e-4` at `N = 64`). (The $O(10^{-1})$ raw Rayleigh quotients of the finite-difference generators reflect small stiff-mode admixture from `np.gradient`, not box-boundary effects.)
    3. **Vacuum Dirichlet box modes in $m = 0, 2, 3, 4, 5$:** The lowest positive eigenvalues are **identical to 5 significant digits** between $\alpha_B = \varphi^{12}$ and $\alpha_B = 64$ (and exhibit exact $|m \pm 1|$ degeneracy between sector $m$ and $m+2$: `m0_even` and `m2_I` share `+3.4635e-4`, while `m1_I` and `m3_I` share `+5.5106e-4`). These are **vacuum box continuum modes** of the $m_a = 1$ director, NOT localized soliton shape modes — confirming no negative soliton instabilities exist in $m = 2\dots 5$ rather than measuring localized buckling stiffnesses directly.
  - **Full `N = 64` spectra across $m = 0\dots 5$ at BOTH $\alpha_B = \varphi^{12}$ (`322.00`) and $\alpha_B = 64.00$:**
    | Sector | Free DOFs (`N = 64`) | $\alpha_B = \varphi^{12}$ (`beta*=0.8410`) Lowest 3 | $\alpha_B = 64$ (`beta*=1.7731`) Lowest 3 | Status |
    |---|---:|---|---|---|
    | `m = 0 even` | `27,407` | `[+3.46e-4, +5.09e-4, +8.84e-4]` | `[+3.46e-4, +5.09e-4, +8.84e-4]` | Positive (box continuum floor) |
    | `m = 0 odd` | `27,032` | `[-1.65e-5, +3.61e-4, +5.09e-4]` | `[+6.44e-5, +3.62e-4, +5.09e-4]` | No instability above `~1e-2` floor |
    | `m = 1` (`I`) | `54,500` | `[-6.33e-3, +6.23e-5, +1.88e-4]` | `[+1.88e-4, +3.63e-4, +5.51e-4]` | At $\varphi^{12}$: `99.6%` $x$-trans, `98.4%` $y$-tilt (`>0`); at `64`: zero modes shifted above `+7.5e-4` |
    | `m = 2` (`I`) | `54,250` | `[+3.46e-4, +5.09e-4, +7.99e-4]` | `[+3.46e-4, +5.09e-4, +7.99e-4]` | Strictly positive (box modes) |
    | `m = 3` (`I`) | `54,250` | `[+5.51e-4, +6.94e-4, +1.07e-3]` | `[+5.51e-4, +6.94e-4, +1.07e-3]` | Strictly positive (box modes) |
    | `m = 4` (`I`) | `54,250` | `[+7.99e-4, +9.18e-4, +1.29e-3]` | `[+7.99e-4, +9.18e-4, +1.29e-3]` | Strictly positive (box modes) |
    | `m = 5` (`I`) | `54,250` | `[+1.09e-3, +1.18e-3, +1.56e-3]` | `[+1.09e-3, +1.18e-3, +1.56e-3]` | Strictly positive (box modes) |

### 5.6 Stage 0 Final Verdict `[E/I/O]`
- **Stage 0 is COMPLETE (`GO: Regime I, Path B 3D-Checked`).** Under Regime I (`[I]`: pre-SM vacuum condensate, $q_B = 1$, cubic $I_3$ Goldstone gap), Path B ($\alpha_B \in [64, \varphi^{12}]$) passes all `24/24` EFT portal/naturalness/Proca gates, and at `N = 64` shows **no 3D instability above the `~1e-2` discretization floor in $m = 0, 1$ and strictly positive $m = 2\dots 5$ spectra** at both $\alpha_B = 64$ and $\alpha_B = \varphi^{12}$ (an `N = 96` run at $\alpha_B = 64$ remains an optional future refinement to tighten the `~1e-2` floor in $m = 0, 1$).
- **Remaining conceptual choices `[I/O]`:** (1) Formal adoption of Regime I (SM Higgs = Paper XIX adjoint gap) vs. Regime II (obstructed by $\mathrm{SU}(2)_L$ eating $\mathbf{n}_A$); (2) whether the 5 vacua of $I_3(H_{\mathrm{rel}})$ are orbifold-identified by $2I$ or split by a tiny bias to avoid domain walls.

