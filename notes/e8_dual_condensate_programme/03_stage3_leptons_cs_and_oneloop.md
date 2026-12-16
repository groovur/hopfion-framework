# Stage 3: Lepton Mass Ratios, $\Delta\mathrm{CS} = 2/5 = h_1$, & $\psi_B$-Coupled 1-Loop Electron Residual

**Status:** `COMPLETE — DECISIVE NEGATIVE ON BOTH LEPTON DRESSING & 1-LOOP RESIDUALS (2026-12-15; 7/7 gates PASS)`  
**Script & Data:** `notes/e8_dual_condensate_programme/stage3/stage3_cs_orientation_and_oneloop.py` $\to$ `stage3/data/stage3_cs_orientation_and_oneloop/stage3_summary.json`.  
**Prerequisites:** `notes/e8_dual_condensate_programme/README.md`, Stage 0 Lagrangian from `00_stage0_stiff_singlet_gate.md`, `proof/layer23.py` (Nodes 2, 7, 10), `notes/poincare_sphere_and_eft_hedron_audit.md` (§7), `notes/two_tube_swap_solver.md` (`(uu)`, `(vv)`), `papers/src_paper1/two_tube_axi_c2_full_oneloop.py`, `papers/main_paper1.tex`, `papers/main_paper3.tex`, `papers/main_paper6.tex`.

---

## 1. Verified Baseline Numbers (Do Not Confuse These!) `[E]`

1. **Leading lepton mass ratios are NOT replaced by $2I\backslash S^3$ spectra:**
   - Paper I gets $m_\mu/m_e = 206.690$ (`0.04%` vs obs `206.768`) and $m_\tau/m_e = 3476.24$ (`0.03%` vs obs `3477.23`) from Koide $K = 2/3$ + WZW Koide angle (`main_paper1.tex` l.1386–1387).
   - Raw spectral ratios on $2I\backslash S^3$ (spinor Dirac ladder `3/2, 7/2, 11/2, 15/2`, Casimir ratio `5197/16403`, or $E_8$ radius ratio $c_2/c_1 = \varphi$) are $O(1\text{--}5)$ and cannot replace the exponential WZW $T$-phase / $\varphi$-tower hierarchy.
2. **Two distinct residual targets (from `two_tube_swap_solver.md` `(uu)`):**
   - **Target A (Electron-only `+0.68%` $v_{\mathrm{EW}}$ residual):** Splits into `+0.22%` in the electron spoke $m_e/\Lambda_{\mathrm{cond}} = \varphi^{20} e^{4\pi - 3/400}$ and `+0.46%` in the electron Yukawa $y_e = e^{-25\pi/6}$.
     - Single-condensate UV-finite 1-loop Casimir shift around the $\mathbb{C}^2_A$ + Proca soliton (`two_tube_axi_c2_full_oneloop.py`, Gates F1–F4 passed): $\Delta E_{\mathrm{tot}}^{\mathrm{sub2}} \approx -0.68\text{ to }-0.88$ (`-0.024%` to `-0.030%` of $E_{\mathrm{cl}}$) — **negative and ~10× smaller** than `+0.22% / +0.46%` (while 2nd-Born vacuum-polarization beta function is `+0.041%` per e-fold, normally absorbed into $\lambda(\mu)$).
   - **Target B (Generation-dependent bare $\mu, \tau$ residuals):** Bare $v_{\mathrm{EW}} e^{-20\pi T_g}$ has residuals `-9.5%` ($\mu$) and `+24.5%` ($\tau$) (`P6:thm:wzw_connection` quotes a "Casimir/RG dressing of Paper IV" that is currently missing from `main_paper4.tex`!). Remember: generations $g = 1, 2, 3$ are **distinct structures** (not a single universal 1-loop shift of the electron soliton!).
3. **Exact arithmetic clue, denominator audit & orientation caveat from Layer 23 Node 10 `[E/I]`:**
   - By Fintushel–Stern / Kirk–Klassen, $\Sigma(2,3,5) = 2I\backslash S^3$ has **only two** irreducible $\mathrm{SU}(2)$ flat connections ($\mathbf{2}$ and $\mathbf{2'}$, with $\mathrm{CS} = \pm e^2/(4pqr) = \pm e^2/120 \pmod 1$ for $e \in \{1, 7\}$, where the sign depends on the orientation of $\Sigma(2,3,5)$):
     - Under Layer 23 Node 2's orientation ($\mathrm{CS} = +e^2/120$): $\mathrm{CS}(\mathbf{2'}) - \mathrm{CS}(\mathbf{2}) = \frac{49}{120} - \frac{1}{120} = \frac{48}{120} = \frac{2}{5}$ (numerically equal to $h_1^{\mathrm{SU}(2)_3} = \frac{2}{5}$, $T_1 = \frac{13}{40}$).
     - **CRITICAL ORIENTATION / SIGN CAVEAT `[E]`:** Fintushel–Stern usually state $\mathrm{CS} = -e^2/(4pqr) \pmod 1$ for the standard orientation of $\Sigma(2,3,5)$. With that sign (or with the $e = 1$ and $e = 7$ labels swapped), the difference is $-2/5 \equiv 3/5 \pmod 1$, and **$3/5$ is NOT an $\mathrm{SU}(2)_3$ weight** (unless a matching orientation/chirality flip on the WZW side sends $h \to -h$). Thus "$\Delta\mathrm{CS} = h_1$" holds **only** once the orientation of the left quotient $2I\backslash S^3$ and the chirality of the WZW sector are fixed consistently!
   - **Arithmetic denominator caveat `[E]`:** The denominator collapses from $120 = 4\cdot 2\cdot 3\cdot 5$ to $5$ automatically because $24 \mid (e_1^2 - e_2^2)$ for any two integers coprime to $6$, while $\mathrm{SU}(2)_3$'s denominators ($5, 20, 40$) come from the same pentagon integer $k + 2 = 5 = r$. Thus $\Delta\mathrm{CS} = 2/5 = h_1$ is currently an orientation-dependent arithmetic match via shared denominator $5$ (`[I]`), **not** yet a derived dynamical bridge!

---

## 2. Exact Tasks for Stage 3

### Task 3A — Pin Down Orientation Consistency & Test Whether $\Delta\mathrm{CS}(\mathbf{2'},\mathbf{2})$ Enters the $H_{\mathrm{rel}}$ Worldsheet Action
- **Step 0 (MANDATORY before any APS/WZW derivation):** Fix the orientation of the left quotient $2I\backslash S^3$ (matching Layer 23 Node 2's $\rho$-invariant sign $\mathrm{CS} = (\rho/2)\bmod 1$, standard Fintushel–Stern orientation $\mathrm{CS} = -e^2/(4pqr)\bmod 1$, and Paper XV's Brieskorn orientation) and the chirality/sign convention of the 2D $\mathrm{SU}(2)_3$ WZW sector ($e^{+2\pi i h}$ vs. $e^{-2\pi i h}$), verifying explicitly whether the consistent physical sign gives $+2/5$ ($= h_1$) or $-2/5 \equiv 3/5 \pmod 1$ (which immediately falsifies a direct $\Delta\mathrm{CS} = h_1$ match!).
- Compute the exact Chern–Simons invariants (via APS $\rho$-invariants from `proof/layer23.py` Node 2) for **all** Galois-paired irreps on $2I\backslash S^3$: specifically $(\mathbf{2}, \mathbf{2'})$ AND $(\mathbf{3}, \mathbf{3'})$, as well as all 4 spinorial irreps $(\mathbf{2}, \mathbf{4'}, \mathbf{6}, \mathbf{2'})$.
- Compare their pairwise differences $\Delta\mathrm{CS}$ against the full $\mathrm{SU}(2)_3$ conformal-weight table $\{h_0, h_{1/2}, h_1, h_{3/2}\} = \{0, \frac{3}{20}, \frac{2}{5}, \frac{3}{4}\}$ and WZW $T$-matrix exponents $\{-\frac{3}{40}, \frac{3}{40}, \frac{13}{40}, \frac{27}{40}\}$.
- Check rigorously whether the relative flat connection $(A_A, A_B) = (\rho, \sigma(\rho))$ on $2I\backslash S^3$ produces a worldsheet/boundary phase $\exp(2\pi i k\,\Delta\mathrm{CS})$ or shifts the Koide angle $\theta_K$ / bare $\mu,\tau$ exponents (`-9.5%`, `+24.5%`).
- **Strict anti-numerology guard:** Do NOT fit rational multiples! Require an exact topological derivation (APS index theorem / boundary WZW anomaly) linking $\Delta\mathrm{CS}$ to the physical generation phase; if $\Delta\mathrm{CS}(\mathbf{2'}, \mathbf{2}) = 2/5$ is purely a representation-theoretic consequence of $5 \mid 120$, document that honestly!

### Task 3B — $\psi_B$-Coupled 1-Loop Electron Casimir & LSC Virial Shift
- Extend `papers/src_paper1/two_tube_axi_c2_full_oneloop.py` (keeping all Landau-gauge Gates F1–F4!) to include the Stage 0 $\psi_B$ fluctuation sector ($h_B$ + 3 gapped $H_{\mathrm{rel}}$ modes) around the converged $Q_A = 1, Q_B = 0$ axisymmetric soliton:
  1. Compute the exact UV-finite `sub2` 1-loop Casimir shift $\Delta E_{\psi_B}^{\mathrm{sub2}}$ (does $\psi_B$ decouple as $O(1/\alpha_B)$ in Path B, or contribute appreciably in Path A?).
  2. Compute the change in the 2nd-Born vacuum-polarization slope (`+0.041%/e-fold` for 1 condensate) and check whether a physically motivated matching scale $\mu_{\mathrm{match}} = M_V(\alpha_B)$ or $m_{H,B}$ yields a scheme-independent shift matching `+0.22%` / `+0.46%` (or clearly rules it out).
  3. Check whether an $H_4$-coupled cross-potential $V_{\mathrm{cross}}(\psi_A, \psi_B)$ (if allowed by Stage 0) generates the $+0.0288$ virial shift needed to close the $-0.70\%$ LSC gap (Open #2: $\tilde\varepsilon^* = 2.55\times 10^{-3}$).

---

## 3. Deliverable & Exit Criteria
- Log exact $\Delta\mathrm{CS}$ table (all 9 irreps) and $\psi_B$ 1-loop numbers here and in `notes/e8_two_condensate_galois_impact_catalog.md`.
- Explicitly distinguish any genuine dynamical mechanism from algebraic coincidences (`[E]` vs. `[I]` vs. `[O]`).

---

## 4. Verified Stage 3 Results Log (2026-12-15; 7/7 Gates PASS) `[E]`

Executed `stage3/stage3_cs_orientation_and_oneloop.py` (27.4 s; outputs in `stage3/data/stage3_cs_orientation_and_oneloop/stage3_summary.json`).

### 4.1 Task 3A — Orientation-Pinned 9-Irrep CS Table & WRT Saddle-Phase Verdict (`[E]`)
- **Exact 9-irrep APS $\rho$-invariants on $2I\backslash S^3$ (`matches_layer23_etaD: PASS`):**
  | Irrep | $\dim$ | $\eta_D(0)$ | $\rho_{\mathrm{APS}}$ | $\mathrm{CS}_{\mathrm{L23}} = (+\rho/2)\bmod 1$ | $\mathrm{CS}_{\mathrm{FS}} = (-\rho/2)\bmod 1$ |
  |---|---:|---:|---:|---:|---:|
  | `1` | 1 | `1079/720` | `0` | `0` | `0` |
  | `2` | 2 | `73/72` | `-119/60` | `1/120` | `119/120` |
  | `2'` | 2 | `-67/360` | `-191/60` | `49/120` | `71/120` |
  | `3` | 3 | `9/16` | `-59/15` | `1/30` | `29/30` |
  | `3'` | 3 | `-19/80` | `-71/15` | `19/30` | `11/30` |
  | `4` | 4 | `-61/180` | `-19/3` | `5/6` | `1/6` |
  | `4'` | 4 | `29/180` | `-35/6` | `1/12` | `11/12` |
  | `5` | 5 | `-25/144` | `-23/3` | `1/6` | `5/6` |
  | `6` | 6 | `-17/40` | `-113/12` | `7/24` | `17/24` |
- **Orientation flip (`orientation_flips_2over5_to_3over5: PASS`):** Under Layer 23's $+\rho/2$ sign, $\Delta\mathrm{CS}(\mathbf{2'}, \mathbf{2}) = 2/5$ ($= h_1$) while $\Delta\mathrm{CS}(\mathbf{3'}, \mathbf{3}) = 3/5$; under Fintushel–Stern's $-\rho/2$ sign, they swap to $\Delta\mathrm{CS}(\mathbf{2'}, \mathbf{2}) = 3/5$ (NOT an $\mathrm{SU}(2)_3$ weight!) and $\Delta\mathrm{CS}(\mathbf{3'}, \mathbf{3}) = 2/5$.
- **Decisive $\mathrm{SU}(2)_3$ WRT/Chern–Simons saddle-phase check (`wrt_shifted_phase_trivial_at_k3: PASS`):**
  - At the 1-loop shifted level $k + 2 = 5$: $(k + 2)\,\Delta\mathrm{CS} = 5 \cdot (\pm 2/5) \equiv 0 \pmod 1 \implies \exp(\pm 2\pi i (k+2)\Delta\mathrm{CS}) = +1$ (**TRIVIAL!**).
  - At bare level $k = 3$: $k\,\Delta\mathrm{CS} \equiv 1/5$ or $4/5 \pmod 1$ ($\neq h_1 = 2/5$).
  - **Verdict `[E]`:** $\Delta\mathrm{CS}(\mathbf{2'},\mathbf{2}) = \pm 2/5$ is strictly a shared-denominator-5 arithmetic match ($24 \mid (7^2 - 1^2)$, $r = k+2 = 5$), **not** a dynamical worldsheet dressing mechanism for the bare $\mu,\tau$ residuals (`-9.5% / +24.5%`) or Koide angle $\theta_K$.

### 4.2 Task 3B — $\psi_B$-Coupled 1-Loop Electron Casimir & LSC Portal Virial (`[E]`)
- **Automated gates:** `flat_symbol_schrodinger_identity` (`PASS`, exact $\int u_A^2|\nabla\pi|^2 = \int[|\nabla\tilde\pi|^2 + (\nabla^2 u_A/u_A)\tilde\pi^2]$, zero $\Lambda^4$ acoustic-metric divergence); `sparse_LU_casimir_vs_dense_eigh` (`PASS`, $N=10$ `m=0`: `-0.000499` vs `-0.000499`, `rel = 1.87e-4`).
- **Sector A — 3-mode $H_{\mathrm{rel}}$ triplet (`N = 32`, `m_max = 6`):**
  - If uncoupled from $u_A$: identically **`0.000%`**.
  - Even if maximally coupled via shared density feedback $u_A^2|\nabla H_{\mathrm{rel}}|^2$: $\Delta E_{H_{\mathrm{rel}}}^{\mathrm{sub2}} = +0.00289$ (`m_rel = 0.50`, `+0.0001%`), $+0.00672$ (`m_rel = 0.25`, `+0.0002%`), $+0.01191$ (`m_rel = 0.10`, `+0.0004%` of $E_{\mathrm{cl}} = 2910.8$) — **~500–2000× too small** for the electron's `+0.22% / +0.46%` residuals!
- **Sector B — Heavy radial scalar $h_B$ on converged `N = 32` 4-field soliton (`V_{h_B} = |C_0|^2`, eq-quartic):**
  - $\alpha_B = 64$ ($M_{H,B} = 4.71$, $\max|\mathbf{C}_0|^2 = 9.03\times 10^{-3}$): $\Delta E_{h_B}^{\mathrm{sub2}} = +7.67\times 10^{-6}$ (**`+2.79e-7%`** of $E_{\mathrm{cl}}$); portal LSC virial $\le 1.44\times 10^{-4}$ ($\ll 2.88\times 10^{-2}$ needed for Open #2).
  - $\alpha_B = \varphi^{12} = 322$ ($M_{H,B} = 10.56$, $\max|\mathbf{C}_0|^2 = 1.78\times 10^{-4}$): $\Delta E_{h_B}^{\mathrm{sub2}} = +2.24\times 10^{-6}$ (**`+7.78e-8%`** of $E_{\mathrm{cl}}$); portal LSC virial $\le 1.87\times 10^{-6}$.
- **Verdict `[E]`:** A stiff electroweak-singlet $\psi_B$ is **radiatively invisible on the electron soliton** — it neither spoils Paper I's single-condensate 1-loop Casimir (`-0.024%..-0.030%`) nor explains the electron's `+0.22% / +0.46%` residuals or Open #2's `-0.70%` LSC gap.

### 4.3 Follow-Up Test — Exact Cubic $I_3(H_{\mathrm{rel}})$ ($J = \tfrac{3}{2}$) Worldsheet Mixing on $\mu, \tau$ Residuals (`[E]`)
Executed `stage3/stage3_i3_lepton_mixing_test.py` (`0.13 s`, `4/4` gates PASS; JSON in `stage3/data/stage3_i3_lepton_mixing_test/i3_lepton_summary.json`):
- **Exact Peter–Weyl & $\mathrm{SU}(2)_3$ simple-current structure (`I3-1`, `I3-2`, `I3-4`: PASS):**
  - Exact closed-form $I_3(x) = -x_0^3 + x_0(x_1^2 + x_2^2 + x_3^2) + 2\sqrt{5}\,x_1 x_2 x_3$ expands into $D^{3/2}_{M_L,M_R}(g)$ to `3.18e-15` with exact Haar variance $\langle I_3^2\rangle_{S^3} = \frac{1}{6}$.
  - Obeys the exact isotropic Wigner–Eckart sum rule $W_{j\to j'} = \frac{2j'+1}{24(2j+1)}$ (verified to `5.08e-16` against 600-cell spherical 11-design quadrature), preserving 4-fold degeneracy on $j = \tfrac{1}{2}$ at $O(\varepsilon^2)$ while splitting $j = 1$.
  - In $\mathrm{SU}(2)_3$ WZW, $J = \tfrac{3}{2}$ is the **exact simple current** ($\tfrac{3}{2}\otimes j = \tfrac{3}{2} - j$), strictly partitioning the 4 primaries into $\{0 \leftrightarrow \tfrac{3}{2}\}$ and $\{\tfrac{1}{2} \leftrightarrow 1\}$ (and $\Delta = 2 h_{3/2} = \frac{3}{2} < 2$ is strictly relevant in 2D).
- **Decisive sign theorem against Paper VI's bare $\mu, \tau$ residuals (`I3-3`: PASS — DECISIVE NEGATIVE):**
  - Paper VI's bare scales ($M_{n_\mu} = 96.24\text{ MeV}$ [`-8.92%` vs obs `105.66`], $M_{n_\tau} = 2226.98\text{ MeV}$ [`+25.33%` vs obs `1776.86`]) are **too far apart** — matching PDG requires **level attraction**: $\Delta T_\mu^{\mathrm{req}} = -0.001487 < 0$ (push $m_\mu$ UP) and $\Delta T_\tau^{\mathrm{req}} = +0.003594 > 0$ (push $m_\tau$ DOWN), ratio $\Delta T_\mu/\Delta T_\tau = -0.4137$ (spoke $v_{\mathrm{EW}}$) or $-0.4576$ (obs $v_{\mathrm{EW}}$).
  - By contrast, **any** Hermitian 2nd-order perturbation $V = \varepsilon_{\mathrm{lock}} I_3$ produces **level repulsion**, giving the **strictly opposite signs** in BOTH $\mathrm{SU}(2)_3$ WZW $T$-ordering ($\Delta T_{1/2} = -\frac{1}{4}\varepsilon^2 < 0 \Rightarrow m_\tau$ UP; $\Delta T_1 = +\frac{1}{9}\varepsilon^2 > 0 \Rightarrow m_\mu$ DOWN — notably hitting the right magnitude ratio $4/9 = 0.4444$ with the strictly wrong sign!) and direct mass-matrix mixing ($m_\mu$ DOWN, $m_\tau$ UP), as well as in the untruncated $S^3$ rotor ($\Delta E_0 = -\frac{1}{90}$, $\Delta E_{1/2} = -\frac{11}{630}$, $\Delta E_1 = -\frac{31}{5670}$, $\Delta E_{3/2} = -\frac{59}{20790}$).
  - Under Paper XV's ascending-spin assignment $(e,\mu,\tau) = (\tfrac{1}{2}, 1, \tfrac{3}{2})$, $e$ receives the largest shift ($-\frac{1}{4}\varepsilon^2$) while $\tau$ receives the smallest ($+\frac{1}{72}\varepsilon^2$), also contradicting observations.
  - **Bottom line `[E]`:** Hermiticity / unitarity cleanly rules out *direct* (unscreened) perturbative cubic $I_3(H_{\mathrm{rel}})$ mixing as the source of the bare $\mu, \tau$ residuals; whatever dresses bare $v_{\mathrm{EW}} e^{-20\pi T_g}$ to PDG must pull $\mu$ and $\tau$ *closer together* in physical mass.

### 4.4 Density-Feedback Sign-Inversion Hypothesis ("Repulsion Screened as Attraction") `[E/I/O]`
- **Exact sign-inversion mechanism `[E]`:** In the density-feedback radial-modulus action (Layer 23 Node 4), $u^2(\rho) = (1 + \beta\rho)^{-1}$ obeys $\partial(u^2)/\partial\rho = -\beta/(1+\beta\rho)^2 < 0$. If an internal $H_{\mathrm{rel}}$ worldsheet excitation experiences ordinary **Hermitian level repulsion** ($\Delta\rho_j = \Delta E_j^{(2)}$ with $\Delta\rho_{1/2} < 0 < \Delta\rho_1$) inside a shared soliton core whose exponential Yukawa action is screened as $S_{\mathrm{eff}} \propto u^2$, then $\Delta S_{\mathrm{eff},g} = -\kappa_{\mathrm{core}}\Delta E_j^{(2)}$ **strictly inverts the sign**: higher internal energy density ($\mu$) depletes $u^2$ more (smaller $S_{\mathrm{eff}}$, higher $m_\mu$), while lower internal energy density ($\tau$) depletes $u^2$ less (larger $S_{\mathrm{eff}}$, lower $m_\tau$).
- **Koide $K = 2/3$ amplitude check `[E/I]`:** Using the exact multiplet-averaged $\mathrm{SU}(2)_3$ simple-current ratios for $(j_e, j_\mu, j_\tau) = (\tfrac{3}{2}, 1, \tfrac{1}{2})$,
  $$\Delta T_e : \Delta T_\mu : \Delta T_\tau \;=\; -\frac{1}{18} : -\frac{4}{9} : +1,$$
  and fixing the **single** overall amplitude $\kappa_{\mathrm{core}}\varepsilon_{\mathrm{lock}}^2 = 0.01403$ ($\Delta T_\tau = 0.003507$, corresponding to illustrative $\varepsilon_{\mathrm{lock}} \approx 0.12$ only if $\kappa_{\mathrm{core}} = 1$) by importing Paper I's **Koide $\mathbb{Z}_3$-ansatz condition $K = 2/3$** (`P1:thm:koide`, which is algebraically exact for the $\mathbb{Z}_3$ Fourier ansatz and empirically satisfied by leptons to `6e-6`, though not yet derived from bare $T_g$ — so fixing the amplitude by $K = 2/3$ imports that Koide constraint rather than using no lepton-mass input):
  - At $v_{\mathrm{EW}}^{\mathrm{obs}} = 246.22\text{ GeV}$: $(m_e, m_\mu, m_\tau)$ moves from `(-0.46%, -9.54%, +24.48%)` to **`(+0.77%, -0.23%, -0.14%)`** (`0.5149`, `105.42`, `1774.5 MeV`), $m_\tau/m_\mu$ moves from `23.14` (`+37.6%`) to **`16.833`** (`+0.09%` vs. PDG `16.817`), and the Koide angle moves from `2.28008` to **`2.31644 rad`** (`0.008%` vs. PDG `2.31663 rad`).
  - Controls that **fail** at $K = 2/3$: multiplicative screening $T_g\Delta E_j$ (`+2.4%, +3.7%, +3.6%`), untruncated $S^3$ rotor (`+22.8%, +4.4%, +6.0%`), and unaveraged $C^2 = 1$ WZW (`+7.1%, +12.6%`).
- **Three strict open gaps `[O]` (must be derived before any claim):**
  1. *Hybrid-assignment gap:* Reconciling why bare $T_g = (\frac{5}{24}, \frac{1}{8}, \frac{3}{40})$ comes from three levels $k_g = 1, 2, 3$ ($j = \tfrac{1}{2}$) while the dressing ratios $(-\frac{1}{18}, -\frac{4}{9}, +1)$ come from one $\mathrm{SU}(2)_3$ with $T_j$-descending primaries $(j_e, j_\mu, j_\tau) = (\tfrac{3}{2}, 1, \tfrac{1}{2})$ (reversed relative to `lepton_generations_as_su2_3_primaries`).
  2. *Microscopic core susceptibility:* See §4.5 below (sign inversion & additive leverage verified microscopically on the `N=64` soliton; identifying which core functional enters the Yukawa exponent remains `[O]`).
  3. *Electron overshoot:* Understanding the residual `+0.77%` (`+1.46%` at $v_{\mathrm{EW}}^{\mathrm{spoke}}$) shift in $m_e$.

### 4.5 Gap-2 Microscopic 3D Soliton Susceptibility Test (`stage3/stage3_gap2_core_susceptibility.py`) `[E/O]`
Executed on the converged `N = 64` $\mathbb{C}^2$ radial-modulus soliton (`beta = 0.72235`, `E = 2927.09`, `V = 1.61724`, `R_E = 4.0002`, `u_min = 0.4377`; outputs in `stage3/data/stage3_gap2_core_susceptibility/gap2_summary.json`):
- **Gates:** `G2-1` Hellmann–Feynman `PASS` (`max rel err = 9.59e-5`); `G2-2` core stiffness `<u^2>_core < 0` `PASS` across all channels; `G2-3` central-FD linearity `1.66%` (`eps = 5e-4` vs `1e-3`, `nit = 600` L-BFGS cap).
- **Measured dimensionless elasticities $\partial\ln\mathcal{O}/\partial\ln E_{\mathrm{ws}}$ under positive worldsheet energy injection $+\Delta E_{\mathrm{ws}} > 0$:**
  | Channel | $\langle u^2\rangle_{\mathrm{core}}$ | $u_{\min}$ | $R_E$ | $J_{2,u}$ | $J_{\mathrm{fb}}$ | $J_{2a}$ | $V$ | $J_4$ |
  |---|---:|---:|---:|---:|---:|---:|---:|---:|
  | `u`-only ($u^2 g^2$) | `-1.873` | `-4.005` | `+0.083` | `-1.873` | `0.000` | `0.000` | `0.000` | `0.000` |
  | Joint `(m,u)` ($u^2 g^2$) | **`-3.063`** | **`-5.693`** | **`-1.828`** | **`-4.474`** | **`-1.955`** | **`-1.336`** | **`-0.620`** | `+1.440` |
  | Joint `(m,u)` ($u^2 H^2/\lambda$) | **`-11.047`** | **`-13.866`** | **`-0.779`** | **`-4.986`** | **`-0.401`** | **`-0.185`** | **`-0.216`** | `+0.273` |
  | Joint `(m,u)` (bare $g^2$) | **`-0.538`** | **`-0.881`** | **`-1.120`** | **`-1.431`** | **`-1.174`** | **`-0.863`** | **`-0.310`** | `+0.880` |
- **Verdict `[E/O]`:**
  1. **Sign inversion & amplification verified `[E]`:** Both direct radial depletion ($\mathcal{H}_u > 0$) and 3D Derrick torus compression ($\partial\ln R_E/\partial\ln E_{\mathrm{ws}} = -1.83$) universally produce **strictly negative, amplified elasticities** (`-1.8×` to `-4.5×`) for every core stiffness / radius observable ($\langle u^2\rangle_{\mathrm{core}}, R_E, J_{2,u}, J_{\mathrm{fb}}, V$), even without direct $u^2$-coupling! Because all three generations share the same $Q_H = 1$ background core, any additive core-stiffness contribution $S_{\mathrm{core}}[m, u]$ automatically shifts as $\Delta S_{\mathrm{core},g} = -\kappa_{\mathrm{core}}\Delta E_j^{(2)}$ — requiring only a `~0.4%` internal worldsheet energy shift ($\Delta E_{\mathrm{ws}}/E_0 \approx 4\times 10^{-3}$ at $S_{\mathrm{core}}^{(0)} \sim 4\pi$) to generate the entire `-9.5% / +24.5%` lepton dressing!
  2. **Precise remaining Gap-2 question `[O]`:** Resolved at the 1D Jackiw–Rebbi Dirac level in §4.6 below!

### 4.6 Exact 1D Jackiw–Rebbi Dirac Chiral-Flip Yukawa Verification & `e`-Decoupled `(0, -4/9, +1)` Audit (`stage3/stage3_gap12_yukawa_bridge_audit.py`) `[E/O]`
Executed on the converged `N = 64` $\mathbb{C}^2$ soliton (`R_core = 3.8192`, `u_core = 0.6347`, two-tube JR walls `r_1 = 1.8054`, `r_2 = 6.6138`, wall width `4.8084`, `S_wkb_jr = 1.88814`; JSON in `stage3/data/stage3_gap12_yukawa_bridge_audit/gap12_summary.json`):
- **Exact 1D Dirac operator across the two-tube wall:** $H_D = \begin{pmatrix} 0 & -\partial_r + M_0 u_A m_3 \\ \partial_r + M_0 u_A m_3 & 0 \end{pmatrix}$ hosts two opposite-chirality zero modes localized at the inner-to-outer wall $r_1$ and outer-to-vacuum wall $r_2$, whose exact tunneling splitting $\Delta_{\mathrm{JR}}(M_0)$ is the chiral-flip Yukawa amplitude (pre-exponential-corrected WKB slope matches `S_wkb_jr = 1.888` to `0.05%`).
- **Gates JR-2 & JR-3 (`PASS` across ALL 3 channels & ALL $M_0 = 1, 2, 3$):** Under positive internal worldsheet energy injection $+\Delta E_{\mathrm{ws}} > 0$, both the barrier height $u_A$ and wall width $r_2 - r_1$ shrink, lowering $S_{\mathrm{WKB}}^{\mathrm{JR}}$ (`-4.51` in `u2_g2_dyn`, `-4.73` in `u2_H2_dyn`, `-1.23` in bare `bare_g2_dyn`) and **strictly INCREASING the exact Dirac chiral-flip Yukawa amplitude $\Delta_{\mathrm{JR}}$**:
  - `u2_g2_dyn`: $\partial\ln\Delta_{\mathrm{JR}}/\partial\ln E_{\mathrm{ws}} = \mathbf{+8.19, +16.60, +25.14}$ for $M_0 = 1, 2, 3$ ($\approx +8.5\,M_0$).
  - `u2_H2_dyn`: **`+6.70, +15.12, +23.86`**.
  - `bare_g2_dyn` (no direct $u^2$-coupling): **`+2.61, +4.94, +7.29`**.
  - **Gap 2 physically resolved `[E]`:** A fermion Yukawa tunneling amplitude exponentiates the Jackiw–Rebbi two-tube wall action $M_0\int_{r_1}^{r_2} u_A|m_3|\,dr$ (NOT bosonic $E_{\mathrm{tot}}$), automatically giving a strictly negative, additive, amplified susceptibility $\Delta S_{\mathrm{eff},g} = -\kappa_{\mathrm{core}}\Delta E_j^{(2)}$ requiring only $|\Delta E_{\mathrm{ws}}|/E_0 \approx 0.4\%$!
- **Gap 1 & Gap 3 audit (`e`-decoupled `(0, -4/9, +1)` vs. all-3 `(-1/18, -4/9, +1)` under the Koide $K = 2/3$ condition):**
  - Both options are reported symmetrically: all-3 `(-1/18, -4/9, +1)` (single $\mathrm{SU}(2)_3$ WZW where $j_e = \tfrac{3}{2} \leftrightarrow 0$) gives $m_\tau/m_\mu = 16.833$ (`+0.09%`, `m_e` shifted `+0.77%` at $v_{\mathrm{EW}}^{\mathrm{obs}}$), while `e`-decoupled `(0, -4/9, +1)` (where $e$ stays in $k_1 = 1$, which truncates $J = \tfrac{3}{2}$ out, leaving bare $m_e$ unshifted at `-0.46%` at $v_{\mathrm{EW}}^{\mathrm{obs}}$ or `+0.22%` at $v_{\mathrm{EW}}^{\mathrm{spoke}}$) gives:
    - At $v_{\mathrm{EW}}^{\mathrm{obs}} = 246.22\text{ GeV}$: $(m_e, m_\mu, m_\tau)$ errors = **`(-0.46%, -0.19%, -0.21%)`**!
    - At $v_{\mathrm{EW}}^{\mathrm{spoke}} = 247.90\text{ GeV}$ (from $T_{\mathrm{CMB}}$ + $K = 2/3$ condition): **`(+0.22%, +0.49%, +0.47%)`**!
    - Scale-independent ratio $m_\tau/m_\mu = \mathbf{16.814}$ vs. PDG `16.817` (**`-0.02%`**; down from `+37.6%` bare!), and Koide angle $\theta_K = \mathbf{2.316665\text{ rad}}$ vs. PDG `2.316625 rad` (`+0.000040 rad`).
    - Note honestly: `(0, -4/9, +1)` sits closer to PDG (`-0.02%` vs `+0.09%`) primarily because $k_1 = 1$ avoids shifting $m_e$ upward by `+1.23%`, while unifying bare $k_g = 1, 2, 3$ with single-$\mathrm{SU}(2)_3$ dressing remains open (see Test 2 below).
- **Gap 1 GKO Coset Audit & Exact Remaining Obstruction (`[E/O]`):**
  - Under the exact GKO nested chain $\mathrm{SU}(2)_1^{\times 3} \supset \mathrm{SU}(2)_2 \times \mathrm{SU}(2)_1 \supset \mathrm{SU}(2)_3$, we have $\mathrm{SU}(2)_1^{\times 3} = \mathrm{SU}(2)_3 \times M(4,5) \times M(3,4)$ ($c = \frac{9}{5} + \frac{7}{10} + \frac{1}{2} = 3$):
    - Both the 2-doublet channel $(\tfrac{1}{2})_2 \otimes (\tfrac{1}{2})_1 \supset \mathbf{1}_3 \otimes \sigma_{3/80}^{M(4,5)}$ ($n_{\mathrm{act}} = 2$, $h_{1/2,2} + h_{1/2,1} - h_{1,3} = \frac{3}{80}$) and the 1-doublet channel $(\tfrac{1}{2})_2 \otimes 0_1 \supset (\tfrac{1}{2})_3 \otimes \sigma_{3/80}^{M(4,5)}$ ($n_{\mathrm{act}} = 1$, $h_{1/2,2} - h_{1/2,3} = \frac{3}{80}$) carry the **exact same** Tricritical Ising spin field $h_{2,2}^{M(4,5)} = \frac{3}{80}$! (Corrected from an earlier "3-doublet" label by Test 2 in §4.8 below.)
    - Meanwhile, $(\tfrac{1}{2})_1 \otimes 0_1 \supset (\tfrac{1}{2})_2 \otimes \sigma_{1/16}^{M(3,4)}$ ($h_{1/2,1} - h_{1/2,2} = \frac{1}{16}$).
  - **Honest Gap 1 obstruction (`[O]`):** Two concrete links remain unclosed: (i) in $(\tfrac{1}{2})_1 \otimes 0_1 \otimes 0_1$, the 1-doublet electron's diagonal $\mathrm{SU}(2)_3$ spin is $j = \tfrac{1}{2}$ (not $j = 0$ or $\tfrac{3}{2}$, so $\Delta T_e = 0$ requires $e$ to stay strictly inside $\mathrm{SU}(2)_1$ where $J = \tfrac{3}{2}$ is truncated out, whereas $\mu$ and $\tau$ mix inside ambient $\mathrm{SU}(2)_3$); and (ii) the conformal weight of $(\tfrac{1}{2})_2 \otimes (\tfrac{1}{2})_1$ is $\frac{7}{16}$ (not $h_{1/2,2} = \frac{3}{16}$), and why $\kappa_{\mathrm{core}}\varepsilon_{\mathrm{lock}}^2$ lands at Koide $K = 2/3$ remains open.
- **Formalized in Derivation Graph:** Layer 23 Node 13 `cubic_I3_peter_weyl_simple_current_gko_and_jr_sign_inversion` (`proof/layer23.py`, hash `3cc4ec404b55`), formalizing all `[E]` Peter–Weyl, $\mathrm{SU}(2)_3$ simple-current, GKO coset, and 1D Jackiw–Rebbi Dirac sign-inversion theorems while keeping Gap 1 explicitly tagged open.

### 4.7 Gap-1 Follow-Up Tests 1 & 3 (`stage3/stage3_gap1_tests1_and_3.py`) `[E]`
Executed (`1.1 s`, `2/2` PASS; JSON in `stage3/data/stage3_gap1_tests1_and_3/gap1_tests13_summary.json`):
1. **Test 1 ($I_3^p \to I_6$ Hopf projection / Open #2 link — DECISIVE NEGATIVE on magnitude & cumulant sign):**
   - Exact Hopf-fibre averages: $\langle I_3\rangle_\alpha = \langle I_3^3\rangle_\alpha \equiv 0$; under $2I_A$ averaging, $F_2(\hat{\mathbf{n}}) = \langle I_3(g q)^2\rangle_{2I,\alpha} \equiv \frac{1}{6}$ (strictly isotropic on $S^2$ — **zero** $I_6$ at $O(\varepsilon_{\mathrm{lock}}^2)$ because $\hat{\mathbf{n}}(q)$ is quadratic in $q$, so $\ell = 6$ on $S^2$ requires degree 12 on $S^3$!).
   - At 4th order, exact identity (`fit err = 1.25e-16`):
     $$F_4(\hat{\mathbf{n}}) \;=\; \langle I_3(g q)^4\rangle_{2I,\alpha} \;=\; \frac{1}{14} - \frac{11}{6720}\,I_6(\hat{\mathbf{n}}) \;=\; \frac{67}{960} + \frac{11}{6720}\bigl(1 - I_6(\hat{\mathbf{n}})\bigr).$$
     **Model-independent sign no-go (`[E]`):** The 4th-order free-energy cumulant $-\frac{\varepsilon^4}{24}F_4(\hat{\mathbf{n}}) = -\frac{\varepsilon^4}{24}\cdot\frac{67}{960} - \frac{11}{161280}\varepsilon^4\bigl(1 - I_6(\hat{\mathbf{n}})\bigr)$ carries the **strictly opposite sign** (maximizing rather than minimizing at the 5-fold vertices) for *every* $\varepsilon \ne 0$, completely independent of $\kappa_{\mathrm{core}}$ or Koide! Including the $\frac{1}{24}$ factor, the exact cumulant magnitude is $\frac{11}{161280}\varepsilon^4 \approx 6.82\times 10^{-5}\varepsilon^4$ (which even at $\varepsilon = 1$ is $37\times$ below Open #2's $\tilde\varepsilon^* = 2.55\times 10^{-3}$, and at the illustrative $\kappa_{\mathrm{core}}=1$ Koide value $\varepsilon \approx 0.12$ is $1.41\times 10^{-8}$, correcting an earlier note that omitted the $1/24$ factor). Thus Open #2 does **not** come from integrating out $I_3(H_{\mathrm{rel}})$.
2. **Test 3 (1-loop QED / $\overline{\mathrm{MS}}$ running on $r = \Delta T_\mu / \Delta T_\tau$ vs. $-\frac{4}{9} = -0.44444$):**
   - At PDG pole masses: $K - \frac{2}{3} = -6\times 10^{-6}$, with $r(dT_e = 0) = -0.4276$ and $r(v_{\mathrm{EW}}^{\mathrm{obs}}) = -0.4576$ straddling $-\frac{4}{9} = -0.4444$ within `~3%`.
   - Running UP to $\mu = 1\text{ GeV}, M_Z, v_{\mathrm{EW}}$ moves **away** from both $K = 2/3$ (`+0.00126`) and $-\frac{4}{9}$ ($r_{dT_e=0}: -0.4276 \to -0.6060$ at $M_Z$, $-0.6068$ at $v_{\mathrm{EW}}$; $r_{v_{\mathrm{EW}}}: -0.4576 \to -0.3045$ at $M_Z$, $-0.2839$ at $v_{\mathrm{EW}}$).
   - **Takeaway `[E]`:** Just like Koide $K = 2/3$ itself, the $-\frac{4}{9}$ ratio holds specifically for the **IR physical pole masses** (matching the framework's IR soliton-mass picture), not for UV $\overline{\mathrm{MS}}$ running Yukawas.

### 4.8 Gap-1A Test 2 — Exact $\mathrm{SU}(2)_1^{\times 3}$ GKO Branching & Both Actions of Cubic $I_3(H_{\mathrm{rel}})$ (`stage3/stage3_gap1_test2_su2_1_cubed.py`) `[E]`
Executed (`0.05 s`, `PASS`; JSON in `stage3/data/stage3_gap1_test2_su2_1_cubed/gap1_test2_summary.json`):
- **Exact algebraic selection-rule theorem across BOTH actions (`[E]`):**
  In $\mathrm{SU}(2)_1^{\times 3} = \mathrm{SU}(2)_3^{\mathrm{diag}} \times M(4,5) \times M(3,4)$, the diagonal $\mathrm{SU}(2)_3$ simple current $J_{\mathrm{diag}} = (\tfrac{3}{2})_{\mathrm{SU}(2)_3} \otimes \mathbf{1}_{M(4,5)} \otimes \mathbf{1}_{M(3,4)}$ ($h = \frac{3}{4} + 0 + 0$) is **identically** the all-three-doublet operator $(\tfrac{1}{2})_1 \otimes (\tfrac{1}{2})_1 \otimes (\tfrac{1}{2})_1$ ($h = \frac{1}{4} + \frac{1}{4} + \frac{1}{4} = \frac{3}{4}$). Fusing $J_{\mathrm{diag}}$ with any sector $(j_1, j_2, j_3) \in \{0, \tfrac{1}{2}\}^3$ flips **every** factor simultaneously:
  $$(j_1, j_2, j_3) \;\longleftrightarrow\; \bigl(\tfrac{1}{2}-j_1,\;\tfrac{1}{2}-j_2,\;\tfrac{1}{2}-j_3\bigr), \qquad n_{\mathrm{act}} \;\longleftrightarrow\; 3 - n_{\mathrm{act}}.$$
- **Action 1 (exact 125-state trilinear $\mathcal{O}_{I_3}(g_1, g_2, g_3)$ on $L^2(\mathrm{SU}(2)^3)$):**
  - Diagonal restriction $|\mathcal{O}_{I_3}(g,g,g) - I_3(g)| \le 2.41\times 10^{-15}$; Hermiticity error `9.95e-17`.
  - **Exact flip rule verified:** Every nonzero sector block has $(s_1,s_2,s_3) \leftrightarrow (1-s_1, 1-s_2, 1-s_3)$ with identical Frobenius norm squared $\frac{1}{12}$ (`0.08333333`) and zero elsewhere:
    - `n_act = 0 <-> 3`: `(0,0,0) <-> (1,1,1)` (`dims = [1, 64]`, singular value `1/(2*sqrt(3)) = 0.28867513`, $W_{0\to 3} = \frac{1}{12}$).
    - `n_act = 1 <-> 2`: `(1,0,0) <-> (0,1,1)` and permutations (`dims = [4, 16]`, 4 degenerate singular values `1/(4*sqrt(3)) = 0.14433757`, $W_{1\to 2} = \frac{1}{48}$, $W_{2\to 1} = \frac{1}{192}$ — a `4:1` dimension ratio, NOT `9:4`).
    - **`n_act = 2 <-> 3`: IDENTICALLY ZERO.**
- **Action 2 (diagonal $I_3(H_{\mathrm{rel}})$ on $\mathrm{SU}(2)_3^{\mathrm{diag}} \otimes \mathbf{1}_{M(4,5)} \otimes \mathbf{1}_{M(3,4)}$):**
  - Verified across all 8 sectors at **both leading (level-0) AND all excited Virasoro descendant levels** (10 distinct `(h_TCI, h_Ising)` coset buckets total): **ZERO** buckets contain both `n_act = 2` and `n_act = 3` (`has(2&3) = False` for all 10/10 buckets!).
  - Leading (level-0) coset-conserving $I_3$ pairs:
    - `(TCI=0, Ising=0)`: **`n_act = 0` ($j_3 = 0$) $\leftrightarrow$ `n_act = 3` ($j_3 = \tfrac{3}{2}$)**.
    - `(TCI=1/10, Ising=0)` and `(TCI=3/80, Ising=1/16)`: **`n_act = 1` ($j_3 = \tfrac{1}{2}$) $\leftrightarrow$ `n_act = 2` ($j_3 = 1$)**.
  - Meanwhile, the two leading $j_3 = \tfrac{1}{2}$ states inside `n_act = 3` (`(1/2,1/2,1/2)`) carry `(TCI=1/10, Ising=1/2)` and `(TCI=3/5, Ising=0)`, which pair under diagonal $I_3$ ONLY with **level-1 descendants of the `n_act = 0` vacuum `(0,0,0)`**, never with `n_act = 2`.
- **Decisive Gap-1A Verdict `[E/O]`:**
  1. **Naive unification $k_g \equiv n_{\mathrm{act}} = (1, 2, 3)$ is algebraically RULED OUT `[E]`:** Inside $\mathrm{SU}(2)_1^{\times 3}$, neither trilinear $\mathcal{O}_{I_3}$ nor diagonal $I_3$ (at any descendant level) can couple `n_act = 2` to `n_act = 3`; both strictly pair `{0 <-> 3}` and `{1 <-> 2}`.
  2. **Clean structural localization of Gap 1A `[E/O]`:** Ordering $(e, \mu, \tau)$ by **descending** conformal weight $h_{\mathrm{tot}} = (\frac{3}{4}, \frac{1}{2}, \frac{1}{4})$ — i.e., **descending** $n_{\mathrm{act}} = (3, 2, 1)$ — naturally produces the exact diagonal-$I_3$ pairing $(j_e, j_\mu, j_\tau) = (\tfrac{3}{2}, 1, \tfrac{1}{2})$ with $e \leftrightarrow \text{vac}$ in `(0,0)` and $\mu \leftrightarrow \tau$ inside shared coset buckets `(1/10, 0)` and `(3/80, 1/16)`. However, fixed-$k=3$ $\mathrm{SU}(2)_1^{\times 3}$ gives $h_{\mathrm{tot}} - \frac{3}{24} = (\frac{5}{8}, \frac{3}{8}, \frac{1}{8})$ rather than Paper VI's three-level bare exponents $T_g = \frac{6-k_g}{8(k_g+2)} = (\frac{5}{24}, \frac{1}{8}, \frac{3}{40})$. Thus the bare $k_g = 1, 2, 3$ level-indexed spectrum and the single-$\mathrm{SU}(2)_3$ $(-\tfrac{1}{18}, -\tfrac{4}{9}, +1)$ / $(0, -\tfrac{4}{9}, +1)$ simple-current dressing remain **genuinely distinct frameworks** unless a separate mechanism maps the three levels $k_g = 1, 2, 3$ onto a shared $\mathrm{SU}(2)_3$ dressing space (`[O]`).

### 4.9 Self-Consistent Fermion $\leftrightarrow$ $u_A$ Jackiw–Rebbi Backreaction (`stage3/stage3_fermion_uA_backreaction.py`) `[E]`
Executed on the converged `N = 64` $\mathbb{C}^2$ soliton equatorial wall (`beta = 0.72235`, `E_bos0 = 3.9760`, `uA0_min = 0.1552`, two-tube wall `[1.867, 6.600]`, `M_0 = 2.0`, `Delta_JR(0) = 3.292e-2`; JSON in `stage3/data/stage3_fermion_uA_backreaction/backreaction_summary.json`):
- **Exact Hellmann–Feynman Wall-Force Sign Theorem (`Gate B1 PASS`):** Everywhere inside the two-tube wall $[r_1, r_2]$, the exact variational derivative of the 1D Jackiw–Rebbi chiral-flip mass $\Delta_{\mathrm{JR}}[u_A]$ is **strictly negative**:
  $$\frac{\delta\Delta_{\mathrm{JR}}[u_A]}{\delta u_A(r)} \;<\; 0 \quad \forall\, r\in[r_1, r_2] \qquad \bigl(\sum_{\mathrm{wall}} = -0.1668,\;\max_{\mathrm{wall}} = -1.74\times 10^{-5}\bigr).$$
- **Channel 1 — Variational Yukawa backreaction ($\min_{u_A}(E_{\mathrm{bos}}[u_A] + \gamma_F\Delta_{\mathrm{JR}}[u_A])$) = STRICTLY SELF-STABILIZING (NEGATIVE FEEDBACK):**
  - Minimizing the coupled bosonic + fermionic energy stiffens $u_A(r)$ **UP** inside the wall (`uA_min: 0.1552 -> 0.1828 -> 0.2536 -> 0.3474`, `wall_mean: 0.4507 -> 0.8754` for $R_Y = \gamma_F\Delta_0/E_{\mathrm{bos},0} \in [0, 5]$) and smoothly **REDUCES** $\Delta_{\mathrm{JR}}$ (`-7.7%` at $R_Y = 0.01$, `-26.7%` at $R_Y = 0.05$, `-67.8%` at $R_Y = 0.50$, `-89.8%` at $R_Y = 5.00$) with zero runaway!
  - Physically: because $m_\tau / m_\mu \approx 16.8$ and $m_\tau / m_e \approx 3477$, variational Yukawa backreaction preferentially lowers the heaviest generation ($\tau$, in the right direction for bare $+24.5\%$!) while leaving $e$ virtually untouched, though it also lowers $\mu$ slightly rather than lifting bare $\mu$ ($-9.5\%$).
- **Channel 2 — Non-variational scalar energy-density injection ($g^2_{\mathrm{eff}} = g^2 + \gamma_\rho(\Delta/\Delta_0)|\psi|^2$) = STRICTLY SELF-AMPLIFYING (POSITIVE FEEDBACK / WALL MELTING):**
  - Feeding $+\rho_\psi > 0$ into $(1 + \beta\rho_{\mathrm{tot}})^{-1}$ depletes $u_A$ **DOWN** (`0.1552 -> 0.1179 -> 0.0542 -> 0.0200` floor by $\chi_0 \approx 0.25\text{--}0.30$), explosively amplifying $\Delta_{\mathrm{JR}}$ (`+13.7%` at $\chi_0 = 0.05$, `+149%` at $\chi_0 = 0.20$, `+318%` at $\chi_0 = 0.30$, `+553%` at $\chi_0 = 2.00$).
  - **Key structural takeaway `[E]`:** Bosonic worldsheet energy ($+\mu u_A^2 \Delta\rho_{\mathrm{ws}}$, Gap 2) genuinely depletes $u_A$ and lifts $\Delta_{\mathrm{JR}}$, whereas a *fermionic* chiral-flip mass term $\Delta_{\mathrm{JR}}[u_A]$ couples variationally with the **opposite** (self-stabilizing, wall-stiffening) sign — naively substituting $+\rho_\psi$ into the bosonic density-feedback denominator reverses the physical sign and creates an artificial wall-melting runaway.









