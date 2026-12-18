# $E_8$ Dual-Condensate Research Programme — Cold-Start Master Handoff

**Created:** 2026-12-15  
**Location:** `notes/e8_dual_condensate_programme/`  
**Purpose:** Self-contained research plan, verified context snapshot, and gated workflow so any future session (human or AI, starting from a blank prompt with zero chat history) can pick up and execute any stage cleanly without re-deriving prior work.

---

## 0. Copy-Paste Cold-Start Prompt (For a Fresh AI Session)

> Read `notes/e8_dual_condensate_programme/README.md` and `notes/e8_dual_condensate_programme/00_stage0_stiff_singlet_gate.md`. Respect all standing repo constraints (`python3.11`, no `git add`/`git commit`, strict `[E]`/`[I]`/`[O]` tagging, `0` paper references inside `proof/`). Execute Stage 0 (Gate 1) and log all exact algebraic/numerical results and the Go/No-Go verdict back into `00_stage0_stiff_singlet_gate.md` and `README.md`.

*(Swap `00_stage0_stiff_singlet_gate.md` for `01_...` through `04_...` once Stage 0's gate is resolved, or jump straight to `04_stage4_light_polaritons_wave_particle.md`, which is completely independent of Stage 0.)*

---

## 1. Standing Repository Constraints & Conventions

- **Workspace root:** `/Users/frederick/Dropbox/Computing/Course Work/Physics/PDF/Hopfion Series/src/hopfion-framework`
- **Toolchain:** `python3.11` (`numpy`, `scipy`, `sympy`, `torch` installed); `/Users/frederick/.local/bin/tectonic` for LaTeX (`-Z search-path=img_paper18` for Paper XVIII); `grep -rn` (`rg` is NOT installed).
- **Hard rules:**
  1. **NEVER** run `git add`, `git commit`, or `caffeinate`.
  2. Keep `proof/` and `graph_site/site/llms.txt` **100% paper-free** (`0` matches for `\bPaper\s+[IVX0-9]+`).
  3. **NEVER** use `&thinsp;` in `papers/html_desc/*.html`.
  4. Hold off on updating 3D HTML visualisations (`papers/src_paper*/*.html`) until the theory base settles.
  5. Enforce strict epistemic tags in all notes:
     - `[E]` = exact machine-verified algebraic/numerical calculation;
     - `[I]` = physical interpretation / structural model / ansatz;
     - `[O]` = open calculation, untested hypothesis, or unresolved tension.
  6. Every new numerical script MUST pass explicit verification gates (analytic FD gradient check $\lesssim 10^{-8}$, Derrick/virial check, convergence check) before trusting any physics output.
  7. **Directory & data hygiene (author rule, 2026-12-15):** Keep all existing Paper I–XXIII scripts under `papers/src_paper*/` **strictly intact** (import from them read-only). Place all new programme scripts inside `notes/e8_dual_condensate_programme/stage<k>/` with descriptive names, and write new script outputs under `notes/e8_dual_condensate_programme/stage<k>/data/<scriptname>/` (do NOT copy old `.npy`/`.npz` files).

---

## 2. Verified Baseline Context Snapshot (As of 2026-12-15) `[E]`

### 2.1 Derivation Graph State
- **Build command:** `python3.11 graph_site/build.py` (takes ~13 s cached)
- **Query tool:** `python3.11 proof/query_graph.py stats|open|node <name>`
- **Current totals:** **211 nodes across 24 layers** (`170 PROVEN`, `16 CITED`, `25 DEFINED`, `0 FAIL`, `0` paper leaks; Layer 21 includes Open #6 CPTP decoherence; Layer 23 Nodes 1–18 include Koide $\mathbb{Z}_3$, Gap-1 Tests 1–2, density-feedback backreaction / Born–Infeld null sign theorems, Stage 5's $S^3$ domain-wall / Higgs-decay / $\alpha^{-1}$ / $\alpha_B$ exclusion theorem, and the exploratory Klinkhamer–Volovik $q$-theory CC audit).
- **6 Root Open Questions (`proof/query_graph.py open`):**
  1. **Open #1 (`lambda_geometric_scale_postulate`):** Derive $\tilde\beta^* = \beta^*/\lambda = 0.03870$ (equivalently $V(\tilde\beta^*) = J_{2,\mathrm{iso,fb}}/J_{2a} = \varphi$) from the 3D microscopic action.
  2. **Open #2 (`icosahedral_A5_potential_uniqueness_and_LSC_lock`):** Derive $\tilde\varepsilon^* = \varepsilon^*\lambda = 2.55\times 10^{-3}$ (fitted to close the $-0.70\%$ LSC virial gap).
  3. **Open #3 (`abanov_wiegmann_worldsheet_wzw_and_no_go`):** Derive microscopically the chiral $\mathrm{SU}(2)$ factor $h(t,z)$ on $S^2_{\mathrm{Hopf}} \times \mathrm{SU}(2)_{\mathrm{chiral}}$ (realized explicitly with zero $B_\mu$ mixing by two-condensate $H_{\mathrm{rel}} = h_A h_B^{-1}$ in Layer 23, leaving open whether $\psi_B$ is dynamically present or single-condensate decoupling occurs).
  4. **Open #4 (`alpha_cascade_delta1_and_anyonic_monodromy`):** Explain the orbifold normalisation $360 = k|2I|$ in $\theta_G = k|2I|\operatorname{Tr}[\rho U_{\mathrm{mono}}]$ (note: $\alpha_{\mathrm{geo}}^{-1}$ never enters the four-term $\alpha^{-1}$ formula).
  5. **Open #5 (`hopf_spinor_2I_k3_flavour_filter`):** Identify the physical second $\mathrm{SU}(2)_{\mathrm{chiral}}$ factor + derive dynamically why the 3D soliton fixes $V^* = \varphi$.
  6. **Open #6 (`screened_bell_visibility_ansatz`):** Derive $V_{\mathrm{phys}}(G,\rho) = \exp(-\langle S_{\mathrm{eff}}\rangle_G)$ dynamically from condensate decoherence.

### 2.2 Canonical Framework Constants & Single-Condensate Baseline (`[E]`)
- **Golden ratio:** $\varphi = (1+\sqrt{5})/2 \approx 1.6180339887$, $\mu = 3 - \varphi = 1 + \varphi^{-2} \approx 1.3819660113$, $\lambda = \varphi^6 = 8\varphi + 5 \approx 17.94427191$.
- **Unweighted-$J_4$ ($p_4 = 0$) continuum $Q_H = 1$ lepton (`N = 256`):**
  - At $\varepsilon = 0$: $\beta^* = 0.694425$ ($\tilde\beta^* = \beta^*/\lambda = 0.038699$), $E = 2933.61$, $V = 1.61802 \approx \varphi$, $J_4/J_{2a} = 0.22561$ (`-0.70%` vs LSC $2^{4/3}/\varphi^5 = 0.22721$), $R_{\mathrm{core}} = 3.7886$, linearly stable in 3D across $m = 0..5$.
  - At $\varepsilon^* = 1.42\times 10^{-4}$ ($\tilde\varepsilon^* = 2.55\times 10^{-3}$): $\beta^* = 0.6855$, closes LSC gap exactly, locks $s_{\mathrm{opt}} = 2^{1/6}$.
- **Dynamical $\mathbb{C}^2$ Mexican-Hat UV Completion (Layer 23 Node 4):**
  - Exact Legendre dual of rational density feedback $\mu g^2/(1+\beta g^2)$ introduces radial modulus $u(x) = \rho/\rho_0$ with potential $V_{\mathrm{MH}}(u) = \frac{\mu}{\beta}(1 - u)^2$ (giving $M_H^2 = 1/(4\beta)$, $M_H \approx 0.588$, Type-II Ginzburg–Landau ratio $\kappa_{\mathrm{GL}} = M_H/M_V = 2.162$ at $\beta^* = 0.6944$, $2.120$ in MH soliton at $\beta = 0.72235$). Eliminates $\beta g^2 > 1/3$ EFT sickness without changing $V = \varphi$ or Paper I–XXIII topological/weak-field results.
- **Gauged Core Stability (Layer 23 Node 6 — `gauged_c2_abelian_higgs_collapse_vs_proca_survival_and_rg`):**
  - Single-$\mathrm{U}(1)$ Abelian–Higgs ($4\mu\alpha_B u^2|\mathbf{C}|^2$) suffers total Derrick collapse at all $\alpha_B \in [1, 256]$ by driving $u_{\min} \to 0$ on the core.
  - Constant-mass Proca / non-vanishing core vector mass ($4\mu\alpha_B|\mathbf{C}|^2$, $M_V = \sqrt{\mu\alpha_B/\lambda}$) yields a clean metastable gauged soliton for **$\alpha_B \gtrsim 64$ ($M_V \gtrsim 2.22$)**, and collapses for $\alpha_B \le 16$ ($M_V \le 1.11$).
- **Two-Condensate Goldstone Theorem (Layer 23 Node 7 — `two_condensate_su2R_goldstones_and_smooth_hopf_connection`):**
  - On $(\psi_A, \psi_B) \in \mathbb{C}^2_A \times \mathbb{C}^2_B$ with diagonal $\mathrm{U}(1)_B$, the phase mass matrix has eigenvalues $\{0, \rho_A^2 + v_B^2\}$, leaving **5 massless Goldstones**: $(S^3_A \times S^3_B)/\mathrm{U}(1)_B \cong S^2_{\mathrm{Hopf}} \times \mathrm{SU}(2)_{\mathrm{chiral}}$, where $H_{\mathrm{rel}} = h_A h_B^{-1} \in \mathrm{SU}(2)$ is strictly $\mathrm{U}(1)_B$-neutral and yields $S_{\mathrm{top}} = 3\Gamma_{\mathrm{WZ}}[H_{\mathrm{rel}}]$ with zero $B_\mu$ mixing (bypassing $\Omega^5(S^3)=0$).
  - Because $\mathbf{A}_{\mathrm{Hopf}}$ for $Q_H=1$ is globally smooth and $L^2$-finite ($\int|\mathbf{A}_{\mathrm{Hopf}}|^2 = 4\pi^2$), dynamical core survival without an external Proca mass uses relative-connection locking $(u_A^2 + \alpha_B u_B^2)|\mathbf{B} - \mathbf{A}|^2$ (converged 4-field soliton at $\alpha_B = 64$, $u_{B,\min} = 0.9996$).
- **$E_8$ Two-600-Cell Galois-Chirality Theorem (Layer 23 Node 10 — `e8_two_600cell_galois_chirality_and_2T_fixed_subgroup`):**
  1. The 240 vectors $(c_1 u, c_2\sigma(u))$ and $(c_2 u, -c_1\sigma(u))$ ($u \in 2I_A$, $c_1 = \sqrt{1-1/\sqrt{5}}$, $c_2 = \sqrt{1+1/\sqrt{5}}$, projection-weight ratio $c_2/c_1 = \varphi$; reading $c_2/c_1$ as a physical VEV ratio $v_B/v_A$ is a separate `[I]` identification) form the exact **$E_8$ root system** inside $\mathbb{C}^2_A \oplus \mathbb{C}^2_B = \mathbb{R}^8$ (all inner products $\in \{-2,-1,0,1,2\}$ to $<10^{-12}$).
  2. $\sigma: 2I_A \xrightarrow{\sim} 2I_B = \sigma(2I_A)$ is an exact group isomorphism onto the distinct odd-permutation 600-cell subgroup $2I_B \subset \mathrm{SU}(2)$ (and composes with $(q_0,q_1,q_2,q_3)\mapsto(q_0,-q_1,-q_3,-q_2)$ to give $\alpha \in \mathrm{Out}(2I_A)\cong \mathbb{Z}_2$). Both factors remain left-folded $2I\backslash S^3$ quotients with unbroken right $\mathrm{SU}(2)_R$.
  3. **5-twin $\leftrightarrow$ 5-$2T$ bijection & subgroup profile:** The 5 conjugate twin 600-cells $g\,2I_B\,g^{-1}$ ($g \in 2I_A$) stand in 1-to-1 bijection with the 5 conjugate copies of $2T \subset 2I_A$ via $2I_A \cap (g\,2I_B\,g^{-1}) = g\,2T\,g^{-1}$ (so fixing a twin pair is equivalent to fixing one of the 5 copies of $2T = \operatorname{Fix}(\sigma)$, order 24). By Lagrange ($20 \nmid 24$) and $2T$ having no order-12 subgroup, `0/6` copies of $2D_5$ and `0/10` copies of $2D_3$ lie in $2I_A \cap 2I_B$; refined intersections are $|H \cap 2T| = [4^6]$ for $2D_5$ (democratic, `0/6` $\alpha$-invariant) and $[4^6, 6^4]$ for $2D_3$ (`6+4` split, `4/10` $\alpha$-invariant).
  4. **Non-cancelling opposite polarity & unique irreducible $\Delta\mathrm{CS} = 2/5$:** Galois pairs $(\mathbf{2},\mathbf{2'})$ and $(\mathbf{3},\mathbf{3'})$ sit on opposite sides of the affine $\widehat{E}_8$ spectral polarity cut yet do NOT cancel ($\eta_D(\mathbf{2})+\eta_D(\mathbf{2'}) = 149/180$, $\eta_{\mathrm{EM}} = -76/45$, $E_{\mathrm{EM}} = -5603/5400 < 0$). The unique difference of the 2 irreducible $\mathrm{SU}(2)$ flat connections on $\Sigma(2,3,5)$ is $\mathrm{CS}(\mathbf{2'}) - \mathrm{CS}(\mathbf{2}) = 49/120 - 1/120 = 48/120 = 2/5$ (collapsing to denominator 5 via $24 \mid (7^2 - 1^2)$, numerically matching $h_1^{\mathrm{SU}(2)_3} = 2/5$ via shared denominator $5 = r = k+2$; any dynamical bridge is `[I/O]` pending Stage 3).
- **Why Paper I's Two Tubes Stay in $\psi_A$ While $\psi_B$ Sits Unwound ($Q_B = 0$):**
  - Splitting $(z_1, z_2)$ breaks $\mathrm{SU}(2)$ to $\mathrm{U}(1)^2$ ($\pi_3(T^2)=0$); making the electron $(Q_A=1, Q_B=1)$ leaves lighter unbound $(1,0)$ "half-electrons" and breaks odd-$Q_H=3$ baryons and Paper I's `f_in + f_out = 1` algebra.
  - Using a single shared $S^7$ norm $|\psi_A|^2 + |\psi_B|^2 = u^2$ kills the second radial mode, **but** $\pi_3(S^7) = 0$ allows the 3D Hopfion to unwind completely! Protecting $Q_A = 1$ therefore **forces** $S^3_A \times S^3_B$, which necessarily carries a second massive scalar mode $h_B$ even when $Q_B = 0$.

---

## 3. Programme Stage Tracker & Dependencies

```
[Stage 0: Stiff Electroweak-Singlet psi_B Gate]  <-- LOAD-BEARING GATE 1
        |
        +---> [Stage 1: Dark Sector (2D_3, 2D_5) & Canonical 2T Quarks]
        |
        +---> [Stage 2: 3D Q_H = 3 Trefoil Stabilization with (psi_A, psi_B)]
        |
        +---> [Stage 3: Lepton Mass Ratios, Delta CS = 2/5 & 1-Loop Residual]
        |
        +---> [Stage 5: alpha_B Ladder vs. Portal/Cosmo — Dynamical vs. Kinematic Verdict]

[Stage 4: Hopf-Fibre Light, Frozen-Light Polaritons & Wave-Particle Duality]  <-- PARALLEL / INDEPENDENT
```

| Stage | File | Status | Depends On | Core Question / Gate |
|---|---|---|---|---|
| **Stage 0** | [00_stage0_stiff_singlet_gate.md](./00_stage0_stiff_singlet_gate.md) | `COMPLETE (GO: Regime I, Path B 3D-Checked)` | — | All EFT (`24/24`), 4-field solver (`3/3`), and 3D Hessian (`2/2`) gates PASS: Regime I (`[I]`: pre-SM condensate, $q_B=1$, cubic $I_3$ gap) passes portal/naturalness/Proca; at `N=64`, Path B's retuned $V=\varphi$ minimum ($\alpha_B = \varphi^{12}$, $\beta^* = 0.8410$ & $\alpha_B = 64$, $\beta^* = 1.7731$; screened $J_{4,B}/J_{2a}$ misses LSC by `1.9–3.1%`) shows no instability above the `~1e-2` grid floor in $m = 0, 1$ (at $\varphi^{12}$, `mode[0] = -6.33e-3` is `99.6%` $x$-trans & `mode[1] = +6.23e-5` is `98.4%` $y$-tilt; at `64`, all modes $\ge +1.88\times 10^{-4}$) and strictly positive $m = 2\dots 5$ vacuum-box spectra. |
| **Stage 1** | [01_stage1_dark_sector_and_2T_quarks.md](./01_stage1_dark_sector_and_2T_quarks.md) | `COMPLETE (9/9 gates PASS)` | Stage 0 | Verified 5-minima regular 4-simplex of $I_3$ ($\Delta I_3 = 1 - \sqrt{6}/9 = 0.7278$), exact `6+4` $\mathbb{Z}_4$-restriction split of $2D_3$ & transitive 5-vac jump of $2D_5$, Paper XXI/XXII $r=5/6$ invariance, Derrick $Q_B=1$ scaling ($\sigma/m \propto \alpha_B^{-3/2}$), and Paper VII $\omega_{\mathrm{BD}} = 127.6$ at $\varphi^{12}$. |
| **Stage 2** | [02_stage2_qh3_trefoil_stabilization.md](./02_stage2_qh3_trefoil_stabilization.md) | `COMPLETE (Decisive Negative)` | Stage 0 | All 4 gates PASS, 4/4 intact 3D runs (`N=64`, 500 steps): scalar shared-feedback $u_A^2|\nabla H_{\mathrm{rel}}|^2$ + Skyrme $B=1$ + cubic $I_3$ binds more strongly to compact `Q3_ring` (`7160`, `E_H=486`) than `Q3_trefoil` (`12357`, `E_H=601`); `Q3_trefoil` stabilization requires fermion zero-mode / Pauli exclusion or $\mathbb{CP}^2$ colour junctions. |
| **Stage 3** | [03_stage3_leptons_cs_and_oneloop.md](./03_stage3_leptons_cs_and_oneloop.md) | `COMPLETE + Gap 1–3 Audited` | Stage 0 | 7/7 baseline gates PASS (Fintushel–Stern $\Delta\mathrm{CS}$ sign/trivial phase; 1-loop $h_B, H_{\mathrm{rel}}$ decouple cleanly). Follow-up Gap 1–3 audit (`[E/O]`): cubic $I_3$ ($J=\tfrac{3}{2}$, $\Delta=\tfrac{3}{2}<2$) acts as exact $\mathrm{SU}(2)_3$ simple current (`{0<->3/2}`, `{1/2<->1}`, multiplet-averaged ratios $-\tfrac{1}{18}:-\tfrac{4}{9}:+1$). **Gap 2 resolved (`[E]`):** on converged `N=64` soliton, $+\Delta E_{\mathrm{ws}}>0$ depletes $u_A$ and narrows the 2-tube Jackiw–Rebbi wall, strictly increasing 1D Dirac chiral-flip Yukawa $\Delta_{\mathrm{JR}}$ (inverting repulsion $\to$ attraction; at Koide $K=2/3$, `e`-decoupled `(0,-4/9,+1)` gives $m_\tau/m_\mu = 16.814$ [`-0.02%`]). **Gap 1 Tests 1–3 (`[E]`):** Test 1 rules out $I_3^p \to I_6$ for Open #2 (`~10^4x` too small, wrong cumulant sign); Test 2 proves exact $n_{\mathrm{act}} \leftrightarrow 3-n_{\mathrm{act}}$ selection rule in $\mathrm{SU}(2)_1^{\times 3}$ across BOTH trilinear & all-level diagonal GKO actions (ruling out naive $k_g \equiv n_{\mathrm{act}}$ unification); Test 3 shows $-\tfrac{4}{9}$ holds at IR pole masses, not UV $\overline{\mathrm{MS}}$. Formalized in Layer 23 Nodes 12–13. |
| **Stage 4** | [04_stage4_light_polaritons_wave_particle.md](./04_stage4_light_polaritons_wave_particle.md) | `COMPLETE (8/8 gates PASS)` | None | 8/8 symbolic+numerical gates PASS: exact composite-FN helical/3D expansion (proving $\mathrm{U}(1)$ gauge protection is essential against PDG $m_\gamma$!), gauge-invariant Hopfield/DSP polariton ($v_g: c\to 0$, zero linear LIV, $\Lambda_{\mathrm{UV}}$ clears LHAASO by $>10^6\times$, forbids $O(1)$ vac mix $< 10^{12}\text{ GeV}$), exact Fock quantization ($\mathcal{H}_{\mathrm{opt}} = \pm\hbar$, $Q_H^{\mathrm{geom}} = \pm\alpha/\pi \Rightarrow \pi/\alpha \approx 430.5$ photons per classical $Q_H=1$ Rañada knot), Mach–Zehnder $G^{(2)}_{+-} = 0$, and exact 3+1D Rañada $(1,1)$ null Hopfion ($v_{\mathrm{CM}} = -c/2$, $M_{\mathrm{inv}} = \frac{\sqrt{3}}{2}E/c^2$, `99.998%` helicity purity). |
| **Stage 5** | [05_stage5_alphaB_ladder_verdict.md](./05_stage5_alphaB_ladder_verdict.md) | `COMPLETE (VERDICT B: Conditional Regime I ew; me & hadron = C)` | Stages 0, 1, 3 | All `6/6` EFT/cosmo/$S^3$-kink gates + `2/2` $\alpha^{-1}$ kinetic-mixing gates (`5B-7a/b`) + single-script Task 5.1 (`5A-2` & strict `<1e-4` `5A-3` PASS; `5A-1` `max|D|=3.03e-3` vs `2e-3`): `N=64` cliff $\alpha_{B,\mathrm{crit}}^{(64)} \in (\varphi^8=46.98, 56.0]$; at `N=128`, `64` fails `|D|<5e-3` even at `3500` iters (`uA_min` drifts `0.192->0.099`, `D=+5.14e-3`), leaving `{phi^10, phi^12}` as the sole continuum-verified survivors (non-gating LSC `-2.46%..-2.61%`, Rich `-2.52%..-2.81%`); straight great circle proved min-tension $S^3$ domain wall (`EL=6.6e-12`, $\sigma_{\mathrm{dw}} = 0.63480 m_{\mathrm{rel}} f_{\mathrm{rel}}^2$); exact KM diag gives $\Delta\alpha^{-1}(0)=0$, zero dark millicharge, $|\Delta\alpha^{-1}|_{\mathrm{KM}} \sim 10^{-15}\ll 10^{-6}$ at `ew`. **`me` & `hadron` = VERDICT C** (BBN-coupled $T_{\mathrm{dec}}<1\text{ MeV}$, $\Delta N_{\mathrm{eff}}^{\mathrm{BBN}} = 1.71\text{--}2.29$ + $|\Delta\alpha^{-1}| > 10^{-6}$); **Native VERDICT A = EMPTY** (`[E given I]`: ZKO $m_{\mathrm{rel}}\le 26\,\mu\text{eV}$ vs BBN/Higgs $m_{\mathrm{rel}}\ge 10\text{ MeV}/62.55\text{ GeV}$); **sole continuum-verified conditional window = `(Regime I, ew)` at $\alpha_B \in \{\varphi^{10}, \varphi^{12}\}$** (`M_V = 229–369 GeV`, `m_B = 483–782 GeV`, `nat = 0.53–1.36`; `43.6 GeV` $h_A$ SM coupling `[O]`) **conditional on $2I$-orbifold gauge identification of the 5 vacua** (or $v_B > H_{\mathrm{inf}}$ / bias). |

---

## 4. Key Reference Files in the Repo

- **Full 202-node impact catalog:** `notes/e8_two_condensate_galois_impact_catalog.md`
- **Stage 0 audited EFT script & 4-field solver:**
  - `notes/e8_dual_condensate_programme/stage0/stage0_eft_audit.py`
  - `notes/e8_dual_condensate_programme/stage0/axi_c2_4field_solver.py` (outputs in `stage0/data/axi_c2_4field_solver/`)
- **Layer 23 proofs (Nodes 1–18):** `proof/layer23.py`
- **Exploratory Klinkhamer–Volovik $q$-theory CC audit:** `notes/q_theory_cc_audit/README.md` (`q_theory_cc_audit.py`)
- **Layer 9 ($E_8 \supset \mathrm{SU}(5)^2$):** `proof/layer9.py`
- **Layer 20 (binary dihedral $2D_3, 2D_5$):** `proof/layer20.py`
- **Poincaré sphere / EFT-hedron / gauged $\mathbb{C}^2$ audit:** `notes/poincare_sphere_and_eft_hedron_audit.md`
- **Numerical solver log (`(aa)`–`(ccc)`):** `notes/two_tube_swap_solver.md`
- **Read-only base solvers in `papers/src_paper*/` (do NOT modify for new programme experiments):**
  - `papers/src_paper1/two_tube_axi_c2_gauged.py` (2D gauged $\mathbb{C}^2$ / Proca solver)
  - `papers/src_paper1/two_tube_axi_c2_full_oneloop.py` (multi-sector Landau-gauge 1-loop Casimir)
  - `papers/src_paper16/qh3_c2_mh_test.py` & `qh3_qgp_medium_and_lobes_test.py` (3D $Q_H=3$ dynamical $\mathbb{C}^2$ solver with `FLIPS4` & FFT Whitehead charge)
- **Relevant manuscripts:** `papers/main_paper1.tex`, `main_paper3.tex`, `main_paper13.tex` (`P13:sec:photon`), `main_paper15.tex`, `main_paper16.tex`, `main_paper21.tex`, `main_paper22.tex`.
