# Stage 1: Dark Sector ($2D_3, 2D_5$) & Canonical Quark ($2T$) Symmetry Audit

**Status:** `COMPLETE (2026-12-15; 9/9 automated gates PASS)`  
**Script & Data:** `notes/e8_dual_condensate_programme/stage1/stage1_subgroup_and_dark_audit.py` $\to$ `stage1/data/stage1_subgroup_and_dark_audit/stage1_summary.json`.  
**Prerequisites:** `notes/e8_dual_condensate_programme/README.md`, Stage 0 verdict in `00_stage0_stiff_singlet_gate.md`, `proof/layer20.py` (`binary_dihedral_subgroups_of_2I_and_no_E7`, `SO2r_1_T_closure_obstruction_and_Z4_spinor`), `proof/layer23.py` (Node 10), `papers/main_paper16.tex` (`P16:sec:5copies`), `papers/main_paper21.tex`, `papers/main_paper22.tex`.

---

## 1. Verified Group-Theoretic Facts Already Established `[E]`

From Layer 23 Node 10 and the 2026-12-15 subgroup-intersection check (`notes/e8_two_condensate_galois_impact_catalog.md` §6.3):

| Subgroup $H \subset 2I_A$ | Order | Physical Sector | Conjugate Copies | $|H \cap 2T_{\mathrm{fixed}}|$ across all copies | $|H \cap \sigma(H)|$ across all copies | $\alpha$-Invariant Copies ($\mathrm{Out}(2I_A)$) |
|---|---:|---|---:|---|---|---:|
| **$2T$** | 24 | Quarks / $(E_6)_1 \supset \mathrm{SU}(3)_1^{\times 3}$ | 5 | `[6, 6, 6, 6, 24]` | `[6, 6, 6, 6, 24]` | `3 / 5` |
| **$2D_5$** | 20 | Dark $\mathrm{SO}(14)_1$ ($r = 7$) | 6 | `[4, 4, 4, 4, 4, 4]` | `[4, 4, 4, 4, 4, 4]` | `0 / 6` (3 pairs) |
| **$2D_3$** | 12 | Dark $\mathrm{SO}(10)_1$ ($r = 5$) | 10 | `[4, 4, 4, 4, 4, 4, 6, 6, 6, 6]` | `[4, 4, 4, 4, 4, 4, 6, 6, 6, 6]` | `4 / 10` (4 fixed + 3 pairs) |

- **Note on group orders vs. refined profiles `[E]`:** The 5 conjugate twin 600-cells $g\,2I_B\,g^{-1}$ ($g \in 2I_A$) stand in 1-to-1 bijection with the 5 conjugate copies of $2T \subset 2I_A$ (fixing the twin pair fixes the copy of $2T$, rather than eliminating the 5-fold choice). That `0/6` copies of $2D_5$ and `0/10` copies of $2D_3$ lie inside $2I_A \cap 2I_B = 2T$ follows directly from Lagrange's theorem ($20 \nmid 24$) and $2T$ having no order-12 subgroup; the genuinely non-trivial structure is the `6 + 4` intersection split of $2D_3$ vs. the democratic `[4^6]` profile of $2D_5$.
- **Already verified against Paper XXI (`main_paper21.tex` l.487–499):** Paper XXI's conditional asymmetric-dark-matter (ADM) abundance estimate uses the **central-charge ratio** $r \simeq c(\mathrm{SO}(10)_1)/c((E_6)_1) = 5/6$ (giving $m_{\mathrm{DM}} \sim 5\text{ GeV}$), **not** the subgroup conjugacy multiplicity `10` or `6`. Therefore, Paper XXI's baseline ADM scenario is **not broken** by the dual condensate!

---

## 2. Exact Tasks for Stage 1

### Task 1.1 — Physical Meaning of the `6 + 4` Split of $2D_3$ & 5-Twin $\leftrightarrow$ 5-$2T$ Bijection
- Write a short verification script (`stage1_subgroup_physics.py`) examining the **4** $\alpha$-invariant copies of $2D_3$ (`|H ∩ 2T| = 6`, sharing the 4 $\mathbb{Z}_6$ tetrahedral axes of $2T_{\mathrm{fixed}}$) vs. the **6** $\alpha$-swapped copies (`|H ∩ 2T| = 4`, sharing the 3 $\mathbb{Z}_4$ axes):
  1. Check how the $\mathbb{Z}_4$ spinor matter parity of $\mathrm{SO}(10)_1$ (`SO2r_1_T_closure_obstruction_and_Z4_spinor`, Layer 20) restricts onto $H \cap 2T_{\mathrm{fixed}}$ for both the `4` and `6` families.
  2. Check whether the Galois mismatch ($H \neq \sigma(H)$ for **every** copy of $2D_3$ and $2D_5$, vs. $H = \sigma(H)$ for $2T_{\mathrm{fixed}}$) provides a **symmetry-protected selection rule** forbidding dark $2D_n$ relics from decaying into $2T$ baryons (strengthening Paper XXI's stability argument beyond $\mathbb{Z}_4$ matter parity).
  3. Re-read Paper XVI `P16:sec:5copies` (`papers/main_paper16.tex`) and verify how the 5-twin $\leftrightarrow$ 5-$2T$ bijection interacts with the 5 conjugate $2T$ copies (remembering that it links choosing $2I_B$ to choosing $2T$, rather than eliminating the 5-fold choice).

### Task 1.2 — Heavy $Q_B \neq 0$ Dark Knots Inside the Stiff-Singlet Condensate $\psi_B$
- Given Stage 0's winning parameter window ($\alpha_B, v_B / v_A, \mu_B/\mu_A$ from Path A or Path B):
  1. Estimate the topological mass of the lightest $Q_B = 1$ knot inside $\psi_B$ — **being explicit `[I]`** about whether mass scales via bare classical soliton energy (e.g., $M(Q_B=1)/m_e \sim (v_B/v_A)^p$ under geometric conversion) vs. an exponential $\varphi$-tower / WZW $T$-phase formula:
     - Under Path B ($\alpha_B \ge 64$, e.g. $v_B/v_A = \varphi^5$ or $\varphi^6$), check both the classical energy scale and the EW-scale estimate.
     - Under Path A (`[I]` $v_B/v_A = \varphi$), if classical energy scales as $\varphi\, m_e \approx 0.83\text{ MeV}$ or $\varphi^2 m_e \approx 1.34\text{ MeV}$, **WARNING:** a stable $\sim 1\text{ MeV}$ dark particle thermally produced in the early universe is tightly constrained by BBN / CMB / stellar cooling! Check explicitly if Path A overproduces $Q_B = 1$ dark knots!
  2. Check self-interaction cross section $\sigma/m$ of $Q_B = 1$ knots (if light) vs. Paper XXI's self-interacting dark matter (SIDM) discussion and Bullet Cluster bound ($\sigma/m \lesssim 1\text{ cm}^2/\text{g}$).
  3. Check whether a **composite** dark state or reheating temperature $T_{\mathrm{reh}} < M(Q_B=1)$ naturally prevents overclosure in Path B.

### Task 1.3 — Paper XXII Cosmology / Chameleon Screening Cross-Check
- Verify in `papers/main_paper22.tex` and `proof/layer22.py` (`vainshtein_chameleon_screening_halo_geff_and_scale_modulus`, `cosmology_audits_thawing_slope_and_harmonic_kerr_potential`) that adding a stiff electroweak-singlet $\psi_B$ with $Q_B = 0$ leaves the cosmological DE thawing slope, chameleon screening, and Vainshtein radius $r_V$ strictly unchanged.

---

## 3. Deliverable & Exit Criteria
- Log all exact group-theoretic & relic-abundance results into this file and `notes/e8_two_condensate_galois_impact_catalog.md`.
- Flag clearly if Path A's light $Q_B = 1$ dark hopfions are ruled out by BBN/overclosure (which would independently force Path B!).

---

## 4. Verified Stage 1 Results Log (2026-12-15; 9/9 Gates PASS) `[E/I/O]`

Executed `stage1/stage1_subgroup_and_dark_audit.py` (outputs saved in `stage1/data/stage1_subgroup_and_dark_audit/stage1_summary.json`).

### 4.1 Task 1.1 — Exact 4-Simplex Vacua of $I_3$, $\mathbb{Z}_4$ Dark-Number Restriction & Vacuum-Jump Orbits `[E]`
1. **Exact 5-way bijection & regular 4-simplex (`five_I3_vacua_biject_five_2T`, `matches_Paper16_five_copies`, `five_vacua_regular_4simplex`, `I3_intervacuum_barrier_positive` — ALL PASS):**
   - The 5 global minima $\{g\sigma(g)^{-1}\}$ of Stage 0's cubic potential $V_{\mathrm{lock}} = \varepsilon_{\mathrm{lock}}(I_3(H_{\mathrm{rel}}) + 1)$ form an **exact regular 4-simplex** on $S^3 \subset \mathbb{R}^4$ (all 10 pairwise inner products $= -1/4$, geodesic angle $104.48^\circ$).
   - Their stabilizers in $2I_A$ are the **exact 5 conjugate copies of $2T$**, with $H_{\mathrm{rel}} = \mathbf{1}$ stabilized by Paper XVI's unique $\varphi$-free copy `P16:prop:five_copies` ($\operatorname{Fix}(\sigma) = 2T_{\mathrm{fixed}}$).
   - The geodesic midpoint barrier between any two vacua has exact closed form:
     $$I_3(\text{midpoint}) \;=\; -\frac{\sqrt{6}}{9} \;=\; -0.272166, \qquad \Delta I_3 \;=\; 1 - \frac{\sqrt{6}}{9} \;=\; 0.727834 > 0 \qquad (\text{err } 5.6\times 10^{-16}).$$
2. **Exact $\mathbb{Z}_4$ abelianization restriction & vacuum-jump orbits (correcting an earlier assumption about $\alpha$-invariance!):**
   | Subgroup $H$ | Copies | $H \cap 2T_{\mathrm{fixed}}$ | Image in $H/[H,H]$ | Vac-jump orbit on 5 minima | $\alpha$-invariant ($\mathrm{Out}(2I_A)$) |
   |---|---:|---|---:|---:|---|
   | **$2T$** (quarks, $|H/[H,H]|=3$) | `1` | $2T$ (ord 24) | `3/3` | `1/5` (fixes $\mathbf{1}$) | `1` fixed |
   | **$2T$** (other 4 copies) | `4` | $\mathbb{Z}_6$ (ord 6) | `3/3` | `4/5` | `2` fixed + `2` swapped |
   | **$2D_5$** (dark $\mathrm{SO}(14)_1$, $|H/[H,H]|=4$) | `6` | $\mathbb{Z}_4$ (ord 4) | **`4/4`** (full $\mathbb{Z}_4$) | **`5/5` (transitive!)** | `0` fixed (`3` pairs) |
   | **$2D_3$** (dark $\mathrm{SO}(10)_1$, `6`-family) | `6` | $\mathbb{Z}_4$ (ord 4) | **`4/4`** (full $\mathbb{Z}_4$ inside $2T$) | `3/5` | `2` fixed + `4` swapped |
   | **$2D_3$** (dark $\mathrm{SO}(10)_1$, `4`-family) | `4` | $\mathbb{Z}_6$ (ord 6) | **`2/4`** (order-4 generator OUTSIDE $2T$!) | `2/5` | `2` fixed + `2` swapped |
   - **Key finding `[E]`:** Every single dark subgroup copy ($2D_3$ and $2D_5$) acts non-trivially on the 5 vacua of $I_3$ (`2/5`, `3/5`, or `5/5`), jumping across the exact barrier $\Delta I_3 = 1 - \sqrt{6}/9$, whereas $2T_{\mathrm{fixed}}$ fixes $H_{\mathrm{rel}} = \mathbf{1}$ (`1/5`). Notice also that $\alpha$-invariance cuts *across* the `6 + 4` split of $2D_3$ (`2 + 4` and `2 + 2`) rather than coinciding with it!
3. **Paper XXI/XXII central-charge abundance invariance (`Paper21_22_central_charge_r_invariant: PASS`):** $r(2D_3) = c(\mathrm{SO}(10)_1)/c((E_6)_1) = 5/6$ and $r(2D_5) = 7/6$ are strictly independent of subgroup copy multiplicity, leaving Paper XXI/XXII's conditional $\sim 5\text{--}6\text{ GeV}$ ADM scenario intact.

### 4.2 Task 1.2 — Heavy $Q_B \neq 0$ Dark Knots Inside $\psi_B$ (`derrick_3d_soliton_mass_scaling: PASS`) `[E/I/O]`
- **Exact 3+1D Derrick scaling `[E]`:** $M(Q_B = 1)/M(Q_A = 1) = (v_B/v_A)(e_A/e_B) = \sqrt{\alpha_B}$ (at equal $e, \mu$).
- **Physical mass benchmarks `[I]` (explicitly distinguishing classical energy anchors!):**
  - Anchored to $m_e$ (`[I]`): Path A ($\varphi$) $\to 0.83\text{ MeV}$; Path B ($\alpha_B = 64, \varphi^{10}, \varphi^{12}, \varphi^{18}$) $\to 4.09, 5.67, 9.17, 38.8\text{ MeV}$. **Honest caveat `[O]`:** Under $m_e$-anchored classical scaling, BOTH Path A and Path B ($\alpha_B \le 322$) sit in the $0.8\text{--}10\text{ MeV}$ window — safe from BBN/overclosure *only* if tiny portal coupling ($\sin^2\theta \sim 10^{-9}$) keeps $\psi_B$ non-thermal below $T_{\mathrm{reh}}$ (or $Q_B = \pm 1$ annihilates efficiently via $B_\mu / H_{\mathrm{rel}}$).
  - Anchored to hadronic/ADM scale $m_p$ (`[I]`): Path B ($\varphi^{10}\text{--}\varphi^{12}$) $\to 10.4\text{--}16.8\text{ GeV}$.
  - Anchored to EW scale $v_A$ (`[I]`, Regime II): Path B ($\varphi^{10}\text{--}\varphi^{12}$) $\to 1.93\text{--}3.12\text{ TeV}$.
- **Geometric SIDM suppression `[E]`:** Since $R_B \sim R_A/\sqrt{\alpha_B}$ and $M_B \sim \sqrt{\alpha_B} M_A$, geometric $\sigma/m \propto \alpha_B^{-3/2}$ is suppressed by **$\sim 5800\times$** at $\alpha_B = \varphi^{12} = 322$ relative to a $\psi_A$ soliton (easily safe from Bullet Cluster bounds).

### 4.3 Task 1.3 — Paper VII / Paper XXII Cosmology, Screening & 5-Vacuum Domain Walls `[E/I/O]`
- Heavy $h_B$ ($u_{B,\min} > 0.99995$ at $\alpha_B \ge \varphi^{10}$) and $I_3$-gapped $H_{\mathrm{rel}}$ ($m_{\mathrm{rel}} \gg H_0, r_{\mathrm{solar}}^{-1}$) decouple cleanly from late-time DE thawing, galactic RAR, chameleon screening, and Vainshtein radius $r_V$.
- Plugging Path B's retuned $\beta^*$ into Paper VII's $\omega_{\mathrm{BD}} = \varphi^{12}/(3\beta^*)$ shifts unscreened $\omega_{\mathrm{BD}}$ modestly from `154.56` (Paper VII) to `127.63` ($\alpha_B = \varphi^{12}$, $\gamma = 0.9923$; still screened inside $r_V$ to Cassini $> 43,000$).
- **Cosmological domain-wall condition `[O]`:** Because $V_{\mathrm{lock}}(H_{\mathrm{rel}})$ has 5 exactly degenerate minima separated by $\Delta I_3 = 1 - \sqrt{6}/9$, avoiding cosmological domain-wall overclosure requires either (a) $2I$ orbifold/gauge identification (making all 5 vacua 1 physical vacuum), (b) symmetry breaking before inflation, or (c) a tiny explicit bias.

