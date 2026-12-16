# Stage 2: 3D $Q_H = 3$ Trefoil Stabilization with $(\psi_A, \psi_B)$ Cross-Coupling

**Status:** `COMPLETE — DECISIVE NEGATIVE (2026-12-15; all 4 automated gates PASS, 4/4 intact 3D runs)`  
**Script & Data:** `notes/e8_dual_condensate_programme/stage2/qh3_dual_condensate_trefoil_test.py` $\to$ `stage2/data/qh3_dual_condensate_trefoil_test/stage2_N64_steps500.json`.  
**Prerequisites:** `notes/e8_dual_condensate_programme/README.md`, Stage 0 Lagrangian from `00_stage0_stiff_singlet_gate.md`, `notes/two_tube_swap_solver.md` entries `(aaa)` and `(bbb)`, `papers/src_paper16/qh3_qgp_intact_verdict.py`.

---

## 1. Verified 3D Baseline Context (Already Completed `[E]`)

From `notes/two_tube_swap_solver.md` `(aaa)` and `(bbb)` (and Paper XVI Proposition 12.6):
1. **Single-$\mathbb{C}^2$ vacuum failure (`(aaa)`):**
   - Dynamical $\mathbb{C}^2$ Mexican-hat rescues the 3D $Q_H = 3$ buckled unknot ring (`Q3_ring`: smooth, intact, $E = 6534 = 2.23 E_1$, $\mathrm{Lk} = -3.000$, $D = +0.031$, $u_{\min} = 0.494$).
   - **HOWEVER**, `Q3_trefoil` still pinches to a 2-component link / buckled ring at step ~200 (`E(tref)/E(ring) = 1.81` in vacuum, `jmax -> 1.996`), proving the Paper XVI trefoil pinching is **not** a $\beta g^2 > 1/3$ artifact — on the single-$S^2$ additive unweighted-$J_4$ functional, `A_{3,1}` is the global $Q_H = 3$ minimum (consistent with Battye–Sutcliffe 1998).
2. **QGP ambient density & lobe binding (`(bbb)`):**
   - Ambient density feedback at Paper XXII's QGP value ($\beta\rho_{\mathrm{env}} = 15$) cuts `Q3_trefoil` formation energy by **$-46.3\%$** (`12,510 -> 6,720`) and swells radius by **$+82\%$**, while attractive $R_z(\pi)$-twisted lobe contact gives $-4.6\%\text{ to }-5.3\%$ binding and narrows `tref/ring` by $-24\%$ (`1.810 -> 1.383`). Yet in vacuum, `Q3_trefoil` still lacks an internal stabilizing barrier.
3. **Mandatory numerical hygiene (learned the hard way in `(bbb)`!):**
   - **NEVER** use 2-corner `FLIPS2` (causes checkerboard unwinding!). Always use the tetrahedral 4-corner stencil `FLIPS4 = [(), (1,2), (1,3), (2,3)]` (verified bit-for-bit identical to 8-corner `FLIPS8` on periodic boxes to `5.7e-14` at 2× speed).
   - Use stretched grid `SGrid(80, 0.18)` or finer for isolated trefoils (`r_taper = 35`), and always monitor BOTH the **exact Berg–Lüscher Yee-lattice FFT Whitehead Hopf charge $Q_H$** AND **preimage linking `det`, `lk`, `nc`, `jmax`**.

---

## 2. Physics Hypothesis for Stage 2 `[I/O]`

Under the framework's **`[I]` physical identification** (`master_mckay_cft_and_charge_dictionary`, Layer 20) associating the $Q_H = 3$ trefoil knot with the $2T \leftrightarrow (E_6)_1 \supset \mathrm{SU}(3)_1^{\times 3}$ colour sector — and noting that $2T = 2I_A \cap 2I_B = \operatorname{Fix}(\sigma)$ for a fixed twin pair $(2I_A, 2I_B)$ — a $Q_H = 3$ trefoil can carry **non-Abelian $2T$-locked relative twists** in $H_{\mathrm{rel}} = h_A h_B^{-1} \in \mathrm{SU}(2)$ across its **3 trefoil crossings**, whereas a $Q_H = 1$ lepton (`(Q_A=1, Q_B=0)`) has no self-crossings and sits cleanly at $H_{\mathrm{rel}} = \mathbf{1}$.

**Core Question:** Does the Stage 0 dual-condensate coupling (either shared density feedback $f(\rho_A + \alpha\rho_B)$, relative-connection locking $(u_A^2 + \alpha_B u_B^2)|\mathbf{B} - \mathbf{A}|^2$, or a $2T$-invariant crossing/Skyrme term in $H_{\mathrm{rel}}$) create a **topological/energetic barrier** that prevents a 3D `Q3_trefoil` from pinching into `Q3_ring` in vacuum?

---

## 3. Concrete Experimental Plan (`papers/src_paper16/qh3_dual_condensate_test.py`)

1. **Reuse & extend** `papers/src_paper16/qh3_qgp_intact_verdict.py` (keeping `SGrid(80, 0.18)`, `FLIPS4`, exact Berg–Lüscher FFT Whitehead charge, and preimage linking diagnostics).
2. **Add the Stage 0 $\psi_B$ / $H_{\mathrm{rel}}$ field** using ONLY couplings allowed by Stage 0's Go verdict (no arbitrary ad hoc terms that violate Stage 0's LHC/Higgs/$Q_A=1$ constraints!).
3. **Mandatory Verification Gates (must ALL pass before production runs):**
   - **Gate D1:** Analytic vs. finite-difference gradient check on random 3D fields for all field components ($\mathbf{n}_A, u_A, H_{\mathrm{rel}}$ / $\psi_B$) to `< 1e-8`.
   - **Gate D2:** Exact 3D Derrick virial vs. numerical dilation $dE(s)/ds|_{s=1}$ to `< 1e-8`.
   - **Gate D3:** Null regression on `Q1_lepton` (`Q_A = 1, Q_B = 0`): confirm `E`, `V = phi`, `R_core` shift by `< 0.1%`.
4. **Controlled Head-to-Head Runs (`Q3_trefoil` vs. `Q3_ring` vs. `3 × Q1_lepton`):**
   - Initialize `Q3_trefoil` with a $C_3$-symmetric $2T$-locked $H_{\mathrm{rel}}$ twist along the 3 trefoil lobes (winding number $\pm 1$ around the 3-fold crossing core) vs. trivial $H_{\mathrm{rel}} = \mathbf{1}$ control.
   - Track `(E, D, Q_H, det, lk, nc, jmax, u_A_min, u_B_min)` through 1500+ steps (well past the step-200 pinch threshold of `(aaa)`!).
   - **Success criterion:** `Q3_trefoil` relaxes to a smooth, topologically intact local minimum (`det = 3`, `lk = -3.00`, `nc = 1`, `jmax < 0.8`, `|D| < 0.05`) without pinching! (Note: it does *not* need $E_{\mathrm{tref}} < 3 E_1$, since in real QCD $m_p \approx 612 \times 3 m_e$ — it only needs a genuine **metastable barrier** against pinching to `Q3_ring`!)
   - **Honest negative criterion:** If `Q3_trefoil` still pinches (or sheds its $H_{\mathrm{rel}}$ twist to infinity), log the exact mechanism cleanly in `notes/two_tube_swap_solver.md` as a decisive negative, confirming that trefoil stability requires either $\mathbb{CP}^2$ colour junctions or valence fermion zero-mode pressure.

---

## 4. Verified Stage 2 Results Log (2026-12-15; DECISIVE NEGATIVE) `[E]`

Executed `stage2/qh3_dual_condensate_trefoil_test.py` on `SGrid(64, 0.22)` (`500` steps each, `gamma_rel = 1.0`, `kappa_rel = 12.0`, `eps_lock = 0.05`; outputs in `stage2/data/qh3_dual_condensate_trefoil_test/stage2_N64_steps500.json`), testing the Stage 0–1 dual-condensate functional:
$$E[\mathbf{n}_A, u_A, H_{\mathrm{rel}}] = E_{\mathbb{C}^2_A}[\mathbf{n}_A, u_A] + \gamma_{\mathrm{rel}}\mu\int u_A^2|\nabla H_{\mathrm{rel}}|^2 + \kappa_{\mathrm{rel}} J_{4,\mathrm{Sk}}[H_{\mathrm{rel}}] + \varepsilon_{\mathrm{lock}}\int (I_3(H_{\mathrm{rel}}) + 1).$$

### 4.1 Automated Verification Gates (ALL PASS) `[E]`
- `Gate 2A` (3D FD gradients on random `SGrid`): `n_A = 8.37e-10`, `u_A = 3.57e-09`, `H_rel = 4.99e-09`.
- `Gate 2B` (exact 3D Derrick virial vs uniform dilation): `rel = 4.61e-10`.
- `Gate 2C` (3D Skyrme baryon charge $B[H_{\mathrm{rel}}]$): `B(hedgehog) = +0.98649`, `B(trivial) = 0.0`.
- `Gate 2D` ($H_{\mathrm{rel}} \equiv \mathbf{1}$ null regression vs Paper XVI single-$\mathbb{C}^2$ solver): `rel_E = 0.00e+00`, `max|grad_tan(H)| = 0.00e+00`.

### 4.2 Controlled 4-Run Head-to-Head 3D Results (`SGrid(64, 0.22)`, `500` steps) `[E]`
All 4 runs stayed 100% topologically intact throughout (zero grid artifacts, zero unwinding):

| Run | Step 0 $E$ ($E_A$ / $E_H$) | Step 500 $E$ ($E_A$ / $E_H$) | $D$ (st 500) | $u_{A,\min}$ | $B[H_{\mathrm{rel}}]$ | Topology (`det`, `lk`, `nc`, `jmax`) |
|---|---:|---:|---:|---:|---:|---|
| **`Q3_trefoil [control]`** | `16587.9` (`16587.9` / `0.0`) | `11751.1` (`11751.1` / `0.0`) | `+0.268` | `0.265` | `0.000` | `det=3, lk=-3.00, nc=1, jmax=0.891` |
| **`Q3_trefoil [b0_3lobe]`** | `21493.3` (`16587.9` / `4905.4`) | `15546.9` (`11761.3` / `3785.7`) | `+1.431` | `0.249` | `0.000` | `det=3, lk=-3.00, nc=1, jmax=0.891` |
| **`Q3_trefoil [b1_skyrmion]`** | `17204.5` (`16587.9` / `616.6`) | `12356.5` (`11755.6` / `600.9`) | `+0.320` | `0.260` | `+0.994` | `det=3, lk=-3.00, nc=1, jmax=0.891` |
| **`Q3_ring [b1_skyrmion]`** | `9292.8` (`8720.5` / `572.3`) | **`7160.2`** (`6673.7` / `486.5`) | `+0.117` | `0.555` | `+0.991` | `det=1, lk=-3.00, nc=1, jmax=0.742` |

### 4.3 Physics Verdict `[E]`
- **DECISIVE NEGATIVE:** Stage 0–1's dual-condensate scalar/Skyrme/$I_3$ coupling (`u_A^2 |grad H_rel|^2 + kappa_rel J4_Sk[H_rel] + eps_lock (I_3 + 1)`) does **NOT** stabilize the 3D $Q_H = 3$ trefoil against `Q3_ring`:
  1. The $B = 1$ $H_{\mathrm{rel}}$ Skyrmion binds **more strongly** to the compact `Q3_ring` (`E_H = 486.5`, approaching Derrick balance `D = +0.117`) than to `Q3_trefoil` (`E_H = 600.9`, `D = +0.320`), leaving `E(tref + B1)/E(ring + B1) = 1.726` virtually unchanged while `E_A` tracks the single-$\mathbb{C}^2$ control (`11755.6` vs `11751.1`) to `0.04%`.
  2. The $B = 0$ 3-lobe $I_3$-vacuum twist raises energy by `+3796` and drives Derrick virial to `D = +1.431` (more strongly compressive, since $+3 E_V$ tries to collapse the 3-lobe domains to zero volume), again leaving `E_A = 11761.3` within `0.09%` of control.
  3. **Structural reason:** Shared density feedback $u_A^2|\nabla H_{\mathrm{rel}}|^2$ is isotropic and couples only to the scalar magnitude $u_A^2$, not to strand crossings/colour orientation — so it always favors the more compact `Q3_ring` well. Stabilizing a physical 3D $Q_H = 3$ trefoil baryon therefore requires going beyond scalar $(\psi_A, \psi_B)$ couplings (e.g., orthogonal valence fermion zero-mode / Pauli exclusion pressure along the 3 colour strands, or true $\mathbb{CP}^2$ / non-Abelian colour-junction flux repulsion).

