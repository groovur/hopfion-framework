# Stage 4 (Parallel / Independent Track): Hopf-Fibre Light, Frozen-Light Polaritons & Photon Wave–Particle Duality

**Status:** `COMPLETE (2026-12-15; 8/8 automated symbolic + numerical gates PASS)`  
**Script & Data:** `notes/e8_dual_condensate_programme/stage4/stage4_polariton_and_photon_quantization.py` $\to$ `stage4/data/stage4_polariton_and_photon_quantization/stage4_summary.json`.  
**Prerequisites:** `notes/e8_dual_condensate_programme/README.md`, `papers/main_paper13.tex` (`P13:sec:schrodinger` l.1046–1399 & `P13:sec:photon` l.1694–1996), `proof/layer22.py` (`hopf_fibre_curvature_wound_vacuum_and_conformal_photon_optics`), `proof/layer23.py` (Node 1 `poincare_2I_beltrami_null_maxwell_and_seifert_fibers` & Node 8 `isospinning_hopfion_null_orthogonality_poynting_and_derrick`).

---

## 1. Verified Baseline Already in Paper XIII & Layers 22–23 `[E]`

1. **Free photon = linear ripple of the wound Hopf fibre (`P13:prop:wound_vacuum`):**
   - In a uniform unwound vacuum ($\hat{\mathbf{n}}_0 = \text{const}$), the linear term in $h_{ij} = \hat{\mathbf{n}}\cdot(\partial_i\hat{\mathbf{n}}\times\partial_j\hat{\mathbf{n}})$ vanishes identically — **no linear photon can propagate without a wound background texture**.
   - On a 3D $2I$-wound texture, two transverse polarizations emerge with amplitude proportional to the background winding density $k$, and $2I$ rank-4 isotropy ensures isotropic vacuum propagation.
2. **Conformal optics & gravitational lensing (`P13:prop:fibre_medium`, `P13:prop:light_scalar`):**
   - In static isotropic geometry $ds^2 = -N^2 c^2 dt^2 + a^2 d\mathbf{x}^2$, the covariant fibre ripple has $\epsilon_F = \mu_F = a/N$, refractive index $n = a/N$, and impedance $\sqrt{\mu_F/\epsilon_F} = 1$ (zero reflection off density gradients, zero birefringence, exact GR deflection $\alpha = 4GM/(bc^2)$ inside $r_V$).
3. **Confined null Beltrami light = stationary rest mass (`P13:prop:beltrami_confined_light`, L23 Node 1):**
   - On $2I\backslash S^3_R$, $\mathbf{E} = A(\cos\omega t\,X_1 + \sin\omega t\,X_2)$, $c\mathbf{B} = A(\sin\omega t\,X_1 - \cos\omega t\,X_2)$ at $\omega = 2c/R$ is everywhere locally null ($\mathbf{E}\cdot\mathbf{B} = 0$, $|\mathbf{E}| = c|\mathbf{B}| = A$), circulates along closed Seifert fibres of length $\pi R$, and yields wall-free, charge-free rest mass $M = 2\hbar/(Rc)$ purely from $T_{00} > 0$.
4. **Electron wave–particle duality (`P13:sec:schrodinger`):**
   - Already derived for the *electron* knot via collective-coordinate quantization + exact free-knot Born–Oppenheimer separation.

---

## 2. Two Concrete Research Tasks for Stage 4

### Task 4A — Hopf-Fibre Polaritons & the "Frozen / Slow Light" Bridge ($v_g: c \to 0$)
**Goal:** Derive the linearized **dispersive coupled-mode system** between the Hopf-fibre electromagnetic wave $\delta\mathbf{A}$ and the condensate's internal director/spin-wave modes $\delta\hat{\mathbf{n}}$ (and, if Stage 0 passes, the relative chiral mode $H_{\mathrm{rel}}$) on a wound background texture!
- **Exact calculations to perform (create `stage4_polariton_verify.py` with SymPy):**
  1. Expand the covariant $\mathbb{C}^2$ / density-feedback action around a wound background $\hat{\mathbf{n}}_0(\mathbf{x})$ (e.g., Paper XIII's helical/3D texture or left-invariant $S^3$ Beltrami background) keeping **both** kinetic $(\partial_t \delta\hat{\mathbf{n}})^2$ and Skyrme/Maxwell $(\delta F_{\mu\nu})^2$ terms — plus the $\varepsilon^*(1-I_6)$ director mass $m_{\mathrm{dir}} = \sqrt{21\varepsilon^*/(2\mu)}$.
  2. Derive the exact $2\times 2$ (or $3\times 3$) **polariton dispersion relation** $\omega_\pm(q)$ coupling the fibre photon to the condensate twist/spin wave.
  3. Compute the **group velocity** $v_g(q) = d\omega/dq$ and check:
     - Does an avoided crossing / dark-state polariton branch exist whose group velocity drops continuously from $v_g \to c$ (free Hopf-fibre photon in the optical/IR limit) down to **$v_g \to 0$** (stationary twist/Beltrami mode stored inside the condensate — exact analogue of Hau/Lukin BEC slow & stopped light)?
     - Check **observational safety**: at optical/radio/gamma frequencies in vacuum, ensure the dispersive correction $|v_g/c - 1|$ satisfies GRB/Lorentz-invariance time-of-flight bounds ($|v_g/c - 1| \lesssim 10^{-17}$ for $E_\gamma \ll \Lambda_{\mathrm{UV}}$)!
  4. Compare the $v_g = 0$ stopped-polariton energy density directly against `P13:prop:beltrami_confined_light`'s rest mass $M = 2\hbar/(Rc)$ and `isospinning_hopfion_null_orthogonality_poynting_and_derrick` (L23 Node 8).

### Task 4B — Single-Photon Quantization & Wave–Particle Duality on the $2I$-Wound Vacuum
**Goal:** Close the gap in Paper XIII where electrons have a derived quantum wave equation (`P13:sec:schrodinger`) while photons are still treated as classical linear fibre ripples.
- **Exact calculations to perform:**
  1. **Canonical quantization of the Hopf-fibre ripple:** Using the exact symplectic structure of the wound background (`P13:prop:wound_vacuum` + Layer 21 `canonical_kessence_momentum_symplectic_and_wald_entropy`), compute the canonical momentum $\Pi^i = \partial\mathcal{L}/\partial(\partial_t \delta A_i)$ in Coulomb/transverse gauge and verify the exact equal-time commutation relations and Fock-space Hamiltonian $H = \sum_{\mathbf{k},\lambda=\pm} \hbar\omega_k (a^\dagger_{\mathbf{k},\lambda} a_{\mathbf{k},\lambda} + \frac{1}{2})$.
  2. **Wave vs. Particle measurement picture (double-slit / Mach–Zehnder):**
     - Show explicitly how the **extended wave** is the single-quantum Hopf-fibre excitation $a^\dagger_{\mathbf{k},\lambda}|0\rangle$ interfering across both slits (preserving exact linear superposition because the wound background makes $h_{ij}$ linear in $\delta\hat{\mathbf{n}}$), while the **localized particle click** is the discrete transition of a detector electron knot ($\Delta Q_{\mathrm{link}}$ / discrete atomic orbital jump in `P13:sec:schrodinger`) coupled to $\delta\mathbf{A}$ via minimal coupling $\mathbf{p} - e\mathbf{A}$.
  3. **Rañada / Kedia knotted null pulses vs. single-photon wavepackets:** Check whether a single-photon Fock state built from Hopf-linked Rañada null modes carries quantized optical helicity $\mathcal{H} = \pm \hbar$ (matching Paper XIII `P13:rem:photon_interpretation` and linking cleanly to Layer 23 Node 1's Beltrami helicity!).

---

## 3. Deliverable & Exit Criteria
- Gated symbolic verification script `notes/e8_dual_condensate_programme/stage4/stage4_polariton_and_photon_quantization.py` (`0` algebraic errors, explicit GRB/Lorentz-invariance safety check).
- Ready-to-integrate proposition/remark drafts for `papers/main_paper13.tex` (`P13:sec:photon`) and (if clean theorems emerge) a candidate node for `proof/layer23.py`.

---

## 4. Verified Stage 4 Results Log (2026-12-15; 8/8 Gates PASS) `[E]`

Executed `stage4/stage4_polariton_and_photon_quantization.py` (`32.62 s`, `EXIT=0`, `8/8` gates PASS; JSON saved to `stage4/data/stage4_polariton_and_photon_quantization/stage4_summary.json`).

### 4.1 Task 4A — Hopf-Fibre Polaritons, Frozen Light ($v_g: c \to 0$), & GRB/PDG Safety (`[E]`)

1. **Exact Composite Faddeev–Niemi Expansion & Gauge-Invariance Audit (`4A-1`, `4A-2`: PASS):**
   - Expanding $\mathcal{L}_{\mathrm{FN}} = -\mu\,\partial_\mu\hat{\mathbf{n}}\cdot\partial^\mu\hat{\mathbf{n}} - \frac{\lambda}{4} H_{\mu\nu} H^{\mu\nu} - \mu m_{\mathrm{dir}}^2|\delta\hat{\mathbf{n}}|^2$ to exact $O(\varepsilon^2)$ around Paper XIII's helical background $\hat{\mathbf{n}}_0 = (\cos kz, \sin kz, 0)$ (keeping $|\hat{\mathbf{n}}|^2 = 1$):
     - The in-plane twist $s$ decouples identically from $H_{\mu\nu}$ ($\delta H_{\mu\nu}[s] = 0$, $\omega_s^2 = q^2 + m_{\mathrm{dir}}^2$).
     - The out-of-plane fibre-photon mode $c$ ($\delta\mathbf{A} = \frac{k}{2}c\hat{\mathbf{z}}$, $\delta H_{0z} = -k\dot{c}$, $\delta H_{xz} = -k c_x$, $\delta H_{yz} = -k c_y$) satisfies:
       $$\omega_c^2(q_\perp, q_z) \;=\; q_\perp^2 \;+\; \frac{q_z^2}{1 + \chi} \;+\; \frac{m_{\mathrm{dir}}^2 - k^2}{1 + \chi}, \qquad \chi \equiv \frac{\lambda k^2}{2\mu}.$$
     - Along the winding axis ($q_\perp = 0$), the longitudinal speed slows continuously as $v_\parallel = c/\sqrt{1 + \chi} \to 0$ when $\chi \gg 1$.
     - **Critical gauge-invariance audit (`[E]`):** Without exact $\mathrm{U}(1)$ fibre-gauge protection ($z \to e^{i\lambda}z$, which leaves $\hat{\mathbf{n}}$ and $V_{2I}(\hat{\mathbf{n}})$ strictly invariant), directly equating $\delta\mathbf{A} \propto \delta\hat{\mathbf{n}}$ on a finite-$k$ texture transmits $m_{\mathrm{dir}}$ into an effective photon mass $M_{\gamma,\mathrm{eff}} = m_{\mathrm{dir}}/\sqrt{1 + \chi}$: at $k = \Lambda_{\mathrm{UV}} = 6.80\times 10^{17}\text{ GeV}$, $m_{\mathrm{dir}} = 70.8\text{ keV}$, and $f = v_{\mathrm{EW}}$, this gives $M_{\gamma,\mathrm{eff}} = 8.56\times 10^{-12}\text{ eV}$ (violating PDG $m_\gamma < 10^{-18}\text{ eV}$; even at $f = m_e$, it gives $1.78\times 10^{-17}\text{ eV}$). Therefore, physical photon couplings to gapped condensate modes **must** enter gauge-invariantly through $F_{\mu\nu}$ ($\mathbf{E}\cdot\mathbf{P}$ or $\phi\,\mathbf{E}\cdot\mathbf{B}$), keeping $m_\gamma \equiv 0$ identically!
   - On Paper XIII's 3D wound texture ($\theta = k_1 x, \phi = k_2 z$, `P13:prop:wound_vacuum`(iii)), both electric and magnetic linearizations obey $\delta F_{0i} = -\frac{1}{2}\delta H_{0i} = \partial_t(\delta A_i)$ and $\mathbf{B} = \nabla\times\delta\mathbf{A}$ identically for both polarizations $(u, w) \leftrightarrow (\delta A_z, \delta A_x)$.

2. **Gauge-Invariant Hopfield / Hopf-Fibre Polariton & Stopped-Light Limit (`4A-3`: PASS):**
   - For $\mathcal{L}_{\mathrm{pol}} = \frac{1}{2}(|\mathbf{E}|^2 - c^2|\mathbf{B}|^2) + \frac{1}{2}(|\dot{\mathbf{P}}|^2 - c_s^2|\nabla\mathbf{P}|^2 - \omega_0^2|\mathbf{P}|^2) + g\,\mathbf{E}\cdot\mathbf{P}$ (exact $\mathrm{U}(1)$ gauge invariance):
     $$(\omega^2 - c^2 q^2)(\omega^2 - \omega_0^2 - c_s^2 q^2) \;-\; g^2 \omega^2 \;=\; 0.$$
   - **Exact $q \to 0$ limits:** $\omega_-(0) \equiv 0$ (strictly massless photon!), IR speed $\tilde{c} = c/\sqrt{1 + \eta}$ ($\eta \equiv g^2/\omega_0^2$), upper polariton gap $\Omega_+ = \sqrt{\omega_0^2 + g^2}$.
   - **Zero linear LIV & exact quadratic LIV ($c_s = 0$):** The $O(q^2)$ (linear-LIV) term vanishes **identically** (`coeff_q2 = 0`), and the fractional group-velocity shift is
     $$\frac{v_g(E_\gamma) - \tilde{c}}{\tilde{c}} \;=\; -\frac{3}{2}\,\frac{\eta}{1 + \eta}\left(\frac{E_\gamma}{E_0}\right)^2, \qquad E_{\mathrm{QG},2} \;=\; E_0\sqrt{\frac{1 + \eta}{\eta}} \;\ge\; E_0.$$
   - **Stopped-light limit ($q \to \infty$, $c_s = 0$):** $\omega_-(q) = \omega_0 - \frac{g^2\omega_0}{2 c^2 q^2} + O(q^{-4})$, so $v_g(q) = \frac{g^2\omega_0}{c^2 q^3} \to 0$.
   - **Unification with `P13:prop:beltrami_confined_light` (`L23 Node 1`) & `L23 Node 8`:** Near $q = 0$, the upper branch has $\omega_+(q) = \Omega_+ + \frac{g^2 c^2}{2\Omega_+^3} q^2$, giving inertial mass $m_* = \frac{\hbar\Omega_+}{c^2}\frac{\omega_0^2 + g^2}{g^2}$; in the pure cavity/Beltrami limit $\omega_0 \to 0$, $m_* / (\hbar\Omega_+/c^2) = 1$ identically (matching `P13:prop:beltrami_confined_light`'s $M = 2\hbar/(Rc)$!). Conversely, in the stopped lower-branch / dark-state polariton, energy transfers into the condensate twist, breaking $|\mathbf{E}| = c|\mathbf{B}|$ while keeping $\mathbf{E}\cdot\mathbf{B} = 0$ (matching `L23 Node 8`'s isospinning hopfion).

3. **3-Mode Dark-State Polariton ($v_g: c \to 0$) & $2I$-Protected Axion-Helicity Mixing (`4A-4`: PASS):**
   - Coupling the fibre photon to a bright twist $B$ and metastable dark twist/Beltrami mode $D$ via control field $\Omega_c$ produces the exact dark eigenvector $\Psi_{\mathrm{DSP}} \propto (\Omega_c, 0, -g)$ (zero bright-mode component) with tunable group velocity:
     - Paraxial / EIT slow-envelope regime: $v_g^{\mathrm{EIT}} = c\cos^2\theta = \frac{c}{1 + g^2/\Omega_c^2} \to 0$ as $\Omega_c \to 0$ ($\tan\theta = g/\Omega_c$).
     - Relativistic 3-mode derivative-coupled regime: $v_g^{\mathrm{rel}} = c\sqrt{\frac{\omega_0^2 + \Omega_c^2}{\omega_0^2 + \Omega_c^2 + g^2}} \xrightarrow{\omega_0 \to 0} c\cos\theta$.
   - Under gauge-invariant helicity coupling $g_a\phi\,\mathbf{E}\cdot\mathbf{B}$ in a local background $\mathbf{B}_0$, $\mathbf{A}_\parallel$ slows to $c_\parallel = c/\sqrt{1 + (g_a B_0/m_\phi)^2}$ while $\mathbf{A}_\perp$ stays free; in flat $2I$-wound vacuum, $\langle\mathbf{B}_0\rangle_{2I} = \mathbf{0}$ identically (verified on exact icosahedral vertices), guaranteeing zero empty-vacuum birefringence.

4. **GRB / LHAASO Lorentz-Invariance Safety Audit (`4A-5`: PASS):**
   Comparing $E_{\mathrm{QG},2}$ against Fermi-LAT GRB 090510 ($E_{\mathrm{QG},2} > 1.3\times 10^{11}\text{ GeV}$) and LHAASO GRB 221009A ($E_{\mathrm{QG},2} > 6.0\times 10^{11}\text{ GeV}$):
   | Vacuum Polariton Scale $E_0$ | $E_{\mathrm{QG},2}(\eta=1)$ | $E_{\mathrm{QG},2}(\eta\to\infty)$ | $|\Delta v_g/\tilde{c}|$ at $10\text{ TeV}$ | LHAASO Status at $O(1)$ Mixing |
   |---|---:|---:|---:|---|
   | **UV cutoff $\Lambda_{\mathrm{UV}} = M_{\mathrm{Pl}}/\varphi^6 = 6.80\times 10^{17}\text{ GeV}$** | $9.62\times 10^{17}\text{ GeV}$ | $6.80\times 10^{17}\text{ GeV}$ | $1.62\times 10^{-28}$ | **PASS** (by $> 10^6\times$ in $E$, $> 10^{12}\times$ in $\Delta v_g/c$) |
   | Stage 0 $m_{H,B}(\varphi^{12}) = 2.24\text{ TeV}$ | $3.17\text{ TeV}$ | $2.24\text{ TeV}$ | — | **FAIL** at $O(1)$ (requires $\eta_{\mathrm{vac}} < 1.40\times 10^{-17}$) |
   | Electroweak Higgs $m_H = 125.1\text{ GeV}$ | $176.9\text{ GeV}$ | $125.1\text{ GeV}$ | — | **FAIL** at $O(1)$ (requires $\eta_{\mathrm{vac}} < 4.35\times 10^{-20}$) |
   | Paper I director $m_{\mathrm{dir}} = 70.8\text{ keV}$ | $100.2\text{ keV}$ | $70.8\text{ keV}$ | — | **FAIL** at $O(1)$ (requires $\eta_{\mathrm{vac}} < 1.39\times 10^{-32}$) |
   - **Sharp constraint `[E]`:** Vacuum polariton resonances with $O(1)$ photon mixing must sit at $\ge 10^{12}\text{ GeV}$ (naturally satisfied at $\Lambda_{\mathrm{UV}} = M_{\mathrm{Pl}}/\varphi^6$), while low-energy polariton slowing ($m_{\mathrm{dir}}, H_{\mathrm{rel}}$) can occur only inside localized condensate/soliton cores where $\mathbf{B}_0 \neq 0$ (not in flat empty vacuum).

### 4.2 Task 4B — Single-Photon Quantization, Wave–Particle Duality & Rañada–Kedia Null Helicity (`[E]`)

1. **Canonical Quantization & Exact Helicity / Hopf-Charge Ratio (`4B-1`: PASS):**
   - Verified in full symbolic generality for arbitrary $\hat{\mathbf{k}}(\theta,\phi)$: circular basis $\boldsymbol{\epsilon}_{\mathbf{k},\pm} = (\hat{\mathbf{e}}_1 \pm i\hat{\mathbf{e}}_2)/\sqrt{2}$ obeys $i\hat{\mathbf{k}}\times\boldsymbol{\epsilon}_{\mathbf{k},\lambda} = \lambda\boldsymbol{\epsilon}_{\mathbf{k},\lambda}$, exact transverse completeness $\sum_\lambda \epsilon_i^*\epsilon_j = \delta_{ij} - \hat{k}_i\hat{k}_j$, equal-time commutator $[A_i(\mathbf{x}), \Pi^j(\mathbf{y})] = i\hbar\delta_{ij}^\perp(\mathbf{x}-\mathbf{y})$, mode Hamiltonian $H = \sum\hbar\omega_k(n_{\mathbf{k},\lambda} + \frac{1}{2})$, and **exact optical helicity operator**
     $$\mathcal{H}_{\mathrm{opt}} \;=\; \kappa_F c \int \mathbf{A}\cdot\mathbf{B}\,d^3x \;=\; \sum_{\mathbf{k}}\hbar\bigl(n_{\mathbf{k},+} - n_{\mathbf{k},-}\bigr)$$
     (zero-point $\frac{1}{2}$ cancels **identically** between $\lambda = +1$ and $-1$, and cross-terms $a_+ a_-$ vanish identically!).
   - **Exact single-photon Hopf integral vs. classical Rañada knot (`[E]`):** Under Paper XIII's minimal coupling $\mathbf{A}_{\mathrm{geom}} = \frac{e}{\hbar c}\mathbf{A}_{\mathrm{EM}}$ (Gaussian, and identically $\frac{e}{\hbar}\mathbf{A}_{\mathrm{EM}}$ in SI), the dimensionless Hopf charge of a single circularly polarized photon is unit-independently
     $$Q_H^{\mathrm{geom}}\bigl(|1_{\mathbf{k},\pm}\rangle\bigr) \;=\; \pm\frac{\alpha}{\pi} \;\approx\; \pm 2.3228 \times 10^{-3}!!$$
     Thus a single photon carries quantized optical helicity $\mathcal{H}_{\mathrm{opt}} = \pm\hbar$ (NOT $Q_H^{\mathrm{geom}} = \pm 1$), while a classical topological Rañada electromagnetic knot with $Q_H^{\mathrm{geom}} = 1$ requires an intense coherent state of **$\langle N_\gamma\rangle = \pi/\alpha \approx 430.51$ photons**!

2. **Wave–Particle Duality & Mach–Zehnder Indivisibility (`4B-2`: PASS):**
   - On the $2I$-wound vacuum (`P13:prop:wound_vacuum`), linearity of $\delta\mathbf{A}$ supports the single-quantum two-path superposition $|\psi_1\rangle = \frac{1}{\sqrt{2}}(a_1^\dagger + e^{i\phi}a_2^\dagger)|0\rangle$, giving exact 100% wave interference $P_\pm(\phi) = \frac{1 \pm \cos\phi}{2}$ at the output ports AND exact Grangier–Roger–Aspect anti-bunching $G^{(2)}_{+-} = \langle c_+^\dagger c_-^\dagger c_- c_+\rangle = 0$ (vs. $g^{(2)}_{+-} = 1$ for a classical coherent wavepacket of mean photon number $1$).
   - Coupled to localized Paper XIII detector electron knots via minimal coupling $H_{\mathrm{int}} = \frac{e}{m_e c}\hat{\mathbf{p}}\cdot\hat{\mathbf{A}}(\mathbf{r}_D)$ (`P13:sec:schrodinger`), the entire quantum $\hbar\omega$ is transferred into a single localized knot transition (leaving $|0\rangle$ so no second detector can fire). *(Epistemic boundary `[O]`: this establishes the full QED wave–particle / anti-bunching structure without claiming to resolve the foundational measurement/collapse interpretation.)*

3. **Exact 3+1D Rañada–Kedia $(1,1)$ Null Hopfion Verification (`4B-3`: PASS):**
   - Verified closed-form Bateman–Rañada field $\mathbf{F} = \mathbf{E} + i\mathbf{B} = \nabla\alpha_B \times \nabla\beta_B$ in full 3+1D: $\mathbf{F}\cdot\mathbf{F} \equiv 0$ (everywhere locally null), $\nabla\cdot\mathbf{F} \equiv 0$, $\partial_t\mathbf{F} + i\nabla\times\mathbf{F} \equiv \mathbf{0}$.
   - Exact closed-form 3D integrals at $t = 0$: $|\mathbf{F}_0|^2 = 32/(1+r^2)^4 \implies E_{\mathrm{tot}} = 2\pi^2$, $P_z = -\pi^2$, giving **exact center-of-energy drift $v_{\mathrm{CM}}/c = -1/2$** and **invariant mass $M_{\mathrm{inv}}/E = \sqrt{3}/2$** (transient flat-space pulse that defocuses as $t \to \pm\infty$, contrasting cleanly with Paper XIII's strictly stationary $v_{\mathrm{CM}} = 0$, $M = 2\hbar/(Rc)$ Beltrami light on $2I\backslash S^3_R$).
   - 3D FFT helicity projection confirms **`99.9983%` pure single helicity** ($\lambda = +1$), so a 1-photon Fock state built from the Rañada $(1,1)$ mode carries exact quantized optical helicity $\mathcal{H}_{\mathrm{opt}} = +\hbar$ (and geometric Hopf integral $+\alpha/\pi$).

### 4.3 Follow-Up Test — Nonlinear Born–Infeld & Chameleon Density Feedback on the Classical Rañada $(1,1)$ Knot (`stage4/stage4_nonlinear_ranada_feedback.py`) `[E]`
Executed (`0.07 s`, `3/3` gates `PASS`; JSON in `stage4/data/stage4_nonlinear_ranada_feedback/nonlinear_ranada_summary.json`):
1. **Exact Born–Infeld Null-Field Invariance (`Gate R1 PASS`):** Because the Rañada $(1,1)$ Hopfion is strictly null ($\mathcal{S} = \frac{1}{2}(|\mathbf{E}|^2 - |\mathbf{B}|^2) \equiv 0$, $\mathcal{P} = \mathbf{E}\cdot\mathbf{B} \equiv 0$ everywhere in 3+1D), the nonlinear Born–Infeld constitutive fields satisfy $\mathbf{D} \equiv \mathbf{E}$, $\mathbf{H} \equiv \mathbf{B}$, and $T_{00}^{\mathrm{BI}} \equiv T_{00}^{\mathrm{Max}}$ to `1.31e-16` even at the Born–Infeld critical field $E_0/b = 1$: a single Rañada knot is an **exact, undeformed solution** of full nonlinear Born–Infeld electrodynamics (Layer 2 `parent_born_infeld_bound`).
2. **Two-Knot Light-by-Light Interaction (`Gate R2 PASS`):** Nonlinearity turns on only when two knots overlap (breaking $\mathcal{S} = \mathcal{P} = 0$): colliding two counter-propagating Rañada knots at $E_{\max}/b = 0.5$ produces a nonzero nonlinear constitutive shift and Born–Infeld interaction energy shift.
3. **Classical $Q_H = 1$ Chameleon Core Hole & Strict Anti-Guiding / Defocusing Sign (`Gate R3 PASS`):**
   - Although $\mathcal{S} = \mathcal{P} = 0$, $T_{00}(r, t=0) = 1/(1+r^2)^4 > 0$ (`E_dimless = pi^2/8 = 1.2337`, `peak_factor = 8/pi^2 = 0.8106`). For a classical $Q_H = 1$ optical knot ($\lambda = 500\text{ nm}$, $\pi/\alpha = 430.51$ photons, $R_0 = \lambda/(2\pi)$), peak energy density reaches `2.75e5 J/m^3`, i.e., $\rho_{\mathrm{peak}}/\Lambda_{\mathrm{cond}}^4 = 6.59\times 10^{19}$, carving a deep chameleon-screened hole $u_A^2(\text{core}) = 2.19\times 10^{-20} \ll 1$.
   - **Exact Anti-Guiding Sign Theorem (`[E]`):** In the condensate-frame Hopfield polariton with chameleon-screened mixing $\eta(\rho) = \eta_0/(1 + \beta^*\rho)$, the effective refractive index $n_{\mathrm{eff}}(\rho) = \sqrt{1 + \eta(\rho)}$ obeys $\partial n_{\mathrm{eff}}/\partial\rho < 0$ **strictly** ($n_{\mathrm{core}} < n_{\mathrm{vac}}$, $v_{\mathrm{core}} > v_{\mathrm{vac}}$): density feedback is **strictly defocusing / anti-guiding** (like a plasma channel, NOT a Kerr self-focusing trap!), and under Stage 4's $\Lambda_{\mathrm{UV}}$ / LHAASO bound $|\Delta n| \le \eta_0/2 = 6.64\times 10^{-54}$ (completely negligible in optical vacuum).


---

## 5. Ready-to-Integrate Paper XIII Drafts (`P13:sec:photon`) `[E/I]`

1. **Candidate Proposition (`P13:prop:fibre_quantization_helicity`):** Canonical transverse-gauge quantization of the linear Hopf-fibre ripple on the $2I$-wound vacuum yields the Fock Hamiltonian $H = \sum_{\mathbf{k},\lambda=\pm}\hbar\omega_k(n_{\mathbf{k},\lambda}+\frac{1}{2})$, exact optical helicity $\mathcal{H}_{\mathrm{opt}} = \sum_{\mathbf{k}}\hbar(n_{\mathbf{k},+} - n_{\mathbf{k},-})$ (zero-point cancelling identically), single-photon anti-bunching $G^{(2)}_{+-} = 0$ with 100% interferometric visibility $P_\pm(\phi) = \frac{1\pm\cos\phi}{2}$, and the exact unit-independent Hopf-charge relation $Q_H^{\mathrm{geom}}(|1_{\mathbf{k},\pm}\rangle) = \pm\alpha/\pi$ (so a classical $Q_H^{\mathrm{geom}} = 1$ Rañada knot corresponds to $\langle N_\gamma\rangle = \pi/\alpha \approx 430.5$ photons, whereas a 1-photon Rañada Fock state has $\mathcal{H}_{\mathrm{opt}} = \pm\hbar$, transient drift $|v_{\mathrm{CM}}| = c/2$, and invariant mass $\frac{\sqrt{3}}{2}E/c^2$).
2. **Candidate Proposition (`P13:prop:fibre_polariton_liv`):** Gauge-invariant coupling of the fibre photon to a gapped condensate twist mode ($\omega_0$) preserves exact masslessness $\omega_-(0) = 0$, eliminates linear $O(E_\gamma/E_0)$ Lorentz violation identically, gives quadratic dispersion $|\Delta v_g/\tilde{c}| = \frac{3}{2}\frac{\eta}{1+\eta}(E_\gamma/E_0)^2$ (clearing Fermi-LAT/LHAASO by $> 10^6\times$ in energy at $E_0 = \Lambda_{\mathrm{UV}} = M_{\mathrm{Pl}}/\varphi^6$, while forbidding $O(1)$ empty-vacuum mixing below $10^{12}\text{ GeV}$ and showing that exact $\mathrm{U}(1)$ gauge protection is essential to avoid a PDG-violating $m_{\mathrm{dir}}$-induced photon mass), and admits a 3-mode dark-state polariton interpolating $v_g: c \to 0$ (bridging free null fibre light, stationary Beltrami light on $2I\backslash S^3_R$, and non-null condensate twist energy).

