# Exploratory Study: Microscopic Rule Turning Bulk Isotropic Dirac into a Local 3D Semi-Dirac Soliton Wall

**Date:** 2026-12-08  
**Scratch verification scripts:** `microscopic_2I_rule_test.py` and `microscopic_wall_semidirac_verify.py` (in conversation scratch; all symbolic & numerical checks `PASS`).  
**Epistemic tags:** `[E]` = exact symbolic/numerical theorem; `[I]` = physical identification / framework synthesis; `[O]` = open bridge / negative verdict.

---

## 1. Motivation: The Bulk-Isotropy vs. Wall-Anisotropy Problem

From [semidirac_vacuum_polarization.md](file:///Users/frederick/Dropbox/Computing/Course%20Work/Physics/PDF/Hopfion%20Series/src/hopfion-framework/notes/semidirac_vacuum_polarization.md) (and Paper VII, `P7:prop:2I_isotropy_semidirac`), we established two rigid constraints:
1. A pure 3D semi-Dirac dispersion $E^2 = A^2 k_\perp^4 + v^2 k_z^2$ **cannot** govern charged Standard Model fermions in the bulk IR vacuum (causing $1/|q_z|$ super-screening if $m = 0$, or a catastrophic $\delta c/c = -\frac{\alpha}{72}\frac{v^2}{A m_e}$ speed shift if $A = c/\Lambda_{\mathrm{UV}}$).
2. Exact $2I$ icosahedral symmetry in the bulk vacuum **forbids** a single preferred axis $\hat{\mathbf{n}}$ and enforces exact $\mathrm{SO}(3)$ isotropy through rank 4 ($\ell < 6$).

This raises a crisp microscopic question: **Is there a single, simple, $2I$-invariant (bulk-isotropic) relativistic microscopic Lagrangian whose excitations are 100% isotropic relativistic Dirac fermions in the bulk vacuum, yet automatically become our exact 3D semi-Dirac dispersion ($1$ linear axis + $2$ quadratic axes) on a soliton wall where $2I \to \mathrm{U}(1)$ is locally broken?**

---

## 2. Exhaustive Classification & Exact Pauli-Dipole Hopf-Flux Theorem `[E]`

Start from the unique $\mathrm{SO}(3)$-isotropic (hence automatically $2I$-invariant) 4-band relativistic Dirac Hamiltonian (in $\tau \otimes \sigma$ Dirac representation: $\gamma^0 = \tau_z\otimes\sigma_0$, $\boldsymbol{\alpha} = \tau_x\otimes\boldsymbol{\sigma}$, $\gamma^i = i\tau_y\otimes\sigma_i$, spin operator $\boldsymbol{\Sigma} = \tau_0\otimes\boldsymbol{\sigma}$):
$$H_{\mathrm{bulk}}(\mathbf{k}) = v\,(\mathbf{k}\cdot\boldsymbol{\sigma})\tau_x + M_0\,\tau_z.$$
Testing **all 8** azimuthally symmetric ($J_z$-preserving) $4\times 4$ perturbations $b\,(\tau_a\otimes\sigma_b)$ ($a\in\{0,x,y,z\}$, $b\in\{0,z\}$) at the gap-closing threshold $b = M_0$ reveals a **unique** generator of the 3D semi-Dirac signature ($1$ linear easy axis $z$ + $2$ quadratic hard axes $x, y$):

| Perturbation $b\,\Gamma$ | Spectrum at $b = M_0$ | Verdict |
|---|---|---|
| $\tau_0\otimes\sigma_0$ | $E_z \sim k_z^2$, $E_\perp \sim k_\perp^2$ | Isotropic quadratic (no linear axis) |
| $\tau_0\otimes\sigma_z$ | $E_z \sim k_z^2$, $E_\perp \sim k_\perp^1$ | Opposite signature (2 linear + 1 quadratic) |
| $\tau_x\otimes\sigma_{0,z}$, $\tau_y\otimes\sigma_{0,z}$, $\tau_z\otimes\sigma_0$ | Gapped at $\mathbf{k}=0$ | No gap closing |
| **$\tau_z\otimes\sigma_z = \gamma^0\Sigma_z$** | **$E_z \sim k_z^1$, $E_\perp \sim k_\perp^2$** | **UNIQUE 3D SEMI-DIRAC (1 linear + 2 quadratic)** |

### Exact Covariant Lagrangian & Physical Identification `[E]`/`[I]`
Because $\tau_z\otimes\sigma_z = \gamma^0\Sigma_z = \gamma^0(i\gamma^1\gamma^2)$, the unique perturbation is the **standard, parity-even Pauli magnetic dipole coupling** to the Hopfion's own emergent magnetic field $F_{\mu\nu}^{\mathrm{Hopf}} = \mathbf{n}\cdot(\partial_\mu\mathbf{n}\times\partial_\nu\mathbf{n})$ ($B_i^{\mathrm{Hopf}} = \frac{1}{2}\epsilon_{ijk} F_{jk}^{\mathrm{Hopf}}$, an axial vector pointing along the soliton tube axis $\hat{\mathbf{z}}$):
$$\mathcal{L} \;=\; \bar{\psi}\!\left(i\gamma^\mu\partial_\mu \;-\; M_0 \;-\; \frac{\mu_H}{2}\,F_{\mu\nu}^{\mathrm{Hopf}}\,\sigma^{\mu\nu}\right)\!\psi \quad\Longleftrightarrow\quad H(\mathbf{k}; \mathbf{b}) \;=\; v\,(\mathbf{k}\cdot\boldsymbol{\sigma})\tau_x \;+\; M_0\,\tau_z \;+\; (\mathbf{b}\cdot\boldsymbol{\sigma})\tau_z,$$
where $\mathbf{b} \equiv \mu_H\,\mathbf{B}^{\mathrm{Hopf}}$. (Equivalently, a $P$-odd, $T$-odd, $PT$-even coupling to a scalar gradient $\mathbf{b} = \lambda_G\nabla\rho$ gives the same algebra.)

### Exact Closed-Form 4-Band Dispersion (Ternov–Bagrov Anomalous-Moment Spectrum) `[E]`
With **zero** ad-hoc UV Wilson term $A k^2$ required, the exact characteristic polynomial for uniform $\mathbf{b}$ reproduces the textbook **Ternov–Bagrov** spectrum of a Dirac fermion with an anomalous magnetic moment in a magnetic field (Ternov, Bagrov & Zhukovskii 1966; Bagrov & Gitman 1990; SymPy-verified identically):
$$E_{\pm}^2(\mathbf{k}) \;=\; v^2 k_z^2 \;+\; \left(\sqrt{M_0^2 + v^2 k_\perp^2} \;\mp\; |\mathbf{b}|\right)^2.$$
*(Scope note: uniqueness of $\tau_z\otimes\sigma_z$ holds within the 8-element basis of $\mathbf{k}$-independent, azimuthally symmetric $4\times 4$ Hermitian perturbations; $\mathbf{k}$-dependent or higher-derivative operators lie outside this class. Positing the coupling $\mathcal{L}_{\mathrm{int}} = -\frac{\mu_H}{2} F_{\mu\nu}^{\mathrm{Hopf}}\bar\psi\sigma^{\mu\nu}\psi$ for the framework's bulk fermions is an explicit `Physical Identification`, quarantined in `pauli_dipole_and_hopf_spinor_fermion_coupling`.)*

### Exact Direction of $\mathbf{B}^{\mathrm{Hopf}}$ (Fibre-Tangent Theorem & Open Question Q3) `[E]`
For any smooth $S^2$ director field $\mathbf{n}(\mathbf{x})$, SymPy confirms identically (verified on the 3D stereographic Hopf map) that $\mathbf{B}^{\mathrm{Hopf}}\cdot\nabla n_a \equiv 0$ ($a = 1, 2, 3$):
- **$\mathbf{B}^{\mathrm{Hopf}}$ always points strictly tangent to the preimage curves (the Hopf fibres $\mathbf{n}^{-1}(p)$)** — e.g., purely toroidal $(0, -4, 0)$ at the equatorial core $(1,0,0)$ and axial $(0, 0, +16)$ at the origin of the stereographic Hopf map — geometrically **distinct** from both Paper VII's radial $\hat{\mathbf{e}}_r = \nabla\rho/|\nabla\rho|$ and target-space $\hat{\mathbf{n}}$.
- On an axisymmetric tube of profile $f(\rho)$, $|\mathbf{B}^{\mathrm{Hopf}}| = \sin f\,|f'|/\rho$ links the critical surface $\mu_H|\mathbf{B}^{\mathrm{Hopf}}| = M_0$ directly to $\sin f$ while measuring $\theta$ from the fibre tangent $\hat{\mathbf{t}}_{\mathrm{fibre}}$.

This single equation produces **four exact physical regimes** across a soliton profile $|\mathbf{b}(\mathbf{x})| = \mu_H |\mathbf{B}^{\mathrm{Hopf}}(\mathbf{x})|$:

1. **Bulk vacuum / cosmic voids ($b = 0$):** $E^2(\mathbf{k}) = M_0^2 + v^2|\mathbf{k}|^2$ — **100% isotropic, Lorentz-invariant relativistic Dirac** (zero void birefringence, benign IR QED, zero $E_*/m$ catastrophe).
2. **Outer soliton halo ($0 < b < M_0$):** Gapped massive Dirac fermion ($m_- = M_0 - b$) with mild perturbative anisotropy.
3. **2D critical soliton wall surface ($|\mathbf{b}(\mathbf{x})| = M_0$):** Exact 2nd-order Schrieffer–Wolff projection onto $\{|\tau_z = \pm 1, \sigma_z = -1\rangle\}$ yields
   $$H_{\mathrm{eff}}(\mathbf{k}) \;=\; \frac{v^2 k_\perp^2}{2 M_0}\,\tau_z - v k_z\,\tau_x \quad\Longrightarrow\quad E_{\mathrm{low}}^2(\mathbf{k}) = \left(\frac{v^2}{2 M_0}\right)^2 k_\perp^4 + v^2 k_z^2 + O(k_\perp^6),$$
   recovering the 3D semi-Dirac dispersion ($A_{\mathrm{eff}} = \frac{v^2}{2M_0}$, $v_{\mathrm{eff}} = v$, $E_* = 2 M_0$) with automatic UV recovery $E \to v|\mathbf{k}|$ for $v k_\perp \gg M_0$. **WKB caveat:** Because $|\mathbf{b}(\mathbf{x})| = M_0$ is a 2D surface (nodal ring inside, gapped outside), reading this as a local $\mathbf{k}$-space dispersion is valid only in the WKB regime $k \gg |\nabla b|/b$; the exact radial bound-state solve below is the genuine non-WKB evidence.
4. **Supercritical tube core ($b > M_0$):** Forms a **1D topological nodal ring** of radius $k_0 = \sqrt{b^2 - M_0^2}/v$ in $(k_x, k_y)$. Solving the 1D slab spectrum for $b(x) = b_{\mathrm{peak}}\operatorname{sech}^2(x/w)$ confirms **trapped sub-gap bound states** ($|E_0|$ dropping from $M_0 = 1.0$ to $0.11$ at $b_{\mathrm{peak}} = 1.5$) with exact 1+1D relativistic **light-cone dispersion coefficient** $v_z = 1.00000\,v$ in $E^2(k_z) = E_0^2 + v_z^2 k_z^2$ (note: for massive bound states $E_0 \neq 0$, the group velocity is $\partial E/\partial k_z = v^2 k_z/E < v$).
5. **1-Loop Back-Reaction Caveat (Not Support for Density Feedback):** Because the Pauli dipole operator has mass dimension $5$ (non-renormalizable EFT), SymPy confirms that **both** its $O(b^2)$ ($\propto -\Lambda^2$) **and** $O(b^4)$ ($\frac{dV_4}{dk} \sim -\frac{1}{24\pi^2 k} \implies -\frac{b^4}{24\pi^2}\ln\frac{\Lambda}{M_0}$) 1-loop vacuum-energy shifts are UV-divergent, regulator/scheme-dependent counterterms. They do **not** provide regulator-independent support for density feedback.

### Exact 2D Cylindrical Battye–Sutcliffe Hopfion Flux Tube & Single-Tube Collapse Verdict `[E]`
Solving the exact radial Dirac operator on a degree-1 Battye–Sutcliffe tube ($f(r) = 2\arctan(C/r)$, $B_z^{\mathrm{Hopf}}(r) = \frac{4C^2}{(r^2+C^2)^2}$, total flux $\Phi = 4\pi$, $A_\chi^{\mathrm{Hopf}}(r) = \frac{2r}{r^2+C^2}$, `cylindrical_hopf_tube_dirac.py`):
- **Minimal coupling alone ($\mu_H = 0$, $q = \frac{1}{2}$ or $1$, $M_0 = 1$):** **Zero** sub-gap bound states ($|E| \ge M_0$ everywhere; Aharonov–Casher transverse zero modes sit at the continuum edge $\pm M_0$).
- **Pauli dipole ($\mu_H > 0$, $q = 0$):** Pulls Kramers pairs ($m \leftrightarrow -(m+1)$) deep inside the bulk gap ($|E_0| = 0.614$ at $\mu_H = 0.5$, $0.362$ at $\mu_H = 1.0$, $0.202$ at $\mu_H = 4.0$ for $C = 1$), with exact 1+1D relativistic **light-cone dispersion coefficient** $v_z = 1.0000\,v$ ($E(k_z) = \pm\sqrt{E_0^2 + v^2 k_z^2}$, group velocity $v^2 k_z/E < v$).
- **Combined minimal + Pauli dipole ($q = \frac{1}{2}, 1$ and $\mu_H > 0$):** Breaks $j_z \leftrightarrow -j_z$ symmetry and drives successive radial bound states **across $E = 0$** as $\mu_H/C^2$ increases (spectral flow: e.g., $q = \frac{1}{2}, \mu_H = 1, m = -1$ hits $|E_0| = 0.025$; $q = 1, \mu_H = 1, m = 0$ crosses $0$ near $C \approx 1.5$ with $|E_0| = 0.071$, bounces to $0.639$ at $C = 1.0$, and crosses again near $C \approx 0.8$ with $|E_0| = 0.167$).
- **Does this prevent single-tube collapse? — NO:** An unlinked ($Q_H = 0$) closed tube still collapses in vacuum ($E(R_0) \propto R_0 \to 0$), and even with occupied valence modes (vorton pressure $+v/(2R_0)$), a $Q_H = 0$ loop has no topological obstruction against unwinding $\mathbf{n}\to\mathbf{e}_3$ ($B_z^{\mathrm{Hopf}}\to 0$), which pushes the bound state back into the $E \ge M_0$ continuum. Topological stability still strictly requires the linked two-tube Hopfion ($Q_H = 1$, $Q_{\mathrm{DFH}} = 2$ in $S^3$).

### Density-Feedback Saturation of the Pauli-Dipole Wall ($\frac{1}{1+\beta\kappa}$ Dressing) `[E]`
On a degree-1 Battye–Sutcliffe tube, the gradient energy density satisfies the exact identity $\kappa(r) = |\nabla\mathbf{n}|^2 = \frac{8C^2}{(r^2+C^2)^2} = 2 B_z^{\mathrm{Hopf}}(r)$. If the effective Pauli-dipole coupling carries the same condensate gradient-screening factor $\frac{1}{1+\beta\kappa}$ (a modeling choice distinct from the unweighted bosonic $J_4$ term):
$$b_{\mathrm{fb}}(r) \;=\; \frac{\mu_H B_z^{\mathrm{Hopf}}(r)}{1 + \beta\kappa(r)} \;=\; \frac{\mu_H\,\kappa(r)/2}{1 + \beta\kappa(r)} \;\le\; \frac{\mu_H}{2\beta} \qquad \forall\,r,\, C > 0.$$
- **Universal Born–Infeld ceiling:** Unlike the bare Pauli wall ($b_{\mathrm{peak}} = 4\mu_H/C^2 \to \infty$ as $C \to 0$, causing unbounded spectral flow), $b_{\mathrm{fb}}$ saturates at $\mu_H/(2\beta)$ independent of $C$ (`1.8235` at $\mu_H = 2.5, \beta^* = 0.6855$), giving a smooth bound-state gap minimum (`|E_0| = 0.699` at $C=0.20 \to 0.329$ at $C=1.00 \to 0.580$ at $C=2.50$).
- **Sharp existence threshold:** A 2D critical semi-Dirac surface $|b_{\mathrm{fb}}(r_*)| = M_0$ forms **if and only if** $\mu_H > 2\beta M_0$.
- **Ambient EM chameleon erasure:** Including ambient $\beta^*\rho_E$ in the denominator ($1 + \beta\kappa + \beta^*\rho_E$) drives $b_{\mathrm{fb}} \to 0$ inside atoms ($\beta^*\rho_E \sim 10^{26}$) and Penning traps ($\sim 10^{21}$), restoring exact 3D Dirac isotropy.

---

## 3. Companion Check: Discrete $2I \subset \mathrm{SU}(2)$ Lattice Gauge Theory `[E]`/`[O]`

We also tested whether replacing continuous $\mathrm{SU}(2)$ gauge links by discrete $2I \subset \mathrm{SU}(2)$ (order 120) could serve directly as the microscopic gauge theory:
- **Exact elementary defect gap `[E]`:** The 12 nearest-neighbor elements ($C_{10}$) of $2I$ satisfy $\frac{1}{2}\operatorname{Tr}(U_{\mathrm{NN}}) = \cos(\pi/5) = \varphi/2$, so the smallest plaquette action excitation is
  $$\Delta S_{\min} = \beta_g\left(1 - \cos\frac{\pi}{5}\right) = \frac{\beta_g}{2\varphi^2} = \frac{p_0}{2}\,\beta_g.$$
- **Exact character table & freezing transition `[E]`/`[O]`:** Constructing all 9 irreps of $2I$ (dims $1,2,2',3,3',4,4',5,6$, orthogonality error $4.4\times 10^{-16}$) shows single-plaquette fidelity to continuous $\mathrm{SU}(2)$ within $10^{-4}\text{--}10^{-12}$ for $\beta_g \le 6$, and a discrete freezing transition at $\beta_f^{\mathrm{MK}}(2I) = 9.990$ in 4D Migdal–Kadanoff RG (vs. $\beta_f^{\mathrm{MC}}(2I) \approx 5.8\text{--}6.0$, $\alpha_2^{-1} = \pi\beta_f \approx 18.5$ in 4D Monte Carlo; Rebbi 1980).
- **Verdict `[O]`:** Because bare $2I$ Wilson lattice gauge theory freezes at $\alpha_2^{-1} \approx 18.5$ — *below* $\alpha_2^{-1}(M_Z) = 29.6$ and $\alpha_2^{-1}(\Lambda_{\mathrm{UV}}) \approx 48$ — a bare $2I$ discrete gauge action cannot by itself sit in the continuous $\mathrm{SU}(2)$ scaling regime at electroweak/UV scales. Consequently, $2I \subset \mathrm{SU}(2)$ must act as a **vacuum / Higgs holonomy subgroup** (spontaneous breaking $\mathrm{SU}(2) \to 2I$) rather than a bare discrete replacement of continuous $\mathrm{SU}(2)$ gauge links.

---

## 4. What Remains Open `[O]`

The Pauli-dipole Hopf-flux mechanism cleanly resolves the **bulk-isotropy vs. wall-semi-Dirac** paradox and explains how localised 1+1D longitudinal modes ($v_z = v$) bind to a Hopfion flux tube. What it does **not** yet derive (remaining open):
1. Why precisely $k = 3$ chiral doublet flavours bind to the two-tube worldsheet (needed for $\mathrm{SU}(2)_3$ WZW);
2. Why the classical soliton feedback ratio locks at $V^* = \varphi$ ($\beta^* = 0.6944$);
3. Why $\sin^2\theta_W = \frac{3}{8\varphi}$ matches the $Z$-pole $\overline{\mathrm{MS}}$ minimum while $\alpha^{-1} = 137.036$ matches $\mu = 0$.
