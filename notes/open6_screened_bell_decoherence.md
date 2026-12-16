# Open Question #6 Audit: Microscopic Condensate Decoherence for Screened Bell Visibility

**Date:** 2026-12-16  
**Graph node:** `layer21:screened_bell_visibility_ansatz` (Open #6)  
**Verification script:** `notes/open6_bell_decoherence_audit.py` (`3/3` gates `PASS`; JSON in `notes/open6_bell_decoherence_summary.json`)

---

## 1. Exact Open Question Statement
> *"Derive the screened Bell visibility law $V_{\mathrm{phys}}(\mathcal{G}, \rho) = \exp(-\langle S_{\mathrm{eff}}\rangle_{\mathcal{G}})$ (and determine whether directional-denominator feedback arises) dynamically from condensate decoherence."*

---

## 2. Exact Microscopic Results (`[E]`)

### 2.1 CPTP Exponential Law & No-Go for the Unscreened Ratio (`Gate 1 PASS`)
Integrating the exact 2-qubit GKSL Lindblad master equation on the singlet $|\Psi^-\rangle = \frac{1}{\sqrt{2}}(|01\rangle - |10\rangle)$ gives:
- **Local pure dephasing** ($L_A = \sigma_z\otimes I$, $L_B = I\otimes\sigma_z$): $V = \exp(-2(\gamma_A+\gamma_B)T)$ (`corr_err = 2.33e-14`, `CHSH_err = 6.59e-14`), exact strict no-signaling $\operatorname{Tr}_A\hat\rho_{AB} = \frac{1}{2}I_2$ (`1.11e-16`).
- **Local isotropic 3D depolarization** ($\sum_{i=1}^3 \frac{\gamma_w}{3}\mathcal{D}[\sigma_i^{(w)}]$): $V = \exp(-\frac{4}{3}(\gamma_A+\gamma_B)T)$ uniformly across **all** 3D spin axes $\hat{a},\hat{b}\in S^2$ (`3D_err = 8.33e-16`, `no-sig err = 0.00e+00`), resolving the spin-plane ambiguity for tilted spin Bell tests.
- **Impossibility of the old unscreened ratio (`[E]`):** By continuity of any CPTP semigroup $\mathcal{E}_t = e^{t\mathcal{L}} \to \mathcal{I}$ as $\gamma \to 0$ ($\beta^*\rho \to \infty$), every quantum decoherence channel satisfies $V \to 1$, whereas $\langle S\rangle_{\mathrm{2D}}/\langle S\rangle_{\mathcal{G}} = 45/64$ has a singular $0/0$ limit stuck below $1$.

### 2.2 Squared-Amplitude Factorization & Propagating vs. Reconfiguration Split (`[E/I]`)
Factorizing $S_{\mathrm{eff}}(\theta, \rho)$ directly into microscopic amplitudes from the framework:
$$S_{\mathrm{eff}}(\theta,\rho) \;=\; \frac{\sin^4\theta}{\varphi^6(1+\beta^*\rho)} \;=\; \bigl|\alpha(\theta,\rho)\bigr|^2, \qquad \alpha(\theta,\rho) \;=\; \frac{u(\rho)\,\sin^2\theta}{\varphi^3},$$
where $u(\rho) = (1+\beta^*\rho)^{-1/2}$ is the exact Legendre-dual $\mathbb{C}^2$ radial-modulus amplitude (Layer 23 Node 4), $\sin^2\theta$ is the transverse semi-Dirac / two-tube Hopf Jacobian amplitude (Papers I & VII), and $\varphi^{-3}$ is the single-tube scale.
- **Continuous propagating Lindblad dephasing (`[E]` — RULED OUT for $O(1)$ vacuum coupling):** Accumulates extensively with propagation distance $L$, contradicting Stage 4's $\mathrm{U}(1)$ Hopf-fibre gauge protection / LHAASO LIV bound ($E_0 \ge 10^{12}\text{ GeV}$, Layer 23 Node 11) and `P13:rem:void_birefringence` (GRB/CMB polarimetry over Gpc).
- **One-shot measurement-reconfiguration Franck–Condon overlap (`[E/I]` — VIABLE):** In Paper IX's global reconfiguration of a linked singlet upon Alice's measurement, exciting bosonic condensate modes with coherent displacement $\sqrt{c_0}\,\alpha(\theta,\rho)$ gives an exact, **strictly path-length-independent ($L$-independent)** overlap:
  $$V(\theta,\rho) \;=\; \bigl|\langle 0|\sqrt{c_0}\,\alpha(\theta,\rho)\rangle\bigr|^2 \;=\; \exp\!\bigl(-c_0\,S_{\mathrm{eff}}(\theta,\rho)\bigr),$$
  which respects Stage 4's free-photon $\mathrm{U}(1)$ gauge protection in flight and derives the exact functional form of $V_{\mathrm{phys}}$ up to a single dimensionless $O(1)$ overlap normalization constant $c_0$.

### 2.3 Coherent $2I$ Product vs. Incoherent CPTP $2I$ Domain Mixture & Physical CMB Floor (`Gate 2 PASS`)
- **Coherent product across all 6 $2I$ axes:** $V_{\mathrm{coh}}(\rho) = \exp(-c_0\langle S_{\mathrm{eff}}\rangle_{2I})$ is **strictly isotropic** (zero $\ell = 6$ at all $\rho$).
- **Incoherent CPTP convex mixture** ($\mathcal{E}_{2I} = \frac{1}{6}\sum_{a=1}^6 \mathcal{E}_a$): averages the channel (not the exponent!), yielding $V_{\mathrm{mix}}(\hat{u},\rho) = \langle e^{-c_0 S_{\mathrm{eff}}}\rangle_{2I}(\hat{u}) > V_{\mathrm{coh}}(\rho)$ strictly by Jensen's inequality, with an exact leading Molien $\ell = 6$ sky contrast (no ad-hoc directional denominator needed!):
  $$\Delta V_{\ell=6}^{\mathrm{mix}}(\rho) \;=\; \frac{512}{10125}\,\frac{c_0^2}{\varphi^{12}(1+\beta^*\rho)^2} + O(S_{\mathrm{eff}}^3).$$
- **Physical CMB screening floor (`[E]`):** By Paper XII Theorem A, $\rho_{\mathrm{CMB}}/\Lambda_{\mathrm{cond}}^4 = Q_{\mathrm{group}}(2I) = 10$ identically, so $1 + \beta^*\rho_{\mathrm{CMB}} = 1 + 10\beta^* \approx 7.944$ everywhere in the present-day universe (`c_0 = 1`):

| Environment | $1 + \beta^*\rho$ | $1 - V_{\mathrm{coh}}^{2I}$ | $\mathrm{CHSH}_{\mathrm{coh}}^{2I}$ | $\Delta V_{\ell=6}^{\mathrm{mix}}$ |
|---|---:|---:|---:|---:|
| Mathematical $\rho = 0$ (unphysical today) | `1.000` | `2.928e-2` | `2.745599` | `1.518e-4` (`0.015%`) |
| Physical intergalactic CMB void ($\rho = 10$) | `7.944` | `3.734e-3` | `2.817865` | `2.478e-6` (`0.00025%`) |
| Micius LEO orbit (solar irradiance alone) | `7.569e8` | `3.927e-11` | `2.828427` | `~0` (`< 10^-21`) |
| Terrestrial lab (300 K blackbody floor alone) | `1.019e9` | `2.916e-11` | `2.828427` | `~0` (`< 10^-21`) |
| Hydrogen Bohr radius (Paper XIII) | `2.800e26` | `0` | `2.828427` | `0` |

### 2.4 Decisive Verdict on Directional-Denominator Feedback (`Gate 3 PASS`)
- **Paper VIII's separate `S_fb = (sin^4/phi^6)/(1 + X sin^4)` with $X = \beta^*\rho_{\mathrm{amb}}/\varphi^6$ does NOT arise microscopically (`[E]`):** In the Legendre-dual action $u^2 = (1 + \beta^*\rho_{\mathrm{tot}})^{-1}$, isotropic ambient energy density $\rho_{\mathrm{amb}}$ enters as a scalar $1 + \beta^*\rho_{\mathrm{amb}}$. Placing $\rho_{\mathrm{amb}}\sin^4\theta$ in the denominator leaves small angles unscreened (`1.00000000` at $\rho = 10^6, \theta = 10^{-4}$ vs. `1.440e-6` uniform screening), directly violating Paper XIII Theorem `P13:thm:chameleon_screening` (uniform atomic screening).
- **Microscopic probe self-feedback** ($\rho_{\mathrm{tot}} = \rho_{\mathrm{amb}} + \rho_0\sin^4\theta$) instead gives $X_{\mathrm{self}} = \beta^*\rho_0/(1 + \beta^*\rho_{\mathrm{amb}})$, which **decreases** with $\rho_{\mathrm{amb}}$ (peaking at `1.706e-4` in physical CMB void only if $X_{\mathrm{self}} \sim 1$, and vanishing in dense environments).

---

## 3. Remaining Open Scope (`[O]`)
What is now **PROVED (`[E]`)**: the exponential CPTP law, exact squared-amplitude factorization $S_{\mathrm{eff}} = |u\sin^2\theta/\varphi^3|^2$, exclusion of propagating $O(1)$ vacuum dephasing, exact $2I$ CPTP mixture $\ell = 6$ scaling (`512/10125`), physical CMB floor ($1 + 10\beta^* = 7.944$), and decisive exclusion of ambient-matter directional-denominator feedback.  
What remains **OPEN (`[O]`)**: computing the single dimensionless $O(1)$ Franck–Condon overlap normalization constant $c_0$ (set to $c_0 = 1$ in Paper VIII's ansatz) directly from the microscopic Paper IX linked-singlet director reconfiguration action.
