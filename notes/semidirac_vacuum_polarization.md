# Exact 1-Loop 3D Semi-Dirac Vacuum Polarization, Anisotropic Screening, and Implications for $\sin^2\theta_W$

**Date:** 2026-12-08  
**Verification script:** [semidirac_vacpol_verify.py](file:///Users/frederick/Dropbox/Computing/Course%20Work/Physics/PDF/Hopfion%20Series/src/hopfion-framework/notes/semidirac_vacpol_verify.py) (all 6 symbolic/numerical blocks `PASS`).  
**Epistemic tags:** `[E]` = exact mathematical theorem / verified 1-loop QFT calculation; `[I]` = physical identification / framework comparison; `[O]` = open problem / negative verdict.

---

## 1. Setup & Motivation

In the Hopfion framework (Papers V, VII, XXII; [wzw_semidirac_open_bridge.md](file:///Users/frederick/Dropbox/Computing/Course%20Work/Physics/PDF/Hopfion%20Series/src/hopfion-framework/notes/wzw_semidirac_open_bridge.md)), condensate excitations around a polarised axis $\hat{\mathbf{z}}$ carry the **3D semi-Dirac dispersion** (one linear easy axis $z$, two quadratic hard axes $x, y$):
$$H(\mathbf{k}) = A(k_x^2 + k_y^2)\,\sigma_x + v k_z\,\sigma_y, \qquad E^2(\mathbf{k}) = A^2 k_\perp^4 + v^2 k_z^2 = A^2 k^4 \sin^4\theta + v^2 k^2 \cos^2\theta.$$
With $A k_\perp^2 = E\sin\psi$ and $v k_z = E\cos\psi$ ($\psi\in[0,\pi]$), the exact 3D phase-space measure is
$$\int \frac{d^3k}{(2\pi)^3} = \frac{1}{8\pi^2 A v}\int_0^\infty E\,dE \int_0^\pi d\psi \int_0^{2\pi}\frac{d\phi}{2\pi},$$
yielding a 2D-like linear density of states $\rho(E) \propto E/(A v)$ (cf. 3D isotropic Weyl $\rho(E) \propto E^2/v^3$).

**Questions tested:**
1. What is the **complete, gauge-invariant 1-loop vacuum polarization tensor** $\Pi_{\mu\nu}(i\Omega, \mathbf{q})$ — all four electric and magnetic susceptibilities $(\varepsilon_\perp, \varepsilon_\parallel, \mu_\perp^{-1}, \mu_\parallel^{-1})$ — for this 3D semi-Dirac dispersion?
2. How does the resulting anisotropic screening feed back into the **1-loop fermion self-energy & RG flow** of $(v, A)$ (comparing with 2D semi-Dirac, Isobe et al. *PRL* 2016, and the semi-Dirac semimetal ZrSiS, Shao et al. *PRX* 2024)?
3. Does 3D semi-Dirac vacuum polarization provide a microscopic mechanism for the framework's Weinberg-angle relation $\sin^2\theta_W = \frac{3}{8\varphi}$ (or for fixed-$\alpha_{\mathrm{em}}^{-1}$ redistribution by $p_0 = 1/\varphi^2$), or does it yield a clean negative?

---

## 2. Exact 1-Loop Polarization Tensor & Gauge-Invariant Effective Action `[E]`

Minimal coupling $\mathbf{k}\to \mathbf{k}-e\mathbf{A}$ yields paramagnetic vertices $v_x = 2A k_x\sigma_x$, $v_y = 2A k_y\sigma_x$, $v_z = v\sigma_y$ and diamagnetic contact vertices $\partial_{k_x}^2 H = \partial_{k_y}^2 H = 2A\sigma_x$, $\partial_{k_z}^2 H = 0$.

To guarantee exact gauge invariance with zero UV surface-term artifacts, we regulate with a **2-regulator Pauli–Villars mass $M\sigma_z$**: $H_M(\mathbf{k}) = A k_\perp^2\sigma_x + v k_z\sigma_y + M\sigma_z$ with $(c_0, M_0) = (+1, m)$, $(c_1, M_1) = (-2, \Lambda)$, $(c_2, M_2) = (+1, \sqrt{2}\Lambda)$ ($\sum c_r = 0$, $\sum c_r M_r^2 = 0$, effective log cutoff $\Lambda_{\mathrm{eff}} = \Lambda/\sqrt{2}$). Because $M\sigma_z$ is $\mathbf{k}$-independent, all current and diamagnetic vertices are untouched, $\Pi_{ii}^{\mathrm{PV}}(0,\mathbf{0}) = 0$ holds identically ($\partial_{k_i}^2(-E_M)$ integrates to zero), and the full Euclidean Ward identity
$$\Omega\,\Pi_{00}^{\mathrm{PV}}(i\Omega, \mathbf{q}) + q_j\,\Pi_{0j}^{\mathrm{PV}}(i\Omega, \mathbf{q}) = 0$$
is verified numerically at generic $(\Omega, q_x, 0, q_z)$ to $< 10^{-14}$.

The 1-loop gauge-field effective action (per 2-band Weyl species; multiply by $2$ for a 4-band Dirac fermion; Heaviside–Lorentz $e^2 = 4\pi\alpha$) is:
$$S_{\mathrm{eff}}^{(1\text{-loop})}[A] = \frac{1}{2}\int dt\,d^2x_\perp\,dz \Bigl[ \varepsilon_\perp E_\perp^2 + \varepsilon_\parallel E_z^2 + \mu_\perp^{-1} B_\perp^2 + \mu_\parallel^{-1} B_z^2 \Bigr],$$
where $\varepsilon_\alpha = 1 + e^2\chi_{E,\alpha}$ and $\mu_\alpha^{-1} = 1 + e^2\chi_{B,\alpha}$. All four susceptibilities are obtained in **exact closed form**:

| Sector | Field | Exact 1-Loop Shift $\delta\chi = e^2\chi$ (per 2-band Weyl) | UV Scaling | IR Limit ($m\to 0$, or $q,\Omega\to 0$) |
|---|---|---|---|---|
| **$\varepsilon_\perp$** (hard plane) | $E_x, E_y$ ($F_{0x}, F_{0y}$) | $+\dfrac{\alpha}{6\pi v}\ln\!\left(\dfrac{\Lambda_{\mathrm{eff}}}{\mu_{\mathrm{IR}}}\right)$ | **Logarithmic: EXACTLY $\frac{1}{2}$ of 3D isotropic Weyl** ($A$-independent) | $\mu_{\mathrm{IR}} = m$, $\Omega$, or $A q_\perp^2$ |
| **$\mu_\perp^{-1}$** (hard plane) | $B_x, B_y$ ($F_{xz}, F_{yz}$) | $+\dfrac{\alpha v}{6\pi}\ln\!\left(\dfrac{\Lambda_{\mathrm{eff}}}{\mu_{\mathrm{IR}}}\right) = v^2\,\delta\varepsilon_\perp$ | **Logarithmic: EXACTLY $\frac{1}{2}$ of 3D isotropic Weyl** ($A$-independent) | $\mu_{\mathrm{IR}} = m$, $v|q_z|$, or $A q_\perp^2$ |
| **$\varepsilon_\parallel$** (easy axis) | $E_z$ ($F_{0z}$) | $+\dfrac{\alpha v}{12 A m}$ (at $m=0$: $+\dfrac{\pi\alpha}{16 A|q_z|}$ static, $+\dfrac{\pi\alpha v}{16 A\Omega}$ dynamic) | **UV-FINITE (ZERO beta function)** | **Power-law $1/m$, $1/|q_z|$, $1/\Omega$ IR super-screening** |
| **$\mu_\parallel^{-1}$** (easy axis) | $B_z$ ($F_{xy}$) | **$0$ identically at $O(B_z^2)$ for all $m > 0$!** | **UV-FINITE (ZERO beta function at $O(B_z^2)$)** | Leading $m=0$ response is **paramagnetic** at $O(q_\perp^4\ln\Lambda)$ and $O(|B_z|^3)$ |

### Key Structural Theorems `[E]`

1. **Exact $1/2$ Hard-Plane Beta Function & Preserved Transverse Wave Speed $v$:**
   Benchmarking against isotropic 3D Weyl ($H = v\mathbf{k}\cdot\boldsymbol{\sigma}$) gives
   $$\frac{d\chi_{\mathrm{iso}}}{dE_0} = \frac{E_0^2(2E_0^2 + 3m^2)}{24\pi^2 v E^5} \sim \frac{1}{12\pi^2 v E_0}, \qquad \frac{d\chi_{E,\perp}}{dE_0} = \frac{E_0^2(E_0^2 + 3m^2)}{24\pi^2 v E^5} \sim \frac{1}{24\pi^2 v E_0},$$
   so $\beta_{\perp,\text{semi-Dirac}} / \beta_{\text{iso}} = \mathbf{1/2}$ **identically**, completely independent of the quadratic stiffness $A$. Moreover, both $\Pi_{zz}(0; q_x, 0)/q_x^2$ and $\Pi_{xx}(0; 0, q_z)/q_z^2$ share the exact same PV-regulated UV logarithm $\chi_{B,\perp}^{\mathrm{PV}} = \frac{v}{24\pi^2}\ln(\Lambda_{\mathrm{eff}}/m) = v^2 \chi_{E,\perp}^{\mathrm{PV}}$ (the sharp-cutoff surface constants $+\frac{7}{15}$ vs. $-\frac{1}{30}$ cancel identically under PV). Thus hard-plane transverse electromagnetic waves ($E_\perp, B_\perp$ propagating along $z$) preserve exact speed $v$ under 1-loop RG.

2. **Exact $(2+1)\mathrm{D}$ Dirac Mapping on the Easy Axis ($q_\perp = 0$):**
   Writing $u = A k_\perp^2 \in [0,\infty)$ converts $d^2k_\perp/(2\pi)^2 = du/(4\pi A)$ — identically $\frac{1}{4A}$ times the $k_y$-measure of a $(2+1)\mathrm{D}$ isotropic Dirac fermion $H = u\sigma_x + v k_z\sigma_y$ restricted to $u\ge 0$. Consequently, for **all** $(\Omega, q_z)$ at $q_\perp = 0$:
   $$\Pi_{00}(i\Omega; 0, q_z) = \frac{q_z^2}{64 A \sqrt{\Omega^2/v^2 + q_z^2}}, \qquad \Pi_{00}(0; 0, q_z) = \frac{|q_z|}{64 A}, \qquad \Pi_{zz}(i\Omega, 0) = \frac{v\Omega}{64 A},$$
   and at $m > 0$, $\chi_{E,\parallel}(m) = \frac{v}{48\pi A m} = \frac{1}{4A}\chi^{2+1\mathrm{D}}(m)$.

3. **Optical Conductivity Tensor (Direct Condensed-Matter / ZrSiS Signature):**
   Analytic continuation $i\Omega \to \omega + i0^+$ (verified directly via Kubo–Greenwood) yields:
   $$\operatorname{Re}\sigma_{xx}(\omega) = \operatorname{Re}\sigma_{yy}(\omega) = \frac{e^2\,\omega}{48\pi v} \;\;(\tfrac{1}{2}\text{ of 3D Weyl}), \qquad \operatorname{Re}\sigma_{zz}(\omega) = \frac{e^2\,v}{64 A} \;\;(\text{frequency-independent, like 2D graphene}).$$

4. **Exact Vanishing of Linear $O(B_z^2)$ Susceptibility & Non-Analytic $O(|B_z|^3)$ Orbital Paramagnetism:**
   For $B_z = F_{xy}$ piercing the hard plane, the sharp-cutoff radial integrand $\frac{d\chi_{B,\parallel}}{dE_0} = \frac{A E_0^3(9E_0^4 + 40E_0^2 m^2 + 56 m^4)}{512\pi v E^7}$ satisfies $\int_0^\infty [\frac{d\chi_{B,\parallel}}{dE_0} - \frac{9A}{512\pi v}]\,dE_0 \equiv 0$, so in any gauge-invariant regulator **$\chi_{B,\parallel}(m) \equiv 0$ for all $m > 0$**. Independently, exact Landau levels $E_n(k_z; B_z) = \sqrt{[2Ae B_z(n+\frac{1}{2})]^2 + v^2 k_z^2 + m^2}$ have $f'(0) = 0$ in the midpoint Euler–Maclaurin formula, proving zero $O(B_z^2)$ response for all $m > 0$. At $m = 0$, the leading responses are **strictly paramagnetic**:
   $$\Pi_{yy}(0; q_x, 0) = -\frac{1}{120\pi^2}\,\frac{A^2 q_x^4}{v}\ln\!\left(\frac{\Lambda}{A q_x^2}\right) + O(q_x^4), \qquad \Delta\Omega(B_z) = -\frac{3\zeta(3)}{16\pi^4}\,\frac{A^2 |e B_z|^3}{v} < 0.$$
   *(Comparison with ZrSiS, Shao et al. PRX 2024: for $\mathbf{B}\parallel \hat{\mathbf{z}}$ in our 3D model, $E_n \propto B_z^1$ because both perpendicular axes $x, y$ are quadratic; for $\mathbf{B}\perp\hat{\mathbf{z}}$, the cyclotron orbit lies in the $(k_x, k_z)$ linear-quadratic plane and reproduces ZrSiS's $B^{2/3}$ semi-Dirac Landau scaling.)*

---

## 3. 1-Loop Fermion Self-Energy & Three-Regime RG Flow in 3D Semi-Dirac `[E]`

The 3D semi-Dirac dispersion possesses an intrinsic crossover scale $E_* = v^2 / A$ ($k_* = v / A$) where $k_\perp = |k_z|$, together with the easy-axis RPA super-screening scale
$$E_{\mathrm{scr}} = \gamma\,E_*, \qquad \gamma = \frac{N_f\,\pi\alpha}{16} \qquad (q_* = \gamma\,k_* = \frac{N_f\pi\alpha}{16 A}),$$
from the RPA-screened Coulomb potential
$$V_{\mathrm{RPA}}(\mathbf{q}) = \frac{e^2}{q_\perp^2\left(1 + \frac{N_f\alpha}{6\pi v}\ln\frac{\Lambda}{A q_\perp^2}\right) + q_z^2 + \frac{N_f\pi\alpha}{16 A}|q_z|}.$$

Evaluating the 1-loop Fock self-energy $\Sigma_C(\mathbf{k}) = \frac{1}{2}\int\frac{d^3p}{(2\pi)^3}\,V_{\mathrm{RPA}}(\mathbf{k}-\mathbf{p})\,\frac{\mathbf{d}(\mathbf{p})\cdot\boldsymbol{\sigma}}{E(\mathbf{p})}$ yields **three distinct regimes** (verified numerically for $x = E/E_* \in [10^{-7}, 10^4]$):

1. **Deep UV ($E \gg E_*$, cigar-shaped momentum shells $|p_z| \gg p_\perp$):**
   Bare Coulomb self-energy is **UV-convergent**: $\frac{d\ln v}{d\ln E} \sim \frac{\alpha}{4\sqrt{E/E_*}}$ and $\frac{d\ln A}{d\ln E} \sim \frac{\alpha}{16\sqrt{E/E_*}}$ (exact ratio $1/4$).
2. **Intermediate IR ($E_{\mathrm{scr}} \ll E \ll E_*$, pancake-shaped shells $p_\perp \gg |p_z|$, unscreened):**
   $v$ increases logarithmically ($\frac{d\ln v}{d\ln(1/E)} \to +\frac{\alpha}{\pi}$, $\frac{3}{2}\times$ 3D Weyl's $\frac{2\alpha}{3\pi}$), while $A$ increases **double-logarithmically** ($\frac{d\ln A}{d\ln(1/E)} \sim +\frac{\alpha}{2\pi}\ln(E_*/E)$).
3. **Deep IR ($E \ll E_{\mathrm{scr}}$, easy-axis $1/|q_z|$ RPA super-screening active):**
   The $\gamma|q_z|$ denominator cuts off the double-log divergence and locks both parameters into logarithmic running:
   $$\frac{d\ln v}{d\ln(1/E)} \to \frac{1}{2(1+\gamma)}\frac{\alpha}{\pi} \approx \frac{\alpha}{2\pi}, \qquad \frac{d\ln A}{d\ln(1/E)} \to \frac{\alpha}{2\pi}\left(\ln\frac{1}{\gamma} - c_0\right) \approx 2.62\,\frac{\alpha}{\pi} \quad (\alpha = 1/137,\,N_f=1).$$

### Does 3D Semi-Dirac Restore Isotropy in the IR? — **NO `[E]`**
- **Symmetry protection:** Reflection $k_x \to -k_x$, $k_y \to -k_y$ leaves $H(\mathbf{k})$ invariant, strictly forbidding perturbative generation of a linear $v_\perp k_\perp$ term at any loop order.
- **Runaway gauge anisotropy in the IR:** Because $\frac{d\ln A}{d\ln(1/E)} > 2\frac{d\ln v}{d\ln(1/E)}$ at weak coupling, $E_* = v^2/A$ **decreases** in the IR while $\varepsilon_\parallel(q_z) \sim q_*/|q_z| \to \infty$ **super-screens $E_z \to 0$** below $q_*$ (whereas $\varepsilon_\perp$ runs only logarithmically and $\mu_\parallel^{-1} = 1$ stays unscreened).
- **Phenomenological constraint `[I]`:** A macroscopically polarised 3D semi-Dirac vacuum is therefore **ruled out** at infrared QED scales (where vacuum isotropy holds to $<10^{-17}$). Within the Hopfion framework, the 3D semi-Dirac dispersion must either (i) be confined to microscopic/UV soliton scales ($E \gg \Lambda_{\mathrm{Lorentz}}$) above the emergent-Lorentz crossover, or (ii) average over randomly oriented local $2I$ vacuum domains at macroscopic scales.

---

## 4. Verdict on the Weinberg Angle $\sin^2\theta_W = \frac{3}{8\varphi}$ `[O]`

We tested whether the exact 1-loop 3D semi-Dirac vacuum polarization reproduces either Route A (SM RGE running from $\Lambda_{\mathrm{UV}} = 6.80\times 10^{17}\,\mathrm{GeV}$) or Route B (fixed-$\alpha_{\mathrm{em}}^{-1}$ redistribution by $p_0 = 1/\varphi^2$). **The result is a clean negative across all viable interpretations:**

1. **Uniform semi-Dirac SM fermions (hard-plane $\beta_i^{\text{ferm}} \to \frac{1}{2}\beta_i^{\text{ferm}}$, or 3D directional average $\frac{1}{3}(\frac{1}{2}+\frac{1}{2}+0) = \frac{1}{3}$):**
   Because each complete SM generation is an $\mathrm{SU}(5)$-universal multiplet ($\Delta b_1^{\text{ferm}} = \Delta b_2^{\text{ferm}} = \Delta b_3^{\text{ferm}} = 4/3$ per generation), rescaling all fermion loops by $\frac{1}{2}$ (or $\frac{1}{3}$) shifts $(b_1, b_2, b_3)$ by the **exact same constant** ($-2$ or $-8/3$). Consequently:
   $$b_1 - b_2 = \frac{109}{15} = 7.2667, \qquad b_2 - b_3 = \frac{23}{6} = 3.8333$$
   are **identically unchanged**, leaving $M_{12} = 1.03\times 10^{13}\,\mathrm{GeV}$, $M_{23} = 9.71\times 10^{16}\,\mathrm{GeV}$, and $\sin^2\theta_W(M_Z)$ completely invariant! Only the unified coupling $\alpha_0^{-1}$ shifts ($42.41 \to 50.51$ for $\frac{1}{2}$, or $53.21$ for $\frac{1}{3}$).

2. **Hypothetical Hopf base/fibre split ($\mathrm{SU}(2)_L$ on hard plane $\frac{1}{2}$, $\mathrm{U}(1)_Y$ on easy axis $0$):**
   Although dropping $b_1^{\text{ferm}}$ to $0$ while halving $b_2^{\text{ferm}}$ numerically reduces $b_1 - b_2$ from $7.267$ to $5.267$ and moves $M_{12}$ from $1.03\times 10^{13}$ to $1.62\times 10^{17}\,\mathrm{GeV}$ (giving $\sin^2\theta_W(M_Z) = 0.2254$ from $\Lambda_{\mathrm{UV}}$, still $-2.5\%$ low), this assignment fails on **three independent physical grounds**:
   - **Spatial vs. internal mismatch:** In 1-loop QFT, hard plane $(x,y)$ vs. easy axis $z$ are *spatial* polarization directions of the *same* gauge field, not distinct internal gauge groups ($\mathrm{SU}(2)_L$ vs. $\mathrm{U}(1)_Y$).
   - **IR super-screening kills $\alpha_Y$:** Projecting $\mathrm{U}(1)_Y$ onto the easy axis does not merely zero its UV log — it introduces $\delta\varepsilon_\parallel = \frac{\pi\alpha_Y}{16 A|q_z|}$, driving $\alpha_Y(q_z) \to 0$ and $\sin^2\theta_W \to 0$ in the IR rather than plateauing at $\frac{3}{8\varphi}$.
   - **Zero appearance of $\varphi$:** Every coefficient in the exact 1-loop 3D semi-Dirac polarization tensor is a pure rational/$\pi$/$\zeta(3)$ constant ($\frac{1}{24\pi^2}$, $\frac{1}{64}$, $-\frac{1}{120\pi^2}$, $-\frac{3\zeta(3)}{16\pi^4}$). Neither $\varphi$ nor $p_0 = 1/\varphi^2$ enters 1-loop vacuum polarization.

3. **Conclusion:** The 1-loop 3D semi-Dirac calculation establishes an **exact, gauge-invariant anisotropic QED structure** (half-rate hard-plane logarithmic running preserving wave speed $v$, exact $(2+1)\mathrm{D}$ easy-axis mapping with $1/|q_z|$ IR super-screening, zero $O(B_z^2)$ susceptibility with $O(|B_z|^3)$ paramagnetism, and a 3-regime RG flow that does **not** restore isotropy in the IR). It cleanly **rules out** 1-loop semi-Dirac vacuum polarization as a dynamical derivation of $\sin^2\theta_W = \frac{3}{8\varphi}$ and sharpens the requirement that Lorentz isotropy must be restored at macroscopic scales by a mechanism outside perturbative 1-loop semi-Dirac QED (e.g., UV-confined anisotropy or $2I$ domain averaging).

---

## 5. Follow-Up: Massive-IR Freezing, $2I$-Domain Averaging, and the Scale Mismatch `[E]`/`[I]`

### A. Why Standard QED Is Benign in the IR vs. Our Gapless Semi-Dirac Runaway
In Section 3, the $1/|q_z|$ IR super-screening occurred solely because we took the **gapless limit $m = 0$** (appropriate to a semimetal like ZrSiS at its band touching). With a nonzero fermion mass gap $m > 0$ (as for the electron $m_e = 0.511\,\mathrm{MeV}$ or a gapped condensate), **all four susceptibilities freeze smoothly below $m$**:
$$\delta\varepsilon_\perp(0) = \frac{\alpha}{6\pi v}\ln\frac{\Lambda_{\mathrm{eff}}}{m}, \qquad \delta\mu_\perp^{-1}(0) = \frac{\alpha v}{6\pi}\ln\frac{\Lambda_{\mathrm{eff}}}{m}, \qquad \delta\varepsilon_\parallel(0) = \frac{\alpha v}{12 A m} = \frac{\alpha}{12}\frac{E_*}{m}, \qquad \delta\mu_\parallel^{-1}(0) = 0.$$
The single dimensionless ruler governing the frozen IR vacuum is therefore the ratio of the semi-Dirac crossover scale $E_* = v^2/A$ to the gap $m$:
$$\frac{\delta\varepsilon_\parallel(0)}{\delta\varepsilon_\perp(0)} = \frac{\pi}{2\ln(\Lambda_{\mathrm{eff}}/m)}\,\frac{E_*}{m}.$$
Crucially, if $A = c\,\ell_*$ has a microscopic UV length $\ell_* \sim \Lambda_{\mathrm{UV}}^{-1}$, then $E_* = c/\ell_* \sim \Lambda_{\mathrm{UV}} \gg m_e$ makes $\delta\varepsilon_\parallel(0) \sim \frac{\alpha}{12}\frac{\Lambda_{\mathrm{UV}}}{m_e} \gg 1$ (an ultra-flat transverse band with huge density of states $\rho \propto E/(Av)$). Thus physical charged leptons **cannot** carry a pure $A k_\perp^2$ kinetic term down to $k_\perp \to 0$; any UV semi-Dirac modification to an IR Dirac fermion must enter as a subleading correction $E^2 = c^2 k_z^2 + c^2 k_\perp^2 + A^2 k_\perp^4 + m^2$ (linear isotropic Dirac for $k_\perp \ll \Lambda_{\mathrm{UV}}$, semi-Dirac only for $k_\perp \gtrsim \Lambda_{\mathrm{UV}}$).

### B. Exact $2I$-Domain Averaging (Icosahedral Isotropy Theorem) `[E]`
Averaging the local semi-Dirac axis $\hat{\mathbf{n}}$ over the 12 fivefold vertices (equivalently the 60 rotations) of the icosahedral group $I = 2I/\{\pm 1\} \subset \mathrm{SO}(3)$ (numerically verified to $2.8\times 10^{-17}$):
- **Rank-2 tensors** ($\varepsilon_{ij}, \mu_{ij}^{-1}, \sigma_{ij}$) average to **exact isotropy**: $\langle n_i n_j\rangle_{2I} = \frac{1}{3}\delta_{ij}$, eliminating all directional birefringence identically.
- **Rank-4 tensors** (Euler–Heisenberg / $F^4$ / elastic) also average to **exact isotropy** ($\max|\langle n^4\rangle_{2I} - \mathrm{iso}_4| = 2.8\times 10^{-17}$). The first anisotropic icosahedral harmonic is **$\ell = 6$** ($\langle(\mathbf{n}\cdot\mathbf{u})^6\rangle = 0.1733$ along a 5-fold vertex vs. $0.1259$ along a 3-fold face vs. $1/7 = 0.1429$ isotropic).
- **What survives $2I$ averaging:**
  $$\bar{\varepsilon}(0) = 1 + \frac{\alpha}{9\pi v}\ln\frac{\Lambda_{\mathrm{eff}}}{m} + \frac{\alpha v}{36 A m}, \qquad \bar{\mu}^{-1}(0) = 1 + \frac{\alpha v}{9\pi}\ln\frac{\Lambda_{\mathrm{eff}}}{m}.$$
  The logarithmic beta function drops to $\bar{\beta} = \frac{1}{3}\beta_{\mathrm{iso}}$ with exact wave speed $v$, while the easy-axis mass term shifts $\bar{\varepsilon} - \bar{\mu}^{-1} = +\frac{\alpha}{36}\frac{E_*}{m}$, producing an **isotropic** photon speed shift $\frac{\delta c}{c} = -\frac{\alpha}{72}\frac{E_*}{m}$ (and at $m = 0$, the non-analytic $|q\cdot n|$ average still retains a $1/q$ isotropic super-screening term plus $\sim 0.5\%$ $\ell = 6$ anisotropy).

### C. Electroweak Scale Audit: Which Scale Do the Framework's Numbers Sit At? `[I]`
Comparing the framework's two flagship electroweak numbers against the PDG $\overline{\mathrm{MS}}$ running curves reveals a **scale mismatch** that any unified microscopic derivation must account for:
- **$\alpha^{-1} \approx 137.036$** sits at **$\mu = 0$ (Thomson limit, below $m_e$)** — *not* at $\mu = M_Z$ ($\alpha^{-1}_{\overline{\mathrm{MS}}}(M_Z) = 127.951$, $+7.1\%$ away; on-shell $128.943$).
- **$\sin^2\theta_W = \frac{3}{8\varphi} = 0.23176$** sits at **$\mu = M_Z$ ($\overline{\mathrm{MS}}$: $0.23122$, $+0.23\%$)** — *not* at $\mu = 0$ ($\sin^2\hat{\theta}_W(0) = 0.23867$, $-2.89\%$ away) and *not* on-shell ($1 - M_W^2/M_Z^2 = 0.22301$, $+3.92\%$).
- Why $\sin^2\hat{\theta}_W$ rises in the IR below $M_Z$: once $W^\pm$ decouple below $M_W$, $\mathrm{SU}(2)_L$ anti-screening turns off, and every charged fermion ($e,\mu,\tau,u,c,d,s,b$) has $N_c Q_f (T_{3,f} - 2 Q_f \sin^2\theta_W) > 0$ (since $\sin^2\theta_W < \frac{1}{4}$), driving $\sin^2\hat{\theta}_W(\mu)$ smoothly *upward* from its minimum at $\mu \approx M_Z$ ($0.2312$) to its frozen Thomson value ($0.2387$).

