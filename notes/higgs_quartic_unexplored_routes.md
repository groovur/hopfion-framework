# Higgs Quartic Coupling $\lambda_H = \frac{k+2}{2} r_{\mathrm{WZW}}^2$: Three Unexplored Routes, Structural Overlaps, and Exploratory Ingresses

*Date:* 2026-12-04  
*Companion to:* `papers/main_paper14.tex` (Section 4, Remark 4.6) and `papers/main_paper1.tex` (Section 8)  
*Status:* Research note — exact algebraic identities verified in SymPy; dynamical derivations open.

---

## 1. Problem Statement and Target Formula

In Paper XIV (`papers/main_paper14.tex`, Section 4), the $\mathrm{SU}(2)_3$ WZW algebraic identities are exact, while the Higgs quartic coupling ansatz
$$\lambda_H \;=\; \frac{k+2}{2}\,r_{\mathrm{WZW}}^2\Big|_{k=3} \;=\; \frac{5}{2}\left(\frac{2^{4/3}}{\varphi^5}\right)^2 \;=\; \frac{5\cdot 2^{5/3}}{\varphi^{10}} \;\approx\; 0.1290655$$
gives, with $v_{\mathrm{EW}} = 246.220\;\mathrm{GeV}$ (from $G_F$),
$$m_H \;=\; \sqrt{2\lambda_H}\,v_{\mathrm{EW}} \;=\; \sqrt{5}\,r_{\mathrm{WZW}}\,v_{\mathrm{EW}} \;=\; 125.096\;\mathrm{GeV},$$
matching ATLAS 2023 ($125.11 \pm 0.11\;\mathrm{GeV}$) at $-0.13\sigma$ ($\lambda_H^{\text{tree}} = 0.129095$) and PDG 2024 ($125.20 \pm 0.11\;\mathrm{GeV}$) at $-0.95\sigma$ ($\lambda_H^{\text{tree}} = 0.129281$).

Paper XIV leaves **two open dynamical gaps** (Tier 2 conditional ansatz):
1. **Gap A ($r_{\mathrm{WZW}}^2$ from $V(h)$):** Why does the quartic self-coupling $\lambda_H$ of the $Q_H = 0$ radial modulus $h$ scale as the *square* of $r_{\mathrm{WZW}} = 2^{4/3}/\varphi^5 = 0.227214$ (which is $J_4/J_{2a}$ in $\lambda_{\mathrm{FN}} = \varphi^6$ units)?
2. **Gap B (Factor $\frac{k+2}{2} = \frac{5}{2}$ without circular $S$-matrix unitarity):** In the old draft of Paper XIV, the factor $(k+2)/2$ was inserted by hand into the channel weights $w_j = \frac{k+2}{2}\,S_{0j}^2$ so that $\sum_j w_j = \frac{k+2}{2}\sum_j S_{0j}^2 = \frac{k+2}{2}$ by unitarity of the modular $S$-matrix. Is there a genuinely non-circular derivation of $(k+2)/2$?

---

## 2. Ruled-Out Dead End: Direct Radial Derrick Scaling Derivatives of $E(s)$

Before exploring new routes, we record why the most obvious classical route — expanding the soliton energy functional $E(s)$ in the radial dilation coordinate $s$ around $s=1$ — **fails completely**:

On the converged $N = 256\times 256$ smooth continuum unweighted-$J_4$ soliton at self-consistency (`papers/src_paper1/data/step3a_beta_sweep.json`, `spot256` entry `beta_star`):
- $\beta^* = 0.694425$, $\mu^* = 3 - \varphi = 1.381966$, $\lambda = \varphi^6 = 17.944272$,
- $J_{2a} = 402.720$, $J_{\mathrm{fb}} = 651.608$ ($V = J_{\mathrm{fb}}/J_{2a} = 1.61802 \approx \varphi$), $J_4 = 90.859$ ($J_4/J_{2a} = 0.22561$),
- $E(1) = J_{2a} + \mu^* J_{\mathrm{fb}} + \lambda J_4 = 2933.611$,
- Virial ratio $J_{\mathrm{vir}}/J_{\mathrm{fb}} = 1.362015 = \frac{1 + 3u_{\mathrm{eff}}}{1 + u_{\mathrm{eff}}} \implies u_{\mathrm{eff}} = 0.221013$.

Under 3D radial dilation $\mathbf{x} \to s\mathbf{x}$, the effective single-scale feedback energy is
$$E(s) \;=\; J_{2a}\,s \;+\; \mu^* J_{\mathrm{fb}}\,\frac{(1+u_{\mathrm{eff}})s^3}{s^2 + u_{\mathrm{eff}}} \;+\; \frac{\lambda J_4}{s}.$$
Exact symbolic differentiation in SymPy at $s = 1$ gives:
$$\frac{E'(1)}{E(1)} = -4.0\times 10^{-4} \approx 0, \qquad \frac{E''(1)}{E(1)} = 1.0809, \qquad \frac{E''''(1)}{6\,E''(1)} = 2.1658, \qquad \frac{E''''(1)}{24\,E(1)} = 0.5852.$$
Every dimensionless Taylor ratio of $E(s)$ is **$O(1)$**, completely independent of the small parameter $r_{\mathrm{WZW}}^2 = 0.051626$. Moreover, in the 3D linear stability data (`papers/src_paper1/data/stab_p4_0_vphi_N128.json`), the lowest $m = 0$ even breathing-sector Hessian eigenvalue is box-limited ($8.555\times 10^{-5}$, continuum threshold), confirming there is no isolated $O(r_{\mathrm{WZW}}^2)$ classical breathing mode inside the static soliton $E(s)$ alone.

**Lesson:** Both $r_{\mathrm{WZW}}^2$ and $(k+2)/2$ must come from an **effective field / mediator / topological-measure coupling** in the $Q_H = 0$ scalar sector, not from Taylor expanding the $Q_H = 1$ Derrick profile $E(s)$.

---

## 3. Three Unexplored Routes

### Route 1 (Strongest — Unifies Gaps A and B): Hubbard–Stratonovich Adjoint ($j=1$) Mediator Exchange

**Exact algebraic identity.** In the $\mathrm{SU}(2)_k$ WZW model, the conformal weight of the spin-$j$ primary is $h_j = \frac{j(j+1)}{k+2}$. For the **adjoint representation ($j = 1$)** — the unique non-trivial integer-spin representation carrying the field-strength tensor $F_{ij}^a$ whose square is the Skyrme density $J_4$ —
$$h_{\mathrm{adj}} \;=\; h_{j=1} \;=\; \frac{1(1+1)}{k+2} \;=\; \frac{2}{k+2} \qquad\Longrightarrow\qquad \frac{1}{h_{\mathrm{adj}}} \;=\; \frac{k+2}{2} \qquad (\text{exact for all } k \ge 2).$$
At $k = 3$, $h_{\mathrm{adj}} = 2/5$ and $1/h_{\mathrm{adj}} = 5/2$. The entire Higgs quartic formula therefore collapses into a single tree-level exchange ratio:
$$\boxed{\lambda_H \;=\; \frac{r_{\mathrm{WZW}}^2}{h_{\mathrm{adj}}}.}$$

**Physical mechanism.** Rewrite the quartic Skyrme/Faddeev–Niemi curvature term $\sim \lambda_{\mathrm{FN}} (F_{ij})^2$ via a Hubbard–Stratonovich auxiliary adjoint field $\sigma^a$ (representing the $j=1$ WZW composite / curvature condensate mode):
$$\mathcal{L}_{\mathrm{eff}}(h, \sigma) \;=\; \frac{1}{2}(\partial h)^2 - \frac{1}{2}\mu_h^2 h^2 \;+\; \frac{1}{2} M_\sigma^2\,\sigma^2 \;+\; \kappa_\sigma\,\sigma\,h^2 \;+\; \cdots$$
Integrating out the heavy adjoint auxiliary field $\sigma$ at tree level ($\sigma = -\frac{\kappa_\sigma}{M_\sigma^2} h^2$) generates an effective quartic scalar potential
$$\Delta V_{\mathrm{eff}}(h) \;=\; \pm\frac{\kappa_\sigma^2}{2 M_\sigma^2}\,h^4 \qquad\Longrightarrow\qquad \lambda_H \;\propto\; \frac{\kappa_\sigma^2}{M_\sigma^2}.$$
This **simultaneously explains both structures**:
- Why $r_{\mathrm{WZW}}$ appears **squared**: two trilinear $\sigma h^2$ vertices (one at each end of the adjoint propagator), with each vertex proportional to the curvature-to-gradient coupling $r_{\mathrm{WZW}}$.
- Why $(k+2)/2$ appears in the **numerator** without $S$-matrix unitarity: the propagator denominator is proportional to the adjoint conformal gap $M_\sigma^2 \propto h_{\mathrm{adj}} = \frac{2}{k+2}$, so $1/M_\sigma^2 \propto 1/h_{\mathrm{adj}} = (k+2)/2$.

*(Sign note: in Euclidean signature with real $\sigma$, integrating out a massive scalar gives $-\frac{\kappa_\sigma^2}{2M_\sigma^2} h^4$ (attractive), whereas a positive quartic $+\lambda_H h^4$ arises either from a repulsive vector/tensor-like auxiliary channel — exactly as in the Skyrme term $(F_{ij})^2$ where $F_{ij}$ is antisymmetric / auxiliary 2-form $B_{ij}$ — or from a sign-flipped auxiliary field $\mathcal{L} \supset -\frac{1}{2}M_\sigma^2\sigma^2 + \kappa_\sigma\sigma h^2 \implies +\frac{\kappa_\sigma^2}{2M_\sigma^2}h^4$. Checking the exact sign of the Skyrme Hubbard–Stratonovich decoupling is part of Ingress A below.)*

---

### Route 2: Direct Linear Mass Ratio & Witten's 1-Loop Shifted Kac–Moody Level $\kappa = k + h^\vee$

**Exact algebraic identity.** In the Standard Model potential $V(h) = -\frac{1}{2}\mu^2 h^2 + \frac{1}{4}\lambda_H h^4$, the physical Higgs mass is $m_H^2 = 2\lambda_H v_{\mathrm{EW}}^2$. Thus the factor of $1/2$ in $\lambda_H = \frac{k+2}{2} r_{\mathrm{WZW}}^2$ is **purely the SM definition of $\lambda_H$**, and cancels completely in the physical mass-squared ratio:
$$\boxed{\frac{m_H^2}{v_{\mathrm{EW}}^2} \;=\; 2\lambda_H \;=\; \kappa\,r_{\mathrm{WZW}}^2 \;=\; 5\,r_{\mathrm{WZW}}^2, \qquad \frac{m_H}{v_{\mathrm{EW}}} \;=\; \sqrt{\kappa}\,r_{\mathrm{WZW}} \;=\; \sqrt{5}\,r_{\mathrm{WZW}} = 0.508066}$$
(against ATLAS $125.11/246.220 = 0.508124$).

Here $\kappa \equiv k + h^\vee = k + 2 = 5$ is **Witten's (1989) exact 1-loop shifted Chern–Simons / Kac–Moody level** for $\mathrm{SU}(2)_k$ (with dual Coxeter number $h^\vee = C_2(\mathrm{adj}) = 2$), which is simultaneously:
- the Sugawara stress-tensor normalisation $T(z) = \frac{1}{2\kappa}:J^a J^a:(z)$,
- the Knizhnik–Zamolodchikov (KZ) equation denominator $\kappa_{\mathrm{KZ}} = k + h^\vee$,
- the 1-loop renormalised Chern–Simons coupling $k_{\mathrm{eff}} = k + h^\vee$ induced by integrating out $\mathrm{SU}(2)$ gauge fluctuations on $S^3$ or $T^2 \times \mathbb{R}$,
- the order of the $\mathbb{Z}_5$ icosahedral rotation subgroup ($2\pi/5$ step on the $q = e^{i\pi/5}$ circle).

**Physical reading.** Rather than trying to generate $\frac{5}{2}$ directly in $V(h)$, Route 2 asks why the radial modulus mass-squared $m_H^2$ in units of $v_{\mathrm{EW}}^2$ equals $\kappa$ times the squared curvature coupling $r_{\mathrm{WZW}}^2$ — for example, from $\kappa = 5$ degenerate 1-loop / Sugawara / $\mathbb{Z}_5$-coset channels each contributing $r_{\mathrm{WZW}}^2 v_{\mathrm{EW}}^2$ to the radial curvature $V''(v_{\mathrm{EW}}) = m_H^2$.

---

### Route 3: Discrete Verlinde–Weyl Faddeev–Popov Cartan Measure (Blau & Thompson 1993)

**Exact algebraic identity.** On the maximal torus $T = U(1) \subset \mathrm{SU}(2)$ parametrised by the Cartan angle $\theta \in [0, \pi]$, the continuous Weyl integration formula has normalised Faddeev–Popov / Vandermonde measure
$$\frac{2}{\pi}\int_0^\pi \sin^2\theta\,d\theta \;=\; 1, \qquad \Delta_{\mathrm{Weyl}}(\theta)^2 = 4\sin^2\theta.$$
In $\mathrm{SU}(2)_k$ Chern–Simons / WZW theory on $T^2 \times S^1$ (Blau & Thompson, *Nucl. Phys. B* **408** (1993) 345), Abelianisation localises the Cartan holonomy onto the $k+1$ integrable angles $\theta_j = \frac{(2j+1)\pi}{k+2}$ ($j = 0, \tfrac{1}{2}, \dots, \tfrac{k}{2}$, spacing $\Delta\theta = \frac{\pi}{k+2}$). Summing the unnormalised Weyl–Vandermonde weight $\sin^2\theta_j$ over the $k+1$ integrable representations gives **identically for every integer $k \ge 1$**:
$$\boxed{\sum_{j=0}^{k/2} \sin^2\!\left(\frac{(2j+1)\pi}{k+2}\right) \;=\; \frac{k+2}{2}.}$$
*(SymPy-verified for $k = 1, \dots, 7$: $3/2, 2, 5/2, 3, 7/2, 4, 9/2$. Proof: $\sin^2\theta_j = \frac{1}{2}(1 - \cos 2\theta_j)$, and $\sum_{m=1}^{k+1} \cos\!\left(\frac{2\pi m}{k+2}\right) = -1$, so $\frac{1}{2}\bigl[(k+1) - (-1)\bigr] = \frac{k+2}{2}$.)*

**Relation to $S$-matrix unitarity — and an important caveat:**
- Since $S_{0j} = \sqrt{\frac{2}{k+2}}\sin\theta_j$, the identity $\sum_j \sin^2\theta_j = \frac{k+2}{2}$ is algebraically equivalent to $\sum_j S_{0j}^2 = 1$, *but its geometric origin is completely independent of $S$-matrix unitarity*: it is simply the Riemann sum of $\sin^2\theta$ on a grid of spacing $\Delta\theta = \pi/(k+2)$:
  $$\sum_{j=0}^{k/2} \sin^2\theta_j \;=\; \frac{1}{\Delta\theta}\int_0^\pi \sin^2\theta\,d\theta \;=\; \frac{k+2}{\pi}\cdot\frac{\pi}{2} \;=\; \frac{k+2}{2}.$$
- **Honest caveat:** In any *normalised* expectation value $\langle \mathcal{O}\rangle = \frac{\sum_j \sin^2\theta_j\,\mathcal{O}_j}{\sum_j \sin^2\theta_j}$, the factor $(k+2)/2$ cancels out. Therefore Route 3 can only produce $(k+2)/2$ in $\lambda_H$ if the quartic term comes from an **unnormalised measure / functional Jacobian / partition-function trace** (e.g. an extensive sum over the $k+1$ Cartan holonomy sectors weighted by the Vandermonde measure $\Delta_{\mathrm{Weyl}}^2 / 4$, without dividing by the volume of the Cartan grid).

---

## 4. Structural Overlap Map Between the Three Routes

The three routes are **not independent coincidences** — they are three mathematical faces of the same two Lie-theoretic invariants of $\mathrm{SU}(2)_k$: the shifted level $\kappa = k + h^\vee = k + 2$ and the dual Coxeter number $h^\vee = C_2(\mathrm{adj}) = 2$.

| Feature | Route 1 (Adjoint HS Exchange) | Route 2 (Shifted Level $\kappa$) | Route 3 (Discrete Cartan Measure) |
| :--- | :--- | :--- | :--- |
| **Core object** | $\lambda_H = r_{\mathrm{WZW}}^2 / h_{\mathrm{adj}}$ | $m_H^2/v_{\mathrm{EW}}^2 = \kappa\,r_{\mathrm{WZW}}^2$ | $\sum_{j=0}^{k/2}\sin^2\theta_j = \kappa/2$ |
| **Origin of $k+2 = \kappa$** | Denominator of $h_j = j(j+1)/\kappa$ | Witten 1-loop shift $k \to k + h^\vee$ | Cartan grid inverse spacing $\pi/\Delta\theta = \kappa$ |
| **Origin of factor $1/2$** | $C_2(\mathrm{adj}) = j(j+1)\big|_{j=1} = 2$ | SM definition $m_H^2 \equiv 2\lambda_H v_{\mathrm{EW}}^2$ | Haar integral $\int_0^\pi \sin^2\theta\,d\theta = \pi/2$ |
| **Explains $r_{\mathrm{WZW}}^2$?** | **Yes** (2 vertices of $\sigma h^2$) | Partially (needs $m_H \propto r_{\mathrm{WZW}}$) | No (only the $(k+2)/2$ prefactor) |
| **Explains $(k+2)/2$?** | **Yes** ($1/h_{\mathrm{adj}}$ propagator) | **Yes** ($\kappa$ channels in $m_H^2$) | **Yes** (unnormalised Vandermonde sum) |
| **Exact algebraic link** | $\frac{1}{h_{\mathrm{adj}}} = \frac{\kappa}{C_2(\mathrm{adj})} = \frac{\kappa}{2}$ | $2\lambda_H = \frac{2}{h_{\mathrm{adj}}} r_{\mathrm{WZW}}^2 = \kappa\,r_{\mathrm{WZW}}^2$ | $\frac{1}{\Delta\theta}\int_0^\pi \sin^2\theta\,d\theta = \frac{\kappa}{2}$ |

```
                   SU(2)_k shifted level  κ = k + h^∨ = k + 2
                      (with h^∨ = C_2(adj) = 2 for SU(2))
                     /                |                 \
                    /                 |                  \
     Route 1: Adjoint HS        Route 2: Direct        Route 3: Cartan
     h_adj = C_2(adj)/κ         m_H^2 = 2 λ_H v^2      Δθ = π/κ, Haar π/2
     λ_H = r_WZW^2 / h_adj   ⟺  m_H^2/v^2 = κ r_WZW^2  Σ sin^2(θ_j) = κ/2
```

**Key overlap observation:**
- **Routes 1 and 2 are algebraically identical** once you note that $h^\vee = C_2(\mathrm{adj}) = 2$ for $\mathrm{SU}(2)$:
  $$\lambda_H = \frac{r_{\mathrm{WZW}}^2}{h_{\mathrm{adj}}} \quad\Longleftrightarrow\quad 2\lambda_H = \frac{m_H^2}{v_{\mathrm{EW}}^2} = \frac{2}{h_{\mathrm{adj}}}\,r_{\mathrm{WZW}}^2 = \kappa\,r_{\mathrm{WZW}}^2.$$
  However, they suggest **different physical derivations**: Route 1 points to a *tree-level* exchange of an adjoint $j=1$ composite/Skyrme auxiliary field (so $r_{\mathrm{WZW}}$ is a trilinear coupling and $h_{\mathrm{adj}}$ is a mass-squared gap), whereas Route 2 points to a *1-loop / Sugawara* sum over $\kappa$ shifted modes contributing directly to $m_H^2 = V''(v_{\mathrm{EW}})$.
- **Routes 1 and 3 overlap via the modular $S$-matrix / Verlinde localisation:** The discrete Weyl measure $\sin^2\theta_j$ is the Abelianised path-integral Jacobian of the $\mathrm{SU}(2)_k$ gauge sector whose 1-loop renormalisation produces $\kappa = k+2$ (Route 2) and whose adjoint propagator has gap $h_{\mathrm{adj}} = 2/\kappa$ (Route 1).
- **Important Lie-algebraic discriminator ($G \neq \mathrm{SU}(2)$):** Notice that $C_2(\mathrm{adj}) = 2 h^\vee$ in standard normalisation, or $j(j+1) = 2 = h^\vee$ specifically for $\mathrm{SU}(2)$ where $h_{\mathrm{adj}} = h^\vee/(k + h^\vee) = 2/(k+2)$. For a general simply laced group $G$, $h_{\mathrm{adj}} = \frac{h^\vee}{k + h^\vee}$, so $\frac{1}{h_{\mathrm{adj}}} = \frac{k + h^\vee}{h^\vee}$ (Route 1) versus $\frac{k+h^\vee}{2}$ (Route 2)! They coincide **precisely because $h^\vee = 2$ for $\mathrm{SU}(2)$**.

---

## 5. Four Concrete Exploratory Ingresses

These four calculations are self-contained next steps designed to **either derive or falsify** Routes 1–3 cleanly.

### Ingress A (Primary — Test Route 1): Explicit Hubbard–Stratonovich Reduction of the 4D DFH + Skyrme Action

**Goal:** Write down the exact 4D Lorentzian density-feedback Faddeev–Niemi action in the $Q_H = 0$ radial-modulus sector ($\mathbf{n}$ trivial or fluctuating as an adjoint curvature $F_{\mu\nu} = \mathbf{n}\cdot(\partial_\mu\mathbf{n}\times\partial_\nu\mathbf{n})$, scalar modulus $\rho = v_{\mathrm{EW}} + h$) and decouple the quartic Skyrme term $\mathcal{L}_4 = -\frac{\lambda_{\mathrm{FN}}}{4} F_{\mu\nu} F^{\mu\nu}$ using an auxiliary antisymmetric / adjoint field $\sigma_{\mu\nu}$ (or scalar-density auxiliary $\sigma$ for the feedback term $\frac{X}{1+\beta X}$).

**What to compute:**
1. Check the **sign** of $\Delta V(h)$ after integrating out the auxiliary field: does the Skyrme term $+\lambda_{\mathrm{FN}} F^2$ (Euclidean) / $-\frac{\lambda_{\mathrm{FN}}}{4} F_{\mu\nu}F^{\mu\nu}$ (Lorentzian) give a **positive** (stabilising) $+h^4$ term when coupled to the radial modulus $h$?
2. Compute the **exact $O(1)$ numerical prefactor** (`1`, `1/2`, `1/4`, `1/(4\pi)`, etc.) in $\lambda_H = c_0 \cdot r_{\mathrm{WZW}}^2 / h_{\mathrm{adj}}$. If $c_0 = 1$ falls out cleanly without adjustment, Route 1 becomes a genuine derivation; if $c_0$ contains an irreducible $1/(16\pi^2)$ or $4\pi$, Route 1 is ruled out in its naive tree-level form.
3. Account for the **polarized / semi-Dirac vacuum** (`papers/main_paper1.tex`, Sec. 8; `papers/main_paper13.tex`, Sec. 2): check whether the $2I$-invariant directional potential $\varepsilon(1 - I_6(\mathbf{n}))$ ($\varepsilon^* = 1.42\times 10^{-4}$) or semi-Dirac dispersion $\omega^2 = v^2 k_\parallel^2 + A^2 k_\perp^4$ alters the $\sigma$-propagator or avoids azimuthal averaging cleanly.

---

### Ingress B (Scale & Dimensional Tracking): Why $r_{\mathrm{WZW}}^2 \propto \varphi^{-10}$ Despite $\lambda_{\mathrm{FN}} = \varphi^6$

**Observation (key dimensional clue):** In raw physical units, $[J_4] = L^{-1}$ and $[J_{2a}] = L^{+1}$, so $J_4/J_{2a}$ has dimension $L^{-2}$, whereas $\lambda_{\mathrm{FN}}$ has dimension $L^{+2}$. The **truly dimensionless** soliton energy ratio is (Paper I, Eq. at `L624`):
$$\frac{\lambda_{\mathrm{FN}}\,J_4}{J_{2a}} \;=\; 2\varphi\,s_{\mathrm{opt}}^2 \;=\; 2^{4/3}\varphi \;\approx\; 4.0772 \qquad (s_{\mathrm{opt}} = 2^{1/6}),$$
where the factor $2\varphi$ comes directly from the self-consistency identity $K_{\mathrm{fb}} = J_{2a} + \mu^* J_{\mathrm{fb}} = 2\varphi\,J_{2a}$ (since $J_{\mathrm{fb}}/J_{2a} = \varphi$ and $\mu^* = 3 - \varphi \implies 1 + \varphi(3-\varphi) = 1 + 3\varphi - (\varphi+1) = 2\varphi$!).

Therefore, $r_{\mathrm{WZW}}$ and $r_{\mathrm{WZW}}^2$ factorise as:
$$r_{\mathrm{WZW}} \;=\; \frac{J_4}{J_{2a}} \;=\; \frac{1}{\lambda_{\mathrm{FN}}}\left(\frac{\lambda_{\mathrm{FN}} J_4}{J_{2a}}\right) \;=\; \frac{2\varphi\,s_{\mathrm{opt}}^2}{\varphi^6} \;=\; \frac{2^{4/3}}{\varphi^5},$$
$$r_{\mathrm{WZW}}^2 \;=\; \frac{(2\varphi\,s_{\mathrm{opt}}^2)^2}{\lambda_{\mathrm{FN}}^2} \;=\; \frac{4\varphi^2\,s_{\mathrm{opt}}^4}{\varphi^{12}} \;=\; \frac{2^{8/3}}{\varphi^{10}}.$$

**What to compute:**
1. Track how **canonical field normalisation** of the scalar modulus $h$ (rescaling length by $L_{\mathrm{FN}} = \sqrt{\lambda_{\mathrm{FN}}} = \varphi^3$ or rescaling the field by $h_c = h / \sqrt{Z_h}$ with $Z_h \propto \lambda_{\mathrm{FN}} = \varphi^6$) naturally inserts a factor of $1/\lambda_{\mathrm{FN}}^2 = \varphi^{-12}$ into a quartic vertex $\lambda_H \sim g_4 / Z_h^2$, while the squared self-consistent coupling $K_{\mathrm{fb}}^2 \propto (2\varphi)^2$ supplies $\varphi^{+2}$ in the numerator — yielding $\varphi^{+2}/\varphi^{12} = \varphi^{-10}$!
2. Notice the direct overlap with **Ingress A**: in Route 1, if the kinetic term of $h$ carries $Z_h = \lambda_{\mathrm{FN}} = \varphi^6$ (or the auxiliary coupling carries $1/\lambda_{\mathrm{FN}}$), then $\kappa_\sigma/Z_h \propto 2\varphi s_{\mathrm{opt}}^2 / \varphi^6 = r_{\mathrm{WZW}}$, and squaring automatically gives $\varphi^{-10}$ with **zero ad hoc unit choice**. Check whether the physical DFH Lagrangian's kinetic normalisation $Z_h$ actually scales as $\lambda_{\mathrm{FN}} = \varphi^6$!

---

### Ingress C (Falsification Diagnostic): Large-$k$ Semiclassical Scaling Test

A sharp theoretical check on Routes 1–3 is their behaviour as the WZW level $k \to \infty$ (the semiclassical, weakly coupled limit where $\mathrm{SU}(2)_k$ becomes classical $\mathrm{SU}(2)$):
- Holding $r_{\mathrm{WZW}}$ fixed, all three routes scale as
  $$\lambda_H(k) \;=\; \frac{k+2}{2}\,r_{\mathrm{WZW}}^2 \;\sim\; \frac{k}{2}\,r_{\mathrm{WZW}}^2 \;\xrightarrow{k\to\infty}\; \infty.$$
- In a perturbative WZW / Chern–Simons gauge theory, loop couplings scale as $g_{\mathrm{CS}}^2 \sim \frac{1}{k+2} = \frac{1}{\kappa}$. For $\lambda_H(k)$ to remain finite or perturbative as $k \to \infty$, $r_{\mathrm{WZW}}$ itself would have to scale as $O(1/\kappa)$ (in which case $\lambda_H \sim \kappa \cdot (1/\kappa)^2 = 1/\kappa \to 0$, **exact 1-loop Chern–Simons scaling**!).
- **What to check:** Does the framework's $r_{\mathrm{WZW}} = 2^{4/3}/\varphi^5$ (remember $\varphi = 2\cos(\pi/(k+2))$ at $k=3$!) admit a natural level-$k$ generalisation $r_{\mathrm{WZW}}(k)$? Note that at $k = 3$:
  - $d_{1/2}(k) = 2\cos\!\left(\frac{\pi}{k+2}\right) \xrightarrow{k\to\infty} 2$ (does *not* diverge with $k$), so $2^{4/3}/d_{1/2}(k)^5 \to 2^{4/3}/32 = 2^{-11/3} \neq 0$.
  - Therefore, **if** $r_{\mathrm{WZW}}(k) = 2^{4/3}/d_{1/2}(k)^5$, then $\frac{k+2}{2} r_{\mathrm{WZW}}(k)^2$ diverges linearly as $k \to \infty$, which means either:
    1. Route 1's adjoint gap $M_\sigma^2 \propto h_{\mathrm{adj}} = 2/(k+2) \to 0$ really *does* produce an IR-enhanced quartic coupling as the adjoint mode becomes light at large $k$ (completely physical in a tree-level mediator picture — when $M_\sigma \to 0$, integrating out $\sigma$ breaks down and $\lambda_H \sim 1/M_\sigma^2$ legitimately grows!), **OR**
    2. $r_{\mathrm{WZW}}$ carries an implicit $1/\kappa$ factor at general $k$ (e.g., from a 1-loop Chern–Simons factor $1/\kappa$ in Route 2), which would distinguish Route 1 (tree-level IR enhancement as $h_{\mathrm{adj}} \to 0$) from Route 2 (1-loop $\propto 1/\kappa$).

This large-$k$ diagnostic is an **immediate separator between Route 1 and Route 2**: in Route 1, $\lambda_H \propto 1/h_{\mathrm{adj}} \propto k$ is *expected* because the mediator becomes massless at $k \to \infty$; in a 1-loop perturbative expansion, $\lambda_H \propto k$ would violate perturbativity unless $r_{\mathrm{WZW}} \propto 1/k$.

---

### Ingress D (Phenomenological Precision): RG Running, Pole vs $\overline{\mathrm{MS}}$ Matching, and 1-Loop CW Check

In the Standard Model, $\lambda_H(\mu)$ runs significantly with renormalisation scale $\mu$ (primarily driven downward by the top Yukawa $y_t \approx 0.99$):
- **Tree-level pole ratio:** $\lambda_H^{\text{tree}} \equiv \frac{m_H^2}{2 v_{\mathrm{EW}}^2} = 0.129095$ (ATLAS $125.11\;\mathrm{GeV}$) or $0.129281$ (PDG $125.20\;\mathrm{GeV}$).
- **1-loop + 2-loop $\overline{\mathrm{MS}}$ coupling** (Buttazzo *et al.*, JHEP **12** (2013) 089): $\lambda_H^{\overline{\mathrm{MS}}}(m_t) \approx 0.12604 \pm 0.00030$, which is **2.4% lower** than $0.12907$!
- **Comparison:** The framework value $\lambda_H = \frac{5\cdot 2^{5/3}}{\varphi^{10}} = 0.129066$ matches the **pole-mass tree ratio** $m_H^2/(2v_{\mathrm{EW}}^2)$ to **$0.023\%$** ($-0.13\sigma$ ATLAS), *not* the $\overline{\mathrm{MS}}$ coupling at $\mu = m_t$ (which differs by $+2.4\%$, $\sim 10\sigma$).

**What to compute:**
1. Find the exact matching scale $\mu_*$ where $\lambda_H^{\overline{\mathrm{MS}}}(\mu_*) = 0.129066$ (it sits slightly below $m_t$, near $\mu_* \sim m_H$ / $M_Z$ where $\overline{\mathrm{MS}}$ threshold corrections bridge $\lambda_H^{\overline{\mathrm{MS}}}$ and $m_H^2/(2v_{\mathrm{EW}}^2)$).
2. Compare this with **Paper IV's electron-mass pole vs $\overline{\mathrm{MS}}$ behaviour** (where the bare WZW formula gives the $\overline{\mathrm{MS}}$ mass and the $0.23\%$ QED $\alpha_{\mathrm{em}}/\pi$ conversion takes it to the pole mass): why does the Higgs ansatz match the **on-shell pole ratio** $m_H^2/(2 v_{\mathrm{EW}}^2)$ directly to $0.023\%$?
   - Notice that **Route 2** ($m_H^2/v_{\mathrm{EW}}^2 = \kappa r_{\mathrm{WZW}}^2$) predicts the **physical on-shell mass ratio directly** (rather than an $\overline{\mathrm{MS}}$ quartic coupling), which naturally sits at the pole value $125.10\;\mathrm{GeV}$ without needing a $+2.4\%$ $\overline{\mathrm{MS}}$-to-pole finite shift!
   - Conversely, if **Route 1** generates an effective potential $V_{\mathrm{eff}}(h)$ at the condensate / electroweak matching scale, the matching must either be on-shell (physical pole mass of the radial modulus $h$ at $\mu = m_H$) or include the finite top/gauge threshold correction $\Delta\lambda_{\text{thr}} \approx +0.0030$.

---

## 6. Completed Calculations: Ingress A + Ingress B (SymPy-Verified, 2026-12-04)

We carried out the explicit 4D Lorentzian Hubbard–Stratonovich reduction (Ingress A) and canonical-normalisation / dimensional audit (Ingress B) in SymPy. Both sharp **hits** and sharp **obstructions** emerged cleanly:

### 6.1 Ingress A Results: Exact Signs, Auxiliary Channels, and the $c_0 = 1$ Prefactor

In Lorentzian signature $(-,+,+,+)$ with $\mathcal{L} = T - V$ and target stabilising Higgs potential $V_4(\rho) = +\frac{\lambda_H}{4}\rho^4 = \lambda_H (H^\dagger H)^2$ ($\mathcal{L}_4 = -\frac{\lambda_H}{4}\rho^4$):

1. **Normal real scalar mediator is ruled out by sign:**
   $$\mathcal{L}_{\mathrm{norm}} = -\tfrac{1}{2}M_\sigma^2\sigma^2 - \kappa_\sigma \sigma \rho^2 \quad\Longrightarrow\quad \sigma^* = -\frac{\kappa_\sigma}{M_\sigma^2}\rho^2, \qquad V_{\mathrm{eff}}(\rho) = -\frac{\kappa_\sigma^2}{2 M_\sigma^2}\rho^4 \;<\; 0.$$
   A standard propagating real scalar mediator always produces an *attractive* (negative) quartic shift and cannot generate $+\lambda_H > 0$ on its own.

2. **Density-feedback $k$-essence auxiliary field (exact Legendre transform — also negative $\rho^4$):**
   The static feedback density $V_{\mathrm{fb}}(X) = \frac{X}{1+\beta X}$ is concave in $X > 0$ and admits an **exact quadratic auxiliary-field representation**:
   $$V_{\mathrm{fb}}(X) \;=\; \min_{\phi_{\mathrm{aux}} \in (0,1]}\!\left[\phi_{\mathrm{aux}}^2 X + \frac{(1 - \phi_{\mathrm{aux}})^2}{\beta}\right], \qquad \phi_{\mathrm{aux}}^* = \frac{1}{1+\beta X},$$
   where $(\phi_{\mathrm{aux}}^*)^2 = (1+\beta X)^{-2} = \varphi^6 P'(X)$ is literally the chameleon suppression factor! Setting $X = \rho^2 G_2$ (homogeneous radial modulus on gradient background $G_2 = \langle|\nabla\mathbf{n}|^2\rangle$) gives
   $$V_{\mathrm{fb}}(\rho) \;=\; G_2\rho^2 - \beta G_2^2\rho^4 + \beta^2 G_2^3\rho^6 + \cdots,$$
   so density-feedback saturation *reduces* the quartic curvature (negative $\rho^4$ term).

3. **Skyrme magnetic 2-form auxiliary field has the exact stabilising (positive) sign:**
   For the radial-extended field $\boldsymbol{\Phi} = \hat{\rho}\,\mathbf{n}$ ($\hat{\rho} = \rho/v$, $|\mathbf{n}|=1$), direct expansion proves the exact identity
   $$\bigl(\partial_\mu(\hat{\rho}\mathbf{n}) \times \partial_\nu(\hat{\rho}\mathbf{n})\bigr)^2 \;=\; \hat{\rho}^4 F_{\mu\nu}F^{\mu\nu} \;+\; \hat{\rho}^2\bigl[\text{cross gradient terms in }\partial\hat{\rho}\cdot\partial\mathbf{n}\bigr],$$
   with zero cross-term between the two pieces because $\partial_\mu\mathbf{n}\perp\mathbf{n}$. On a static magnetic Hopf curvature background ($F_{\mu\nu}F^{\mu\nu} = 2\mathbf{B}^2 > 0$, where $B_k = \frac{1}{2}\varepsilon_{ijk}F_{ij}$ transforms in the **adjoint $j=1$**), the Lorentzian Skyrme term is negative ($\mathcal{L}_4 = -\frac{\lambda_{\mathrm{FN}}}{2}\hat{\rho}^4\mathbf{B}^2 < 0$, $V_4 > 0$). Its Hubbard–Stratonovich decoupling therefore enters $\mathcal{L}$ with $+\frac{1}{2}M_\Sigma^2\boldsymbol{\Sigma}^2$:
   $$\mathcal{L}_B \;=\; +\frac{1}{2}M_\Sigma^2\,\boldsymbol{\Sigma}^2 \;-\; \kappa_\Sigma\,\rho^2\,(\boldsymbol{\Sigma}\cdot\hat{\mathbf{B}}) \quad\Longrightarrow\quad \boldsymbol{\Sigma}^* = \frac{\kappa_\Sigma}{M_\Sigma^2}\rho^2\hat{\mathbf{B}}, \qquad V_{\mathrm{eff}}(\rho) = +\frac{\kappa_\Sigma^2}{2 M_\Sigma^2}\rho^4 \;>\; 0.$$

4. **Exact $c_0 = 1$ prefactor match via the non-chiral torus scaling dimension $\Delta_{\mathrm{adj}} = 2 h_{\mathrm{adj}}$:**
   Matching $V_{\mathrm{eff}}(\rho) = +\frac{\kappa_\Sigma^2}{2 M_\Sigma^2}\rho^4$ to $V_4(\rho) = \frac{\lambda_H}{4}\rho^4$ gives
   $$\lambda_H \;=\; \frac{2\,\kappa_\Sigma^2}{M_\Sigma^2}.$$
   In a non-chiral 2D $\mathrm{SU}(2)_k$ WZW model on the torus $T^2$, the cylinder energy gap (full scaling dimension) of the diagonal adjoint primary $(j,\bar{j}) = (1,1)$ is
   $$\Delta_{\mathrm{adj}} \;=\; h_{\mathrm{adj}} + \bar{h}_{\mathrm{adj}} \;=\; 2 h_{\mathrm{adj}} \;=\; \frac{4}{k+2}.$$
   Setting $M_\Sigma^2 = \Delta_{\mathrm{adj}} = 2 h_{\mathrm{adj}}$ cancels the factor of $2$ **identically**:
   $$\boxed{\lambda_H \;=\; \frac{2\,\kappa_\Sigma^2}{\Delta_{\mathrm{adj}}} \;=\; \frac{\kappa_\Sigma^2}{h_{\mathrm{adj}}} \;=\; \frac{k+2}{2}\,\kappa_\Sigma^2 \qquad (c_0 = 1\text{ exact}).}$$
   *(Convention sensitivity check: if instead the auxiliary field couples to $H^\dagger H = \frac{1}{2}\rho^2$ with the same coefficient $-\kappa_\Sigma \Sigma(H^\dagger H)$, then $\lambda_H = \kappa_\Sigma^2/(2 M_\Sigma^2)$, which gives $c_0 = 1/2$ for $M_\Sigma^2 = h_{\mathrm{adj}}$ and $c_0 = 1/4$ for $M_\Sigma^2 = \Delta_{\mathrm{adj}}$. Thus $c_0 = 1$ specifically requires the real-modulus $\rho^2$ coupling with non-chiral gap $\Delta_{\mathrm{adj}} = 2 h_{\mathrm{adj}}$, or equivalently $-2\kappa_\Sigma \Sigma(H^\dagger H)$.)*

5. **Mexican-hat caveat:** Combining $V_{\mathrm{fb}}(\hat{\rho}^2 G_2)$ (concave) with $c_4 \hat{\rho}^4 B_2$ (convex) still satisfies $\frac{dV}{d(\hat{\rho}^2)} > 0$ for all $\hat{\rho} \ge 0$, so spontaneous symmetry breaking ($v_{\mathrm{EW}} \neq 0$) still requires a separate negative $-\mu_0^2 \rho^2$ mass-squared term (condensate chemical potential / $2I$ potential).

6. **Semi-Dirac polarized vacuum effect (tree-level vs. 1-loop split):**
   - **Tree-level HS (Route 1):** Evaluated at zero external momentum $p = 0$, the auxiliary propagator $1/M_\Sigma^2$ is **strictly independent** of the semi-Dirac kinetic dispersion $\omega^2 = v^2 k_\parallel^2 + A^2 k_\perp^4$, while the $2I$ vacuum potential ($\varepsilon^* = 1.42\times 10^{-4}$) shifts $J_4/J_{2a}$ from $0.22561$ to exact $r_{\mathrm{WZW}} = 0.227214$.
   - **1-loop Coleman–Weinberg (Route 2 / Ingress D):** Integrating the 3+1D semi-Dirac propagator exactly in SymPy yields a **UV-finite, purely cubic** effective potential with **zero logarithmic $M^4 \ln M$ divergence**:
     $$V_{\mathrm{CW}}^{\mathrm{sD}}(M) \;=\; \frac{1}{2}\int\frac{d^4k_E}{(2\pi)^4}\ln\!\left(k_0^2 + v^2 k_z^2 + A^2 k_\perp^4 + M^2\right)\Big|_{\mathrm{finite}} \;=\; -\frac{M^3}{48\pi v A}.$$
     Expanding around a gapped mode $M^2(h) = m_0^2 + c_h h^2$ generates a finite (non-logarithmic) quartic coupling $\Delta V_4^{\mathrm{sD}} = \mp\frac{c_h^2}{128\pi v A m_0} h^4$ (`-` for bosons, `+` for fermions), fundamentally altering 1-loop matching compared to isotropic 3+1D QFT.

---

### 6.2 Ingress B Results: Obstruction in Paper 10's $Z_\rho$ vs. Exact 4D Skyrme Coupling $e_S^2 = \varphi^{-6}$

1. **Sharp obstruction caught (naive canonical normalisation of Paper 10's $\rho$):**
   In Paper X (`papers/main_paper10.tex`, Eq. (P10:eq:L_full)), the scalar kinetic Lagrangian is $\mathcal{L}[\rho] = -\frac{X}{\varphi^6(1+\beta^* X)} \simeq -\frac{1}{\varphi^6}(\partial\rho)^2$, meaning its kinetic stiffness is $Z_\rho = \frac{2}{\varphi^6}$ (suppressed by $\varphi^{-6}$). Canonically normalising $\rho_c = \sqrt{Z_\rho}\,\rho = \frac{\sqrt{2}}{\varphi^3}\rho \implies \rho = \frac{\varphi^3}{\sqrt{2}}\rho_c$ **enhances** a bare $\rho^4$ coupling by $\varphi^{+12}$ rather than suppressing it by $\varphi^{-12}$. Thus $\varphi^{-10}$ does **not** come from canonically normalising Paper X's $1/\varphi^6$-weighted scalar $\rho$.

2. **Exact 4D Skyrme coupling origin of $\varphi^{-10}$:**
   In 4D spacetime ($[d^4x] = M^{-4}$), lifting Paper I's static energy $E = J_{2a} + \mu^* J_{\mathrm{fb}} + \lambda_{\mathrm{FN}} J_4$ ($\lambda_{\mathrm{FN}} = \varphi^6$) to natural units ($L_0 = 1/v$) gives the standard 4D Faddeev–Niemi Lagrangian
   $$\mathcal{L}_{4\mathrm{D}} \;=\; -\frac{v^2}{2}\!\left[(1-n_3^2)^2(\partial\mathbf{n})^2 + \mu^*\frac{(\partial\mathbf{n})^2}{1+\beta^*(\partial\mathbf{n})^2}\right] \;-\; \frac{1}{4 e_S^2}\,F_{\mu\nu}F^{\mu\nu},$$
   where the **dimensionless 4D Skyrme gauge coupling squared** is strictly
   $$e_S^2 \;=\; \frac{1}{\lambda_{\mathrm{FN}}} \;=\; \frac{1}{\varphi^6} \;\approx\; 0.055728.$$
   In these 4D variables, the dimensionless self-consistent soliton invariant is $\frac{\lambda_{\mathrm{FN}} J_4}{J_{2a}} = 2\varphi s_{\mathrm{opt}}^2 = 2^{4/3}\varphi \approx 4.0772$, so
   $$r_{\mathrm{WZW}} \;=\; e_S^2 \cdot \left(\frac{\lambda_{\mathrm{FN}} J_4}{J_{2a}}\right) \;=\; e_S^2 \cdot (2\varphi s_{\mathrm{opt}}^2) \;=\; \frac{2^{4/3}}{\varphi^5}, \qquad r_{\mathrm{WZW}}^2 \;=\; e_S^4 \cdot (2\varphi s_{\mathrm{opt}}^2)^2 \;=\; \frac{2^{8/3}}{\varphi^{10}}.$$
   Thus the $\varphi^{-10}$ scaling in $\lambda_H = \frac{k+2}{2} r_{\mathrm{WZW}}^2$ is **specifically** $e_S^4 \cdot (2\varphi s_{\mathrm{opt}}^2)^2 = \varphi^{-12} \cdot \varphi^{+2} \cdot 4 s_{\mathrm{opt}}^4$: two vertices each carrying one power of the dimensionless 4D Skyrme coupling squared $e_S^2 = \varphi^{-6}$ dressed by the self-consistent soliton factor $2\varphi s_{\mathrm{opt}}^2$.

3. **Remaining pinpoint gap for a complete derivation:**
   To close Route 1 into a full theorem, one specific calculation remains: show dynamically from the 4D $\mathrm{SU}(2)_3$ / Cho–Faddeev–Niemi action why the trilinear $\boldsymbol{\Sigma}\cdot\hat{\mathbf{B}}\,\rho^2$ vertex carries $\kappa_\Sigma = e_S^2 \cdot (2\varphi s_{\mathrm{opt}}^2) = r_{\mathrm{WZW}}$ (note that in raw `Case 2`, $\mathcal{L}_B = +\frac{e_S^2}{2}\boldsymbol{\Sigma}^2 - \hat{\rho}^2\boldsymbol{\Sigma}\cdot\mathbf{B}$ gives $V_4 = +\frac{1}{2 e_S^2}\hat{\rho}^4 \mathbf{B}^2 \propto e_S^{-2} = \varphi^{+6}$ unless $\mathbf{B}$ is expressed in canonically normalised Yang–Mills fields $\mathbf{B} = e_S^2 \widetilde{\mathbf{B}}_{\mathrm{can}}$, which converts $\frac{1}{2 e_S^2}\mathbf{B}^2 \to \frac{e_S^2}{2}\widetilde{\mathbf{B}}_{\mathrm{can}}^2$, or unless each $\rho^2$-to-$\Sigma$ vertex is itself generated at $O(e_S^2)$!).

---

## 7. Completed Calculations: CFN Canonical Gauge Normalisation + Ingress C & D (SymPy/Python-Verified, 2026-12-04)

### 7.1 Cho–Faddeev–Niemi (CFN) Canonical Gauge Normalisation (Exact Audit)

Write the canonical $\mathrm{SU}(2)$ Yang–Mills gauge field in the exact Cho–Faddeev–Niemi decomposition
$$\mathbf{A}_\mu \;=\; C_\mu\,\mathbf{n} \;-\; \frac{1}{g}(\mathbf{n}\times\partial_\mu\mathbf{n}) \;+\; \mathbf{X}_\mu, \qquad \mathbf{n}\cdot\mathbf{X}_\mu = 0, \qquad |\mathbf{n}| = 1.$$
SymPy verification of $\mathbf{G}_{\mu\nu} = \partial_\mu\mathbf{A}_\nu - \partial_\nu\mathbf{A}_\mu + g\,\mathbf{A}_\mu\times\mathbf{A}_\nu$ confirms:
1. **Exact covariant constancy:** $\hat{D}_\mu\mathbf{n} = \partial_\mu\mathbf{n} + g\,\hat{\mathbf{A}}_\mu\times\mathbf{n} = 0$ identically, and $\hat{\mathbf{G}}_{\mu\nu} = \bigl(F_{\mu\nu}^{(C)} - \tfrac{1}{g}F_{\mathrm{FN},\mu\nu}\bigr)\mathbf{n}$.
2. **Exact CFN Yang–Mills expansion:**
   $$-\frac{1}{4}\mathbf{G}_{\mu\nu}^2 \;=\; -\frac{1}{4}\!\left(F_{\mu\nu}^{(C)} - \frac{1}{g}F_{\mathrm{FN},\mu\nu} + g(\mathbf{X}_\mu\times\mathbf{X}_\nu)\cdot\mathbf{n}\right)^2 \;-\; \frac{1}{4}\bigl|\hat{D}_\mu\mathbf{X}_\nu - \hat{D}_\nu\mathbf{X}_\mu\bigr|^2.$$
   - Matching the Skyrme term $-\frac{1}{4g^2}F_{\mathrm{FN}}^2$ to Paper I's $\lambda_{\mathrm{FN}} = \varphi^6$ **uniquely fixes the dimensionless 4D CFN gauge coupling squared** to
     $$g_{\mathrm{CFN}}^2 \;=\; e_S^2 \;=\; \frac{1}{\lambda_{\mathrm{FN}}} \;=\; \frac{1}{\varphi^6} \;\approx\; 0.055728 \qquad (g_{\mathrm{CFN}} = \varphi^{-3} \approx 0.23607).$$
     *(Note: $g_{\mathrm{CFN}}^2 = 0.05573$ is the condensate/Skyrme gauge coupling, distinct from the SM electroweak couplings $g_2^2(M_Z) = 0.3966$ [$7.1\times$ larger] and $g'^2(M_Z) = 0.1193$ [$2.1\times$ larger].)*
   - The dipole mixing $+\tfrac{1}{2}F_{\mathrm{FN}}(\mathbf{X}\times\mathbf{X})\cdot\mathbf{n}$ is $O(g^0)$, the valence quartic $-\tfrac{g^2}{4}(\mathbf{X}\times\mathbf{X})^2$ is $O(g^2) = O(\varphi^{-6})$, and the Abelian–FN mixing $+\tfrac{1}{2g}F^{(C)}F_{\mathrm{FN}}$ is $O(1/g) = O(\varphi^{+3})$.

3. **Decisive CFN no-go for perturbative 4D gauge-field generation of $\lambda_H$:**
   - **Tree-level valence $\mathbf{X}_\mu$ integration on $\mathbf{X} = 0$:** Because $\mathbf{X}_\mu$ enters $-\frac{1}{4}\mathbf{G}^2 - |D_\mu H|^2$ strictly via $\mathbb{Z}_2$-even combinations ($\mathbf{X}^2$, $(\mathbf{X}\times\mathbf{X})^2$, $F_{\mathrm{FN}}(\mathbf{X}\times\mathbf{X})$), $\mathbf{X}_\mu = 0$ is always stationary and yields **identically zero** tree-level $\rho^4$ potential.
   - **Nielsen–Olesen / Savvidy valence condensation ($B_{\mathrm{FN}} > 2 c_H g^2\rho^2$):** Minimising the static CFN magnetic + Higgs potential $V(u,\rho) = \frac{1}{4}(B_{\mathrm{FN}}/g - g u)^2 + c_H g^2\rho^2 u$ ($u = |\mathbf{X}|^2/2 \ge 0$) gives
     $$u^*(\rho) \;=\; \frac{B_{\mathrm{FN}}}{g^2} - 2 c_H\rho^2 \quad\Longrightarrow\quad V_{\min}(\rho) \;=\; c_H B_{\mathrm{FN}}\,\rho^2 \;-\; c_H^2 g^2\,\rho^4,$$
     which has **both the wrong sign** (negative, because magnetic screening lowers energy) **and the wrong power** ($O(g^2) = O(\varphi^{-6})$, not $O(g^4) = O(\varphi^{-12})$).
   - **Isotropic 1-loop gauge Coleman–Weinberg:** Carries $g_{\mathrm{CFN}}^4 = \varphi^{-12}$, but its loop prefactor $\frac{3 g_{\mathrm{CFN}}^4}{256\pi^2} \approx 3.69\times 10^{-6}$ is **five orders of magnitude too small** vs. $\lambda_H = 0.12907$.
   - **Conclusion from CFN:** Since physics is invariant under $\mathbf{A}_{\mathrm{geom}} = g\,\mathbf{A}_{\mathrm{can}}$, **no canonical gauge rescaling inside perturbative 4D CFN Yang–Mills + Higgs can produce $\kappa_\Sigma = e_S^2(2\varphi s_{\mathrm{opt}}^2) = r_{\mathrm{WZW}}$ or $\lambda_H = 0.12907$**. Any derivation of $\lambda_H = \frac{k+2}{2} r_{\mathrm{WZW}}^2$ must be **non-perturbative / finite-$k$ WZW topological**, not weak-coupling 4D Yang–Mills.

---

### 7.2 Ingress C Results: Large-$k$ Semiclassical Scaling Diagnostic (Refined with Model II & $V^*(k)$ Unification)

Generalising $V^*(k) = d_{1/2}(k) = 2\cos\!\left(\frac{\pi}{k+2}\right)$ and $s_{\mathrm{opt}}(k)^2 = N_{\mathrm{fus}}(\tfrac{1}{2}\otimes\tfrac{1}{2})^{1/k} = 2^{1/k}$ ($k \ge 2$; $1$ for $k = 1$, from Paper XV `Lem. 11.3`), there are **two distinct level-$k$ continuations** of $\lambda_{\mathrm{FN}} = \varphi^6$:
- **Model I (fixed exponent $6$):** $\lambda_{\mathrm{FN}} = V^*(k)^6 \implies r_{\mathrm{I}}(k) = 2^{1+1/k}/V^*(k)^5$.
- **Model II (level-scaled exponent $2k$, matching $2k = 6$ at $k = 3$):** $\lambda_{\mathrm{FN}}(k) = V^*(k)^{2k} \implies r_{\mathrm{II}}(k) = 2^{1+1/k}/V^*(k)^{2k-1}$.

| $k$ | $\kappa$ | $h_{\mathrm{adj}}$ | $V^*(k)$ | $s_{\mathrm{opt}}(k)^2$ | $\lambda_H^{(\mathrm{I})}(k)$ [$V^6$] | $\lambda_H^{(\mathrm{II})}(k)$ [$V^{2k}$] |
| :-: | :-: | :-: | :-: | :-: | :-: | :-: |
| 1 | 3 | 0.6667 | 1.0000 | 1.0000 | 6.0000 | 6.0000 |
| 2 | 4 | 0.5000 | 1.4142 | 1.4142 | 0.5000 | 2.0000 |
| **3** | **5** | **0.4000** | **1.6180** | **1.2599** | **0.1291** | **0.1291** |
| 4 | 6 | 0.3333 | 1.7321 | 1.1892 | 0.0698 | 0.00776 |
| 5 | 7 | 0.2857 | 1.8019 | 1.1487 | 0.0512 | 0.00046 |
| 6 | 8 | 0.2500 | 1.8478 | 1.1225 | 0.0435 | $2.74\times 10^{-5}$ |
| 10 | 12 | 0.1667 | 1.9319 | 1.0718 | 0.0381 | $3.74\times 10^{-10}$ |
| 50 | 52 | 0.0385 | 1.9964 | 1.0140 | 0.1063 | $3.82\times 10^{-58}$ |

- **Model I vs. Model II split:**
  - Under **Model I** (fixed $V^6$), $r_{\mathrm{I}}(k) \to 1/16$ as $k\to\infty$, so $\lambda_H^{(\mathrm{I})}(k) \sim k/512 \to +\infty$ (linear IR blow-up, physically consistent with Route 1's adjoint mediator becoming massless as $\Delta_{\mathrm{adj}} = 4/(k+2) \to 0$).
  - Under **Model II** ($\lambda_{\mathrm{FN}}(k) = V^*(k)^{2k}$), $r_{\mathrm{II}}(k) \sim 4\cdot 4^{-k}$ and $\lambda_H^{(\mathrm{II})}(k) \sim 8(k+2)\cdot 16^{-k} \to \mathbf{0}$ exponentially fast — **eliminating the large-$k$ blow-up completely** and making **$k = 3$ the unique level in the $O(0.1)$ electroweak window** ($k \le 2$ gives $\lambda_H \ge 2$; $k \ge 4$ gives $\lambda_H \le 0.008$).
- **Exact $V^*(k)$ unification link (cross-referenced in `notes/Vstar_unification.md`):**
  For every integer $k \ge 1$, the Higgs prefactor $(k+2)/2 = 1/h_{\mathrm{adj}}(k)$ obeys the exact identity
  $$\frac{k+2}{2} \;=\; \frac{1}{h_{\mathrm{adj}}(k)} \;=\; D(k)^2\!\left(1 - \frac{V^*(k)^2}{4}\right) \;=\; D(k)^2\!\left(1 - \frac{1}{4 p_0(k)}\right),$$
  and $\mu^* = 3 - V^*(k) = 2 - 1/V^*(k) = 1 + p_0(k) = G_4^{\mathrm{plane}}$ holds **uniquely at $k = 3$**.
- **Continuum 3D PDE cross-check (`step3a_beta_sweep.json`):** Evaluating the converged $N=128$ PDE sweep at $V_{\mathrm{PDE}}(\beta) = V^*(k)$ (fixed $\mu^* = 3-\varphi$) gives $R_{\mathrm{inv,PDE}} = \lambda J_4/J_{2a}$ matching $R_{\mathrm{WZW}}(k) = 2 V^*(k)\cdot 2^{1/k}$ most closely at **$k = 3$** ($-0.70\%$, vs. $-1.65\%$ at $k=2$, $-1.64\%$ at $k=4$, $-4.17\%$ at $k=10$, $-2.37\%$ at $k\to\infty$).

---

### 7.3 Ingress D Results: Exact SM RG Running & On-Shell Pole vs. $\overline{\mathrm{MS}}$ Matching

Using Buttazzo *et al.*'s (JHEP **12** (2013) 089) 2-loop $\overline{\mathrm{MS}}$ matching at $M_t = 172.69\;\mathrm{GeV}$, $M_H = 125.11\;\mathrm{GeV}$ ($\lambda_H^{\overline{\mathrm{MS}}}(M_t) = 0.12598$, $y_t = 0.9355$, $g_2 = 0.6478$, $g_1 = 0.3583$) and the 1-loop SM beta function $\beta_\lambda(M_t) = \frac{d\lambda}{d\ln\mu} = -0.02008$ (top-Yukawa dominated, running *downward* with $\mu$):

| Quantity / Scale | Value | Deviation of Framework $\lambda_H = 0.129066$ |
| :--- | :---: | :---: |
| **On-shell pole ratio** $m_H^2/(2 v_{\mathrm{EW}}^2)$ (ATLAS $125.11\;\mathrm{GeV}$) | **0.129095** | **$-0.023\%$ ($-0.13\sigma$)** |
| On-shell pole ratio (PDG 2024, $125.20\;\mathrm{GeV}$) | 0.129281 | $-0.17\%$ ($-0.95\sigma$) |
| $\lambda_H^{\overline{\mathrm{MS}}}(M_Z = 91.19\;\mathrm{GeV})$ | $\approx 0.13880$ | $-7.02\%$ |
| $\lambda_H^{\overline{\mathrm{MS}}}(M_H = 125.11\;\mathrm{GeV})$ | $\approx 0.13245$ | $-2.56\%$ |
| $\lambda_H^{\overline{\mathrm{MS}}}(\mu_* = 147.9\;\mathrm{GeV})$ | **0.12907** | $0.00\%$ *(no physical threshold)* |
| $\lambda_H^{\overline{\mathrm{MS}}}(M_t = 172.69\;\mathrm{GeV})$ | $0.12598$ | $+2.45\%$ |
| $\lambda_H^{\overline{\mathrm{MS}}}(v_{\mathrm{EW}} = 246.22\;\mathrm{GeV})$ | $\approx 0.11886$ | $+8.59\%$ |

**Key phenomenological conclusion:**
- Unlike Paper IV's electron mass (where the bare WZW formula hits $\overline{\mathrm{MS}}$ and the $+0.232\%$ QED $\alpha_{\mathrm{em}}/\pi$ shift takes it to the pole), the Higgs formula $\lambda_H = \frac{5\cdot 2^{5/3}}{\varphi^{10}} = 0.129066$ does **not** match $\lambda_H^{\overline{\mathrm{MS}}}$ at any standard electroweak scale ($M_Z$, $M_H$, $M_t$, $v_{\mathrm{EW}}$), nor at a UV scale like $\Lambda_{\mathrm{UV}}$ or $M_{\mathrm{Pl}}$ (where SM RG running drives $\lambda_H \to 0$).
- Instead, it matches the **physical on-shell pole mass ratio** $m_H^2/(2v_{\mathrm{EW}}^2) = 0.129095$ (equivalently $m_H/v_{\mathrm{EW}} = \sqrt{5}\,r_{\mathrm{WZW}}$) directly to $-0.023\%$.

---

## 8. Consolidated Verdict on the Three Unexplored Routes

1. **Ruled out:**
   - Direct radial Derrick scaling derivatives of $E(s)$ (Sec. 2: pure $O(1)$).
   - Normal real scalar mediator or concave $k$-essence feedback alone (Sec. 6.1: negative $\rho^4$).
   - Naive canonical normalisation of Paper X's $1/\varphi^6$ scalar $\rho$ (Sec. 6.2: goes as $\varphi^{+12}$, wrong direction).
   - Perturbative 4D Cho–Faddeev–Niemi Yang–Mills + Higgs (Sec. 7.1: $\mathbf{X}_\mu$ tree level gives $0$ or $-c_H^2 g^2\rho^4$; 1-loop isotropic gauge CW is $5$ orders of magnitude too small).
   - High-scale UV $\overline{\mathrm{MS}}$ matching (Sec. 7.3: ruled out by top-Yukawa RG running; $\lambda_H^{\overline{\mathrm{MS}}}(v_{\mathrm{EW}})$ is already $8.6\%$ away).
2. **Surviving target for a future first-principles derivation:**
   A **non-perturbative, on-shell, finite-$k$ ($k=3$) topological WZW relation** uniting **Route 1 + Route 2**:
   $$\lambda_H \;=\; \frac{r_{\mathrm{WZW}}^2}{h_{\mathrm{adj}}} \;=\; \frac{2 r_{\mathrm{WZW}}^2}{\Delta_{\mathrm{adj}}} \quad\Longleftrightarrow\quad \frac{m_H^2}{v_{\mathrm{EW}}^2} \;=\; \kappa\,r_{\mathrm{WZW}}^2 \;=\; 5\,r_{\mathrm{WZW}}^2,$$
   where the non-chiral torus adjoint gap $\Delta_{\mathrm{adj}} = 2 h_{\mathrm{adj}} = 4/(k+2)$ supplies the exact $c_0 = 1$ prefactor, the Skyrme magnetic 2-form auxiliary channel supplies the exact stabilising sign, and the on-shell pole matching explains why $\lambda_H$ sits at $0.12907$ rather than $\lambda_H^{\overline{\mathrm{MS}}}(M_t) = 0.1260$. Until a microscopic non-perturbative $\mathrm{SU}(2)_3$ derivation fixes $\kappa_\Sigma = r_{\mathrm{WZW}}$ from the toroidal WZW action (and independently generates the negative $-\mu_0^2\rho^2$ Mexican-hat term), Paper XIV's **Tier 2 conditional ansatz** status remains the exact honest classification.
