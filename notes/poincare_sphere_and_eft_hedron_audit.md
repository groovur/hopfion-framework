# Poincaré Homology Sphere Spectral Geometry, EFT-Hedron, and $\mathbb{C}^2$ Radial-Modulus Audit

Date: 2026-12-14  
Tags: `[E]` = verified symbolic/numerical computation; `[D]` = author-defined physical identification / bridge; `[O]` = open question or caveat.

Verification scripts:
- [poincare_2I_spectral_verify.py](poincare_2I_spectral_verify.py) — exact symbolic spectra, $\eta$-invariants, APS $\rho$-invariants, Casimir energies, and $(2,3,5)$ Seifert-fiber holonomies on $2I \backslash S^3_R$.
- [c2_radial_modulus_verify.py](c2_radial_modulus_verify.py) — exact $\mathbb{C}^2$ Abelian-Higgs / Legendre inverse reduction, $\kappa_{\mathrm{GL}}$, sound speed, and Stage-1 inertia operator.
- Prior positivity check: [positivity_eft_verify.py](positivity_eft_verify.py) and [external_literature_connections.md](external_literature_connections.md) §5.

---

## 1. Audit of the External Poincaré Homology Sphere EM PDF

Source: `papers_external/The Intrinsic Geometry of Electromagnetism is the Poincaré Homology Sphere.pdf` (29 pp., ORCID `0009-0001-7225-4558`).

### 1A. Verified Exact Differential Geometry & Algebra `[E]`
All items below were independently checked symbolically in SymPy:

1. **Global, source-free, null Beltrami Maxwell field on $\mathcal{M} = 2I \backslash S^3_R \cong \Sigma(2,3,5)$ (pp. 1, 26):**
   - The left-invariant orthonormal frame $(X_1, X_2, X_3)$ on unit quaternions $S^3_R$ descends smoothly to the left quotient $2I \backslash S^3_R$ and obeys
     $$[X_a, X_b] = \frac{2}{R}\varepsilon_{abc} X_c, \qquad \nabla\cdot X_a = 0, \qquad \nabla\times X_a = -\frac{2}{R} X_a.$$
   - Setting $\mathbf{E} = A(\cos\omega t\, X_1 + \sin\omega t\, X_2)$ and $c\mathbf{B} = A(\sin\omega t\, X_1 - \cos\omega t\, X_2)$ with $\omega = 2c/R$ solves **all four vacuum Maxwell equations identically**, is everywhere nonzero and null ($\mathbf{E}\cdot\mathbf{B} = 0$, $|\mathbf{E}| = c|\mathbf{B}| = A > 0$), has spatially uniform energy density $u = \varepsilon_0 A^2$, and circulates energy at speed $c$ along closed Seifert fibers ($\mathbf{S} = -cu\,X_3$).
   - Regular Seifert fibers close at $L_\gamma = \pi R = \lambda_\gamma$ (one exact period $T_\gamma = \pi R/c$, since $-1 \in 2I$); the three exceptional Seifert fibers of multiplicities $m \in \{2, 3, 5\}$ close in fractional periods $T_\gamma/m$ with holonomy phases $(\pi, 2\pi/3, 2\pi/5)$.
   - **Scope caveat `[O]`:** This left-invariant Maxwell construction exists on *any* spherical space form $\Gamma \backslash S^3$ with $-1 \in \Gamma$ ($2T, 2O, 2D_n, 2I$). What selects $2I$ uniquely is $H_1(S^3/2I; \mathbb{Z}) = 0$ (the unique nontrivial spherical homology 3-sphere) and its Brieskorn / $-E_8$ plumbing structure (already proved in Paper XV).

2. **Volume, Molien series, and heat-kernel spectral zeta residues on $S^3_a/2I$ (pp. 5–6):**
   - $\operatorname{Vol}(S^3_a/2I) = \frac{\pi^2 a^3}{60}$.
   - Molien Poincaré series $\mathcal{H}(q) = \frac{1 + q^{30}}{(1 - q^{12})(1 - q^{20})}$ matches $\dim(V_k^{2I})$ identically for all $k \ge 0$, with $\lim_{q\to 1^-}(1-q)^2 \mathcal{H}(q) = \frac{1}{120}$.
   - Scalar Laplacian zeta residues: $\operatorname{Res}_{s=3/2} Z_{\mathcal{M}}(s) = \frac{a^3}{240}$ and $\operatorname{Res}_{s=1/2} Z_{\mathcal{M}}(s) = \frac{a}{480}$.

3. **Closed $k=+1$ FRW bounce for $w = -2/3$ fluid ($E = \beta a^2 \implies u \propto a^{-1}$) (pp. 3–4, 6–7):**
   - $\dot{a}^2 + c^2 = Aa$ with $A = \frac{160 G\beta}{\pi c^2}$, exact bounce $a(t) = \frac{c^2}{A} + \frac{A}{4}t^2$, total conformal time $\int_{-\infty}^\infty \frac{c\,dt}{a(t)} = 2\pi$, and minimum volume ratio $V_{\min}/(\frac{4\pi}{3}r_s^3) = \frac{6400}{\pi^2}$.

4. **Physical bridge to the Hopfion series `[D]`:**
   - Confined null light circulating on $\Sigma(2,3,5) = 2I\backslash S^3_R$ generates stationary, wall-free, charge-free rest mass $M = E/c^2 = 2\hbar/(Rc)$ from $T_{00} > 0$ despite vanishing local Lorentz invariants $I_1 = I_2 = 0$, directly matching Paper XIII's Hopf-fibre photon (`P13:prop:wound_vacuum`, `P13:prop:fibre_field`) and Paper XV's Brieskorn $\Sigma(2,3,5)$.
   - Dodecahedron $\leftrightarrow$ icosahedron duality on $S^3/2I$ is exact Poincaré duality between the 120-cell (120 dodecahedral fundamental domains) and the 600-cell (120 vertices $= 2I$, icosahedral vertex figures; $E_8$ folds to $\Phi_1 \oplus \varphi\,\Phi_2$).

### 1B. Non-Valid / Numerological Claims Explicitly Excluded
- **Page 2 (60-particle mass table):** Post-hoc lookup through the bijection $E(x) = E_*(1 + 1/x)$ with $E_* = 120 m_e c^2/(\alpha\pi^2)$ (injecting both $m_e$ and $\alpha$ as inputs and picking 60 bespoke expressions for $x$, including $x < -1$ outside the page-1 domain $n \ge 2$). Excluded.
- **Pages 13 & 22 (Riemann Hypothesis):** Invalid extrapolation from finite Euler factors to $\Xi(z)$ (p. 13) and restatement of known equivalences (p. 22). Excluded.
- **Page 16 ($T_{\mathrm{CMB}} = 2.7267\text{ K}$):** Dimensionless coincidence with human Kelvin units. Excluded.

*(Note: `papers_external/2013S-215C-Karmazin-Ivan.pdf` was also reviewed; it is a standard 2-page student review of Witten's 1984 1+1D non-abelian bosonization and spin-charge separation in $SU(N)_1$ WZW models.)*

---

## 2. Exact Twisted Spectral Geometry on $2I \backslash S^3_R$ ($R = 1$) `[E]`

Under $\mathrm{SO}(4) \cong (SU(2)_L \times SU(2)_R)/\mathbb{Z}_2$, folding $S^3$ on the **left** by $2I \subset SU(2)_L$ breaks $L \leftrightarrow R$ symmetry maximally. For each of the 9 irreducible representations $\rho$ of $2I$ (flat bundle $E_\rho = S^3 \times_\rho V_\rho$), let $m_\rho(k) = \dim\operatorname{Hom}_{2I}(V_\rho^*, V_k)$. Then on $2I \backslash S^3_1$:

- **Conformal scalar** ($\Delta_c = \Delta_0 + 1$, $\omega = k+1$): mult $(k+1)\,m_\rho(k)$.
- **Maxwell / Beltrami curl** ($\star d = \pm(k+2)$): Left ($-\omega$) mult $(k+3)\,m_\rho(k)$; Right ($+\omega$) mult $(k+1)\,m_\rho(k+2)$.
- **Dirac operator** (unique spin structure, $\lambda = \pm(k + \frac{3}{2})$): $+$ chirality mult $(k+2)\,m_\rho(k)$; $-$ chirality mult $(k+1)\,m_\rho(k+1)$.

Because $\chi_{V_k}(g)$ is strictly 60-periodic in $k$ for all $g \in 2I \setminus \{\pm 1\}$ ($\operatorname{lcm}(2,4,6,10) = 60$), splitting $k = 60n + r$ reduces every spectral zeta and $\eta$ function to a finite exact sum of Bernoulli polynomials $\zeta_H(-m, u) = -B_{m+1}(u)/(m+1)$ with zero truncation error (`poincare_2I_spectral_verify.py`).

### 2A. Complete Exact Table Across All 9 Irreps of $2I$ (`R = 1`) `[E]`

| Irrep $\rho$ | $\min|\not{D}|$ $(+,-)$ | $\min(\mathrm{EM})$ $(L,R)$ | $\eta_D(0)$ | APS $\rho_D$ | $\eta_{\mathrm{EM}}(0)$ | $E_{\mathrm{Cas}}^{\mathrm{scal}}$ | $E_{\mathrm{Cas}}^{\mathrm{EM}}$ | $E_{\mathrm{Cas}}^{\mathrm{Weyl}}$ |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| $\mathbf{1}$ (bos) | $1.5\,(2,0)$ | $2\,(3,0)$ | $+\frac{1079}{720}$ | $0$ | $-\frac{361}{180}$ | $-\frac{43553}{43200}\;(-1.0082)$ | $-\frac{349}{675}\;(-0.5170)$ | $+\frac{567443}{345600}\;(+1.6419)$ |
| $\mathbf{2}$ (spin) | $1.5\,(0,1)$ | $3\,(4,0)$ | $+\frac{73}{72}$ | $-\frac{119}{60}$ | $-\frac{92}{45}$ | $-\frac{3421}{2700}\;(-1.2670)$ | $-\frac{16403}{10800}\;(-1.5188)$ | $+\frac{394163}{172800}\;(+2.2810)$ |
| $\mathbf{3}$ (bos) | $2.5\,(0,2)$ | $2\,(0,1)$ | $+\frac{9}{16}$ | $-\frac{59}{15}$ | $-\frac{23}{20}$ | $-\frac{4891}{4800}\;(-1.0190)$ | $-\frac{221}{150}\;(-1.4733)$ | $+\frac{72881}{38400}\;(+1.8979)$ |
| $\mathbf{4'}$ (spin) | $3.5\,(0,3)$ | $3\,(0,2)$ | $+\frac{29}{180}$ | $-\frac{35}{6}$ | $-\frac{16}{45}$ | $-\frac{661}{1350}\;(-0.4896)$ | $-\frac{4403}{5400}\;(-0.8154)$ | $+\frac{81203}{86400}\;(+0.9398)$ |
| $\mathbf{5}$ (bos) | $4.5\,(0,4)$ | $4\,(0,3)$ | $-\frac{25}{144}$ | $-\frac{23}{3}$ | $+\frac{11}{36}$ | $+\frac{1039}{8640}\;(+0.1203)$ | $+\frac{19}{270}\;(+0.0704)$ | $-\frac{13549}{69120}\;(-0.1960)$ |
| $\mathbf{6}$ (spin) | $5.5\,(0,5)$ | $5\,(0,4)$ | $-\frac{17}{40}$ | $-\frac{113}{12}$ | $+\frac{4}{5}$ | $+\frac{193}{300}\;(+0.6433)$ | $+\frac{1039}{1200}\;(+0.8658)$ | $-\frac{22639}{19200}\;(-1.1791)$ |
| $\mathbf{4}$ (bos) | $6.5\,(0,6)$ | $6\,(0,5)$ | $-\frac{61}{180}$ | $-\frac{19}{3}$ | $+\frac{29}{45}$ | $+\frac{6187}{10800}\;(+0.5729)$ | $+\frac{1093}{1350}\;(+0.8096)$ | $-\frac{91597}{86400}\;(-1.0602)$ |
| $\mathbf{3'}$ (bos) | $6.5\,(0,6)$ | $6\,(0,5)$ | $-\frac{19}{80}$ | $-\frac{71}{15}$ | $+\frac{9}{20}$ | $+\frac{1829}{4800}\;(+0.3810)$ | $+\frac{79}{150}\;(+0.5267)$ | $-\frac{26959}{38400}\;(-0.7021)$ |
| $\mathbf{2'}$ (spin) | $7.5\,(0,7)$ | $7\,(0,6)$ | $-\frac{67}{360}$ | $-\frac{191}{60}$ | $+\frac{16}{45}$ | $+\frac{899}{2700}\;(+0.3330)$ | $+\frac{5197}{10800}\;(+0.4812)$ | $-\frac{106957}{172800}\;(-0.6190)$ |

**Exact regular-representation sum-rule checks (all verified to exact identity):**
$$\sum_\rho d_\rho E_{\mathrm{Cas}}^{\mathrm{scal}}(\rho) = \frac{1}{240}, \qquad \sum_\rho d_\rho E_{\mathrm{Cas}}^{\mathrm{EM}}(\rho) = \frac{11}{120}, \qquad \sum_\rho d_\rho E_{\mathrm{Cas}}^{\mathrm{Weyl}}(\rho) = \frac{17}{960}, \qquad \sum_\rho d_\rho \eta_D(\rho) = \sum_\rho d_\rho \eta_{\mathrm{EM}}(\rho) = 0,$$
matching the exact Ford (1975, 1976) $S^3$ Casimir energies.

### 2B. Five Structural Theorems Emerging from Table 2A `[E]`

1. **Exact Rationality Across All 9 Irreps:** Every $\sqrt{5}$ term from $\mathbb{Q}(\sqrt{5})$ cancels identically out of all five spectral invariants ($\eta_D, \eta_{\mathrm{EM}}, E_{\mathrm{scal}}, E_{\mathrm{EM}}, E_{\mathrm{Weyl}}$) even for the Galois-conjugate pairs $(\mathbf{2}, \mathbf{2'})$ and $(\mathbf{3}, \mathbf{3'})$.
2. **Maximal IR Chirality + Exact UV Chiral Casimir Balance:**
   - In the trivial bundle $\mathbf{1}$, every Maxwell mode below $\omega R = 32$ is **100% purely one-handed** ($L2(3)$, $R12(11)$, $L14(15)$, $R20(19)$, $L22(23)$, $R24(23)$, $L26(27)$, $R30(29)$ — only at $\omega R = 32$ do both helicities coexist!). The Dirac ground state is an unpaired $+3/(2R)$ doublet with no opposite-chirality partner until $-25/(2R)$ ($8.33\times$ gap).
   - Across the 4 spinorial irreps $(\mathbf{2}, \mathbf{4'}, \mathbf{6}, \mathbf{2'})$, the Dirac ground states form the exact purely negative-chirality arithmetic progression $\lambda_{\min} R = -\frac{3}{2}(1),\; -\frac{7}{2}(3),\; -\frac{11}{2}(5),\; -\frac{15}{2}(7)$.
   - **Yet in the UV-summed zeta-regularised vacuum energy, Left and Right balance identically:**
     $$E_{\mathrm{Cas}}^{\mathrm{EM}}(L; \rho) = E_{\mathrm{Cas}}^{\mathrm{EM}}(R; \rho), \qquad E_{\mathrm{Cas}}^{\mathrm{Weyl}}(+; \rho) = E_{\mathrm{Cas}}^{\mathrm{Weyl}}(-; \rho) \qquad \forall \rho \in \widehat{2I}.$$
     (Equivalently, $\eta_{\mathrm{EM}}(-1; \rho) = \eta_D(-1; \rho) = 0$ identically, even though $\eta(0; \rho) \neq 0$!)
   - **Finite smooth UV cutoff $\Lambda$ (`[E]`):** Because local curvature invariants on $2I\backslash S^3$ are parity-even, all UV divergences ($\Lambda^4, \Lambda^2, \ln\Lambda$) cancel identically between Left and Right, and the $\Lambda^0$ term vanishes by $\eta_{\mathrm{EM}}(-1) = 0$. The leading nonzero chiral vacuum-energy imbalance under $e^{-\omega/\Lambda}$ is therefore strictly finite, positive, and UV-suppressed:
     $$\Delta E_{\mathrm{chiral}}^{\mathrm{EM}}(\Lambda) = \frac{1}{2}\sum_{\omega\ge 2}(d_L - d_R)\,\omega\,e^{-\omega/\Lambda} = \frac{1}{2}\eta_{\mathrm{EM}}(-2;\mathbf{1})\,\frac{1}{\Lambda R^2} + \mathcal{O}(\Lambda^{-2}) = \frac{17731}{2700}\,\frac{1}{\Lambda R^2} + \mathcal{O}(\Lambda^{-2}),$$
     peaking at $\mathcal{O}(1/R)$ near $\Lambda R \sim 4$ and vanishing as $O(1/\Lambda)$ in the continuum UV limit.
3. **Affine $\hat{E}_8$ Spectral Polarity Theorem:** All five invariants flip sign across the **exact same single cut** of the affine $\hat{E}_8$ McKay diagram between nodes $\mathbf{4'}$ and $\mathbf{5}$:
   - **Self-binding EM / repulsive fermion arm** $\{\mathbf{1}, \mathbf{2}, \mathbf{3}, \mathbf{4'}\}$: $\eta_D > 0$, $\eta_{\mathrm{EM}} < 0$, $E_{\mathrm{scal}} < 0$, $E_{\mathrm{EM}} < 0$, $E_{\mathrm{Weyl}} > 0$.
   - **Repulsive EM / attractive fermion branch** $\{\mathbf{5}, \mathbf{6}, \mathbf{4}, \mathbf{3'}, \mathbf{2'}\}$: exact opposite signs on all five.
4. **Exact APS Chern–Simons Reproduction:** For the two irreducible flat $SU(2)$ connections $\mathbf{2}$ and $\mathbf{2'}$ on $\Sigma(2,3,5)$,
   $$\frac{1}{2}\rho_D(\mathbf{2}) = -\frac{119}{120} \equiv +\frac{1}{120}\pmod{1}, \qquad \frac{1}{2}\rho_D(\mathbf{2'}) = -\frac{191}{120} \equiv +\frac{49}{120}\pmod{1},$$
   independently reproducing the exact Fintushel–Stern / Kirk–Klassen Chern–Simons invariants of the Poincaré homology sphere.
5. **Exceptional Seifert Fibers $(2, 3, 5)$:** For the fundamental spinor $\mathbf{2}$, the shorter fiber length $L_m = \pi R/m$ and fractional holonomy $\alpha_m = 1/(2m)$ cancel identically, making the lowest KK frequency **universal** ($\omega_{\min} = 1/R$) on all fibers ($m = 1, 2, 3, 5$), while the 1D fermionic Casimir energies split in sign and magnitude:
   $$E_{1\mathrm{D}}^{\mathrm{ferm}}(\mathbf{2};\, m=2,3,5) = \left(-\frac{1}{12},\; +\frac{1}{6},\; +\frac{23}{30}\right)\frac{1}{R}.$$

### 2C. Exact Twisted Spectral Geometry on $2T \backslash S^3_R$ (Trefoil / $\hat{E}_6$ Quark Sector) `[E]`

Repeating the exact 12-periodic Bernoulli/Hurwitz computation for all 7 irreps of the binary tetrahedral group $2T$ (order 24, abelianization $\mathbb{Z}_3$, McKay $\leftrightarrow \hat{E}_6$; verified in `proof/layer23.py`):
- **Exact $\mathbb{Z}_3$ colour-triality degeneracy:** The complex-conjugate pairs $(\mathbf{1'}, \mathbf{1''})$ and $(\mathbf{2'}, \mathbf{2''})$ have identical spectra, $\eta$-invariants, and Casimir energies.
- **Chiral photon helicity split at $\omega R = 3$:** In the spinorial sectors, the singlet $\mathbf{2}$ has purely **Left-handed** ground-state photons $L3(4)$ with attractive $E_{\mathrm{Cas}}^{\mathrm{EM}} < 0$ ($-371/2160$) and repulsive $E_{\mathrm{Cas}}^{\mathrm{Weyl}} > 0$, whereas its $\mathbb{Z}_3$-triality partners $(\mathbf{2'}, \mathbf{2''})$ have purely **Right-handed** ground-state photons $R3(2)$ at the exact same frequency $\omega R = 3$ with repulsive $E_{\mathrm{Cas}}^{\mathrm{EM}} > 0$ ($+109/2160$) and attractive $E_{\mathrm{Cas}}^{\mathrm{Weyl}} < 0$.
- **Exact UV chiral balance & Chern–Simons invariants:** $E_L = E_R$ and $E_+ = E_-$ identically across all 7 irreps; exact $S^3$ sum rules hold; and the APS $\rho$-invariants independently reproduce $\mathrm{CS}(2T\backslash S^3, \mathbf{2}) \equiv \frac{1}{24}$ and $\mathrm{CS}(2T\backslash S^3, \mathbf{2'}) \equiv \frac{17}{24} \pmod{1}$.

### 2D. Honest Assessment for Lepton Masses `[O]`
Raw linear/polynomial spectral ratios on a fixed-radius $2I \backslash S^3_R$ are $\mathcal{O}(1\text{--}10)$ and do **not** directly generate the exponential lepton hierarchy $m_\mu/m_e \approx 206.8$, $m_\tau/m_e \approx 3477.2$. Those exponential hierarchies belong to topological action / Chern–Simons / WZW / Koide mechanisms, whereas $2I \backslash S^3$ contributes intrinsic chirality, confined-light rest mass, exact Chern–Simons phases ($1/120, 49/120$), and the $\hat{E}_8$ Casimir polarity split.

---

## 3. Positive Geometry / Amplituhedron Additions Beyond `external_literature_connections.md` §5

1. **Galashin–Lam (`arXiv:2012.09745`) label mismatch confirmed `[E]`:** The top-dimensional open positroid variety $\Pi^\circ_{k,n} \subset \operatorname{Gr}(k,n)$ corresponds to the torus link $T(k, n-k)$ (Hodge polynomial $= \mathcal{C}_{k,n-k}(q,t)$). Thus Grassmannian cluster types map $\operatorname{Gr}(2,5)=A_2 \leftrightarrow T(2,3)$, $\operatorname{Gr}(3,6)=D_4 \leftrightarrow T(3,3)$, $\operatorname{Gr}(3,7)=E_6 \leftrightarrow T(3,4)$, $\operatorname{Gr}(3,8)=E_8 \leftrightarrow T(3,5)$ — distinct from the Kleinian McKay/Brieskorn map ($E_6 \leftrightarrow T(2,3)$, $E_8 \leftrightarrow \Sigma(2,3,5)$).
2. **Non-crystallographic $H_3, H_4$ generalized associahedra (`|H_4| = 14400 = 120^2`):** Missed in §5; under $E_8 \to H_4$ folding of cluster algebras / Zamolodchikov $Y$-systems, the $Y$-system fixed points are algebraically $\varphi$ and $\varphi^2$, aligning directly with the $2I$/600-cell sector.
3. **EFT-hedron $J=0$ vs. $J=1$ UV-completion decomposition `[E]`:** In the $O(3)/O(2)$ Goldstone EFT $\mathcal{L}_4 = c_1 X^2 + c_2 Y$, pure FN ($c_1 = -c_2 = -\lambda/2$) lies on the forward boundary $c_1 + c_2 = 0$ saturated by pure spin-1 vector/2-form exchange ($J=1$). Adding density feedback ($\beta > 0$) adds $\Delta c_1 = +\mu\beta > 0$, the exact signature of spin-0 singlet scalar exchange ($J=0$). Thus $(c_1+c_2)/c_2 = 2\mu\beta^*/\lambda = 0.1070$ ($c_1/c_2 = -0.8930$) measures the relative $J=0$ to $J=1$ UV exchange weight. (The next feedback term $-\mu\beta^2 X^3$ is a 6-field $3\to 3$ vertex and does not enter tree-level $2\to 2$ at $O(p^6)$.)

---

## 4. Microscopic $\mathbb{C}^2$ Radial-Modulus Reduction & Unblocking 1-Loop Stage 1 `[E]`

Consider a $\mathbb{C}^2$ condensate spinor $\psi = \rho(x) z(x)$ ($|z|^2 = 1$, $n = z^\dagger \vec\sigma z$, $A_\mu = -i z^\dagger \partial_\mu z$) minimally coupled to a $U(1)$ Hopf gauge field $B_\mu$ in mostly-minus signature $(+,-,-,-)$:
$$\mathcal{L}_{\mathbb{C}^2} = |(\partial_\mu - i B_\mu)\psi|^2 - V(\rho) - \frac{1}{4 e^2} F_{\mu\nu}(B)^2 = (\partial_\mu\rho)^2 + \rho^2\!\left[\frac{1}{4} X + (B_\mu - A_\mu)^2\right] - V(\rho) - \frac{1}{4 e^2} F_{\mu\nu}(B)^2.$$
Using the verified Hopf identities $|dz|^2 = \frac{1}{4}|dn|^2 + A^2$ and $F_{\mu\nu}(A) = \frac{1}{2} H_{\mu\nu} = \frac{1}{2} n\cdot(\partial_\mu n \times \partial_\nu n)$ (`c2_radial_modulus_verify.py`):

1. **Exact All-Orders Legendre Inverse of Density Feedback `[E]`:**
   In the Thomas–Fermi limit (dropping $(\nabla\rho)^2$), setting $B_\mu = A_\mu + \mathcal{O}(\partial^3)$ yields $\mathcal{L}_4^{(V)} = -\frac{1}{16 e^2} H_{\mu\nu} H^{\mu\nu}$ ($\lambda = \frac{1}{8e^2}$), while eliminating $\rho$ in the quadratic radial spring potential $V_{\mathrm{exact}}(\rho) = \frac{1}{4\beta}(\rho - \rho_0)^2$ gives **identically to all orders in $g^2 = |\nabla n|^2$**:
   $$\rho^*(x) = \frac{\rho_0}{1 + \beta |\nabla n|^2}, \qquad E_{\min}[n] = \int \frac{\mu |\nabla n|^2}{1 + \beta |\nabla n|^2}\, d^3x \qquad \left(\mu \equiv \frac{\rho_0^2}{4}\right).$$
   A standard analytic Mexican hat $V_{\mathrm{MH}}(\rho) = \frac{\kappa}{2}(\rho^2 - \rho_0^2)^2$ matches identically through $O(g^4)$ (the full $2\to 2$ $O(p^4)$ EFT-hedron) with $\beta = \frac{1}{8\kappa\rho_0^2}$, i.e. $M_H^2 = 2\kappa\rho_0^2 = \frac{1}{4\beta}$ (in canonical normalisation $h = \sqrt{2}(\rho - \rho_0)$), while depleting to $\rho = 0$ at $\beta g^2 = 1/2$ unless smoothed by $(\nabla\rho)^2$.

2. **Type-II Ginzburg–Landau Parameter $\kappa_{\mathrm{GL}}$ at $\tilde\beta^*$ `[E]`:**
   With radial Higgs mass $M_H^2 = 2\kappa\rho_0^2 = \frac{1}{4\beta}$ ($M_H = \frac{1}{2\sqrt{\beta}} = 0.588$ at $\beta^* = 0.7224$) and Meissner vector mass $M_V^2 = 2 e^2 \rho_0^2 = \frac{\mu}{\lambda}$ ($M_V = 0.2775$), the scale-invariant coupling ratio is unchanged:
   $$\frac{c_1 + c_2}{2 c_2} = \frac{\mu\beta}{\lambda} = \frac{1}{4\kappa_{\mathrm{GL}}^2} \implies \kappa_{\mathrm{GL}} = \frac{M_H}{M_V} = \frac{1}{2}\sqrt{\frac{\lambda}{\mu\beta^*}} = \begin{cases} \mathbf{2.162} & (\varepsilon = 0,\; \beta^* = 0.694425), \\ \mathbf{2.176} & (\varepsilon = \varepsilon^*,\; \beta^* = 0.6855). \end{cases}$$
   Because the relativistic Abelian–Higgs Bogomolny (critical Type-I/Type-II) boundary is $\kappa_{\mathrm{GL}} = M_H / M_V = 1$ (equivalently, Tinkham's condensed-matter parameter $\kappa_{\mathrm{GL}}^{\mathrm{Tinkham}} = \lambda_L / \xi_{\mathrm{GL}} = M_H / (\sqrt{2}\, M_V) = 1.529 > 1/\sqrt{2} \approx 0.707$), $M_H/M_V = 2.162 > 1$ sits firmly in the **Type-II superconductor** regime (repulsive vortex cores, consistent with the smooth $Q=1$ soliton core and clean $(+1,-1)$ link unlinking). Note also that $M_H/M_V \approx 2.16$ is $\mathcal{O}(1)$ — the radial modulus is only $\sim 2.2\times$ heavier than the Hopf-gauge mode, not infinitely decoupled.

3. **Sound Speed Pathology of Static $P(X)$ vs. Smooth $\mathbb{C}^2$ Completion `[E]`:**
   For $P(X) = \frac{\mu X}{1 - \beta X}$,
   $$c_s^2(X) = \frac{1 - \beta X}{1 + 3\beta X}.$$
   Timelike waves ($X = +\dot{n}^2 > 0$) are strictly subluminal ($0 < c_s^2 < 1$ for $\beta\dot{n}^2 < 1$), whereas on static soliton cores ($X = -g^2 < 0$), $c_s^2 = (1+\beta g^2)/(1-3\beta g^2)$ has a pole and longitudinal stiffness flips sign at $\beta g^2 = 1/3$ (explaining the anisotropic gradient-sharpening sheets seen in 3D runs whenever $\max(\beta g^2) > 1/3$). In the dynamical $\mathbb{C}^2$ completion with $(\nabla\rho)^2$, this pathology is absent because $\rho(x)$ is resolved dynamically at healing length $\xi_H = 1/M_H$.

4. **Converged Dynamical $\mathbb{C}^2$ Abelian–Higgs Soliton Test (`papers/src_paper1/two_tube_axi_c2_radial.py`, $N = 64 \to 128$, $a = 5.0$) `[E]`:**
   Restoring the dynamical radial gradient term $c_{\mathrm{grad}}(\nabla\rho)^2 = 4\mu c_{\mathrm{grad}}|\nabla u|^2$ ($u = \rho/\rho_0$) and minimizing jointly over $(m(r,z), u(r,z))$ passed Gate G0 ($c_{\mathrm{grad}} = 0$ spring matches algebraic solver to $6\times 10^{-6}$), Gate G1 (FD gradient `rel = 5.2e-9 .. 5.9e-9`), and Gate G2 (Derrick virial `rel = 3.7e-10 .. 3.9e-10`):

   | Model ($N=128$, $a=5.0$, $Q=0.9994$) | $\beta$ ($\tilde\beta$) | $\kappa_{\mathrm{GL}}$ | $E$ ($E_{\mathrm{grad},\rho}$) | $V_{\mathrm{tot}}$ | $J_4/J_{2a}$ (vs LSC) | $u_{\min} = \rho_{\min}/\rho_0$ | $D$ |
   |---|---:|---:|---:|---:|---:|---:|---:|
   | Algebraic $P(X)$ baseline ($c_{\mathrm{grad}}=0$) | $0.6944\;(0.03870)$ | $2.162$ | $2932.59\;(0)$ | $1.61814$ | $0.22550\;(-0.75\%)$ | $0.473$ (alg.) | $-9\times 10^{-4}$ |
   | Dynamical spring ($c_{\mathrm{grad}}=1$) | $0.6944\;(0.03870)$ | $2.162$ | $2972.13\;(30.18)$ | $1.69595$ | $0.21916\;(-3.55\%)$ | $0.5859$ | $-3.5\times 10^{-4}$ |
   | Dynamical Mexican hat ($c_{\mathrm{grad}}=1$) | $0.6944\;(0.03870)$ | $2.162$ | $2936.81\;(53.72)$ | $1.62830$ | $0.22091\;(-2.77\%)$ | $0.4444$ | $-2.4\times 10^{-4}$ |
   | Dynamical spring ($V_{\mathrm{tot}}=\varphi$ root) | $0.9803\;(0.05463)$ | $1.820$ | $2928.78\;(41.63)$ | $1.61910$ | $0.21604\;(-4.92\%)$ | $0.5270$ | $-4.9\times 10^{-4}$ |
   | **Dynamical Mexican hat ($V_{\mathrm{tot}}=\varphi$ root)** | **$0.7224\;(0.04025)$** | **$2.120$** | **$2931.04\;(55.61)$** | **$1.61795$** | **$0.22063\;(-2.90\%)$** | **$0.4399$** | **$-1.5\times 10^{-3}$** |

   - **Key takeaway:** In the standard analytic quartic Mexican-hat $\mathbb{C}^2$ model, radial gradient stiffening ($+4.8\%$ on $V$) and softer quartic core depletion ($-4.2\%$ on $V$) cancel almost completely: $V_{\mathrm{tot}} = \varphi$ is restored at $\kappa_{\mathrm{GL}}^* = \mathbf{2.120}$ (only $-1.95\%$ from $2.162$) and $E = 2931.04$ (within $-0.05\%$ of the algebraic soliton), while $u_{\min} = 0.440 > 0$ stays strictly positive everywhere — **completely eliminating both Mexican-hat core melting ($\beta g^2 > 1/2$) and the rational $P(X)$ anisotropic gradient-sheet instability ($\beta g^2 > 1/3$)** because the director kinetic matrix $\mu u^2 g^2$ is strictly elliptic everywhere.

5. **Direct Unblock for Stage 1 of the $N=256$ 1-Loop Determinant `[E/O]`:**
   At $\dot{n} = 0$, the covariant $P(X) = \frac{\mu X}{1-\beta X}$ completion and the $\mathbb{C}^2$ radial-modulus kinetic term $\frac{(\rho^*)^2}{4}|\dot{n}|^2$ yield the **exact same strictly positive-definite** $2\times 2$ local director inertia operator (and $\delta\rho$ decouples from $\dot{n}$ at $\dot{n} = 0$):
   $$M(x) = \left[2(1 - n_3^2)^2 + \frac{2\mu}{(1 + \beta g^2)^2}\right] I_2 + 2\lambda \sum_{i=1}^3 (n \times \partial_i n)(n \times \partial_i n)^T \;\succ\; 0.$$
   - **Caveats for Stage 1–3 `[O]`:** (i) Fix the analytic $m=1$ zero-mode trial vectors (`x_trans`, `x_tilt`) and project out the discretized negative zero modes (`m0_odd`, `m1_I`) before taking $\sqrt{M^{-1}H}$ or $\log\det$; (ii) vary stretched-grid scale $a$ independently of $N$ (or include a small $A_5$ Yukawa mass) to decouple IR box size from UV spacing; (iii) because $M_H \approx 2.16 M_V$ is finite, modes with $\omega \gtrsim M_H = 1/(2\sqrt{\beta}) \approx 0.588$ physically activate $\delta\rho$, providing a natural EFT cutoff $\Lambda_{\mathrm{UV}} \sim M_H$ for Stage 3's counterterm subtraction.

---

## 5. Formalized Derivation-Graph Nodes (`proof/layer23.py`, 9 `PROVEN` Nodes) `[E]`

All candidate items below — together with the downstream spinning-Hopfion, two-condensate $H_{\mathrm{rel}}$, $V^* = \varphi$ frontier, and $E_8$ two-600-cell Galois-chirality theorems — have now been formalized and machine-verified (`0 FAIL`) as **Layer 23** (`proof/layer23.py`, 10 `DERIVED/PROVEN` nodes):
1. `poincare_2I_beltrami_null_maxwell_and_seifert_fibers` & `poincare_2I_twisted_chiral_spectra_eta_cs_and_e8_casimir` & `trefoil_2T_twisted_chiral_spectra_triality_and_cs` (Beltrami confined light, exact $\mathbb{Q}$ $\eta$-invariants, Casimir polarity, UV chiral balance, and APS Chern–Simons invariants on $2I\backslash S^3$ and $2T\backslash S^3$).
2. `c2_radial_modulus_legendre_eft_hedron_and_gl_type2` (exact all-orders Legendre transform, EFT-hedron interior lift $c_1 + c_2 = +\mu\beta > 0$, $M_H^2 = 1/(4\beta)$, Type-II $\kappa_{\mathrm{GL}} = M_H/M_V = 2.162$, and Stage-1 inertia $M(x) \succ 0$).
3. `goldstone_wilczek_su2R_independent_gauge_5form`, `gauged_c2_abelian_higgs_collapse_vs_proca_survival_and_rg`, and `two_condensate_su2R_goldstones_and_smooth_hopf_connection` (exact $H_{\mathrm{rel}} = h_A h_B^{-1}$ zero-$B_\mu$-mixing realization of $S_{\mathrm{top}} = 3\Gamma_{\mathrm{WZ}}[H_{\mathrm{rel}}]$, Abelian–Higgs collapse vs. Proca survival for $M_V \gtrsim 2.2$, and 4D RG negative).
4. `isospinning_hopfion_null_orthogonality_poynting_and_derrick` (exact $\mathbf{E}\cdot\mathbf{H} \equiv 0$, Poynting $L_z^{\mathrm{EM}} = \omega I_E$, spinning Derrick virial, and $N=128$ $g_{J_4} = 1.007$; see `notes/two_tube_swap_solver.md` `(yy)`).
5. `vstar_entanglement_6th_face_maxent_and_spectral_action_frontier` (exact 6th $k=3$ uniqueness face $S_{\mathrm{EE}}(3) = \mu^*\ln\varphi$, Path B MaxEnt KL lock $V = d_1 = \varphi$, Path A Connes–Chamseddine $a_4$ Type-II bracket $[2.000, 2.309]$, and $N=256$ MH root $\ell_{\mathrm{fb}}/\ell_4 = 0.2002 \approx 1/5$; see `notes/Vstar_unification.md` & `notes/two_tube_swap_solver.md` `(zz)`).

*(For the subsequent 3D $Q_H = 3$ dynamical $\mathbb{C}^2$ Mexican-hat rescue of `Q3_ring`, QGP ambient density feedback `-46.3%` mass / `+82%` radius, and attractive $R_z(\pi)$ lobe-to-lobe binding `-4.6%..-5.3%`, see `notes/two_tube_swap_solver.md` entries `(aaa)`–`(bbb)`.)*

---

## 6. Dynamical Gauged $\mathbb{C}^2$ Stability (Abelian–Higgs Collapse vs. Heavy Proca Survival) & Open #3/#5 Chiral $\mathrm{SU}(2)_R$ Bridge (2026-12-14) `[E/O]`

### 6A. Full Dynamical Gauged $\mathbb{C}^2$ Test (`papers/src_paper1/two_tube_axi_c2_gauged.py`, $N = 64$, $a = 5.0$, $\beta = 0.72235$) `[E]`
Promoting both the radial modulus $u = \rho/\rho_0$ and the gauge-invariant supercurrent $\mathbf{C} = \mathbf{B} - \mathbf{A}$ (zero Dirac strings; Gates G1 `rel = 1.58e-11`, G2 Derrick `rel = 1.16e-10`) to dynamical fields reveals a sharp dichotomy:

1. **Single-$U(1)$ Abelian–Higgs (`4 mu alpha_B u^2 |C|^2`) — TOTAL DERRICK COLLAPSE AT ALL $\alpha_B \in [1, 256]$:**
   - At canonical $\alpha_B = 1$ ($M_V = 0.278$, $\lambda_L = 3.60 \approx R_{\mathrm{core}}$), even with $(m, u)$ frozen, $\mathbf{B}$ screens $97.8\%$ of $\lambda J_4$.
   - Under joint relaxation of $(m, u, \mathbf{C})$, even at $\alpha_B = 256$ ($M_V = 4.44$, $16\times$ stiffer), the soliton drives $u_{\min} \to 0$ (`-0.035`) on the vortex core, extinguishing the $u^2 |\mathbf{C}|^2$ Meissner mass, screening $99.1\%$ of $\lambda J_4$ (`1610 -> 14`), and collapsing via Derrick scaling (`E: 2927 -> 662`, `D = +65.5`). This independently confirms Ward (2002) / Jaykka–Hietarinta–Salo (2008) on the framework functional.
   - **4D RG / Coleman–Weinberg check (`[E]`):** In 4D $\mathbb{C}^2$ scalar QED, CW radiative breaking gives deep Type-I ($\kappa_{\mathrm{GL}} \ll 1$, not $2.12$), and the 1-loop ratio flow $16\pi^2 \frac{d(\kappa/e^2)}{dt} = e^2(12x^2 - \frac{40}{3}x + 12)$ has discriminant $-398.2 < 0$ (no 4D fixed point; Halperin–Lubensky–Ma 1974).

2. **Constant-Mass Proca / Non-Vanishing Core-Mass Vector (`4 mu alpha_B |C|^2`, no $u^2$ factor) — METASTABLE GAUGED SOLITON SURVIVES FOR $M_V \gtrsim 2.2$:**
   - $\alpha_B = 256$ ($M_V = 4.44$): $E = 2891.25$, $R_{\mathrm{core}} = 3.649$, $u_{\min} = 0.4228 > 0$, $V = 1.6725$, $\lambda J_{4,B} = 1588.5$, $D = -7.67\times 10^{-4}$, $Q = 0.9975$ (clean converged equilibrium!).
   - $\alpha_B = 64$ ($M_V = 2.22$): $E = 2773.86$, $R_{\mathrm{core}} = 3.205$, $u_{\min} = 0.3725 > 0$, $V = 1.9168$, $\lambda J_{4,B} = 1508.1$, $D = +5.40\times 10^{-3}$, $Q = 0.9974$ (clean converged equilibrium!).
   - Collapse threshold lies between $M_V = 1.11$ ($\alpha_B = 16$, $D = +1.59$, barrier lost) and $M_V = 2.22$ ($\alpha_B = 64$).
   - **Implication for Task 3 (1-loop determinant):** Because this Proca + Mexican-hat $\mathbb{C}^2$ soliton is **purely 2-derivative** (zero 4-derivative Skyrme term, zero $P(X)$ denominator, flat principal symbol $c_{\mathrm{eff}} \equiv 1$), it eliminates the quartic $\Lambda^4$ acoustic-metric UV divergence found in Stage 2 (`two_tube_swap_solver.md` `(vv)`), making it the right background for a renormalizable 1-loop mass-shift calculation.

### 6B. Open #3 & #5 — Exact Goldstone–Wilczek 5-Form Resolution via Independent Transverse Gauge Field + $\mathrm{SU}(2)_R$ `[E/O]`
Direct 5-form tests on $M_5 = D^2_{r,\chi} \times B^3_{t,z,\tau}$ establish:
- **Locked pullback $A = A[U]$ (both left $U = h_L U_0$ and right $U = U_0 h_R$):** $F[U]\wedge\operatorname{tr}(L_U^3) \equiv 0$ (exact $\Omega^5(S^3)=0$ no-go).
- **Independent transverse gauge field $B_\mu = A_\mu[U_0] + C_\mu$ coupled to single $\mathrm{SU}(2)$ field $U = U_0(r,\chi)\,h_R(t,z)$ (unbroken $\mathrm{SU}(2)_R$ right-isometry of $2I\backslash S^3$ from Layer 23!):**
  $$F(B)\wedge\operatorname{tr}(L_U^3) \;=\; F(B)\wedge\operatorname{tr}(h_R^{-1} dh_R)^3 \qquad (\text{exact ratio } +1.000000000),$$
  and because $C_\mu \to 0$ at $r \to \infty$, Stokes' theorem guarantees **exact quantized transverse flux** $\int_{D^2_\perp} F(B) = \oint_{\partial D^2_\perp} A[U_0] = 2\pi Q_H$ for every finite $M_V \gtrsim 2.2$ — yielding $S_{\mathrm{top}} = N_f q Q_H \Gamma_{\mathrm{WZ}}[h_R] = 3\Gamma_{\mathrm{WZ}}[h_R]$ with **zero** extra target manifold beyond the single $\mathbb{C}^2$ spinor matrix $U \in \mathrm{SU}(2)$ and the dynamical Proca/Hopf gauge field $B_\mu$! (What remains open `[O]`: showing dynamically why the worldsheet fluctuations $h_R(t,z)$ decouple from $B_\mu$ at low energy, i.e., why the $\mathrm{SU}(2)_R$ mode is not fully Higgsed by $B_\mu$.)

---

## 7. Two-Condensate Goldstone Theorem, Multi-Sector 1-Loop Casimir & Open-Problem Impact Audit (2026-12-14) `[E/O]`

1. **Two-Condensate $(\psi_A, \psi_B)$ Goldstones & Smooth-$\mathbf{A}_{\mathrm{Hopf}}$ Constraint (`proof/layer23.py` Node 7) `[E]`:**
   - Gauging diagonal $U(1)_B$ on $(\psi_A, \psi_B) \in \mathbb{C}^2 \times \mathbb{C}^2$ gives phase mass eigenvalues $\{0, \rho_A^2 + v_B^2\}$, leaving **5 exact massless Goldstones** $(S^3_A \times S^3_B)/U(1)_B \cong S^2_{\mathrm{Hopf}} \times \mathrm{SU}(2)_{\mathrm{chiral}}$ (with $64/65 = 98.46\%$ of $\psi_A$'s $\mathrm{SU}(2)_R$ fibre phase un-Higgsed at $\alpha_B = 64$).
   - **Honest constraint:** Because $\mathbf{A}_{\mathrm{Hopf}}$ for the $Q_H=1$ stereographic Hopfion is globally smooth and $L^2$-finite ($\int |\mathbf{A}_{\mathrm{Hopf}}|^2 d^3x = 4\pi^2$, $\int |\nabla\times\mathbf{A}_{\mathrm{Hopf}}|^2 d^3x = 8\pi^2$), an unwound second Higgs $\psi_B$ ($\mathbf{A}_B = 0$) allows smooth $\mathbf{B}=0$ Derrick collapse. Dynamical core survival without an external Proca mass requires either relative-connection locking $(u_A^2 + \alpha_B u_B^2)|\mathbf{B}-\mathbf{A}|^2$ (converged 4-field soliton at $\alpha_B=64$ with unmelted $u_{B,\min}=0.9996$) or composite $A_\mu[m]$ in the IR.
2. **Multi-Sector 1-Loop Casimir (`papers/src_paper1/two_tube_axi_c2_full_oneloop.py`, $N=32\to 40$, Gates F1–F4 passed) `[E]`:**
   - Exact Landau-gauge UV-finite 3rd+ Born Casimir energy (`sub2`, $\hbar=1$) across all 4 sectors converges cleanly to:
     $\Delta E_{\mathrm{rad}} = -0.0029$, $\Delta E_{\mathbb{C}^2\,\mathrm{spinor}} \approx -0.43$ (IR-stable across $m_{\mathrm{IR}} \in [0.10, 0.50]$), $\Delta E_{\mathrm{Proca}} \approx -1.5\times 10^{-5}$, $\Delta E_{3\,\mathrm{Dirac}} \approx -0.25\text{ to }-0.45$ $\implies$ total $\Delta E_{\mathrm{tot}}^{\mathrm{sub2}} \approx -0.68\text{ to }-0.88$ (`-0.024%` to `-0.030%` of $E_{\mathrm{cl}}$).
   - Thus the UV-finite 1-loop Casimir shift is **negative and ~10× smaller** than the electron's `+0.22%` / `+0.46%` residuals. The 2nd-Born QED vacuum-polarization beta-function coefficient is positive ($dE_{\mathrm{vacpol}}/d\ln(\Lambda/\mu) = +1.172 = +0.041\%$ of $E_{\mathrm{cl}}$ per e-fold), but that logarithm is normally absorbed into the renormalized coupling $\lambda(\mu)$ and does **not** by itself constitute a scheme-independent physical mass shift without deriving a physical UV matching scale and renormalization condition.
3. **Open-Problem Impact Summary (`graph_site/site/graph.json`, 6 open questions):**
   - **Open #3 & #5 (chiral $\mathrm{SU}(2)$ target $h(t,z)$):** Substantially advanced — $\mathrm{SU}(2)_R$ of $2I\backslash S^3$ + independent $B_\mu$ (or two-condensate $(S^3_A\times S^3_B)/U(1)_B$) yields $S_{\mathrm{top}} = 3\Gamma_{\mathrm{WZ}}[h_R]$ explicitly; what remains open is deriving dynamically why the soliton fixes $V^* = \varphi$ (Open #1 & second half of #5).
   - **Open #6 (Bell visibility):** Internal unscreened-ratio tension closed (`bell_ratio_visibility_hypothesis` superseded by `screened_bell_visibility_ansatz` in `proof/layer21.py`); only the dynamical condensate-decoherence derivation of $V_{\mathrm{phys}} = \exp(-\langle S_{\mathrm{eff}}\rangle)$ remains open.
   - **Open #1 ($\tilde\beta^* = 0.03870 \Leftrightarrow V^* = \varphi$), #2 ($\tilde\varepsilon^* = 2.55\times 10^{-3}$), #4 ($360 = k|2I|$ normalisation):** Unsolved at the microscopic level, though sharpened: (i) dynamical MH $\mathbb{C}^2$ eliminates the $\beta g^2 > 1/3$ EFT sickness without changing $V=\varphi$ or any Paper I–XXIII topological/weak-field results; (ii) finite Proca vector mass shifts $J_4/J_{2a}$ upward across LSC while pure composite MH shifts it downward (`-2.34%`); (iii) 4D $\mathbb{C}^2$ scalar QED has no RG fixed point ($\Delta = -3584/9 < 0$), ruling out perturbative 4D RG attraction to $\kappa_{\mathrm{GL}}^* = 2.12$.

---

## 8. $E_8$ Two-600-Cell Icosian Embedding, Galois-Chirality Non-Cancellation & 5-Twin $\leftrightarrow$ 5-$2T$ Bijection (2026-12-15) `[E/I/O]`

Formalized and verified as **Layer 23 Node 10** (`proof/layer23.py`, `e8_two_600cell_galois_chirality_and_2T_fixed_subgroup`; full 202-node derivation-graph impact catalog in `notes/e8_two_condensate_galois_impact_catalog.md`, cold-start staged research programme in `notes/e8_dual_condensate_programme/README.md`):

1. **Exact $E_8$ ambient space = $\mathbb{C}^2_A \oplus \mathbb{C}^2_B$ `[E]`:** The 240 vectors $(c_1 u, c_2 \sigma(u))$ and $(c_2 u, -c_1 \sigma(u))$ with $u \in 2I_A$, $c_1 = \sqrt{1 - 1/\sqrt{5}}$, $c_2 = \sqrt{1 + 1/\sqrt{5}}$ (geometric projection-weight ratio $c_2/c_1 = \varphi$; reading $c_2/c_1$ as a physical VEV ratio $v_B/v_A$ is a separate `[I]` identification) form the exact $E_8$ root system (all inner products in $\{-2,-1,0,1,2\}$ to $<10^{-12}$), projecting onto two golden-scaled 600-cells inside the ambient space of Node 7.
2. **Galois isomorphism & preserved right-chirality `[E]`:** $\sigma: 2I_A \xrightarrow{\sim} 2I_B = \sigma(2I_A)$ is a multiplication-preserving isomorphism onto the distinct odd-permutation 600-cell subgroup $2I_B \subset \mathrm{SU}(2)$ (and composes with $(q_0,q_1,q_2,q_3)\mapsto(q_0,-q_1,-q_3,-q_2)$ to give $\alpha \in \mathrm{Out}(2I_A) \cong \mathbb{Z}_2$). Both factors remain left-folded $2I\backslash S^3$ quotients with unbroken $\mathrm{SU}(2)_R$.
3. **Exact 5-twin $\leftrightarrow$ 5-$2T$ bijection `[E]`:** The 5 conjugate twin 600-cells $g\,2I_B\,g^{-1}$ ($g \in 2I_A$) stand in 1-to-1 bijection with the 5 conjugate copies of $2T \subset 2I_A$ via $2I_A \cap (g\,2I_B\,g^{-1}) = g\,2T\,g^{-1}$ (so fixing a twin pair is equivalent to fixing one of the 5 copies of $2T = \operatorname{Fix}(\sigma)$, order 24). By Lagrange ($20 \nmid 24$) and $2T$ having no order-12 subgroup, `0/6` copies of $2D_5$ and `0/10` copies of $2D_3$ lie in $2I_A \cap 2I_B$; refined intersection profiles are $|H \cap 2T| = [4^6]$ for $2D_5$ (democratic) and $[4^6, 6^4]$ for $2D_3$ (`6 + 4` split).
4. **Opposite polarity without cancellation & $\Delta\mathrm{CS} = 2/5$ `[E/I]`:** Galois pairs $(\mathbf{2}, \mathbf{2'})$ and $(\mathbf{3}, \mathbf{3'})$ sit on opposite sides of the affine $\widehat{E}_8$ polarity cut yet do not cancel ($\eta_D(\mathbf{2})+\eta_D(\mathbf{2'}) = 149/180$, $\eta_{\mathrm{EM}} = -76/45$, $E_{\mathrm{EM}} = -5603/5400 < 0$). The unique pairwise difference of the 2 irreducible $\mathrm{SU}(2)$ flat connections on $\Sigma(2,3,5)$ is $\mathrm{CS}(\mathbf{2'}) - \mathrm{CS}(\mathbf{2}) = 49/120 - 1/120 = 48/120 = 2/5$ (collapsing to denominator 5 because $24 \mid (7^2 - 1^2)$, numerically equal to $h_1^{\mathrm{SU}(2)_3} = 2/5$ via shared denominator $5 = r = k+2$; any dynamical link is `[I/O]` pending Stage 3).
5. **Key constraints & staged programme `[I/O]`:** Full tier-by-tier audit of all 24 layers (Higgs 2nd radial mode $h_B$ vs. LHC / Stage 0 Gate 1, general locking stiffness $\alpha_B = (\mu_B/\mu_A)(q_B/q_A)^2(v_B/v_A)^2$ vs. Proca floor $\alpha_B \ge 64$, lepton residuals, $Q_H=3$ trefoil barrier, and dark $2D_3/2D_5$ split) is catalogued in `notes/e8_two_condensate_galois_impact_catalog.md` and `notes/e8_dual_condensate_programme/README.md`.



