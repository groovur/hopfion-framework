# V* across sectors (mostly pre-existing; corrected)

CORRECTION (2026-08): an earlier version of this note overstated a "solar-angle
finding." On checking, the solar/V* connection was ALREADY in the papers:
- Paper 19 Remark P19:rem:solar_physical already states tan(theta_12^0) and
  |J_{T(2,2)}(q_5)| are both = reciprocal of S_{01}/S_{00}=phi (i.e. 1/V*), AND
  already makes the correct honest call: "no identity beyond this numerical
  coincidence of moduli" (the two derivations are independent).
- Paper 17 (l.1099) already defines/uses V* = S_{0,1/2}/S_{0,0} (Verlinde virial).
So there was nothing to "upgrade to a derivation" -- the papers had it and framed it
correctly. My claim that the CC work established it was WRONG. Retracted.

WHAT IS ACTUALLY TRUE (modest): V* = S_{0,1/2}/S_{0,0} = phi (NOTE: the earlier
Paper III bosonization "proof" of V* = phi is RETRACTED as of 2026-12; deriving an
SU(2)_3 WZ term or V* = phi from the 3D classical density-feedback PDE remains OPEN
-- see notes/wzw_semidirac_open_bridge.md) recurs across sectors --
  alpha^-1 = k|2I|/V*^2 ;  solar tan(theta_12)=1/V* ;  |J_{T(2,2)}(q_5)|=1/V* .
The only NEW place it appears is the CC vacuum weight p0 = 1/V*^2 and the CC
normalisation c = phi^3 + p0^{Q_H} (Paper VII, this session). That is a genuine new
occurrence of V*, but it does NOT change Paper 19's "coincidence of moduli" verdict
and is not a new solar-angle result.

NET of the 18/19 applications of the CC work:
- solar angle: already done in Papers 17/19 (redundant).
- quark-mass monodromy correction: checked, does NOT fit (residuals +0.7/-6.1/-19%,
  grow with ladder rung; fixed p0^3=5.6% matches only m_t/m_c coincidentally). Dead end.
- trefoil-departure (Paper 18): interpretive lens, under investigation.
Genuine outputs of the CC thread remain: Paper VII (derived CC, c=phi^3+p0^{Q_H}) and
Paper III (one-line p0=1/V*^2 identification).

---

## Addendum (2026-12-04): Level-$k$ Scaling Audit (Ingress C $\times$ $V^*(k)$)

Extending $V^*(k) \equiv d_{1/2}(k) = S_{0,1/2}/S_{0,0} = 2\cos\!\left(\frac{\pi}{k+2}\right)$ and $p_0(k) \equiv 1/V^*(k)^2$ across all $\mathrm{SU}(2)_k$ levels ($k = 1, 2, 3, \dots, \infty$) yields **three exact algebraic unifications** (all verified in Python/SymPy, without overclaiming a dynamical PDE derivation of $V^* = \varphi$):

1. **Five-way $k = 3$ uniqueness theorem ($V^{*2} - V^* - 1 = 0$):** Among all non-abelian levels $k \ge 2$, the following five identities hold **simultaneously if and only if $k = 3$ ($V^* = \varphi$)**:
   - Adjoint-fundamental degeneracy: $d_1(k) = V^*(k)^2 - 1 = V^*(k) = d_{1/2}(k)$.
   - Modular Hopf-link self-duality: $S_{1/2,1/2}/S_{0,0} = +1 \iff |S_{1/2,1/2}/S_{0,1/2}| = 1/V^*(k)$ and $(S_{1/2,1/2}/S_{0,0})/V^*(k)^2 = p_0(k)$. (For $k = 2$, $S_{1/2,1/2} = 0$; for $k \ge 4$, $S_{1/2,1/2}/S_{0,0} > 1$.)
   - **New triple identity tying Paper I ($\mu^*$), Paper VII ($p_0$), and Paper XIV ($G_4^{\mathrm{plane}}$):**
     $$\underbrace{3 - V^*(k)}_{\text{Paper I } \mu^*} \;=\; \underbrace{2 - \frac{1}{V^*(k)}}_{K_{\mathrm{fb}}/J_{2a} = 2 V^*} \;=\; \underbrace{1 + p_0(k)}_{\text{Paper VII } p_0 = 1/V^{*2}\text{ \& Paper XIV } G_4^{\mathrm{plane}}} \quad\Longleftrightarrow\quad k = 3.$$
2. **Exact universal link between $p_0(k)$, $V^*(k)$, and Paper XIV's Higgs factor $(k+2)/2 = 1/h_{\mathrm{adj}}(k)$ (all $k \ge 1$):**
   $$\frac{k+2}{2} \;=\; \frac{1}{h_{\mathrm{adj}}(k)} \;=\; D(k)^2\!\left(1 - \frac{V^*(k)^2}{4}\right) \;=\; D(k)^2\!\left(1 - \frac{1}{4 p_0(k)}\right), \qquad S_{0,0}(k)^2 = h_{\mathrm{adj}}(k)\!\left(1 - \frac{V^*(k)^2}{4}\right).$$
3. **Continuum 3D PDE branch check (`papers/src_paper1/data/step3a_beta_sweep.json`):**
   - In the 2D thin-tube Battye–Sutcliffe limit, $V_{\mathrm{BS}}(\beta=0) = I_{2\mathrm{iso}}/I_{2a} = 15/8 = 1.875 < 2$, which fits only $k \le 6$ ($V^*(7) = 1.8794 > 1.875$). On the true 3D thick-torus continuum soliton, the far-field tail lifts $V_{\mathrm{PDE}}(\beta=0) = 2.0546 > 2 = V^*(\infty)$, so **every** $\mathrm{SU}(2)_k$ level $k \ge 1$ has a unique continuum equilibrium $\tilde\beta^*(k) > 0$.
   - Interpolating the converged $N=128$ sweep (at fixed $\mu^* = 3-\varphi$) against the scale-invariant WZW target $R_{\mathrm{WZW}}(k) = 2 V^*(k)\cdot 2^{1/k}$ achieves its unique closest match at **$k = 3$** ($-0.70\%$, vs. $-1.65\%$ at $k=2$, $-1.64\%$ at $k=4$, $-4.17\%$ at $k=10$, $-2.37\%$ at $k\to\infty$). Meanwhile $\tilde\beta^*(k)$ scales linearly with $2.0546 - V^*(k)$ near $\beta = 0$ and obeys no simple closed form in $h_{\mathrm{adj}}(k)$ or $\sin^2(\pi/(k+2))$, consistent with `notes/wzw_semidirac_open_bridge.md` Sec. 4B.

---

## Addendum (2026-12-07): Multi-$\mu^*(k)$ Continuum PDE Sweep, $C^*$ Flexibility, and Covariant-Feedback No-Go

1. **Multi-$\mu^*(k)$ continuum PDE sweep ($N=48$, unweighted $J_4$, `p4=0`, `two_tube_axi_step3.py`):**
   Sweeping $k \in \{1,2,3,4,6,10\}$ with exact root-finding for $\beta^*(k,\mu)$ at $V = V^*(k) = 2\cos(\pi/(k+2))$ across all three $\mu^*(k)$ continuations coinciding at $k=3$:
   - **Branch A ($\mu_A = 3 - V^*$):** `err(R)` ($\lambda J_4/J_{2a}$ vs $2V^* 2^{1/k}$) $= (+14.35, +9.82, \mathbf{-0.26}, -7.12, -14.53, -19.80)\%$; `err(s2)` ($\lambda J_4/K_{\mathrm{fb}}$ vs $2^{1/k}$) $= (-23.75, -4.23, \mathbf{-0.24}, +0.65, +0.93, +1.13)\%$.
   - **Branch B ($\mu_B = 2 - 1/V^*$, where $K_{\mathrm{fb}}/J_{2a} = 2V^*$ identically):** `err(R)` $=$ `err(s2)` $= (-30.86, -5.88, \mathbf{-0.26}, +1.20, +1.64, +1.65)\%$.
   - **Branch C ($\mu_C = 1 + 1/V^{*2} = 1 + p_0(k)$):** `err(R)` $= (+14.35, +5.24, \mathbf{-0.26}, -3.60, -7.11, -9.46)\%$; `err(s2)` $= (-23.75, -4.73, \mathbf{-0.25}, +0.89, +1.26, +1.42)\%$.
   - **Quasi-universal $J_{\mathrm{vir}}/J_{\mathrm{fb}}(V^*)$:** Across all three branches, $J_{\mathrm{vir}}/J_{\mathrm{fb}}$ depends almost solely on $V^*(k)$ ($1.77, 1.50, 1.363, 1.278, 1.186, 1.116$ for $k=1,2,3,4,6,10$), explaining why **all three** $\mu^*(k)$ families exhibit a unique zero-crossing right at **$k = 3$** (converging to $-0.69\%$ at $N=128/256$, closed by the $A_5$ potential at $\varepsilon^* = 1.42\times 10^{-4}$). Formalized in **Paper III** (`P3:prop:vstar_unification_k3`, Proposition 10.10, right where the old $V^*=\varphi$ unification/bosonization claim was retracted in Sec. 10), cross-referenced by Paper XIV (`P14:prop:k3_uniqueness`, `P14:prop:multi_mu_c_flex`), and verified in `proof/layer19.py`.

2. **Exact $C^*$ flexibility ($f(\rho) = 2\arctan((a/\rho)^C)$, $t = C\ln(\rho/a)$):**
   $$I_{2\mathrm{iso}}(C) = 2\!\left(C+\frac{1}{C}\right),\quad I_{2a}(C) = \frac{16}{15}\!\left(C+\frac{1}{C}\right),\quad I_4^{\mathrm{true}}(C,a) = \frac{4\pi}{3a^2}\frac{1-C^{-2}}{\sin(\pi/C)}\quad (C > \tfrac{1}{2}).$$
   Hence $V(\beta=0) = 15/8$ is identically independent of $C$, and **any** $C > 1/2$ reproduces $J_4/J_{2a} = r_{\mathrm{WZW}}$ by adjusting the tube radius $a(C) \in [2.27, 2.35]$ across $C \in [1, 3.5]$.

3. **Covariant-feedback no-go for $\varphi^8 + 1$ inside $J_4$ or $J_{2a}$:**
   Inserting any covariant local weight $W(\kappa(\mathbf{x}))$ inside $J_4$ or $J_{2a}$ multiplies both poloidal ($1/\rho^2$) and toroidal ($1/r^2$) densities by the same factor, leaving the pointwise ratio $\mathcal{E}_{\mathrm{tor}}/\mathcal{E}_{\mathrm{pol}} = (\rho/r)^2$ (for $J_4$) or $\frac{1}{C^2+1}(\rho/r)^2$ (for $J_{2a}$) unchanged. Numerical integration at $R_0=3, a=1$ ($C\in\{1, 2.51, 3.43\}$) across saturating $1/(1+\beta\kappa)$ and enhancing $1+\beta\kappa$ weights gives $K_{\mathrm{eff}} \in [0.93, 2.22]$, never $\varphi^8 + 1 \approx 47.98$.

---

## Addendum (2026-12-14): Entanglement-Entropy Reformulation of $k = 3$ Uniqueness & Path A/B Verdict for Open #1 `[E/O]`

1. **Entanglement-entropy reformulation of $k = 3$ uniqueness (equivalent to $V^2 - V - 1 = 0$):** For the $\mathrm{SU}(2)_k$ two-tube fusion state $j_{1/2}\otimes j_{1/2} = j_0\oplus j_1$ with Born weights $(p_0, p_1) = (1/V^{*2}, 1 - 1/V^{*2})$,
   $$S_{\mathrm{EE}}(k) - (1 + p_0(k))\ln V^*(k) \;=\; -p_1(k)\ln\!\left(\frac{V^*(k)^2 - 1}{V^*(k)}\right) \;=\; 0 \quad\Longleftrightarrow\quad V^*(k)^2 - V^*(k) - 1 = 0 \quad\Longleftrightarrow\quad k = 3.$$
   Algebraically equivalent to the five-way conditions above (re-expressing $d_1 = V^*$ and $1 + p_0 = 3 - \varphi = \mu^*$ in entanglement language), uniquely at $k = 3$ the entanglement Hamiltonian $H_{\mathrm{ent}} = -\ln\rho = \mathrm{diag}(2\ln\varphi,\; \ln\varphi)$ has an exact single-scale $2:1$ spectrum, giving $S_{\mathrm{EE}}(3) = (1+p_0)\ln\varphi = (3-\varphi)\ln\varphi = \mathbf{\mu^*\,\ln\varphi} = 0.66501839$ (while $K_{\mathrm{fb}}/(J_{2a}+J_{\mathrm{fb}}) = 2/\varphi = 2 p_1$).
2. **Path A vs. Path B summary (`notes/two_tube_swap_solver.md` `(zz)`):**
   - *Path A (microscopic geometric scale):* On the unique renormalizable quartic Mexican-hat $\mathbb{C}^2$ PDE ($N = 64\to 128\to 256$), the continuum root locks onto $\tilde\beta^*_{\mathrm{MH}}(\infty) = 0.0401 \pm 0.0002$ ($\ell_{\mathrm{fb}}/\ell_4 = 0.2002 \pm 0.0005$, within $0.25\%$ of the 5-fold Seifert-fiber length ratio $1/(k+2) = 1/5$), while the Connes–Chamseddine $a_4$ spectral action universally forces Type-II ($M_H/M_V \ge \sqrt{8/3} = 1.633$, bracketing $2.124$ between $2.00$ and $2.31$).
   - *Path B (topological/entanglement lock):* Neither classical energy minimization ($dE/d\beta < 0$) nor spatial configurational entropy ($S_{\mathrm{spatial}}(E)$ monotonic across $\beta \in [0.4, 1.5]$) nor unweighted channel Shannon entropy selects $V = \varphi$. Maximizing the quantum-dimension-weighted channel entropy $-\sum_a q_a\ln(q_a/d_a)$ (equivalently minimizing $D_{\mathrm{KL}}(q\|p)$) uniquely fixes $V = d_1(k) = p_1/p_0 = \varphi$, isolating the irreducible Physical Identification: equipping the classical channels $(J_{2a}, J_{\mathrm{fb}})$ with the quantum-dimension prior $(d_0, d_1) = (1, \varphi)$ of $\mathrm{SU}(2)_3$ fusion.
