# Open Problem: Dynamical Bridge from the 3D Classical PDE to SU(2)_3 WZW and V* = phi

Status: **OPEN** (recorded 2026-12-03 following the Paper III / Paper IV audit).

## 1. What Was Retracted (Paper III, Section 8)
Earlier drafts of Paper III (`P3:thm:bosonization`, `P3:thm:bos_3d`) claimed an analytic proof that the 3+1D classical density-feedback Hopfion reduces to an `SU(2)_3` WZW model of "3 free Dirac fermions" with `O(R_0^{-2})` KK error, thereby proving `V* = phi` and the Linking Scale Conjecture. That proof is retired because:
1. **Fermion count / central charge error:** `SU(2)_3` has `c = 9/5`, not `c = 3` (which is `U(3)_1`). Realizing `SU(2)_3` via Witten (1984) requires `2k = 6` complex Dirac fermions (`12` Majorana, `c = 6`) inside the exact conformal embedding `U(6)_1 supset U(1) x SU(2)_3 x SU(3)_2` (`1 + 9/5 + 16/5 = 6`), or `SO(12)_1 supset SU(2)_3 x Sp(3)_1`.
2. **Inverted KK scaling:** Modes on the longitudinal circle `S^1_{R_0}` have `m_n = n/R_0`, which *decrease* as `R_0 -> infinity`, so `delta S_KK ~ (E R_0)^2 S_0` diverges as `O(R_0^{+2})` rather than decaying as `O(R_0^{-2})`.
3. **Target-space & descent errors:** A 2D Euclidean real-scalar k-essence action has no `SU(2)` target or WZ 3-form; the written form `rho d(rho d rho) ^ d rho` is a 3-form that vanishes identically (`d rho ^ d rho = 0`); and `pi_3(D x S^1) = 0` is domain homotopy rather than the Hopf invariant in `pi_3(S^2)`.

## 2. Role of the Semi-Dirac (`sin^4`) Dispersion
The retracted proof treated the fermionic side purely as isotropic 1+1D Dirac fermions and dropped the `sin^4` anisotropy in Step 1. Properly accounting for the framework's 3+1D semi-Dirac dispersion (Papers V and VII; `proof/layer1_draft.py`),
$$E^2(\mathbf{k}) = v^2 k_\parallel^2 + A^2 k_\perp^4 = v^2 k^2 \cos^2\theta + A^2 k^4 \sin^4\theta,$$
gives two structural conclusions (note: 3+1D Lorentz invariance is recovered in another regime in later papers and is not the issue here):
1. **Witten bosonization is strictly 1+1D conformal:** A semi-Dirac dispersion requires at least two spatial dimensions (one linear axis, one or more quadratic transverse axes), so there is no direct 3+1D semi-Dirac analogue of Witten's 1+1D CFT Sugawara equivalence.
2. **Reversed dimensional-reduction hierarchy (longitudinal worldsheet vs. transverse disk):** On a Hopfion tube of core radius `r_core << R_0`, the heavy transverse quadratic modes `k_perp ~ n / r_core` are genuinely gapped at energy `~ A / r_core^2` and decouple for `E << A / r_core^2`, whereas the surviving longitudinal excitations along `(t, z)` retain the **linear 1+1D Dirac dispersion** `E = +- v k_z` (consistent with the linear tense-string Kelvin ripples on the tube in `notes/tube_mode_leads_kelvin_sg_casimir.md`). On that `(t, z)` worldsheet, the low-energy fermion count for `SU(2)_3` is still `2k = 6` Dirac modes (`3` flavours on each of the two complementary tubes of the `Q_DFH = 2` Hopfion).

## 3. Open Questions to Resolve
1. **Deriving an effective 1+1D `SU(2)_3` WZ term from the 3D classical density-feedback PDE:** Show whether integrating out the gapped transverse semi-Dirac / tube-profile modes of the two-tube (`Q_DFH = 2`) Hopfion generates a 1+1D longitudinal worldsheet action carrying an `SU(2)_3` Wess-Zumino term at level `k = 3`, and identify the dynamical mechanism that gaps or decouples the companion coset factors `U(1) x SU(3)_2` (`c = 21/5`).
2. **Deriving `V* = phi` from the 3D classical PDE:** Establish an analytic (non-circular) derivation fixing the equilibrium feedback virial `V* = J_fb / J_{2a} = phi` (or `beta*`) directly from the 3D density-feedback functional + `2I` holonomy quantization, without assuming `lambda_eff* = phi^6 / 2^{1/3}` or invoking the retracted bosonization dictionary.
3. **Profile angle `f(x)` vs. momentum angle `theta`:** Clarify the exact relation (`Q3` in `proof/layer1_draft.py`) between the `sin^4 f` spatial profile weight in Paper I's `J_{2a} = int sin^4 f kappa dV` and the `sin^4 theta` momentum-space angular factor of the semi-Dirac heavy band in Papers V and VII.

## 4. Exploratory Calculations (2026-12-03)

### A. Effective 1+1D `SU(2)_3` WZ Term and Decoupling `U(1) x SU(3)_2`
1. **Collective-coordinate kinetic term along `(t, z)` IS an `SU(2)` PCM (exact isotropic limit holds strictly for quartic `J_4`, updated 2026-12-07):**
   Modulating a static axisymmetric tube `n_0(rho, chi)` by a left-action `SU(2)` collective coordinate `n(t, x) = R(h(t, z)) n_0(rho, chi)` gives the azimuthally averaged inertia tensor `I_11 = I_22 = 1 - (1/2) sin^2 f`, `I_33 = sin^2 f`. For the degree-1 Battye-Sutcliffe profile `f = 2 arctan(C/rho)`, exact `SU(2)` isotropy `I_11 = I_22 = I_33 = 4/3` (`I_33/I_11 = 1`, `C`-independent) holds **strictly for the quartic Skyrme term `J_4`** (whose azimuthal density is `(1/2) kappa (1 - sin^2 f / 2, sin^2 f)`), whereas `J_{2a}` (`sin^4 f`) gives `28 C^2/15` vs `8 C^2/5` (`I_33/I_11 = 6/7`), unweighted `mu J_{2iso}` diverges (`I_11 ~ R^2/2` area-divergent, `I_33 ~ 4 C^2 ln(R/C)` log-divergent because left rotations about `e_1, e_2` rotate the asymptotic vacuum `n -> e_3`), and `beta > 0` breaks exact isotropy.
2. **Exact No-Go from the pure bosonic 3D classical PDE alone:**
   - **Parity / T-reversal obstruction:** The 3+1D classical density-feedback FN action (`J_{2a} + mu J_{2iso}^fb + lam J_4`, plus any even-time-derivative kinetic term) is strictly even under worldsheet parity `(t,z) -> (t,-z)` and time reversal, whereas the 1+1D Wess-Zumino 3-form `Gamma_WZ[h] = (1/24 pi) int_{B^3} tr(h^-1 dh)^3` is parity-odd and first-order in both `d_t` and `d_z`. Therefore **no purely bosonic, parity-even 3D classical PDE can generate `k Gamma_WZ[h]` by itself**.
   - **Cohomology / dimensionality:** On target `S^2`, every pullback 3-form `n_t . (n_z x n_rho)` vanishes identically (`dim S^2 = 2`). Obtaining a 3-form on `B^3` (`dB^3 = Sigma^2_{t,z}`) by integrating over the 2D tube cross-section `D^2` requires a 5-form bulk term (4+1D), not a 3+1D bosonic term.
3. **Viable constructive route (Abanov-Wiegmann / Polyakov-Wiegmann 1-loop fermion determinant) — automatically decouples `U(1) x SU(3)_2`:**
   - Couple `k = 3` flavours of 1+1D `SU(2)`-doublet Dirac fermions `psi_{i,a}` (`i in {1,2}` tube-isospin doublet, `a in {1,2,3}` flavour; `2k = 6` Dirac modes = 3 per complementary tube, obtained from the longitudinal `(t,z)` semi-Dirac modes after transverse `k_perp^2` modes gap at `~ A/r_core^2`) to the `SU(2)` collective field `h(t, z)` via the chiral Yukawa coupling `m bar{psi}_a (P_L h + P_R h^dag) psi_a` (diagonal `delta_{ab}` in flavour).
   - Integrating out the massive fermions (`E << m`) produces **exactly** `S_eff[h] = (1/2 g_eff^2) int dt dz tr(d_mu h^-1 d^mu h) + 3 Gamma_WZ[h]`, which flows in the IR to the **pure `SU(2)_3` WZW CFT** (`g_*^2 = 8 pi / 3` in the `1/(2 g^2)` normalisation, equivalent to Witten's `lambda_*^2 = 4 pi / 3` in `1/(4 lambda^2)`; `c = 9/5`).
   - **Automatic coset decoupling:** Because the chiral condensate is restricted to `h(t,z) in SU(2)` (no dynamical `U(1)` or `SU(3)` phase fields), all `U(1) x SU(3)_2` fluctuations (`c = 21/5`) are gapped at mass `m` and decouple automatically in the IR without needing explicit gauging.
   - **What remains open on this route:** Deriving from the microscopic condensate/Hopfion action why exactly `k = 3` chiral Dirac-doublet zero modes trap on the two-tube worldsheet and couple via `m (P_L h + P_R h^dag)`.

### B. Deriving `V* = phi` Directly from the 3D Classical PDE? (Exact Obstruction)
- Under spatial rescaling `x -> sqrt(lam) x_tilde`, the 3D classical density-feedback functional `E[n; beta, lam]` depends **only** on the single dimensionless ratio `beta_tilde = beta / lam in [0, oo)`.
- By Hellmann-Feynman, along the branch of 3D equilibria `n*(beta_tilde)`,
  `dE / d(beta_tilde) = -mu lam^{3/2} int kappa_tilde^2 / (1 + beta_tilde kappa_tilde)^2 d^3 x_tilde < 0` **strictly for all `beta_tilde >= 0`**.
- On the converged `N = 128/256` beta sweep (`papers/src_paper1/data/step3a_beta_sweep.json`):
  - `E(beta)` and `E_geom_fb(beta)` decrease strictly monotonically (no stationary point in `beta`).
  - `V(beta)` decreases strictly monotonically from `V(0) = 2.0542` to `V(oo) = 0`, hitting every value in `(0, 2.0542)` uniquely.
  - The only intrinsic PDE extrema along the `beta`-family are `min R_core` at `beta ~ 0.38` (`V ~ 1.78`) and `max(J4/J2a) ~ 0.2262` at `beta ~ 0.57` (`V ~ 1.675`, still `-0.44%` below `2^{4/3}/phi^5`) — neither sits at `V* = phi` (`beta* = 0.6944`).
- **Conclusion:** No purely classical variational condition on `E[n; beta, lam]` alone can select `V* = phi` (or `beta_tilde* = 0.03870`). Fixing `beta_tilde*` strictly requires either (i) a second independent vacuum length scale `l_fb = sqrt(beta*)` (analogous to `l_4 = phi^3`), or (ii) a quantum/CFT matching condition on the 1+1D worldsheet (fixing `V* = dim_q(1/2; 3) = phi`).

## 5. Recovery Audit: What the Abanov-Wiegmann / Polyakov-Wiegmann Route Recovers (and What It Cannot)

SymPy 1-loop gradient expansion of `L_F = sum_{a=1}^k bar{psi}_a [i dslash - m (P_L h + P_R h^dag)] psi_a` in a constant chiral twist `h(x) = exp(i q x_1 sigma_3)` (`tr(d_1 h^-1 d_1 h) = 2 q^2`):
- `q^2` coefficient (per `SU(2)` doublet): `1/(8 pi) = (1/(16 pi)) tr(d_1 h^-1 d_1 h)` (exact UV-convergent chiral anomaly term -> `(k/(16 pi)) tr(d_mu h^-1 d^mu h)` for `k` doublets, ALREADY at the exact WZW fixed-point coupling).
- `q^4`, `q^6`, `q^8` coefficients: **identically `0`** (exact 1+1D chiral-anomaly truncation for an abelian constant twist; non-abelian `O(1/m^2)` corrections are commutator/Skyrme terms `[L_mu, L_nu]^2 / m^2`, NOT a scalar resolvent `1/(1 + beta kappa)`).

### Recovered (conditional on `k = 3` chiral doublet zero modes coupling via `m (P_L h + P_R h^dag)`):
1. **Exact 1+1D `SU(2)_3` WZW action on the closed tube worldsheet `(t, z)`:** Induced kinetic term `(k/16pi) tr(d_mu h^-1 d^mu h)` + bare isotropic `J_4` tube kinetic term (`I_33/I_11 = 1` in 1D BS) + exact quantized `3 Gamma_WZ[h]` -> flows in the IR to the pure `SU(2)_3` WZW fixed point (`g_*^2 = 8pi/3`, equivalent to Witten `lambda_*^2 = 4pi/3`; `c = 9/5`).
2. **Automatic decoupling of `U(1) x SU(3)_2` (`c = 21/5`):** All `2k = 6` Dirac fermions are gapped at mass `m`; only `h(t, z) in SU(2)` is dynamical in the IR.
3. **Genuine low-energy error bound:** Corrections are suppressed by `O((E/M_perp)^2, (E/m)^2)` for `E << min(A/r_core^2, m)` with no `O(R_0^{+2})` KK divergence (`R_0 -> oo` is simply the thermodynamic limit of the 1+1D circle `S^1_{R_0}`).
4. **All `SU(2)_3` modular / CFT / Casimir observables on `S^1_{R_0}`:** `c = 9/5`, Casimir `-c/24`, `h_j = j(j+1)/5`, `T_{1/2} = 3/40` (`-3/400` spoke shift), fusion `1/2 x 1/2 = 0 + 1`, `d_{1/2} = phi`, and anyonic monodromy `Tr[rho U_mono] = 1/phi^2`.

### NOT Recovered (remains retired / open):
1. **Density-feedback resolvent dictionary `J_fb(beta) <-> <psi^dag (1 + beta H_F)^-1 psi>`:** Higher powers `q^4, q^6, q^8` vanish identically rather than producing `kappa/(1 + beta kappa) = kappa - beta kappa^2 + ...`.
2. **`V* = phi` and the LSC `J4/J2a = 2^{4/3}/phi^5`:** Worldsheet `d_{1/2} = phi` does not constrain the 3D radial integral ratio `V(beta)` (and `V* = phi` alone still leaves the `-0.70%` continuum LSC gap at `eps = 0`).
3. **Compton pole `beta* = 1/m_WZW^2`:** Neither generated by the fermion determinant nor internally consistent (`V(1/m^2) = 15/16 != phi`).
4. **Microscopic origin of `k = 3` worldsheet doublet modes:** Still needed as an input (why 3 flavours of `SU(2)`-doublet Dirac zero modes bind to the two-tube worldsheet with coupling `m (P_L h + P_R h^dag)`).

---

## 6. Exploratory Ingresses 1, 2 & 4 (2026-12-07)

### Ingress 1 — Exact Closed-Form 3D Stereographic Hopf-Map Derivation of the $k = 3$ Crossing (POSITIVE / ANALYTIC BREAKTHROUGH!)
Evaluating the density-feedback functional on the exact 3D stereographic Hopf map $\mathbf{n}: \mathbb{R}^3 \to S^2$ ($\kappa(r) = 32/(1+r^2)^2$, $F^2(r) = 256/(1+r^2)^4$, both spherically symmetric) gives exact elementary closed forms with zero PDE solver:
- $J_{2\mathrm{iso}}^{\mathrm{Hopf}}(0) = J_4^{\mathrm{Hopf}} = 32\pi^2$, $J_{2a}^{\mathrm{Hopf}} = \frac{4096}{315}\pi^2 \implies \mathbf{V_{\mathrm{Hopf}}(0) = \frac{315}{128} = 2.4609375}$ (bracketing the 3D continuum PDE $V_{\mathrm{PDE}}(0) = 2.0546$ between 1D BS $15/8 = 1.875$ and 3D Hopf $315/128$).
- Exact feedback integral ($b_h = 32\beta$): $J_{\mathrm{fb}}^{\mathrm{Hopf}}(b_h) = 32\pi^2\sqrt{\frac{2}{1 + \sqrt{1+b_h}}}$.
- Exact Derrick virial ratio ($y = V^*(k)/V_{\mathrm{Hopf}}(0) = \frac{128}{315} V^*(k)$):
  $$\frac{J_{\mathrm{vir}}}{J_{\mathrm{fb}}}(y) \;=\; \frac{3 - 2y^2}{2 - y^2} \quad\in [1, \tfrac{3}{2}).$$
  *(Note why the 3D limit as $\beta\to\infty$ is $3/2$, not $3$: the $1/r^4$ dipole tail remains unsaturated, giving $J_{\mathrm{fb}} \sim \beta^{-1/4}$ and $J_{\mathrm{vir}}/J_{\mathrm{fb}} \to 1 + 2(1/4) = 3/2$.)*
- **Exact analytic prediction at $k = 3$ ($V^* = \varphi$) — zero PDE needed:**
  - $J_{\mathrm{vir}}/J_{\mathrm{fb}} = 1.3621$ vs. converged 3D continuum PDE **$1.3634$** (**$0.09\%$ match!**).
  - $\lambda J_4/K_{\mathrm{fb}}$ vs. $2^{1/k}$ across $k = (1, 2, \mathbf{3}, 4, 6, 10)$:
    - $\mu_A = 3 - V^*$: $(-34.83, -9.67, \mathbf{-0.77}, +3.47, +7.50, +10.73)\%$
    - $\mu_B = 2 - 1/V^*$: $(-38.62, -10.95, \mathbf{-0.77}, +4.15, +8.83, +12.48)\%$
  - Even on the 1D BS profile ($J_{\mathrm{vir}}/J_{\mathrm{fb}} = 2 - x/((1+x^2)\arctan x)$), $k = 3$ is already the unique closest approach ($-7.13\%$ vs. $-9.41\%$ at $k=2$ and $-7.62\%$ at $k=4$); the 3D dipole tail raises $V(0)$ above $2$ and lifts the $k=3$ peak right onto $2^{1/3}$ ($-0.77\%$ analytic Hopf map; $-0.69\%$ converged $N=256$ PDE).

### Ingress 2 — 3D Continuum $J_4$ Collective-Coordinate Isotropy & Stability vs. $\beta$ (CLEAN NEGATIVE)
- Exact 3D stereographic Hopf map $J_4$ inertia: $I_{11}^{(J_4)} = \frac{176}{15}\pi^2$, $I_{33}^{(J_4)} = \frac{128}{15}\pi^2 \implies I_{33}/I_{11} = \frac{8}{11} = 0.7273$.
- Converged 3D continuum PDE ($N=256$, $V = \varphi$, $\beta^* = 0.6944$): $I_{11}^{(J_4)} = 264.43$, $I_{33}^{(J_4)} = 297.21 \implies I_{33}/I_{11} = 1.1240$ (increasing monotonically from $1.054$ at $\beta=0$ to $1.229$ at $\beta=4.0$, never crossing $1$).
- $I_{11}^{(J_4)}(\beta)$ at fixed $\lambda = \varphi^6$ ($N=64$) has a shallow scale-dependent minimum at $\beta \approx 0.78$ ($V \approx 1.58$, not $\beta^* = 0.6944$), while scale-invariant $I_{11}/J_{2a}$ and $I_{11} J_4$ are strictly decreasing.
- Lowest $m=0$ Hessian stability eigenvalues (`stab_p4_0_beta0_N128.json` vs. `stab_p4_0_vphi_N128.json`) are unchanged to 5 digits (`8.555e-5`, scattering continuum edge).
- **Verdict:** Neither 3D $J_4$ isotropy, nor $I_{11}^{(J_4)}$ minimization, nor the Hessian stability edge selects $\beta^* = 0.6944$.

### Ingress 4 — Affleck–Ludwig Defect $g$-Function Matching & Overlap with Ingress 1 (STRUCTURAL CLARIFICATION)
- Replaces the invalid bulk 1-point VEV in Paper III with a legitimate, non-vanishing 1+1D CFT observable: on $S^1_{R_0}\times\mathbb{R}_t$, the Verlinde topological defect line $\mathcal{L}_{1/2}$ (Cardy boundary $|B_{1/2}\rangle$) has exact Affleck–Ludwig ground-state degeneracy ratio
  $$\frac{g_{1/2}}{g_0} \;=\; \langle 0|\mathcal{L}_{1/2}|0\rangle \;=\; \frac{S_{0,1/2}}{S_{0,0}} \;=\; d_{1/2}(k) \;=\; V^*(k), \qquad S_{\mathrm{def}}(\mathcal{L}_{1/2}) = \ln V^*(k), \qquad p_0(k) = \left(\frac{g_0}{g_{1/2}}\right)^2 = \frac{1}{V^*(k)^2}.$$
- **Restatement of condition (b) (not an independent 6th face):** In the excited $j = 1/2$ sector, the exact Verlinde defect eigenvalue is $\langle\tfrac{1}{2}|\mathcal{L}_{1/2}|\tfrac{1}{2}\rangle = \frac{S_{1/2,1/2}}{S_{0,1/2}} = V^*(k)^2 - 2$, which equals $1/V^*(k) = \langle 0|\mathcal{L}_{1/2}|0\rangle^{-1}$ ($= 1/\varphi$) iff $k = 3$ — while $\operatorname{Tr}[\rho\,U_{\mathrm{mono}}] = \frac{S_{1/2,1/2}}{d_{1/2} S_{0,1/2}} = \frac{V^*(k)^2 - 2}{V^*(k)}$ equals $p_0(k) = 1/V^*(k)^2$ ($= 1/\varphi^2$) iff $k = 3$. Both are algebraically equivalent to $S_{1/2,1/2}/S_{0,0} = +1$ (keeping the honest five-way count with zero double-counting).
- **Four-route analysis of the matching condition $J_{\mathrm{fb}}/J_{2a} = g_{1/2}/g_0$:**
  - *Route A (Topological defect stress-tensor transmission):* No-go — a purely topological Verlinde line commutes with $T_{\mu\nu}$ ($\mathcal{T} = 1, \mathcal{R} = 0$, no classical stress-energy contrast).
  - *Route B (Direct boundary free energy $\Delta F = -T\ln(g_{1/2}/g_0)$):* Produces $\ln V^*$, not $V^*$ itself.
  - *Route C (Length-scale RG flow via Friedan–Konechny $g$-theorem — tested & falsified below):* Both $J_{\mathrm{fb}}$ and $J_{2a}$ carry dimension $[\text{length}]^{+1}$, so $V = J_{\mathrm{fb}}/J_{2a} = L_{\mathrm{fb}}/L_{2a}$ is a pure length-scale ratio. Taking logs defines an RG flow length $\Delta t = \ln(L_{\mathrm{fb}}/L_{2a})$, and integrating the Friedan–Konechny $g$-theorem (which unifies Route B's free-energy derivative with Route C's scale flow) yields $\ln(g_{1/2}/g_0) = \overline{\gamma}_g \ln(L_{\mathrm{fb}}/L_{2a}) \iff J_{\mathrm{fb}}/J_{2a} = V^*(k)^{1/\overline{\gamma}_g}$. Equating $J_{\mathrm{fb}}/J_{2a} = V^*(k)$ therefore requires unit mean slope $\overline{\gamma}_g = 1$ — which Section 7 below tests quantitatively and falsifies by an order of magnitude ($\gamma_{g,\max} \approx 0.14\text{–}0.15 \ll 1$).
  - *Route D (Two-tube fusion-channel ratio $p_1/p_0 = d_1(k)$):* In $j_{1/2}\otimes j_{1/2} = j_0\oplus j_1$, the triplet-to-singlet probability ratio is $p_1/p_0 = d_1(k) = V^*(k)^2 - 1$, which coincides with $g_{1/2}/g_0 = d_{1/2}(k)$ uniquely at $k = 3$ ($= \varphi$), and on the 3D PDE ($V_{\mathrm{PDE}}(0) = 2.0546$ at $N=128$, $2.0542$ at $N=48$) excludes all $k \ge 5$ ($d_1(5) = 2.2470 > V_{\mathrm{PDE}}(0)$). Equating classical energy ratio to fusion probability ratio remains a postulate.
- **Overlap & honest boundary:** Ingress 4 supplies the valid CFT identity of $V^*(k) = g_{1/2}/g_0$, and Ingress 1 proves *analytically* (via the exact 3D Hopf map) that imposing $V(\tilde\beta^*) = g_{1/2}/g_0$ locks the 3D saturation virial to $2^{1/k}$ uniquely at $k = 3$ ($-0.77\%$). However, the quantitative boundary-RG test in Section 7 shows that Route C's unit-slope hypothesis ($\overline{\gamma}_g = 1$) fails by a factor of $\sim 7$; deriving $V(\tilde\beta^*) = g_{1/2}/g_0$ from the 3D microscopic action remains open.

---

## 7. Quantitative Examination of the Boundary RG Flow $|B_{1/2}\rangle \to |B_0\rangle$ in $\mathrm{SU}(2)_k$ WZW (2026-12-07)

### A. Unifying Route B and Route C via the Friedan–Konechny $g$-Theorem
On a thermal cylinder of circumference $L = \beta_T$, the universal boundary free energy $F_b(L) = -(1/L)\ln Z_b(L)$ (Route B) and the Affleck–Ludwig boundary entropy $S_g(L) = \ln g(L)$ are linked by the exact Legendre/Friedan–Konechny (2004) identities:
$$\ln g(L) \;=\; (1 - L\partial_L)\ln Z_b(L), \qquad \gamma_g(L) \;\equiv\; -\frac{d\ln g}{d\ln L} \;=\; L^2 \int_0^L \langle \Theta(\tau)\,\Theta(0)\rangle_c\,d\tau \;\ge\; 0,$$
where $\Theta(\tau) = \beta^a \phi_a(\tau)$ is the boundary trace-anomaly operator. Integrating from $L_{\mathrm{UV}}$ ($|B_{1/2}\rangle$, $g = g_{1/2}$) to $L_{\mathrm{IR}}$ ($|B_0\rangle$, $g = g_0$) in RG time $t = \ln L$ yields
$$\Delta S_g \;=\; \ln\frac{g_{1/2}}{g_0} \;=\; \int_{t_{\mathrm{UV}}}^{t_{\mathrm{IR}}} \gamma_g(t)\,dt \;=\; \overline{\gamma}_g\,\Delta t \quad\Longleftrightarrow\quad \frac{L_{\mathrm{IR}}}{L_{\mathrm{UV}}} \;=\; \left(\frac{g_{1/2}}{g_0}\right)^{1/\overline{\gamma}_g} \;=\; V^*(k)^{1/\overline{\gamma}_g}.$$
Thus Route B supplies the exact differential generator $\gamma_g(t)$ for Route C's log-length flow, and equating $V = J_{\mathrm{fb}}/J_{2a} = L_{\mathrm{fb}}/L_{2a}$ directly to $V^*(k) = g_{1/2}/g_0$ requires **$\overline{\gamma}_g = 1$** across the crossover.

### B. Exact BCFT Structure of $|B_{1/2}\rangle \to |B_0\rangle$ at $k = 3$ (POSITIVE STRUCTURAL MATCHES)
1. **Unique relevant boundary primary:** On the Cardy state $|B_{1/2}\rangle$ of $\mathrm{SU}(2)_k$ WZW ($k \ge 2$), fusion $\frac{1}{2}\otimes\frac{1}{2} = 0\oplus 1$ gives boundary spectrum $\mathcal{H}_{B_{1/2},B_{1/2}} = \mathcal{H}_0 \oplus \mathcal{H}_1$. Thus the **unique** relevant boundary primary is the spin-$1$ adjoint triplet $\phi_{j=1}^a$ ($a \in \{1,2,3\}$) of exact dimension
   $$h_{\mathrm{adj}}(k) \;=\; \frac{2}{k+2} \;\xrightarrow{k=3}\; \frac{2}{5}, \qquad y(k) \;=\; 1 - h_{\mathrm{adj}}(k) \;=\; \frac{k}{k+2} \;\xrightarrow{k=3}\; \frac{3}{5}$$
   (the exact same adjoint operator whose inverse weight $1/h_{\mathrm{adj}} = (k+2)/2 = 5/2$ governs Paper XIV's Higgs Parseval identity `P14:prop:k3_uniqueness`).
2. **Cardy rigidity at $k = 3$:** The four $\mathrm{SU}(2)_3$ Cardy states have $g_j/g_0 = (1, \varphi, \varphi, 1)$; there is **no intermediate Cardy fixed point** between $|B_{1/2}\rangle$ ($g = \varphi g_0$) and $|B_0\rangle$ ($g = g_0$).
3. **Exact $\mathrm{SU}(2)\to\mathrm{U}(1)$ breaking & coset reduction to 3-state Potts (SymPy-verified to $q^8$):** Perturbing $|B_{1/2}\rangle$ by $\delta S_{\mathrm{bdy}} = \lambda \int \phi_{j=1}^3(\tau)\,d\tau$ breaks $\mathrm{SU}(2)\to\mathrm{U}(1)$ along $\mathbf{e}_3$ (matching the 3D Hopfion's axisymmetric vacuum $\mathbf{n}_\infty = \mathbf{e}_3$). Under $\mathrm{SU}(2)_3 \supset \mathrm{U}(1)_6 \times \mathcal{M}(5,6)_{D_4}$ ($c = \frac{9}{5} = 1 + \frac{4}{5}$), the $J_0^3 = 0$ weight-space characters factorize identically:
   $$\left.\chi_{j=0}^{(3)}(q,z)\right|_{z^0} = \frac{\chi_0(q) + q^3\chi_3(q)}{\prod_{n\ge 1}(1-q^n)}, \qquad \left.\chi_{j=1}^{(3)}(q,z)\right|_{z^0} = \frac{\chi_{2/5}(q) + q\chi_{7/5}(q)}{\prod_{n\ge 1}(1-q^n)}.$$
   Hence $\phi_{j=1}^3$ decouples completely from $\mathrm{U}(1)_6$ and sits purely inside the 3-state Potts / $\mathbb{Z}_3$-parafermion coset ($c = 4/5$), where $|B_{1/2}\rangle \xrightarrow{\lambda\phi_{j=1}^3} |B_0\rangle$ is **identical** to both the integrable 3-state Potts `mixed -> fixed` boundary flow (driven by $\varepsilon$, $h = 2/5$, $g_{\mathrm{mixed}}/g_{\mathrm{fixed}} = \varphi$; Affleck–Oshikawa–Saleur 1998) and the 3-channel Kondo magnetic-field crossover ($T_H \sim H^{5/3}$).

### C. Exact Non-Perturbative Computation of $\gamma_g(t)$ (QUANTITATIVE FALSIFICATION OF $\overline{\gamma}_g = 1$)
Because the bulk CFT is strictly critical (massless), the bulk TBA pseudo-energy $\epsilon(\theta)$ is independent of the boundary scale $\theta_B = \ln(T_B L)$, so the Fredholm-determinant factor cancels from $g(\theta_B)/g_0$ (Dorey–Runkel–Tateo–Watts 2000) and $\ln(g(\theta_B)/g_0) = (1 - \partial_{\theta_B})\,I(\theta_B)$ is **non-perturbatively exact**:

1. **Exact closed-form benchmark at $k = 2$ (Ising `free -> fixed` = $\mathrm{SU}(2)_2$ $|B_{1/2}\rangle \to |B_0\rangle$, $h = \frac{1}{2}$, $y = \frac{1}{2}$, $\Delta\ln g = \frac{1}{2}\ln 2 = 0.346574$):**
   $$\ln\frac{g(x)}{g_0} \;=\; \frac{1}{2}\ln(2\pi) - \ln\Gamma\!\left(\tfrac{1}{2}+x\right) + x\,\psi\!\left(\tfrac{1}{2}+x\right) - x, \qquad \gamma_g(x) \;=\; x\bigl(1 - x\,\psi'(\tfrac{1}{2}+x)\bigr)$$
   (verified to 6 digits against $(1-\partial_{\theta_B})\int \frac{d\theta}{2\pi\cosh(\theta-\theta_B)}\ln(1+e^{-e^\theta})$ with $x = e^{\theta_B}/(2\pi)$):
   - Peak slope: $\mathbf{\gamma_{g,\max} = 0.093344}$ at $x = 0.3327$ ($> 10\times$ below $1$).
   - 10%–90% mean slope: $\overline{\gamma}_{g,10\text{–}90} = 0.067135$; crossover width $\Delta t_{\mathrm{peak}} = \Delta\ln g/\gamma_{g,\max} = 3.713$, $\Delta t_{10\text{–}90} = 4.130$ ($L_{\mathrm{IR}}/L_{\mathrm{UV}} \approx 41\text{–}62$, not $\sqrt{2} = 1.414$).
2. **Universal 1-loop perturbative formula** ($\beta(g_c) = y g_c - b g_c^2$):
   $$\gamma_{g,\max}^{\text{1-loop}} \;=\; \frac{3}{8}\,y\,\Delta\ln g, \qquad \Delta t_{\mathrm{peak}}^{\text{1-loop}} \;=\; \frac{8}{3y}.$$
   At $k = 3$ ($y = 3/5$, $\Delta\ln g = \ln\varphi = 0.481212$): $\gamma_{g,\max}^{\text{1-loop}} = 0.10827$, $\Delta t_{\mathrm{peak}}^{\text{1-loop}} = 4.444$.
3. **Exact non-perturbative $A_2$ massless TBA at $k = 3$ ($\mathrm{SU}(2)_3$ $|B_{1/2}\rangle \to |B_0\rangle$ = 3-state Potts `mixed -> fixed` = 3CK magnetic field):**
   Solving $\epsilon(\theta) = e^\theta + \int K_{A_2}(\theta-\theta')\ln(1+e^{-\epsilon(\theta')})\,d\theta'$ with exact kernel $K_{A_2}(\theta) = \frac{\sqrt{3}}{\pi}\frac{\sinh(2\theta)}{\sinh(3\theta)}$ ($\widehat{K}_{A_2}(\omega) = (2\cosh\frac{\pi\omega}{3}-1)^{-1}$) passes every CFT benchmark to $10^{-5}\text{–}10^{-10}$: central charge $c = 0.8000000000 = \frac{4}{5}$, UV exponent $2y = 1.19997 = \frac{6}{5}$, UV boundary entropy $\ln\varphi = 0.481204$, IR stress-tensor ($h=2$) exponent $\delta_{\mathrm{IR}} = 1.0000$. Evaluating $\ln(g(\theta_B)/g_0) = (1 - \partial_{\theta_B})\,2\int \phi_B'(\theta-\theta_B)\ln(1+e^{-\epsilon(\theta)})\,d\theta$:

   | Boundary reflection kernel $\phi_B'(\theta)$ | $\gamma_{g,\max}$ | $\overline{\gamma}_{g,10\text{–}90}$ | $\Delta t_{\mathrm{peak}}$ | $\Delta t_{10\text{–}90}$ | $L_{\mathrm{IR}}/L_{\mathrm{UV}} = e^{\Delta t_{10\text{–}90}}$ |
   |---|---|---|---|---|---|
   | $k=2$ exact closed form (Ising) | $0.09334$ | $0.06714$ | $3.713$ | $4.130$ | $62.2$ |
   | $k=3$ 1-loop perturbative | $0.10827$ | — | $4.444$ | — | — |
   | $k=3$ $A_2$ TBA, $\phi_B' = \frac{1}{2\pi\cosh\theta}$ | $\mathbf{0.13726}$ | $0.09922$ | $3.506$ | $3.880$ | $48.4$ |
   | $k=3$ $A_2$ TBA, $\phi_B' = \frac{1}{2}K_{A_2}(\theta)$ | $\mathbf{0.15042}$ | $0.10635$ | $3.199$ | $3.620$ | $37.3$ |
   | $k=3$ $A_2$ TBA, $\delta$-kernel upper bound ($\phi_B' \ge 0$) | $\le \mathbf{0.35034}$ | — | $\ge 1.374$ | — | $\ge 3.95$ |

4. **Physical reason & 3D soliton comparison (`axi_s2_p4_0_vphi_N256.npz`):**
   - Any smooth single-operator boundary RG trajectory with UV growth $\sim e^{2yt} = e^{1.2t}$ and IR stress-tensor decay $\sim e^{-t}$ necessarily spans $\Delta t \sim 3\text{–}4$ e-foldings while enclosing total area $\int_{-\infty}^\infty \gamma_g(t)\,dt = \ln\varphi = 0.4812$, forcing $\gamma_{g,\max} \approx 0.4812/3.5 \approx 0.14 \ll 1$.
   - In the converged $N=256$ 3D Hopfion at $V = \varphi$ ($\beta^* = 0.6967$), the radial scale separation between the $J_{2a}$ wall and the $J_{\mathrm{fb}}$ halo is modest: $\langle R\rangle_{\mathrm{fb}}/\langle R\rangle_{2a} = 6.816/5.070 = 1.345$ ($\ln = 0.296$), geometric-mean ratio $R_{g,\mathrm{fb}}/R_{g,2a} = 5.763/4.619 = 1.248$ ($\ln = 0.221$), median ratio $R_{50,\mathrm{fb}}/R_{50,2a} = 5.841/5.210 = 1.121$, and even the 10%–90% span $\ln(R_{90,\mathrm{fb}}/R_{10,2a}) = \ln(11.211/2.305) = 1.582$ ($4.86\times$) is far smaller than the $37\text{–}48\times$ RG crossover width of $|B_{1/2}\rangle \to |B_0\rangle$.
   - **Verdict:** While the **qualitative/algebraic match** of the $|B_{1/2}\rangle \xrightarrow{\lambda\phi_{j=1}^3} |B_0\rangle$ boundary flow is striking (unique relevant primary $\phi_{\mathrm{adj}}$ with $h = 2/5$ matching Paper XIV, $\mathrm{SU}(2)\to\mathrm{U}(1)$ breaking matching the Hopfion's $\mathbf{e}_3$ axis, exact reduction to 3-state Potts `mixed -> fixed`), **Route C's quantitative unit-slope hypothesis ($\overline{\gamma}_g = 1$) is falsified** ($\gamma_{g,\max} \approx 0.14\text{–}0.15$, absolute $\delta$-kernel ceiling $0.350 \ll 1$). The matching condition $V(\tilde\beta^*) = g_{1/2}/g_0 = \varphi$ therefore cannot arise as a direct Friedan–Konechny RG length-ratio identity and remains an open microscopic bridge (a direct algebraic/spectral matching condition rather than a unit-slope RG scale ratio).

---

## 8. Quantitative Exploration of Route D: Fusion-Channel Born Partition $V_D(k) = p_1(k)/p_0(k) = d_1(k)$ (2026-12-07)

### A. Unified $(p_0, p_1)$ Structure & Dynamical $k$-Selection (STRONG POSITIVE)
In $\mathrm{SU}(2)_k$ ($k \ge 2$), the two-tube fusion $j_{1/2}\otimes j_{1/2} = j_0 \oplus j_1$ has exact Born weights $p_0(k) = 1/d_{1/2}(k)^2$ and $p_1(k) = d_1(k)/d_{1/2}(k)^2$ ($p_0 + p_1 = 1$), already used across Papers III, IV, V, XIV, XV, and XVII. Under Route D,
$$\frac{J_{2a}}{J_{2a} + J_{\mathrm{fb}}} = p_0(k), \qquad \frac{J_{\mathrm{fb}}}{J_{2a} + J_{\mathrm{fb}}} = p_1(k) \quad\Longleftrightarrow\quad V_D(k) \equiv \frac{J_{\mathrm{fb}}}{J_{2a}} = \frac{p_1(k)}{p_0(k)} = d_1(k) = 4\cos^2\!\left(\frac{\pi}{k+2}\right) - 1.$$
1. **Single-vocabulary algebraic lock at $k = 3$:** Pairing Route D with $\mu_C(k) = 1 + p_0(k)$ puts both 3D PDE parameters in the same $(p_0, p_1)$ vocabulary; demanding $K_{\mathrm{fb}} = J_{2a} + \mu_C J_{\mathrm{fb}} = 2 J_{\mathrm{fb}}$ ($J_{2a} = p_1 J_{\mathrm{fb}}$) simultaneously with $J_{2a}/J_{\mathrm{fb}} = p_0/p_1$ forces $p_1^2 + p_1 - 1 = 0 \iff p_1 = 1/\varphi \iff k = 3$ (the unique level where $p_1/p_0 = g_{1/2}/g_0 = d_{1/2}$).
2. **Hard 3D continuum PDE cutoff leaves ONLY $k \in \{2, 3, 4\}$:**
   - $k = 1$: $d_1(1) = 0$ ($j=1$ absent; $\beta^* = \infty$, forbidden).
   - $k \ge 5$: $d_1(k) \ge 2.2470 > V_{\mathrm{PDE}}(0) = 2.0546$ ($N=128$; $2.0542$ at $N=48$) — strictly unreachable for any $\beta \ge 0$.
3. **Exact $N = 48$ 3D continuum PDE sweep across the 3 surviving levels $k \in \{2, 3, 4\}$ (`two_tube_axi_s2.py`):**

   | $k$ | $p_0$ | $p_1$ | $V_D = d_1(k)$ | $\mu_C = 1+p_0$: $\lambda J_4/K_{\mathrm{fb}}$ vs $2^{1/k}$ | $\mu_B = 2-1/V_D$: $\lambda J_4/K_{\mathrm{fb}}$ vs $2^{1/k}$ |
   |---|---|---|---|---|---|
   | $2$ | $1/2$ | $1/2$ | $1.0000$ | $1.4656$ vs $1.4142$ ($+3.63\%$, $\beta^* = 3.494$) | $1.3817$ vs $1.4142$ ($-2.30\%$, $\beta^* = 4.961$) |
   | **$3$** | **$1/\varphi^2$** | **$1/\varphi$** | **$\varphi = 1.6180$** | **$1.2542$ vs $1.2599$ (`-0.45%`; `-0.69%` at $N=256$)** | **$1.2542$ vs $1.2599$ (`-0.45%`; `-0.69%` at $N=256$)** |
   | $4$ | $1/3$ | $2/3$ | $2.0000$ | $1.0423$ vs $1.1892$ ($-12.35\%$, $\beta^* = 0.068$) | $1.0427$ vs $1.1892$ ($-12.32\%$, $\beta^* = 0.060$) |

   *(Note: the analytic stereographic Hopf map has a higher ceiling $V_{\mathrm{Hopf}}(0) = 315/128 = 2.4609$, so it misses the sharp $k=4$ cutoff at $-0.41\%$; the real 3D continuum PDE ceiling $V_{\mathrm{PDE}}(0) = 2.0546$ at $N=128$ ($2.0542$ at $N=48$) crushes $k=4$ to $-12.35\%$ and eliminates all $k \ge 5$ outright.)*

### B. Microscopic & Geometric Obstructions (HONEST NEGATIVES)
1. **Not a spatial inner/outer $S^3$ golden-torus split of $J_{2a}$ vs. $J_{\mathrm{fb}}$:** On the exact 3D stereographic Hopf map, $J_4$ *does* split on the golden torus $\sin\eta_0 = 1/\varphi$ into exact $(p_0, p_1) = (0.3820, 0.6180)$ (because $F^2\,dV_{\mathbb{R}^3} = 32\frac{1+x_4}{2}\,dV_{S^3}$ averages uniformly in $s = \sin^2\eta$; in the $N=256$ continuum PDE this shifts to $(0.436, 0.564)$). By contrast, $J_{2a}$ and $J_{\mathrm{fb}}$ are **not** localized on opposite sides of the golden torus: in `axi_s2_p4_0_vphi_N256.npz`, the inner golden tube ($s > 1/\varphi$) holds nearly identical fractions of both — $25.5\%$ of $J_{2a}$ and $26.5\%$ of $J_{\mathrm{fb}}$.
2. **Inverted target-space $\mathrm{SO}(3)$ symmetry roles:** $J_{\mathrm{fb}} = \int \frac{\kappa}{1+\beta\kappa}\,dV$ is strictly **$\mathrm{SO}(3)$-invariant** (a target-space singlet), whereas $J_{2a} = \int \sin^4 f\,\kappa\,dV$ breaks $\mathrm{SO}(3)\to\mathrm{SO}(2)$ via $(1-n_3^2)^2 = \frac{8}{15}P_0 - \frac{16}{21}P_2 + \frac{8}{35}P_4$ (even-$\ell$ quadrupole + hexadecapole, zero $\ell=1$ piece). Hence $J_{2a}$ and $J_{\mathrm{fb}}$ cannot be naively projected as $j=0$ singlet vs. $j=1$ triplet target-space operators.
3. **Status:** Route D sharpens the dynamical $k = 3$ selection (eliminating $k = 1$ and all $k \ge 5$ outright and separating $k=3$ cleanly from $k=2,4$) and unifies $\mu^* = 1+p_0$ with $V^* = p_1/p_0$ in one Born-weight vocabulary, but identifying the unweighted classical energy shares $(J_{2a}, J_{\mathrm{fb}})/(J_{2a}+J_{\mathrm{fb}})$ with $(p_0, p_1)$ remains a **macroscopic matching postulate**, not a local operator-projection theorem.

---

## 9. $\pi_4(S^2) = \mathbb{Z}_2$ Center Anomaly, Route-D Intersection, and Dynkin-Index Uniqueness of $k = 3$ (2026-12-08)

### A. Exact $\mathbb{Z}_2$ Anomaly Intersection Eliminates $k = 2, 4$
In $\mathrm{SU}(2)_k$ WZW, the simple current $J = k/2$ has conformal weight $h_{k/2} = k/4$, so its $\mathbb{Z}_2$ 1-form center symmetry carries a non-trivial $\mathbb{Z}_2$ 't Hooft anomaly ($2h_{k/2}\notin\mathbb{Z}$, semionic self-braiding phase $i^k = \pm i$) **if and only if $k$ is odd**. Matching a 3+1D bulk $\mathbb{Z}_2$ topological anomaly ($\pi_4(S^2) = \mathbb{Z}_2$ Finkelstein–Rubinstein or Chen–Kapustin 2-form $\mathbb{Z}_2$ loop-linking duality) onto the 1+1D Hopfion worldsheet therefore forces **$k \equiv 1 \pmod 2$**, eliminating $k = 2$ and $k = 4$ outright. Intersecting with Section 8's Route-D PDE ceiling ($k \in \{2, 3, 4\}$) and non-Abelian fusion ($d_{1/2}(k) > 1 \implies k \ge 2$) leaves **$k = 3$ as the unique survivor**:
$$\{k\text{ odd}\} \;\cap\; \{k \ge 2\} \;\cap\; \{d_1(k) \le V_{\mathrm{PDE}}(0) = 2.0546\;(2.0542\text{ at }N=48)\} \;=\; \{3\}.$$

### B. Exact Dynkin-Index Uniqueness Theorem & Scoped Open Problem
On a unit-winding ($w = 1$) flux string in 3+1D, a single chiral fermion in $\mathrm{SU}(2)$ spin $j$ induces Callan–Harvey WZW level $k = 2T(j) = \frac{2}{3}j(j+1)(2j+1) \in \{1, 4, 10, 20, 35, \dots\}$ ($j = \frac{1}{2}, 1, \frac{3}{2}, 2, \frac{5}{2}, \dots$).
- **Exact No-Go for any single higher-spin irrep:** $2T(j)$ skips $3$ completely (and is even for $j = 1, \frac{3}{2}, 2$, not hitting another odd integer until $j = \frac{5}{2}$ where $2T = 35 \gg 4$).
- **Unique fermionic realization:** On a $w = 1$ tube, $\mathrm{SU}(2)_3$ **uniquely** requires $N_f = 3$ copies of the fundamental doublet $j = \frac{1}{2}$: $\mathbf{2}_{\mathrm{SU}(2)} \otimes \mathbf{3}_{\mathrm{flavour}}$ (6 complex Weyl / 3 Dirac doublets, matching Witten's `U(6)_1 supset U(1) x SU(2)_3 x SU(3)_2`).
- **Natural $2I$ / $A_5$ link:** Under $\mathrm{SO}(3)\downarrow I = A_5 = 2I/\{\pm 1\}$, $\mathbf{3}_{\mathrm{flavour}}$ is irreducible (the 3D vector irrep $\mathbf{3}$ of $A_5$, matching the 3-generation modular flavour triplet of Layer 10).
- **Scoped microscopic open problem:** Coupled with the Pauli-dipole Hopf-flux trapping mechanism ([microscopic_wall_semidirac.md](file:///Users/frederick/Dropbox/Computing/Course%20Work/Physics/PDF/Hopfion%20Series/src/hopfion-framework/notes/microscopic_wall_semidirac.md)), which explains how a 3+1D bulk-isotropic Dirac fermion traps 1+1D $v_z = v$ modes on a Hopfion wall, what remains open is a 3+1D index-theorem derivation explaining why a **single** $Q_H = 1$ tube traps chiral (rather than vector-like) modes in the specific multiplet $\mathbf{2}_{\mathrm{SU}(2)}\otimes\mathbf{3}_I$.

---

## 10. 3+1D Index-Theorem Check on Paper XIII's Wound Fibre Ripple & Exact Hopf-Spinor Jackiw–Rossi Chiral Zero Mode (2026-12-08)

### A. Exact No-Go for Pure $S^2$ Director Ripples ($F \wedge F \equiv 0$) `[E]`
In Paper XIII (`P13:sec:photon`, `P13:prop:fibre_field`), the photon is the curvature of the Hopf fibre connection $A_\mu = i z^\dagger\partial_\mu z$, $F_{\mu\nu} = -\tfrac{1}{2}\hat{\mathbf{n}}\cdot(\partial_\mu\hat{\mathbf{n}}\times\partial_\nu\hat{\mathbf{n}})$ (with `P13:prop:wound_vacuum` requiring a wound $2I$ vacuum texture for linear photon ripples, whose rank-2/rank-4 isotropy is now proved by `icosahedral_2I_rank4_isotropy`). Because $F$ is the pullback of the 2-form $\omega_{S^2}$ on the 2-manifold $S^2$, SymPy confirms identically for *every* smooth $\hat{\mathbf{n}}(t, \mathbf{x}) \in S^2$:
$$F \wedge F \;\equiv\; 0 \quad\Longleftrightarrow\quad \mathbf{E}\cdot\mathbf{B} \;\equiv\; 0 \quad (\forall\,\hat{\mathbf{n}}: \mathbb{R}^{3,1}\to S^2).$$
Hence pure $S^2$ director ripples cannot drive a 4D ABJ chiral index $\int F\wedge F$; trapping **permanent chirality** via a 3+1D index theorem requires stepping up from the base $S^2$ to the **Hopf spinor $z = (z_1, z_2) \in S^3 \cong \mathrm{SU}(2)$** (already introduced in `P13:eq:fibre_connection`).

### B. Exact Closed-Form Jackiw–Rossi Chiral Zero Mode on the $Q_H = 1$ Hopf Spinor $z_1$ `[E]`
On a degree-1 Battye–Sutcliffe Hopfion tube ($f(r) = 2\arctan(C/r)$), the smooth-core Hopf spinor $z \in S^3$ reproducing $\hat{\mathbf{n}} = z^\dagger\boldsymbol{\sigma}z$ is
$$z_1(r, \chi) = \cos\!\left(\frac{f(r)}{2}\right) e^{-i\chi} = \frac{r}{\sqrt{r^2 + C^2}}\,e^{-i\chi}, \qquad z_2(r) = \sin\!\left(\frac{f(r)}{2}\right) = \frac{C}{\sqrt{r^2 + C^2}}.$$
Unlike $\sin f(r)$ (which vanishes at both $r=0$ and $r=\infty$), $z_1(r,\chi)$ is an **exact Nielsen–Olesen / Jackiw–Rossi winding-1 vortex**: $|z_1(0)| = 0$ with winding $-1$ at the core and $|z_1(\infty)| = 1$ in the bulk. Coupling a 3+1D Dirac fermion via the Hopf-fibre gauge-invariant chiral Yukawa action ($q_L - q_R = 1$ under $z \to e^{i\lambda} z$, $A_\mu \to A_\mu - \partial_\mu\lambda$; Witten 1985 superconducting string):
$$\mathcal{L}_{\mathrm{JR}} = \bar{\psi}_L i\gamma^\mu(\partial_\mu - i q_L A_\mu)\psi_L + \bar{\psi}_R i\gamma^\mu(\partial_\mu - i q_R A_\mu)\psi_R - m\bigl(z_1\,\bar{\psi}_L\psi_R + z_1^*\,\bar{\psi}_R\psi_L\bigr)$$
admits by the exact Callias–Weinberg–Jackiw–Rossi index theorem ($\mathcal{I}_{\mathrm{JR}} = -\tfrac{1}{2\pi}\oint d\arg z_1 = +1$) **exact, topologically protected, strictly one-way chiral 1+1D zero modes** ($E = +v k_z$; opposite chirality $E = -v k_z$ on an antihopfion $Q_H = -1$). In the ungauged limit ($A_\mu = 0$), the exact closed-form zero mode is verified in SymPy to zero residual across all four Dirac components:
$$\psi_0(r, z) = e^{i k_z z}\,e^{-m\sqrt{r^2 + C^2}}\begin{pmatrix}0 \\ 1 \\ i \\ 0\end{pmatrix}, \qquad E(k_z) = +v k_z, \qquad \int_{\mathbb{R}^2}|\psi_0|^2\,d^2x = \frac{\pi(2mC+1)}{m^2}\,e^{-2mC} < \infty.$$
- **What this closes:** It resolves the chirality half of the Section 9 open problem — a $Q_H = 1$ Hopfion tube traps **strictly chiral** 1+1D modes ($E = +v k_z$, bulk gapped at $m$) directly from the Hopf spinor $z_1$ of Paper XIII via an exact 3+1D index theorem (no external light driving needed).

### C. Existing Proof-Layer Synthesis: Complete 9-Irrep $2I$ Filter for $N_f = 3$ `[E]`/`[I]`
Connecting existing proven nodes across Layers 7 (`2I_irreducible_characters`), 9 (`E8_248_branching` + `borel_de_siebenthal`), 10 (`flavour_group_is_hopfion_I`), and 17 (`witten_embedding` + `abanov_wiegmann_worldsheet_wzw_and_no_go`) tightly constrains the bulk flavour multiplet $\mathbf{2}_{\mathrm{SU}(2)} \otimes R_{2I}$:
1. **Exact 9-irrep $2I$ filter:** Across all 9 irreducible representations of $2I$ ($\mathbf{1}, \mathbf{2}, \mathbf{2'}, \mathbf{3}, \mathbf{3'}, \mathbf{4}, \mathbf{4'}, \mathbf{5}, \mathbf{6}$, $\sum d^2 = 120$):
   - All 4 spinorial irreps ($\mathbf{2}, \mathbf{2'}, \mathbf{4}, \mathbf{6}$) and bosonic $\mathbf{4'}$ have **even** dimension $\implies$ even WZW level $k$, **excluded** by the $\pi_4(S^2) = \mathbb{Z}_2$ / Chen–Kapustin center anomaly ($h_{k/2} = k/4 \implies k$ odd).
   - Bosonic $\mathbf{1}$ gives $k = 1$ (Abelian $\mathrm{SU}(2)_1$ — the unlocked $\mathbb{Z}_2$ neutrino sector).
   - Bosonic $\mathbf{5}$ gives $k = 5$ ($d_1(5) = 2.247 > V_{\mathrm{PDE}}(0) = 2.0546$ — **excluded** by the 3D PDE Route-D ceiling).
   - **Unique non-Abelian survivors across all 9 irreps of $2I$:** $\mathbf{3}$ and its Galois twin $\mathbf{3'}$ (dimension $N_f = 3$, the unique minimal faithful irrep of $I = A_5 = 2I/\{\pm 1\}$, since $A_5$ has **no** 2-dimensional irrep!).
2. **Matching Layer 9 & Layer 10:** Layer 10 already identifies the flavour group as $I = A_5 = 2I/\{\pm 1\}$ (whose minimal non-trivial irrep is $\mathbf{3}$), and deleting the mark-3 node of Layer 9's extended $\widehat{E}_8$ diagram yields $E_8 \supset (\mathrm{SU}(3)\times E_6)/\mathbb{Z}_3$ with $\mathbf{248}\supset(\mathbf{3},\mathbf{27})$ (while $\mathrm{SU}(5)$ contains $(\mathbf{3}_c, \mathbf{2}_L)$, matching Layer 17's $\mathrm{U}(6)_1 \supset \mathrm{U}(1)\times\mathrm{SU}(2)_3\times\mathrm{SU}(3)_2$).
3. **Honest remaining open step:** This proves that *given* a bulk $\mathrm{SU}(2)$ doublet carrying an irreducible non-trivial $2I$ flavour representation coupled gauge-invariantly ($q_L - q_R = 1$) to the Hopf spinor $z_1$, **$\mathbf{2}_{\mathrm{SU}(2)} \otimes \mathbf{3}_I$ ($N_f = 3 \implies \mathrm{SU}(2)_3$) is uniquely forced**. What remains open is deriving dynamically from a single 3+1D microscopic action (i) why the bulk fermion transforms in $\mathbf{2}_{\mathrm{SU}(2)}\otimes\mathbf{3}_I$ with $q_L - q_R = 1$, and (ii) why the 3D soliton selects $V^* = \varphi$.

---

## 11. Dynamical-Step Audit: $\frac{1}{1+\beta\rho}$ Screening & Fixed-Norm $S^3$ Texture No-Go (2026-12-08)

### A. Fixed-Norm $S^3$ Hopf-Spinor Matrix No-Go ($\det U \equiv 1 \implies \mathcal{I} = 0$) `[E]`
Attempting to realize the chiral Yukawa coupling via a full $\mathrm{SU}(2)$-invariant Higgs-like matrix $M(r,\chi) = U(r,\chi)\,\mathrm{diag}(m_1, m_2)$ built from the **fixed-norm** $S^3$ Hopf spinor $U = \begin{pmatrix}z_1 & -z_2^*\\ z_2 & z_1^*\end{pmatrix} \in \mathrm{SU}(2)$ ($|z_1|^2 + |z_2|^2 \equiv 1$ everywhere) **lifts the chiral zero mode**:
- By the 2D Jackiw–Rossi / Weinberg index theorem, $\mathcal{I} = \frac{1}{2\pi}\oint_{S^1_\infty} d\arg\det M$. Because $\det U \equiv +1$ everywhere ($z_2(0) = 1 \neq 0$ "escapes into the third dimension" at the tube core), $\det M = m_1 m_2 = \mathrm{const}$ has winding $0$, giving **$\mathcal{I} = 0$ identically**.
- Verified numerically (`dynamical_step_beta_rho_check.py`, `dynamical_step_beta_rho_check2.py`):
  - Equal masses ($m_1 = m_2 = 2, C = 1$): turning on $z_2$ lifts $|E_0|$ from $0$ ($z_2 = 0$) to $0.402$ ($z_2 = 0.25$), $0.794$ ($z_2 = 0.5$), and $1.524$ ($z_2 = 1.0$; at $mC = 4$, $|E_0| = 3.421$ out of bulk gap $4.0$).
  - Hierarchical masses ($m_1 = 2, m_2 \in \{1.0, 0.5, 0.2\}$): stays gapped at $|E_0| = \{0.844, 0.413, 0.154\} \approx 0.8\,m_2$; at $m_2 = 0$ the second flavour forms a gapless bulk continuum that hybridizes any would-be zero mode into a bulk resonance.
  - Turning on the chiral Berry/Hopf gauge field $a_\chi = -\cos^2(f/2)$ with $q_L - q_R = 1$ does **not** restore the zero mode once $z_2 = 1$ ($|E_0| = 1.567$).
- **Consequence for the remaining dynamical step:** Binding $k = 3$ chiral $\mathrm{SU}(2)$-doublet zero modes requires either (1) **radial core melting** ($|\Phi(0)| = 0$, lifting the fixed-norm $S^3$ constraint to a linear Higgs/Ginzburg–Landau core), (2) a **spectator internal $\mathrm{SU}(2)$ doublet** coupled exclusively to the scalar vortex component $z_1$ (breaking $\mathrm{SU}(2)\to\mathrm{U}(1)_{\mathrm{fibre}}$ in the Yukawa term, as in Section 10B), or (3) genuine 3+1D/framing inflow beyond $S^2$.

### B. Density-Feedback Denominator $\frac{1}{1+\beta\rho}$ / $\frac{1}{1+\beta\kappa}$ Across Fermionic Mechanisms `[E]`/`[O]`
1. **Pure 3D semi-Dirac vacuum polarization (wrong sign under $A_{\mathrm{eff}} = A_0/\sqrt{1+\beta\rho}$):** Replacing $A \to A_{\mathrm{eff}}(\rho_E) = A_0/\sqrt{1+\beta^*\rho_E}$ inside the *pure* semi-Dirac operator $H = A_{\mathrm{eff}} k_\perp^2\sigma_x + v k_z\sigma_y + m\sigma_z$ leaves the hard-plane log $\delta\varepsilon_\perp = \frac{\alpha}{6\pi v}\ln(\Lambda_{\mathrm{eff}}/\mu_{\mathrm{IR}})$ invariant while causing the easy-axis susceptibility $\delta\varepsilon_\parallel(m) = \frac{\alpha v}{12 A_{\mathrm{eff}} m} \propto \sqrt{1+\beta^*\rho_E}$ to **grow** ($\sim 10^{13}\times$ inside atoms) rather than screen, because $A_{\mathrm{eff}} \to 0$ collapses the transverse band to decoupled 1+1D wires instead of restoring 3D isotropy. Only a *perturbation* on top of an already isotropic kinetic term (Paper XIII's $H_{\mathrm{eff}}$ or the Pauli-dipole wall) screens cleanly as $\beta^*\rho_E \to \infty$.
2. **Jackiw–Rossi mass screening (topologically inert):** Replacing $m_0 \to m_{\mathrm{eff}}(r) = \frac{m_0}{1+\beta\kappa(r)}$ leaves $1+\beta\kappa > 0$ everywhere and $m_{\mathrm{eff}}(\infty) = m_0$, preserving the exact zero mode $\psi_0 \propto e^{ik_z z - \int_0^r m_{\mathrm{eff}}(r')|z_1(r')|\,dr'}[0,1,i,0]^T$ with $E = +vk_z$ and $\mathcal{I}_{\mathrm{JR}} = +1$ identically (merely broadening $\langle r\rangle/C$ from $0.76$ at $\beta = 0$ to $1.09$ at $\beta^* = 0.6944$).
3. **$V^* = \varphi$ energetics (still `[O]`):** In the $\frac{1}{1+\beta\kappa}$-screened Pauli wall $b_{\mathrm{fb}} = \frac{\mu_H B_z}{1+\beta\kappa}$, an occupied bound state has $\frac{\partial |E_0|}{\partial\beta} > 0$ past the spectral crossing (`+0.935` at $C=1, \mu_H=2.5, M_0=1, \beta^*=0.6944$, opposite to Hellmann–Feynman $\frac{\partial (J_{\mathrm{fb}}/2\pi)}{\partial\beta} = -0.990$). However, $\beta$ is a fixed Lagrangian parameter (not a dynamical field), and even if promoted to a modulus, $\frac{\partial E_{\mathrm{bos}}}{\partial\beta} + \frac{\partial |E_0|}{\partial\beta} = 0$ selects a continuous parameter-dependent root $\beta_{\min}(\mu_H, M_0, \mu^*, \lambda)$, not the exact algebraic WZW quantum dimension $V^* = \varphi = 2\cos(\pi/5)$.

---

## 12. 3D Hopfion–Skyrmion Isomorphism, 1-Loop Chiral Effective Action, and Kahana–Ripka Back-Reaction (2026-12-08)

Testing whether the 3+1D chiral fermion coupling to the full $S^3$ Hopf spinor matrix $U_{\mathrm{Hopf}}(\mathbf{x})\in\mathrm{SU}(2)$ unifies Root #1 ($V^* = \varphi$, $\tilde\beta^* = 0.03870$), Root #2 ($\tilde\varepsilon^* = 2.55\times 10^{-3}$), and Roots #3/#5 (chiral charge & $k = 3$) (`open_roots_attack.py`, `open_roots_attack2.py`):

### A. Exact 3D Hopfion–Skyrmion Isomorphism & Kahana–Ripka Spectral Flow `[E]`
1. **Exact spatial-rotation identity:** For the stereographic $Q_H = 1$ Hopf spinor $Z_1 = \frac{2(x+iy)}{r^2+1}$, $Z_2 = \frac{r^2-1+2iz}{r^2+1}$, the $\mathrm{SU}(2)$ matrix $U_{\mathrm{Hopf}} = \begin{pmatrix}Z_2 & -Z_1^*\\ Z_1 & Z_2^*\end{pmatrix}$ is identically a $90^\circ$ spatial rotation of the $B = 1$ hedgehog Skyrmion:
   $$U_{\mathrm{Hopf}}(x,y,z) \;\equiv\; U_{\mathrm{hedgehog}}(y,-x,z), \qquad F(r) = 2\arctan(1/r), \qquad b(r) = -\frac{4}{\pi^2(1+r^2)^3}, \qquad B[U_{\mathrm{Hopf}}] = -1 = -Q_H.$$
2. **Escapes the 2D fixed-norm $S^3$ no-go:** Coupling a bulk $\mathrm{SU}(2)$-doublet Dirac fermion via the full $\mathrm{SU}(2)_L\times\mathrm{SU}(2)_R$-invariant chiral Yukawa action $m\bar\psi(P_L U_{\mathrm{Hopf}} + P_R U_{\mathrm{Hopf}}^\dagger)\psi$ requires **no** ad-hoc $q_L - q_R = 1$ fibre-charge breaking and **no** radial core melting $|\Phi(0)| = 0$. Doubler-free Chebyshev spectral collocation on the exact $K = 0^+$ radial Dirac operator (`H12 = +d_r + 1/r - m sin F`, `H21 = -d_r + 1/r - m sin F`, SymPy-verified from 3D) confirms a deep spectral-flow valence mode crossing $E = 0$ at $mR_c \approx 1.38$ on $F_{\mathrm{Hopf}}(r) = 2\arctan(R/r)$ (reproducing the textbook Kahana–Ripka $mR_c \approx 2.04$ benchmark on $F_{\mathrm{exp}}(r) = \pi e^{-r/R}$), inducing quantized fermion number $B = Q_H = 1$ and Witten's $\pi_4(\mathrm{SU}(2)) = \mathbb{Z}_2$ spin-$\tfrac{1}{2}$ quantization iff $N_f$ is odd.

### B. Exact 3+1D 1-Loop Chiral Gradient Expansion & Hopfion Mapping `[E]`
1. **Exact constant-twist dispersion & Weyl-semimetal transition:** For $U(z) = e^{iqz\tau_3}$ ($Q = q/2$), the exact 4-band dispersion is $E_\pm^2(\mathbf{k}) = k_\perp^2 + (\sqrt{k_z^2+m^2} \mp Q)^2$, hitting a Weyl-semimetal transition at $Q = m$ ($q = 2m$).
2. **Exact UV-finite $O(Q^4)$ negative sign & vanishing higher terms for $Q \le m$:** Per complex Dirac species,
   $$c_4^{\mathrm{DR}} = -\frac{1}{12\pi^2} \quad\left(c_4^{\mathrm{3D\text{-}cutoff}} = -\frac{1}{15\pi^2}\right), \qquad c_6 = c_8 \equiv 0 \;\;(\forall\,Q \le m),$$
   verified both analytically (Beta-function + dim-reg) and numerically (`scipy.integrate.quad`, err $< 10^{-10}$).
3. **Exact mapping to Faddeev–Niemi $(\kappa, F^2)$ on the stereographic Hopfion:** Matching $c_4^{\mathrm{DR}}$ reproduces the exact Aitchison–Fraser (1984) / Diakonov–Petrov (1986) 1-loop 4-derivative static energy
   $$E_4^{\text{1-loop}} = \frac{N_f}{384\pi^2}\int d^3x\;\Bigl(-\operatorname{tr}[L_i,L_j]^2 - 2\operatorname{tr}(L_i L_i)^2 + 2\operatorname{tr}(\partial_i L_i)^2\Bigr),$$
   which gives Skyrme coupling $e = 2\pi$ at $N_f = 3$. On the conformal stereographic Hopfion ($|a_r| = |a_\theta| = |a_\phi| = 2/(1+r^2)$), the three integrals evaluate to $+96\pi^2$ (Skyrme $+\lambda_{\mathrm{ind}} F^2$, $\lambda_{\mathrm{ind}} = \frac{N_f}{128\pi^2}$), $-72\pi^2$ (symmetric quartic $-\mu_{\mathrm{ind}}\beta_{\mathrm{ind}}\kappa^2$, $\mu_{\mathrm{ind}}\beta_{\mathrm{ind}} = \frac{3 N_f}{2048\pi^2}$, exact density-feedback sign!), and $-8\pi^2$ (Laplacian), summing to a **strictly positive** total $+16\pi^2\cdot\frac{N_f}{384\pi^2} = \frac{N_f}{24} > 0$.

### C. Four Sharp Obstructions `[E]`
1. **$3.51\times$ mismatch & UV-log dependence on $\tilde\beta^*$:** The parameter-free 1-loop ratio is $\frac{\mu_{\mathrm{ind}}\beta_{\mathrm{ind}}}{\lambda_{\mathrm{ind}}} = \frac{3}{16} = 0.1875$, which is $3.51\times$ larger than the $V^* = \varphi$ target $\frac{\mu^*\beta^*}{\lambda^*} = 0.05348$; furthermore $\mu_{\mathrm{ind}} = \frac{3 N_f m^2}{32\pi^2}\ln(\Lambda/m)$ depends on the UV cutoff, and the constant-twist series truncates at $O(Q^4)$ ($c_6 = c_8 = 0$ for $Q \le m$) rather than resuming into $\frac{\kappa}{1+\beta\kappa}$.
2. **0+1D bound state vs. 1+1D worldsheet WZW:** The 3D $U_{\mathrm{Hopf}}$ coupling produces a 0+1D Kahana–Ripka level + Witten $\pi_4(\mathrm{SU}(2)) = \mathbb{Z}_2$, **not** a 1+1D $(t,z)$ worldsheet $\mathrm{SU}(2)_3$ WZW CFT (and the 5D $\mathrm{SU}(2)$ WZ form $\operatorname{tr}(L^5) \equiv 0$). Deriving the 1+1D worldsheet $\mathrm{SU}(2)_3$ WZW action still requires 1+1D chiral modes along the tube.
3. **Wrong Derrick sign for the $-0.69\%$ LSC gap:** Because the trapped Kahana–Ripka valence fermion lowers its energy as $R$ grows ($\frac{dE_{\mathrm{val}}}{dR} < 0$), it adds $R\frac{dE_{\mathrm{val}}}{dR} < 0$ to $\lambda J_4 = J_{2a} + \mu J_{\mathrm{vir}} + R\frac{dE_{\mathrm{val}}}{dR}$, pushing $\lambda J_4/K_{\mathrm{fb}}$ **down** (worsening the $-0.69\%$ gap instead of closing it).
4. **Extra Laplacian term:** $+2\operatorname{tr}(\partial_i L_i)^2$ is absent from Paper I's functional and destabilizes sharp (non-conformal) profiles.

---

## 13. Non-Perturbative Weyl-Phase Softening, Exact $2I$ $\ell = 6$ Molien Identities, and Unified Diagnosis of Roots #2, #4, and #6 (2026-12-08)

Verified in `roots_2_4_6_attack.py` and `bell_and_eps_check.py`:

### A. Non-Perturbative 3+1D Weyl-Phase ($Q > m$) Cancellation of $-Q^4/(12\pi^2)$ `[E]`
For a complex 3+1D Dirac fermion in constant chiral twist $U(z) = e^{2iQz\tau_3}$, above the Weyl-semimetal threshold $Q > m$ the exact non-analytic contribution
$$\Delta V_{\mathrm{Weyl}}(Q) = \frac{1}{3\pi^2}\int_0^{\sqrt{Q^2-m^2}}\bigl(Q - \sqrt{k^2+m^2}\bigr)^3\,dk$$
**cancels** the perturbative quartic $-\frac{Q^4}{12\pi^2}$ identically as $Q \gg m$, leaving exact **logarithmic gradient softening**:
$$V_{\mathrm{1-loop}}(Q) = \frac{m^2 Q^2}{2\pi^2}\ln\frac{\Lambda}{m} - \frac{Q^4}{12\pi^2} + \theta(Q-m)\,\Delta V_{\mathrm{Weyl}}(Q) \;\xrightarrow{\;Q\gg m\;}\; \frac{m^2 Q^2}{2\pi^2}\ln\!\left(\frac{\Lambda}{2Q}\right) + \frac{m^2 Q^2}{2\pi^2}.$$
Hence 3+1D chiral fermions naturally avoid a $-Q^4$ instability and soften gradient stiffness dynamically above $Q = m$, **but** the softening is logarithmic (UV-log dependent) rather than rational $\frac{\kappa}{1+\beta\kappa}$, and still does not lock $V^* = \varphi$ ($\tilde\beta^* = 0.03870$).

### B. Exact Molien $\ell = 6$ Identities for $\langle\sin^6\theta\rangle_{2I}$ and $\langle\sin^8\theta\rangle_{2I}$ — Pure Math vs. Tier-3 Phenomenology `[E]`/`[O]`
By Molien's theorem on $I = A_5 = 2I/\{\pm 1\}$, $\dim V_\ell^I = 0$ for $\ell = 1,\dots,5$ **and** $\ell = 8$, while $\dim V_6^I = 1$. Averaging over the six fivefold axes of the icosahedron therefore yields exact sphere-wide identities with **zero $\ell = 8$ residue** for any unit direction $\hat{\mathbf{u}}\in S^2$ in terms of Paper I's canonical degree-6 harmonic $I_6(\hat{\mathbf{u}})$ ($I_6(\text{5-fold}) = 1$, $I_6(\text{2-fold}) = -5/16$, $I_6(\text{3-fold}) = -5/9$, $1 - I_6(\theta) = \frac{21}{2}\theta^2$):
$$\langle\sin^6\theta\rangle_{2I}(\hat{\mathbf{u}}) = \frac{32}{75} + \frac{16}{525}\bigl(1 - I_6(\hat{\mathbf{u}})\bigr), \qquad \langle\sin^8\theta\rangle_{2I}(\hat{\mathbf{u}}) = \frac{128}{375} + \frac{512}{7875}\bigl(1 - I_6(\hat{\mathbf{u}})\bigr) \qquad (B_8 = 0.065016).$$
1. **Suggestive sign link to Root #2 ($\tilde\varepsilon^* = 2.55\times 10^{-3}$):** A **fermion** 1-loop Coleman–Weinberg expansion $-\langle\ln(1+S(\theta))\rangle_{2I} = -\frac{8}{15\varphi^6} + \frac{1}{2}\langle S^2\rangle_{2I} - \dots$ ($S = \sin^4\theta/\varphi^6$) carries a **positive** $+\frac{B_8}{2\varphi^{12}}(1 - I_6(\hat{\mathbf{u}}))$ term — selecting the **5-fold vertices** (same sign as Paper I's $+\varepsilon(1 - I_6)$, unlike boson loops or $-\tilde\beta^*\langle\sin^8\theta\rangle_{2I}$ which minimize at 3-fold faces). **Honest caveats:** (i) the dimensionless coefficient $B_8/(2\varphi^6) = 1.81\times 10^{-3}$ vs. $\tilde\varepsilon^* = 2.55\times 10^{-3}$ carries no numerical match on its own because the UV prefactor $\Lambda_{\mathrm{eff}}^4/(f_\pi^2/\lambda)$ is unknown; (ii) $I_6(\hat{\mathbf{u}})$ is a function of spatial propagation direction $\hat{\mathbf{u}}$ relative to the $2I$ frame, whereas Paper I's $I_6(\mathbf{n})$ is a potential on the target-space field value $\mathbf{n}$ (equating them requires spin–orbit/spatial–target locking, cf. `Q3`).
2. **Screened phenomenological alternative to Root #6 (Paper VIII Bell visibility tension — Q6 remains open):** Replacing Paper VIII's unscreened ratio ansatz $V = (3/8)/\langle\sin^4\theta\rangle$ by the alternative Tier-3 phenomenological ansatz $V_{\mathrm{phys}}(\mathcal{G},\rho) = \exp(-\langle S_{\mathrm{eff}}(\theta,\rho)\rangle_{\mathcal{G}})$ with the standard isotropic-$\rho$ formula $S_{\mathrm{eff}} = \sin^4\theta/[\varphi^6(1+\beta^*\rho)]$ avoids cancelling $\varphi^{-6}$ and $(1+\beta^*\rho)^{-1}$:
   - Dense terrestrial labs give $1 - V = O((\varphi^6\beta^*\rho)^{-1}) \to 0$ ($\mathrm{CHSH} \to 2\sqrt{2}$, **indistinguishable from standard QM in terrestrial tests**);
   - Under the standard isotropic-$\rho$ formula, $\langle S_{\mathrm{eff}}\rangle_{2I} = 8/[15\varphi^6(1+\beta^*\rho)]$ is **strictly isotropic (zero $\ell = 6$) at every $\rho$** and stays at $V_{\mathrm{void}}^{2I} = 0.9707$ ($\mathrm{CHSH} = 2.746 > 2$) even in empty void (single-axis empty-void 3D-vs.-2D contrast $0.878\%$);
   - An $\ell = 6$ sky modulation appears **only** under nonlinear $2I$ averaging — either averaging the exponential directly $\langle\exp(-S_{\mathrm{eff}})\rangle_{2I}$ ($\le 0.015\%$ at $\rho = 0$, scaling as $(1+\beta^*\rho)^{-2}$) or switching to the **separate** directional-denominator ansatz $S_{\mathrm{fb}} = (\sin^4\theta/\varphi^6)/(1 + X\sin^4\theta)$ ($\le 0.133\%$ at void-like $X = \beta^*\rho/\varphi^6 \sim 1$, untestable in terrestrial labs). Deriving the true visibility law $V(\mathcal{G},\rho)$ from first-principles decoherence dynamics remains open (Root #6).

### C. Structural Diagnosis of Root #4 ($\Delta_1 = (2136\varphi - 3392)/5 = 12.8240$) `[E]`
$\alpha_{\mathrm{geo}}^{-1} = \varphi^6/\sin^4(\pi/5) = 16\varphi^8/5 = 1/S(\pi/5) = 150.3319$ **never enters** the four-term $\alpha^{-1}(k) = 360/\varphi^2 - k/(2\pi) + \frac{1}{3k\varphi^6}(1 - \frac{1}{4\pi})$ formula, which starts directly at $\theta_G = k|2I|\operatorname{Tr}[\rho\,U_{\mathrm{mono}}] = 360/\varphi^2$ (ratio $\alpha_{\mathrm{geo}}^{-1}/\theta_G = 2\varphi^{10}/225 \approx 1.0933$). Thus $\Delta_1 = \alpha_{\mathrm{geo}}^{-1} - \theta_G$ is simply the offset between an unused bare proxy and $\theta_G$; the genuine open question at that node is why the bare orbifold unit is $360 = k|2I|$.

---

## 14. Pure-Vector Hopf-Flux Coupling, Massive Radial Binding vs. Aharonov–Casher Count, & Exact Goldstone–Wilczek Cohomological Fork (2026-12-08)

Verified in `cluster_c_attack.py` and `goldstone_wilczek_wzw_check.py`:

### A. Pure-Vector 3+1D Coupling: Aharonov–Casher Count ($q - 1$) vs. Massive Radial Well Binding at $q = 1$ `[E]`
Consider the fixed-norm, **pure-vector** ($q_L = q_R = q$, no ad-hoc $q_L - q_R = 1$ breaking, no radial core melting $|\Phi(0)| = 0$) 3+1D action coupled to Paper XIII's Hopf fibre connection $A_\mu^{\mathrm{Hopf}} = i z^\dagger \partial_\mu z$ ($\Phi_{\mathrm{Hopf}} = \int_{\mathbb{R}^2} B_z\,d^2x = 2\pi Q_H$) and Paper I's density-feedback screened chiral mass $m_{\mathrm{eff}}(r) = \frac{m_0}{1 + \beta\kappa(r)}$:
$$\mathcal{L}_{3+1\mathrm{D}} = \sum_{a=1}^{N_f} \bar\psi_a\Bigl[\,i\gamma^\mu(\partial_\mu - i q A_\mu^{\mathrm{Hopf}}) - m_{\mathrm{eff}}(r)\bigl(P_L h(t,z) + P_R h(t,z)^\dagger\bigr)\,\Bigr]\psi_a.$$
1. **4D $\to$ 2D LLL algebra & exact Aharonov–Casher count on $\mathbb{R}^2$:** On the spin-polarized subspace ($\sigma_z = +1$), the 4D Dirac matrices reduce with zero residual to 1+1D Abanov–Wiegmann. However, on non-compact $\mathbb{R}^2$ for total flux $\Phi = 2\pi q$, the Aharonov–Casher count of $L^2(\mathbb{R}^2)$-normalizable massless zero modes $\phi_m = (x+iy)^m/(r^2+C^2)^{q/2}$ is **$q - 1$**:
   - At **$q = 1$**: $q - 1 = \mathbf{0}$ normalizable massless LLL modes ($|\phi_0|^2 = (r^2+C^2)^{-1}$ diverges logarithmically on $\mathbb{R}^2$).
   - At **$q = 2$**: $q - 1 = \mathbf{1}$ exact $L^2(\mathbb{R}^2)$ massless LLL mode with $|\phi_0(r)|^2 = \frac{C^2}{\pi(r^2+C^2)^2} = \frac{1}{8\pi}\kappa(r)$, giving the exact expectation identity $\langle\phi_0|\frac{m_{\mathrm{eff}}(r)}{m_0}|\phi_0\rangle = \frac{J_{\mathrm{fb}}^{\text{1D-BS}}(\beta)}{J_{2\mathrm{iso}}^{\text{1D-BS}}(0)} = \frac{\arctan\sqrt{8\beta}}{\sqrt{8\beta}}$.
2. **Massive radial scalar-well bound state at $q = 1, \beta > 0$ (distinct from massless LLL):** In the massive radial Dirac operator with density-feedback well $m_{\mathrm{eff}}(r) < m_0$, a genuine $L^2(\mathbb{R}^2)$ bound state exists already at **$q = 0$** ($E_0 = 1.18779 < m_0 = 2.0$ at $m_0 C = 2, \beta^* = 0.6944$, unbinding to $+m_0$ as $\beta \to 0$). Adding $q = 1$ Hopf flux splits the spin-up/spin-down doublet ($m = 0$ drops to $E_0 = +0.936242$ with $u_{\mathrm{frac}} = 0.918$, exact dispersion $E(k_z) = \pm\sqrt{k_z^2 + E_0^2}$ to $<10^{-10}$, while $m = -1$ rises to $1.48519$). This sub-gap state comes from the massive radial density-feedback well split by $q = 1$ flux, **not** from an $L^2(\mathbb{R}^2)$ massless Aharonov–Casher LLL mode.

### B. Exact Cohomological No-Go ($\Omega^5(S^3)=0$) vs. Massive Bulk Two-Factor Goldstone–Wilczek Theorem `[E]`
Integrating out the **full massive 3+1D bulk fermion** (bound states + threshold + continuum) generates the Goldstone–Wilczek 5-form topological action $S_{\mathrm{top}} = \frac{N_f q}{24\pi^2}\int_{M_5} F \wedge \operatorname{tr}(L^3)$, which does **not** require a massless $\mathbb{R}^2$ Aharonov–Casher zero mode at $q = 1$ and exhibits an exact dichotomy across all 10 index pairs on $M_5 = \mathbb{R}^2_{r,\chi}\times B^3_{t,z,s}$:
1. **Single fixed-norm $S^3$ field ($U = h U_0$, $A = A[U]$):** The four index sectors evaluate symbolically (for all $f(r)$) to $(-6, +6, +6, -6) f'\sin f\,\det(v_2,v_3,v_4)$, summing **identically to $0$** because $F[U]\wedge\operatorname{tr}(U^{-1}dU)^3 \in U^*\Omega^5(S^3) \equiv 0$. A single fixed-norm $S^3$ field cannot generate a 1+1D worldsheet WZ term on its own.
2. **Two-factor target $S^2_{\mathrm{Hopf}} \times \mathrm{SU}(2)_{\mathrm{chiral}}$ ($\dim = 5$, $\Omega^5 \cong \mathbb{Z}\neq 0$):** When the pure-vector gauge flux $A_\mu^{\mathrm{Hopf}}$ belongs to the Hopfion tube ($\int F^{\mathrm{Hopf}} = 2\pi Q_H$) while $h(t,z) \in \mathrm{SU}(2)_{\mathrm{chiral}}$ is an independent chiral/Higgs/two-tube-exchange field, all cross-terms vanish and Sector $(r,\chi)$ of the massive bulk Goldstone–Wilczek anomaly yields the exact quantized 1+1D WZW term with **zero** $q_L - q_R = 1$ breaking and **zero** core melting:
   $$S_{\mathrm{top}}[A^{\mathrm{Hopf}}, h] = \frac{N_f q}{24\pi^2}\int_{\mathbb{R}^2\times B^3} F^{\mathrm{Hopf}}\wedge\operatorname{tr}(h^{-1}dh)^3 = N_f\,q\,Q_H\,\Gamma_{\mathrm{WZ}}[h] \;\xrightarrow{\;q=1,\,Q_H=1,\,N_f=3\;}\; 3\,\Gamma_{\mathrm{WZ}}[h].$$
   The microscopic worldsheet WZW question is thereby reduced to identifying the physical chiral $\mathrm{SU}(2)$ factor $h(t,z)$, while deriving $V^* = \varphi$ ($\tilde\beta^* = 0.03870$) from the 3D microscopic action remains the single deepest irreducible root.

---

## 15. Pre-Registered Four-Route Audit of $V^* = \varphi$ ($\tilde\beta^* = 0.03870$) — Null-Hypothesis Stop Rule Triggered (2026-12-08)

Testing four previously untested 3D microscopic routes directly on the converged $N = 256 / 128$ continuum Hopfion data (`track1_vstar_routes1234.py`, `track1_routes23_finish.py`):

1. **Route 1 — Exact Auxiliary-Field / Higgs-Modulus Legendre Dual (`FAIL`):**
   $$\frac{\kappa}{1+\beta\kappa} = \min_{\chi>0}\!\left[\chi^2\kappa + \frac{(1-\chi)^2}{\beta}\right], \qquad \chi^*(\mathbf{x}) = \frac{1}{1+\beta\kappa(\mathbf{x})},$$
   yields the exact structural split $J_{\mathrm{fb}} = E_{\mathrm{kin}}[\chi] + E_{\mathrm{pot}}[\chi]$ and $J_{\mathrm{vir}} = E_{\mathrm{kin}}[\chi] + 3 E_{\mathrm{pot}}[\chi]$ (standard 3D Derrick weights $1$ vs. $3$). At $V^* = \varphi$ ($N=256$, $J_{\mathrm{vir}}/J_{\mathrm{fb}} = 1.3634$), $E_{\mathrm{pot}}/J_{\mathrm{fb}} = 0.1817$ and $E_{\mathrm{kin}}/E_{\mathrm{pot}} = 4.504$ (neither Bogomol'nyi equipartition $1$ nor 3D virial $3$), and $dE/d(1/\beta) = +\mu E_{\mathrm{pot}} > 0$ strictly for all $\beta > 0$ even after adding $\gamma_\chi|\nabla\chi|^2$.
2. **Route 2 — $S^3$ Hopf-Bundle & Poloidal/Toroidal Stress-Energy Decomposition on $N = 256$ (`FAIL`):**
   On `axi_s2_p4_0_vphi_N256.npz`, the poloidal/toroidal gradient shares are $(0.812, 0.188)$ for $J_{\mathrm{fb}}$ and $(0.824, 0.176)$ for $J_{2a}$ (ratios $4.31$ and $4.69$, nowhere near $p_1/p_0 = \varphi$), the inner-tube energy fraction is $0.484$ (not $1/\varphi^2 = 0.382$), and on the stereographic Hopfion $|A|^2/(\tfrac{1}{4}|\nabla\mathbf{n}|^2) = \tfrac{1}{2}$ identically for all $\beta$.
3. **Route 3 — 3D Quantum-Fluctuation / Casimir Competition on $N = 128$ Hessian Spectra (`FAIL`):**
   Comparing all 7 sectors (`m0_even` through `m5_I`) of `stab_p4_0_beta0_N128.json` and `stab_p4_0_vphi_N128.json`, every non-zero-mode sector sits at the continuum scattering edge and shifts by $< 10^{-5}$ between $\beta = 0$ and $\beta^* = 0.6967$. Moreover, any semiclassical stationarity $d(E_{\mathrm{cl}} + \hbar\,\Delta E_{\mathrm{1-loop}})/d\beta = 0$ drifts continuously with $\hbar/f_\pi^2$ rather than locking an algebraic number $V^* = 2\cos(\pi/5)$.
4. **Route 4 — $\mathrm{SU}(2)_3$ Torus Partition Function $Z_{T^2}(iy) = \sum_j |\chi_j^{(3)}(iy)|^2$ (`FAIL`):**
   Modular $S$-invariance $Z(i/y) = Z(iy)$ (verified to $1.1\times 10^{-15}$) forces the unique extremum of $Z_{T^2}(iy)$ strictly to the $\mathrm{SL}(2,\mathbb{Z})$ self-dual point $y = 1.000000$ (not $\varphi$), while $F(y) = -\ln Z/y$ has no extremum at $\varphi$.

**Verdict (Null-Hypothesis Stop Rule):** Every classical, 1-loop, non-perturbative Weyl, auxiliary-field, $S^3$-bundle channel, 3D Hessian/Casimir, 1+1D boundary-RG (TBA), and torus-modular mechanism tested has failed to derive $\tilde\beta^* = 0.03870$ ($V^* = \varphi$) from the 3D microscopic action without assuming Route D / Affleck–Ludwig matching. $\tilde\beta^*$ (equivalently $V^* = \varphi$) should therefore be treated cleanly as an **axiomatic vacuum-scale / matching postulate** alongside $\lambda = \varphi^6$.












