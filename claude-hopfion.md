# Hopfion Framework — Geometric Base (read before re-deriving foundations)

Stable, load-bearing facts about the framework's geometry, so they are not
re-worked each session. Epistemic tags per CLAUDE.md §6:
**[E]** established/verified · **[I]** interpretive stance of the framework ·
**[N]** derived this program, in `notes/` (not yet in a paper) · **[O]** open.
Verify against the cited paper before building new results on any single line
(CLAUDE.md §1). Sources are Paper VII (`gravity/`) unless noted.

## 0. The unifying theme (one-paragraph frame)
- **[I]** One structured **2I condensate**; three ingredients, three roles — the series'
  through-line, literally its name ("the **density-feedback** Faddeev–Niemi Hopfion").
  - **(1) The 2I vacuum *classifies* (which structures).** Its finite McKay/ADE subgroups are
    the alphabet of matter (`notes/master_dictionary.md`, synced 2026-12-07): the sector ladder
    `N_sec=1` ν (`Q_H=1` unlocked `Z₂/SU(2)₁`) → `N_sec=2` charged lepton (true `Q_H=1`,
    Heegaard two-tube count `Q_DFH=2`, `2I/SU(2)₃`, `Q_group=10`) → `N_sec=3` baryon trefoil
    (true `Q_H=3`, `2T/(E₆)₁ ⊃ SU(3)₁^{×3}`, `Q_group=6`) → **D-type** dark (`2D₃, 2D₅` →
    `SO(10)₁, SO(14)₁`, beyond-SM). `|2I|=120=2³·3·5` fixes what exists and what cannot
    (**no E₇**, `48∤120`; `2D_n ⊂ 2I ⇔ n ∈ {2,3,5}`). The progression ν→lepton→trefoil→
    D-type **is** the McKay subgroup ladder of 2I (§8).
  - **(2) The semi-Dirac dispersion is the *anisotropy engine*.** `E²=A²k⁴sin⁴θ+v²k²cos²θ` (§3);
    the `sin⁴θ` threads the directional suppression `S_eff` (§3,§4), the Bell geometry-dependence
    (§7), the director-DM mechanism (§4), and the baryon-channel baryogenesis suppression
    (Paper XXII). *How it is anisotropic.*
  - **(3) Density feedback is the *forming/stabilising self-interaction*.** The additive
    unweighted-`J₄` density-feedback functional (`|∇n|²/(1+β*|∇n|²)`, continuum `β*=0.6944`
    at `ε=0` or `β*=0.6855, ε*=1.42×10⁻⁴`) modifies the bare Faddeev–Niemi Hopfion and makes
    the structures **physical** (mass-as-geometry, §2): stabilising the elementary charged lepton
    as a genuine 3D **local minimum** (`E=2933`/`2939.8`; spoke `m_e` residual `+0.22%` open;
    the earlier `-α/π` `0.013%` claim is retired); **saturating** for sharp tubes → confinement,
    the first-order adjoint-`Cl₃` Polyakov transition, baryogenesis (Paper XXII); **screening**
    the DM director (`S_eff` denominator); and, for the D-type, a **sterile Dirac relic**
    stabilised by `ℤ₄` spinor fusion (`SO(10)₁`/`SO(14)₁`, Paper XXI). *Why they form, weigh, and persist.*
  - So: **2I says *which*, the semi-Dirac dispersion says *how anisotropic*, density feedback says
    *why physical*.** [Session framing 2026-10-13, consistent with §§1–10; dark-sector program in
    `notes/fabric_cmb_hypothesis_and_plan.md`.]

## 1. Ontology — one structured condensate
- **[I]** Monistic geometry: the vacuum **is** a structured condensate ("the
  fabric"). There is no separate metric/substrate — the fabric is the thing the
  knots are made from; its geometry changes through its own self-interaction
  (density feedback). Gravity is a function of clustered density, not a fixed
  always-on background.
- **[E]** The vacuum carries **binary-icosahedral (2I)** structure. Under
  isotropic cosmic expansion the 2I symmetry is **preserved** (uniform scaling;
  only the scale grows) — no elongation/breaking, which would need anisotropic
  stretch (Phase 0, `notes/fabric_eos_plan.md`). **[N]**
- **[E]** One connected condensate **from the start** is the founding premise and
  the reason for the hopfion. The cosmology **inherits** this; it is not a new
  assumption (Paper VIII/IX; see §7).

## 2. Mass and temperature are geometry (emergent, not preconditions)
- **[I]** **Mass is output, not input.** `E=mc²` = **coherent geometric stress**:
  a stable, localized, conserved geometric configuration (a knot/texture). Do
  **not** treat "rest mass" as a precondition to look up — it is the downstream
  signature of a coherent lump. When testing whether something is matter-like,
  ask about the *configuration*, not a band-structure gap.
- **[I]** **Temperature = incoherent geometric stress** — disordered fluctuation
  energy that forms no stable knot (distributed, releasable). Cosmic evolution =
  geometric stress cohering from hot/soup to cold/structured as the fabric
  dilutes. (Working interpretation; no geometric *redefinition* of T is in a
  paper yet — `notes/recombination_cdm_brainstorm.md`.)
- **[E]** Cosmological-scaling equivalence used repeatedly: **a⁻³ (matter) ⇔ a
  temperature-INDEPENDENT, number-conserved coherent configuration** (fixed rest
  energy, or a field with m≫H). Anything whose energy scale rides the bath
  (∝T∝1/a) is **a⁻⁴ radiation**; anything frozen is **const (DE)**. So "does it
  cluster as CDM" is a question about temperature-independent coherent lumps, not
  about a mass parameter. **[N]** derivation in `notes/fabric_eos_plan.md`.

## 3. The semi-Dirac dispersion (the anisotropy engine)
- **[E] Two distinct semi-Dirac sectors — do NOT conflate their easy axes:**
  1. **Neutral condensate / director sector** (Paper VII `P7:eq:semidirac`, Papers X & XXII):
     `E² = A²k⁴ sin⁴θ + v²k² cos²θ`, from `H = A k_⊥² σ_x + v k_∥ σ_y`,
     `k_∥ = k cosθ` along the **radial condensate gradient** `ê_r = ∇ρ/|∇ρ|`, `k_⊥ = k sinθ`.
  2. **Charged-fermion Pauli-dipole wall sector** (Paper VII `P7:prop:pauli_dipole_wall`, `layer20:pauli_dipole_hopf_flux_semidirac_wall`):
     bulk empty space is **isotropic relativistic Dirac** (`b = 0`); the 2D critical semi-Dirac surface `|b(x)| = M_0` lives only on soliton walls with easy axis along `b ∝ B^Hopf`, which points **strictly tangent to the Hopf fibres** (`B^Hopf · ∇n_a ≡ 0` — distinct from both radial `ê_r` and target-space `n̂`). Pure bulk semi-Dirac cannot apply to IR charged fermions (`P7:rem:semidirac_scope`).
- **[E]** Dispersion anatomy (for either sector's local easy/hard split):
  - **easy / linear / light axis:** linear, `E = v k` → relativistic.
  - **hard / perpendicular axis:** quadratic, `E = A k²` → "heavy" = vanishing
    **group velocity**, **GAPLESS** (no rest-mass term; E→0 as k→0). "Heavy" is
    NOT a mass gap.
  - The heavy band carries the `sin⁴θ` of the directional suppression
    `S_eff = sin⁴θ / [φ⁶(1+β_*ρ)]` (Axiom A2). The same `sin⁴=(sin²)²` structure,
    via the pentagon `k+2=5`, fixes the **three fermion generations**.
- **[I]** This anisotropy does double duty cosmologically: radiation pressure /
  photon free-streaming run along the **easy-radial** axis; a configuration that
  avoids that pressure sits **hard-perpendicular**.

## 4. Director sector = dark matter (soft mode)
- **[E]** DM lives in the **orientation (director) field n̂** (Axiom A1), the soft
  mode — not in the scalar magnitude ρ. DM = **director strain**: the Frank
  elastic energy `F = ½∫[K_splay(∇·n̂)² + K_bend(n̂×(∇×n̂))²]` of the distortion.
  It gravitates (`E=mc²`) but has no EM coupling → invisible. Being **baryon-
  sourced**, the strain **tracks baryons** automatically (recovers the radial-
  acceleration relation with no tuned halo).
- **[E]** Stiffnesses have **opposite signs**: `K_bend>0` (stable),
  **`K_splay<0`** (unstable) → uniform director spontaneously develops a radial
  **splay/disclination** texture → `|∇n̂|~1/r`, `u~K/r²`, **`M_enc ∝ r`** → flat
  rotation curves (the signature of the splay-driven disclination; a defect-free
  director gives the Keplerian monopole).
- **[E]** **Coldness** is dynamical, not a gap: director speed
  `c_dir² = K/χ`; in the semi-Dirac medium χ (rotational susceptibility) diverges
  faster than K → **`c_dir → 0`** → cold, pressureless, no Jeans obstruction →
  clusters on all scales. (Splay channel: `c_dir²<0` = the instability.)
- **[E]** **`m_ξ ~ H₀`** — the director mass is ultralight (dark-energy sector).
  Consequence: at recombination `m_ξ ≪ H(z_rec)` → **Hubble-frozen, w=−1, DE-
  like** → it does NOT cluster then; the director-strain DM is **LATE (z~few)**.
- **[E]** **Acceleration scale:** strain overtakes Newton at `~cH₀`, matching MOND
  `a₀≈cH₀/(2π)`; the ratio (cutoff / semi-Dirac crossover) is of order **φ⁶** (the
  same normalization as `S_eff`). Magnitude is condensate-derived (from ρ_cond and
  m_ξ) to ~an order of magnitude, no galactic input; exact coefficient not derived.
- **[E]** **Polaron mass — resolves the `K_splay<0` sign paradox** (`P7:rem:polaron`).
  The gravitating/dynamical DM mass is the **effective inertial mass** of a baryon
  dressed by its comoving director distortion:
  `m_eff = (χ/3)∫|∇n̂|² d³x` — **POSITIVE by construction** (χ>0, integrand a sum of
  squares), so **the sign of K_splay never enters**. `K_splay<0` drives the texture's
  FORMATION (`c_dir²<0` in the splay channel), not the sign of the halo mass;
  formation and gravitating mass are cleanly separated. `|∇n̂|²~1/r²` → `m_eff∝r` →
  `M_enc∝r`, positive. **Drag** = the same dressing dynamically: the halo gives the
  standard gravitational **dynamical friction**; a further **elastic** drag (finite
  c_dir, set by the rotational viscosity γ_rot) would scale `F~V`, distinct from
  Chandrasekhar `1/v²` — a CDM-distinguishing signature, unpinned (γ_rot not fixed).
  [Was the A1 static-energy sign tension; `notes/single_galaxy_winding_analysis.md`.]
- **[I]** **CDM ontology — four states of the one condensate** (`P7:rem:cdm_ontology`):
  **baryon** = coherent **knot** (Hopfion, carries Hopf charge, EM-coupled); **dark
  matter** = coherent **deformation** of the director carrying **no Hopf charge** — a
  texture of the medium, not the knot — persisting via `c_dir→0` after the sourcing
  baryon moves on ("**stress without heat**"); **radiation** = *incoherent* thermal
  condensate excitations; **dark energy** = frozen vacuum. DM is not a particle but the
  cold, coherent, EM-neutral **deformation field** of the fabric. (Hopf charge here is
  relative to the ground state — §8.)
- **[E]** **Density-feedback screening → the RAR across ~30 dex** (`S_eff` denominator
  `(1+β_*ρ)`, §3): high-ρ → `S_eff→0` → director OFF → **no DM** (planets, Solar
  System, and cluster **cores**); low-ρ → max director → **max DM** (dwarfs); one law
  spans planets→dwarfs and gives **cored** (not cuspy) profiles. The same feedback that
  turns DM off in dense regions **screens clusters** — the wrong sign for the cluster
  deficit — so the galaxy/RAR mechanism is screening, but the **cluster** fix is the
  topological channel below, NOT screening.
- **[I/E]** **vs MOND** (`P7:rem:bullet`, `P7:rem:defect_network`): MOND = a force law
  slaved to the *local* baryonic `g_N` with universal `a₀`; the framework = a physical
  field with **inertia, topology, and decoupling** that merely *coincides* with MOND in
  the deep-`a₀` galactic regime. Same `a₀`, but the framework can carry mass the
  local-`g_N` law structurally cannot (next bullet). Bullet-cluster lensing/gas offset
  is the *expected* outcome (each galaxy's splay halo rides through collisionlessly;
  shocked incoherent gas seeds no splay) — `P7:rem:bullet`.
- **[N]** **Cluster-mass deficit — TWO pieces, not one** (user-approved 2026-10-13;
  `P7:rem:defect_network`; `notes/single_galaxy_winding_analysis.md`). Baryon-tracking
  strain (RAR, ~5× stellar) underestimates cluster lensing (~28×; ~5.6× BEYOND the RAR —
  different baselines, not a contradiction). The fix is NOT a baryon-tracking channel
  (those SCREEN, wrong sign) but the dark/topological sector in two complementary pieces:
  **(i)** the **D-type dark-Hopfion relic** (dark sector, §8 / Paper XXI) = the
  merger-INDEPENDENT collisionless **bulk** [O, conditional on the D-type existing]; and
  **(ii)** this director-sector **disclination-network channel** = the
  merger-DEPENDENT **modulation** (the falsifiable signature). For (ii): framework-specific,
  baryon-INDEPENDENT recovery — hierarchical/turbulent merger assembly traps disclination
  lines (**Kibble–Zurek**), frozen by `c_dir→0` → a persistent **fossil network**.
  `M_def/M_RAR ~ (R_cl/ξ_net)²`; recovers when the network freezes at the injection
  scale `ξ_net~ξ_turb~½R_cl` (subcluster merger scale), no free normalization beyond
  the `a₀` anchor.
  - **CONDITIONAL [O]**: 3D inertial sim (`defect_network_sim_3d.py`) — as `c_dir→0` the
    KZ tangle freezes at `c=ξ_net/ξ_turb→1` (recovers), but there is **no true plateau**:
    the defect-free ground state always wins eventually; `c_dir` sets only the coarsening
    **RATE** (`t_coarsen ~ 1/c_dir^{1.5–2}`, diverges as `c_dir→0`). "Frozen" is a
    **timescale** statement. Survival over a cluster age needs `c_dir ≪ ξ_turb/t_cl ~
    50 km/s` — the **SAME coldness** the sector already requires (§4). Recovery holds IFF
    `c_dir` is below that threshold; `c_dir` is cutoff-set, NOT derived. (Overdamped
    `c=2.77` and 2D `c≈2` were wrong-dynamics artifacts — the framework is INERTIAL,
    `χ∂²_t n̂=K∇²n̂`, not overdamped/diffusive.)
  - **[E] Three speeds — don't conflate**: (i) **signal** `c_dir=√(K/χ)→0`; (ii)
    **healing/annihilation** rate = a **mobility** (line tension K vs rotational
    viscosity γ_rot + inertia χ) — *this*, not the signal speed, sets network survival;
    (iii) **magnitude/DE** mode (`c_s = 1` for linear-in-`X` scalar-tensor, or dynamical
    `c_s² = (1 - β* ρ̇²)/(1 + 3 β* ρ̇²) < 1` for nonlinear `k`-essence; `c_s = c/φ` is
    **retired** in `P7:rem:cs_de`). **Topological protection**: a defect heals only by
    annihilation or core-melting, so fast smooth reconfiguration heals smooth strain but
    **cannot annihilate a disclination** — the fossil network is safe from it. γ_rot unpinned.
  - **[E] Falsifiable discriminator**: because the network slowly coarsens,
    recently-merged/disturbed clusters carry a **denser** network → **more** mass excess
    than relaxed clusters of equal baryon content. MOND: none; ΛCDM: excess tracks the
    halo, not the merger/relaxation state.

## 5. Magnitude sector = dark energy; scales
- **[E]** Scalar-magnitude perturbation sound speed (`P7:rem:cs_de`): **`c_s = 1`** identically
  for the linear-in-`X` scalar-tensor action `S_eff`, or dynamical
  **`c_s² = (1 - β* ρ̇²)/(1 + 3 β* ρ̇²)`** on timelike backgrounds for the nonlinear `k`-essence
  kinetic term — relativistic/smooth, **NOT** dark matter. The earlier **`c_s = 1/φ`** claim
  is **retracted** in Paper VII (`P7:rem:cs_de`).
- **[E]** **`Λ_cond = T_CMB (π²/150)^{1/4} ≈ 1.19×10⁻⁴ eV`**; condensate energy
  `ρ_CMB = 10 Λ_cond⁴` (Paper XII Theorem A exact arithmetic identity; product-energy
  Theorem E retired). `Λ_cond(T) ~ T ~ 1/a` with `T/Λ_cond(T) = (150/π²)^{1/4} ≈ 1.974`
  identically at every radiation epoch, so the condensate bulk tracks **radiation (a⁻⁴)**;
  the frozen attractor value is **dark energy (const)**.

## 6. Frames — Jordan vs Einstein (avoid the recurring trap)
- **[O]** Under `Λ_UV = M_Pl/φ⁶`, the one-loop non-minimal coupling is **weak**
  (`ξρ_∞/(M_Pl²/2) ≈ 1.59×10⁻⁵`; Paper VII formally retracted the earlier `1+3φ⁷ = 39φ+25 ≈ 88`
  strong-NMC claim). Consequently, reconciling `m_ξ ≈ 213 H₀` (the `φ²⁰` value) with late-time
  Hubble freezing (`m_ξ ≲ H₀`) is explicitly flagged as an **open tension** in Paper VII (l.1375).
- **[E]** **φ-power discriminator:** *physical/topological* powers are real
  (WZW/Bogomolny `λ=φ⁶`, `α⁻¹=360/φ²`, `ω_BD∝φ¹²`); *scalar-tensor-norm* powers
  are **frame artifacts** (`m_ξ φ²⁰`, `r_V∝φ⁻⁸ᐟ³`, `m_g∝φ⁻⁸` — Jordan-only, no
  observable depends on them); `Λ_UV~φ⁶=4π√2` is a ~1% coincidence.
  Cassini is secured frame-robustly by the **chameleon**, not by r_V.
- **[E]** Induced gravity is **flux-primary**: `G_N = G_src²/(4πφ⁶)`;
  `Λ_UV = M_Pl/φ⁶ ≈ 0.0557 M_Pl` is a **tower** relation (gap = 3 steps = φ⁶), and
  `Λ_UV` sub-Planckian is load-bearing (inflation `P_s ∝ (Λ_UV/M_Pl)⁸`).

## 7. Nonlocality without signaling (Bell mechanism) — Papers VIII, IX
- **[E]** Paper VIII (`main_paper8.tex:334, :478, :633`): the condensate
  orientation **n̂ is a single SHARED field quantity**, a boundary condition fixed
  at pair creation. Correlations arise because both sites probe the **same
  geometry** — **no signal travels**; detectable signals / back-action propagate causally
  at `≤ c` (the earlier `c_s = c/φ` quote is retired per `P7:rem:cs_de`); the
  currency is "the **geometric cost** of the ℍ→ℂ reduction." Realistic +
  deterministic at field level. Apparent nonlocality = shared geometry, not FTL.
- **[E]** Paper IX proves a **diagonal/LHV no-go theorem** (any frozen LHV or
  `|φ⟩`-diagonal observable obeys `CHSH ≤ 2`; the earlier `8/3` lepton CHSH ceiling and
  post-hoc rescalings are **retired**), while global Malus reconfiguration reproduces
  `E(α,β) = -cos(2(α-β))`, strict no-signaling, and `CHSH = 2√2` with zero rescaling.
- **[I]** Cosmological use: a globally-correlated fabric configuration + c-limited
  visibility (the "smoke-ring") is the SAME mechanism (would also address the
  horizon problem). Structure is global; the readout is causal.

## 8. Sector ladder and Master Charge Dictionary (synced with `notes/master_dictionary.md`)
- **[E]** **Authoritative Tier-1 rule (`notes/master_dictionary.md`):** never use bare `Q`.
  Always distinguish four distinct quantities:
  - **`Q_H ∈ π₃(S²) = ℤ`**: true **additive** Faddeev–Niemi Hopf invariant
    `Q_H = ∑ slk(γ_a) + 2 ∑_{a<b} lk(γ_a, γ_b)`.
  - **`Q_DFH`**: **non-additive** `S³` Heegaard two-tube count (inner core solid torus
    `n⁻¹(-e₃)` + complementary outer vacuum solid torus `n⁻¹(+e₃)`). In the actual 3D PDE
    solver (`two_tube_link3d.py`, `proof/layer4.py`, `proof/layer11.py`), the elementary
    axisymmetric charged-lepton equilibrium has **true `Q_H = 1`** and **`Q_DFH = 2`**
    (one localized energy torus in `ℝ³`, two complementary linked solid tori in `S³`).
  - **`N_sec ∈ {1, 2, 3}`**: matter sector-ladder index (`1` = neutrino, `2` = charged lepton,
    `3` = baryon trefoil), separating the 1–2–3 subgroup ladder cleanly from `π₃(S²)`.
  - **`Q_group(G) = max_{g∈G} ord(g)`**: maximal element order (`10` for `2I`, `6` for `2T`,
    `2` for `ℤ₂`).
- **[E]** **Audited sector table (McKay Rule 3 + Rule 1 for `2I`; CIZ `k=h-2` retired):**
  - **Vacuum / Meson / Pion (`Q_H = 0`)**: bare condensate or spin-`0` soliton–antisoliton
    (`q q̄`, colour singlet). Strictly distinct from the `Q_H = 1` Majorana neutrino!
  - **Neutrino (`N_sec = 1`, `Q_H = 1` unlocked, `ℤ₂ ↔ Â₁ → SU(2)₁`, `Q_group = 2`)**:
    single unknotted `ℤ₂` tube without `2I` two-tube locking; Majorana (`j* = j = 1/2`,
    `1/2 × 1/2 = 0`, `dim_q = 1`); colour-free (`gcd(2,3)=1`); pairs with `SU(2)₃` via the
    exact GKO coset `(SU(2)₃ × SU(2)₁)/SU(2)₄ = M(5,6)` (`D₄` 3-state Potts). (`42 meV` and
    permutation PMNS retired in Paper XVII.)
  - **Charged lepton (`N_sec = 2`, true `Q_H = 1`, `Q_DFH = 2`, `2I ↔ Ê₈ → SU(2)₃`, `Q_group = 10`)**:
    axisymmetric PDE 3D local minimum at `β* = 0.6944` (`ε=0`) or `β* = 0.6855, ε* = 1.42×10⁻⁴`
    (`E = 2939.8`). Uses Rule 1 (`2(k+2) = Q_group(2I) = 10 ⇒ SU(2)₃`) because `(E₈)₁` has
    only `1` primary. Colour-invisible (`Hom(2I,U(1))={1}`, `Aut(Ê₈)={1}`).
  - **Composite Hopf link `T(2,2)` (`Q_H = 2`)**: two linked localized core tori (`lk=1, slk=0`),
    carrying **twice** the Hopf charge of a single charged lepton (`Q_H=1`). The topological
    reconnection `T(2,2) + T(2,2) → T(2,3) + U` is `Q_H: 2 + 2 → 3 + 1` (producing a `Q_H=1`
    Majorana twist soliton, NOT a spin-`0` `Q_H=0` pion; earlier `e⁻+π⁺→p` / `e⁻+e⁻→p+ν̄`
    particle reactions are retired in Paper XVIII).
  - **Baryon trefoil (`N_sec = 3`, true `Q_H = 3`, `T(2,3)`, `2T ↔ Ê₆ → (E₆)₁ ⊃ SU(3)₁^{×3}`,
    `Q_group = 6`)**: colour `ℤ₃ = Hom(2T,U(1))` and `Aut(Ê₆) ⊃ ℤ₃` (note `Out(2T) = ℤ₂`,
    NOT `ℤ₃`); exact SM `ℤ₆` rule `t/3 + I + Y/2 ∈ ℤ ⇒ Q_em ∈ {+2/3, -1/3}`. Free trefoil
    has `Norm(V_free(q_5)) = 11` vs. 2-component satellite unit norm `1`. **Open 3D PDE
    tension:** at `N=128` (`h0=0.125`, step 350) in the additive+`2I` functional (Paper XVI
    §12.4), the `Q_H=3` unknot ring converges smoothly to a bound plateau (`E = 6765`,
    `V = 1.615 ≈ φ`, zero slip) while the `Q_H=3` trefoil remains intact through step 350
    (showing the `N=64` pinch was a coarse-grid artifact) yet sits `1.81×` higher (`E = 12219`,
    `1.39×` above `3E_1`, still relaxing; `1000+` step continuation pending to test metastability).
  - **Dark sector (`2D₃, 2D₅ ⊂ 2I` → `SO(10)₁, SO(14)₁`)**: `48 ∤ 120` forbids `2O/E₇`;
    `2D_n ⊂ 2I ⇔ n ∈ {2,3,5}`; `ℤ₄` spinor fusion (`s*=c`, sterile Dirac candidate);
    `T_s = -2T_0` obstructs odd-quarter closure for all `r ≥ 1` (Paper XXI).

## 9. Standing cosmological status (the recurring "CDM gap")
- **[I]** **Frame the gap as a REGIME, not a missing particle.** CDM is a theory;
  "cold particle" is its construct (50 yr null direct detection). The data are
  gravitational (rotation curves, lensing/Bullet, CMB peaks, LSS, BAO); "3rd peak →
  Ω_cdm" is a GR-internal interpretation, not a datum. The framework's Frank-elastic
  mechanism *already* reproduces the galactic data particle-free (flat curves, RAR/
  a₀, no BAO shift) but is a **low-density/low-accel** mechanism that **screens to
  ≈GR at recombination** (phaseA) — so it goes quiet exactly where the 3rd peak
  lives. This is the **relativistic-MOND frontier** (nails galaxies, hard at the CMB
  peak), a shared problem of all medium/elastic DM theories — OPEN, not falsified
  (Paper VII hedges "not fixed here"). Real target: extend the elastic mechanism
  into the high-density regime (an unscreened, recombination-active piece), yielding
  a falsifiable CMB prediction that may DIFFER from ΛCDM — don't chase Ω=0.26.
- **[E]** Framework **derives**: late-time galactic DM (director strain, z~few),
  dark energy (frozen vacuum, Λ_obs), baryonic matter (Hopfions, Ω_b~0.05),
  radiation (thermal condensate).
- **[O]** Framework does **NOT** derive the **recombination cold-matter budget**
  (`Ω_DM≈0.26` at z~1100). All internal routes are exhausted at the calculation
  level (`notes/fabric_cmb_hypothesis_and_plan.md`): route 1 (isotropic bulk,
  radiation-like), route 1′ (no temperature-independent coherent non-baryonic lump
  at recombination — textures order too late), route 2 (local fifth-force ~89×
  weak) — these are the DIRECTOR / modified-gravity routes, and they ARE exhausted.
  **Current honest status = OPTION 3, in the precise sense placed-not-derived:** the
  DARK-sector channel (the D-type dark Hopfion, Papers XXI/XXII) PLACES Ω_DM as a cold
  relic (P22 two-epoch), but its **existence/realization is open**, so Paper XXI keeps
  `Ω_DM≈0.26` an **input** (l.460). Not "unexplained" — placed, pending the D-type. 
- **[E]** **Why the gap is structural (do not re-litigate).** Paper VII's own IC
  section (`P7:rem:reheating_IC`, `P7:sec:dm_ic`) already states it: the two cold
  director-sector components each fail for recombination — the **baryon-sourced
  strain** is adiabatic but tracks baryons (only Ω_b≈0.05), and the independent
  **splay texture** is ultralight → Hubble-frozen → "orders only at z~0, absent at
  recombination," *and* is **isocurvature** (peaks need adiabatic). The "no
  feedback" that exists (`P7:rem:lorentz`, l.549) is high-ρ **screening**
  (S_eff→0) — it turns the director *off* in dense regions, the wrong sign for
  clustering. The missing ingredient is a non-baryonic, unscreened, **non-
  ultralight** (m≫H_rec), adiabatic configuration. This no-go is about the **ρ-magnitude
  and director/orientation sectors**: a knot in the **ρ-magnitude sector IS vacuum
  structure** (ρ = the DE/magnitude sector, §5) → DE-like (const) or radiation, not a⁻³
  cold matter; and the director sector's only mass scale is m_ξ~H₀, welded to DE, so the
  very ultralightness that unifies late-DM + DE forbids an early cold component there.
  (Density feedback `(1+β_*ρ)` is NOT a darkness criterion — it is the *universal*
  vacuum-structure self-interaction acting on every rung; it neither makes nor unmakes
  "dark".) **The escape is a DIFFERENT SECTOR, not a tuning of these: the D-type dark
  Hopfion** (Paper XXI — the dicyclic 2D_3/2D_5 completion of the ADE ladder), which is
  dark **because it is sterile**: no quantised SM charge, **Dirac** (a conserved
  dark-number U(1)), stabilised by the **SO(10) spinor matter-parity** (its Z₂ the
  discrete remnant), a **gravitating, EM-dark, cold (a⁻³) relic**. Its darkness and
  coldness come from the sterile spinor sector, not from feedback. Paper XXII (two-epoch)
  **places** this relic as the recombination CDM; Paper XXI keeps Ω_DM an **input**
  (l.460). So option 3 survives only in the precise sense **placed-not-derived** — the
  D-type is an EXPLORED lead whose open piece is its **existence/realization**
  (allowed-not-forced, realization unforced, numerics wall-gated), NOT the identification.
  Full chain in `notes/fabric_cmb_hypothesis_and_plan.md`; memory [[dark-hopfion-cdm-lead]].
- **[I]** **Two-cooling picture (one-line frame for the gap):** as the one
  condensate cools it holds structure in stages — the **charge sector** locks up at
  recombination (z≈1100, α-governed: atoms bind, photons decouple → Ω_b≈0.05), the
  **director sector** long-range-orders only much later (z≈0–few). CORRECTION: Λ_cond
  TRACKS T (Λ_cond=0.506 T_CMB), so T/Λ_cond≈2 at ALL epochs — the medium is
  perpetually MARGINALLY disordered (near-critical), NOT "2000× too hot" at
  recombination (an earlier error that used Λ_cond today). Long-range ordering is
  Hubble-gated (m_ξ~H₀→z≈0), not thermal. So transient/pretransitional order IS live
  at recombination — but the baryon-sourced strain ENERGY is capped at ρ_cond (~ρ_b,
  radiation-like) while CDM needs ~5 ρ_b (Phase 0.1, `phase0_strain_energy.py`: ≥4.5×
  short). The gap survives on ENERGY, not on temperature. The sectors are related at
  the **root** (one 2I/WZW knot — Paper III, "two constants from one knot"), but
  root-related ≠ one supplies the other's scale: α is a dimensionless 2I angle,
  the director mass a dimensionful scale welded to DE. **[E]** the welding is
  structural and sharp: the DM/orientation sector's **entire UV cutoff** is
  m_ξ~H₀, and m_ξ²=φ²^Q·Λ_obs·M_Pl⁴ (Q=10) anchors it to Λ_obs at the field-
  equation level — the whole sector lives at ≲H₀, so there is **no** higher
  director scale to find without severing the DE anchor. Pursuing a second, non-DE
  orientation scale needs new physics (a second orientation sector); program
  **parked** pending that — `notes/nondeweld_director_scale_program.md`.

## 10. How to test in this framework — recurring traps (pick the right instrument)
General verification discipline is in CLAUDE.md §§1,3,4,6. These are the
framework-SPECIFIC ways a test gives a wrong answer through the wrong instrument;
each cost a real detour this session.
- **The elementary charged lepton is `Q_H = 1` (`Q_DFH = 2` Heegaard tubes: inner core torus `n⁻¹(-e₃)` + outer vacuum complement `n⁻¹(+e₃)`, §8). Never confuse `Q_DFH = 2` with an additive `Q_H = 2` two-core Hopf link**, and never
  infer a director/spinor ansatz for an existing solver field — ask the author for the construction. The
  odd/even structure in converged local-minimum fields is deliberate (keeps the geometry aligned on the
  equilibrium); do not smooth or average it — the field degrades off the minimum.
- **Anisotropy vs. orientational averaging — explicit three-regime scope rule:**
  - *Single-axis / soliton-wall / director-strain observables* (Paper I's $J_{2a}$ profile on a single soliton, Paper X/XXII resolved semi-Dirac thermal traces): **never isotropically average** — the physics lives on the resolved axes (easy vs. hard, the `sin⁴θ` structure, directional pressure-decoupling). Averaging over θ washes out the result (e.g., Gate 1's angle-average gave "radiation-like", whereas the anisotropic route 1′ was the right frame).
  - *Single fixed-$2I$-orientation average* (`layer20:icosahedral_2I_rank4_isotropy`): averaging over the 12 fivefold vertices / 60 rotations of ONE fixed $I \subset \mathrm{SO}(3)$ orientation gives exact rank-2 and rank-4 isotropy ($\langle\sin^4\theta\rangle_{2I} = 8/15$) and leaves the **first nonzero directional harmonic at $\ell = 6$** ($13/75$ vertex vs. $17/135$ face vs. $1/7$ iso).
  - *Randomly oriented multi-domain average* (cosmological line-of-sight $\mathrm{SO}(3)$-Haar average over independent domains): washes out **every** multipole $\ell \ge 1$ identically (no $\ell = 6$ residual either; only $\sim 1/\sqrt{N_{\mathrm{dom}}}$ random-walk fluctuations). Never conflate the single-$2I$-orientation $\ell = 6$ residual with a random-domain average.
- **A linear-dispersion gap tests FLUCTUATIONS, not COHERENT configurations.**
  `E(k)` describes small modes (phonons/Goldstone); it does NOT bound the
  gravitating energy of a large-amplitude coherent texture/defect (its energy is
  Frank/gradient energy, non-perturbative). *This session:* the route-1′ "mass
  gate" read the gapless band and under-answered. For "does it gravitate as
  matter," ask about **coherent configurations** (solitons/defects/windings),
  never a band gap. (See §2: mass is emergent — test the configuration, not a rest
  mass; for matter-scaling test temperature-independence + number-conservation.)
- **Don't assume gravity is LOCAL modified-Poisson without checking Paper VII's
  actual source structure.** Density feedback / geometric-cost / shared-n̂ (§7) may
  carry a nonlocal source term; a local `∇²Φ=4πG_eff δρ_local` calc silently
  excludes it. *This session:* `phaseA` assumed local; the Bell reframe implied
  nonlocal. Establish local-vs-nonlocal before trusting a local perturbation calc.
- **Flag cutoff-SET magnitudes as not-derived.** Several Paper VII results are
  explicitly cutoff-dependent ("not fixed here"): the acceleration scale, whether
  the elastic strain dynamics act on galactic timescales, the strain magnitude.
  Signs/scalings are robust; specific numbers are not. Don't quote a cutoff-set
  value as a derived prediction.
- **Run the Jordan/Einstein discriminator on any φ-power before trusting it**
  (§6). A scalar-tensor-norm power (`φ²⁰`, `φ⁻⁸ᐟ³`, `φ⁻⁸`) is likely a frame
  artifact; a topological/WZW power (`φ⁶`, `φ¹²`, `360/φ²`) is physical.
