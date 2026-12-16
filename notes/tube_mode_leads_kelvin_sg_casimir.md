# The Q_H tube's excitation spectrum: Kelvin / sine-Gordon / Casimir -- consolidated
Consolidated 2026-10-21 from the 2026-09-27 brainstorm thread. The full pre-consolidation thread
(the mode hunt and its retractions) is in this file's git history. Authoritative: Paper XVIII
(P18:prop:linear_kelvin, P18:eq:confined_mach), the Lead-C decomposition in Papers IV/XI/XVII
(the -3/400 correction), scripts in src_paper20. Memory [[tube-mode-leads]] (NB: fix its stale
"product-modified kinetic" -> TEXTBOOK, see Lead B). Tags per CLAUDE.md sec.6.

## TWO SECTORS, not one cluster [corrected 2026-09-27]
The opening unification ("all three are one object seen three ways") is SUPERSEDED. Lead B's speed
check split them:
- **MAGNITUDE / sound sector (A + C are ONE object):** Kelvin bending ripples (c_s=c/phi fast) + their
  Casimir zero-point (= the c/24 already inside the -3/400 lepton correction). These WELD together and
  onto the existing mass formula.
- **DIRECTOR / orientation sector (B, SEPARATE):** the framing-twist sine-Gordon is a COLD director mode
  (c_dir=sqrt(K/chi)->0), NOT the magnitude waveguide cutoff, and does NOT weld onto the mass formula.
Twist (director) vs bending (magnitude) are distinct modes -- do not conflate (the earlier "SG gap = P18
waveguide cutoff E_c" was wrong; E_c is the magnitude/sound cutoff, c_s=c/phi).

## Lead A -- Kelvin waves = LINEAR (tense string), not classical quadratic  [E]
`kelvin_bending_dispersion.py` + `kelvin_B_convergence.py`: bent tube x_c(z)=A sin(kz), Faddeev energy
dE = T k^2 + B k^4. T DOMINATES; B is tiny POSITIVE after resolution convergence (coarse negative B was a
(kh)^2 finite-difference artifact; B/T~1e-4-7e-4 -> crossover ell=sqrt(B/T)~0.01-0.03 a, DEEPLY sub-tube).
=> the tube is a PURE-TENSION string, LINEAR dispersion omega = c_s k at ALL physical wavelengths (>~a); the
quadratic regime is unreachable (below tube thickness).
- **Physical crux**: the framework tube is INERTIAL (local chi, chi d^2_t n = K grad^2 n; mass-as-geometry ->
  real line mass) -> wave-on-a-string -> LINEAR -> low-order (3-wave/acoustic) cascade. A CLASSICAL vortex is
  INERTIALESS (non-local self-induction) -> QUADRATIC -> SIX-wave cascade.
- **Barckicke PRL (arXiv:2607.07535) CHECKED**: a classical bathtub vortex, observed SIX-wave resonant
  cascade = the thin/quadratic regime = the OPPOSITE of the framework tube. Not a contradiction (different
  system); it SHARPENS the framework's DISTINGUISHING PREDICTION: a tense/inertial filament shows LINEAR
  Kelvin and NO six-wave signature. [linear-vs-quadratic + inertial-vs-inertialess: E; exact 3-wave order
  follows from linear dispersion by standard weak-turbulence: N.]
- **RETRACTED (see Dead ends): the bending SPEED c_s=c/phi.** Robust content = the linear SHAPE + the
  local-tension-vs-nonlocal-self-induction distinction; the absolute speed is a framework input (chi).

## Lead B -- the framing twist IS a sine-Gordon, in the COLD director sector  [E]
`cable_twist_potential.py`: two overlapping director strands, E vs relative framing Dtheta=theta1-theta2:
- **V(Dtheta) = V0(1 + cos Dtheta)** -- Fourier k=1 dominant (k>=2 each <7.5%); period 2pi -> the kink is a
  full 2pi relative twist = one twist quantum. **Vacuum at Dtheta=pi (ANTI-aligned strands)** -- consistent
  with the inner/outer two-tube anti-structure of Q_H=2. V0 is OVERLAP-driven (falls sharply, ->0 past d=2a).
  Small k=3 harmonic (~7%) = possible 3-fold (colour/mod-3) hint, NOT claimed.
- **Kinetic term is STANDARD / TEXTBOOK** [E, `cable_twist_kinetic.py`]: small oscillation delta-phi about the
  vacuum gives a CLEAN linear y-vs-k^2 (K_eff k^2 + V''), i.e. standard quadratic gradient + cosine potential.
  (The earlier "sub-quadratic / product-modified SG" was a PROBE BUG -- non-integer q wound through the
  potential as a soliton lattice; RETRACTED. The NET paragraph of the old note and MEMORY.md still carry the
  stale "product-modified" -- fix to TEXTBOOK.)
- **Sector: COLD director** [E, `cable_twist_solitonwidth.py`]: the framing rotates n with |n| fixed = pure
  orientation -> c_dir=sqrt(K/chi)->0. So it is NOT the P18 magnitude waveguide cutoff (c_s=c/phi). Distinct
  from Lead A.
- **Soliton width xi = sqrt(K_eff/V'') = 3.60 = 0.93 R** [E] (R=R0+r0=3.87) -- the twist quantum is KNOT-SCALE;
  a twist cannot localize below the knot size.
- CAVEATS: V0 absolute magnitude is grid/profile-dependent (robust = the k=1 FORM, the overlap SCALING, the
  anti-aligned vacuum). Machinery (twist solitons/breathers, knot-scale width) is real but does NOT give the
  quark mass (the mass is algebraic/WZW; twist Faddeev energy ~Tw^{1.5-2.8} is not the mass -- quark note).

## Lead C -- the Casimir is the c/24 ALREADY inside the -3/400 lepton correction  [E, resolved]
`casimir_qh2_lepton.py` (exact, sympy): SU(2)_3 has c=9/5, h_{1/2}=3/20, Casimir c/24=3/40, T_{1/2}=3/40.
The electron correction -3/400 = -T_{1/2}/Q_group (Q=10) reproduces EXACTLY. Decomposition: Casimir
(+c/24)/Q = +3/400 (mass enhancement) PARTIALLY CANCELLED by -(h_{1/2})/Q = -6/400 -> net -3/400.
Physical link: Lead-A trapped LINEAR ripples on the closed lepton loop = a 1D CFT on S^1 whose zero-point
E_Cas = -(pi c_central/6)(hbar c_s/L) ~ c_central = the -c/24 term. So -c/24 is the ALGEBRAIC form of the
physical ripple zero-point -- structural, not a numerical coincidence. NO new adjustable energy; consistent
with the 0.013% lepton precision. This is the weld: Lead A (ripples) + Lead C (their Casimir = c/24) + the
existing T-matrix -3/400 (Papers IV/XI/XVII) are ONE magnitude-sector object.

## OPEN / live leads  [O / N]
- pc / MOVING-KNOT momentum [N, real underdeveloped gap]: mc^2 (static knot = rest mass) is developed
  exhaustively; pc (the moving knot's condensate flow/momentum) barely at all. Semi-Dirac
  E^2=A^2k^4 sin^4 + v^2 k^2 cos^2 is structurally two-term but GAPLESS -> not literally (pc)^2+(mc^2)^2.
  Same physics as the rock/Kelvin energy-transport question.
- The absolute Kelvin/twist speeds and V0 magnitude are chi/cutoff-set inputs (not derived) -- flag, don't quote.
- Lead-A dispersion vs a TENSE/inertial-filament experiment (no six-wave) = the falsifiable distinction to pursue.

## MISC brainstorm items (assessed, kept compact)
- **Rock slows in space [E]**: no Newton violation for slow objects; the framework vacuum is a MEDIUM with a
  Cherenkov threshold v=c_s=c/phi~0.618c (P18) -- below it deformation propagates ahead (no drag), above it
  radiates into the magnitude/DE mode (drag). Built-in, testable-flavored.
- **Cavendish measured Earth's DENSITY not G [E, resonance]**: aligns -- gravity IS clustered density
  (Paper VII), G_N=G_src^2/(4 pi phi^6) is derived, not fundamental.
- **McCulloch quantised inertia [N, parallel competitor]**: QI and the framework both get particle-free galaxy
  rotation at a0~cH0 (QI: Unruh-horizon Casimir cutoff; framework: Frank-elastic strain, a0~cH0/2pi). Same
  anchor, different mechanism; QI's "inertia is dynamical" echoes the pc gap.
- **DVFP (user's Delaunay-Voronoi Fokker-Planck tool) [N, diagnostic]**: could diagnose driven-vs-equilibrium
  in the condensate fluctuation spectrum (the cosmological-arrow question) IF stochastic trajectory data exists.
- **[O / not-connected, no action]**: pi-phi identities / Fibonacci gears (native, not new -- cf. 6 phi^2/5~pi);
  "why do these look like the hopfion" (Hopf fibration is GENERICally emergent, not specific evidence); light
  not straight (consistent with anisotropic medium, need images); gold/mercury amalgam and hemisphere COM=3r/8
  ([--] atomic chemistry / clean geometry fact, do not map to framework quantities -- 3/8 != isospin 0.189).

## DEAD ENDS / RETRACTIONS -- do NOT re-walk
- "The three leads are ONE cluster / same object seen three ways": SUPERSEDED. A+C = magnitude sector; B =
  cold director sector (c_dir->0), separate.
- Kelvin bending speed c_s=c/phi: OVER-CLAIM, RETRACTED. T/E_line=3.03 (not 1, not 1/phi^2) -> naive
  sqrt(3.03)=1.74 c = superluminal; the bend carries director strain so inertia mu involves chi -> static
  K*J4 CANNOT fix the absolute speed. P18:prop:linear_kelvin corrected (shape not speed). Speed = chi input.
- Twist SG "sub-quadratic / product-modified kinetic": PROBE BUG (non-integer q soliton lattice), RETRACTED
  -> the kinetic term is TEXTBOOK (cable_twist_kinetic.py). (Stale copy still in the memory entry -- fix.)
- "Framing-SG gap = the P18 waveguide cutoff E_c; Kelvin = SG linear modes": WRONG -- twist(director,c_dir->0)
  vs bending(magnitude,c/phi) are different sectors.
- Casimir as a NEW lepton-mass piece: NO -- it is the c/24 already inside -3/400 (Lead C), not an addition.
- Coarse NEGATIVE Kelvin B (tube bends easily): finite-difference (kh)^2 artifact; real B is tiny POSITIVE.

## UPDATE 2026-10-23 (aa) -- ROTATION + the pc/moving-knot gap: do the STATIC saddles miss spin/motion?
User: these objects are treated STATIC; the hopfion rotates (spin), and the trefoil is made while the
hopfion is in MOTION -- is that accounted for, and does rotation bear on the thick-torus correction? Real
electron measurements are of electrons IN MOTION, not frozen. Assessed (sources read, not asserted):
- **Spin is IN the framework as a quantum number**: J=Q/4 from the 2I central element (2pi rotation = -1,
  double cover), Paper XIII (l.137,150,221). [E] But it is a REP LABEL, not a rotating-field computation.
- **Motion (pc) is NOT**: grep confirms ZERO rotating/moving/boosted/kinetic-knot treatment in any paper.
  Every mass result (E=K*J4 tower, saddle searches, residuals) is STATIC REST-FRAME. = the pc/moving-knot
  gap (OPEN section above): mc^2 developed exhaustively, pc barely. [O]
- **Framework's implicit account = Paper XX's thesis** "static = leading order; residuals = the dynamical
  layer (~alpha_s)" (P20 sec.628, l.138/666). So motion/formation IS the residual layer, not ignored: the
  ~10-20% QUARK residual is attributed to the confined FORMATION dynamics = "trefoil made in motion." The
  LEPTON static match (0.013%) needs no motional add-on -> consistent with spin being a zero-mode (next). [E/N]
- **ROTATION vs the THICK-TORUS correction (Paper XIV) -- checked, 3 parts:**
  1. **NO direct bearing.** The thick-torus average is over the POLOIDAL angle chi (tube cross-section,
     P14:eq:cos_avg), NOT the symmetry-axis angle phi. The lepton saddle is AXISYMMETRIC in phi (Paper I
     solver), so the spin rotation (phi->phi+const) is a SYMMETRY of the static config and does not enter the
     chi-average. The thick-torus correction is a genuinely static finite-aspect-ratio (rho/R0) effect,
     orthogonal to spin. [E, checked -- my first guess "azimuthal avg = spin avg" was WRONG, chi!=phi.]
  2. **Rotation is WHY the static mass works -- as a ZERO-MODE.** Axisymmetry about the spin axis makes the
     spin a rotational zero-mode; J=Q/4 is its quantization. Zero-mode = no classical energy cost -> the
     non-rotating saddle gives the correct rest mass. Rigorous form of "spin frozen into the rep." [N]
  3. **Where "in motion" DOES bite = the ANISOTROPY.** Paper XIV ties the thick-torus correction to the
     free-electron mass ANISOTROPY Delta m/m = 1/phi^8 ~ 2.1% (m_tangential/m_e = 1+1/phi^8, Q_t^2=phi^8+1,
     P14 l.720-794) -- a DIRECTIONAL effective mass (semi-Dirac easy-radial vs hard-perpendicular) = exactly
     what a MOVING electron with definite momentum samples. The quoted m_e is the chi-averaged ISOTROPIC
     value; the thick-torus paper reconciles that average with the anisotropic (tangential) mass. So the
     "measured in motion" physics is already half-present as 1/phi^8, averaged out of the headline number. [E]
- **ROTATIONAL-KINETIC ESTIMATE (2026-10-23):** moment of inertia about the spin/symmetry axis, mass at the knot
  radius (R_rms of order R0). Relativistic inertia I=int rho_E R^2/c^2,
  hbar=c=1 => E_rot/M = J(J+1)/(2 (R_rms/lambda_C)^2), J=1/2. The ratio hinges ENTIRELY on the knot size in
  reduced-Compton units R_rms/lambda_C (the one thing the static field cannot give):
  R_rms~lambda_C (compact soliton, generic) => E_rot/M ~ 0.375; it would need R_rms~60 lambda_C to be ~1e-4.
  **RESULT => RETRACT the "E_rot ~ 1e-4 residual-of-the-residual" guess above.** For a compact relativistic
  soliton E_rot is O(30%) of the mass (Skyrme physics: the N-Delta splitting is ~30% of m_N, a rotational
  excitation of a compact soliton) -- 3-4 orders too big to be the 0.012% residual. Since the STATIC mass
  already matches to 0.013%, a large E_rot CANNOT be a separate add-on; it must ALREADY be inside the WZW/2I
  mass -- i.e. the static K*J4 saddle, mapped to m_e via the WZW tower, IS the spinning J=1/2 state's energy,
  not a non-rotating lump + correction. Strengthens "spin is frozen into the rep" (now with a number): no room
  for a separate rotational term, so there isn't one. CAVEATS: relativistic I and the semi-Dirac anisotropy
  each shift it O(1); R_rms/lambda_C needs the lepton mass-scale derivation to pin. So the ROTATIONAL-ENERGY
  lead for the lepton is CLOSED (baked into the mass), not an open correction.
- **THE REAL LEAD = ANGULAR MOMENTUM in trefoil FORMATION [N, user 2026-10-23, framework-native]:** the
  rotation invisible in the lepton mass (baked into the rep) becomes VISIBLE in the BARYON because formation
  must CONSERVE it. The reconnection 2+2->3+1 (Paper XXII) takes two spinning Q_H=2 parents (each J=1/2) ->
  trefoil + pion; their spin+orbital angular momentum must be DEPOSITED in the daughters. Natural repository =
  the trefoil's FRAMING TWIST (Calugareanu Lk=Wr+Tw; framing twist IS internal knot angular momentum). So the
  parent's rotation TWISTS the forming trefoil out of perfect static symmetry (user's picture). Lands on
  established pieces: Lead B (framing-twist sine-Gordon), o2 (isospin = twist-SIGN injected "on formation"
  with a definite handedness -> parent rotation SENSE sets the twist sign = isospin; writhe handedness = CP),
  and O3 (the ~2.5% residual = the trefoil "holds its shape only via the shared jam, never the isolated WZW
  ideal"). => parent rotational angular momentum is a PHYSICAL SOURCE of the dynamical/formation residual and
  plausibly the isospin/CP twist-sign. [[o2_gen1_phi_derivation]], [[o3_isospin_residual]].
  NEXT (concrete, un-done): angular-momentum bookkeeping of 2(J=1/2) -> J(trefoil)+J(pion)+L_orbital, and
  whether the deposited twist quantum matches the SG twist / the isospin sign. NB the bookkeeping must be
  SPIN + CHARGE-CURRENT (magnetic moment), not spin alone -- see [[magnetism_moment_2I_vacuum]] (magnetism is
  a GAP; moment = the spinning charged knot; a_e = knot<->2I-vacuum EM modes = framework QED radiative).
- **Baryon side (motion)**: "trefoil made in motion" = upgrade Paper XXIII's quasi-static reaction PATH to a
  finite-velocity reconnection; also feeds Paper XXII baryogenesis (first-order bubble walls genuinely move)
  and the CP question. [O]

## UPDATE 2026-10-23 (bb) -- FORMATION LEDGER of the baryon reconnection Q_H=2+2 -> 3+1
Process (P22:sec:baryo l.165): baryon-number violation = **Q_H=2 + Q_H=2 -> Q_H=3 + Q_H=1** (Hopf charge
4=4). Byproduct identity: P22 calls the Q_H=1 the **NEUTRINO** (light-band, l.322-325); P18/XXIII call it the
**PION** in the hadronic context (forced pion emission, P18 Thm 5.3). Ran spin + twist + charge bookkeeping:
- **SPIN ledger [E] -- forces the byproduct to be a FERMION (neutrino), not the spin-0 pion.** Initial = two
  Q_H=2 fermions (each J=1/2, the Q=2 2I spinor) -> fermion-parity EVEN. Final must be fermion-parity even ->
  the single baryon (J=1/2 fermion) REQUIRES a second fermion. A spin-0 pion would make it ODD (violates
  fermion number / spin-statistics). => the BARE topological byproduct is the Q_H=1 NEUTRINO (J=1/2); the
  spin-0 pion is its HADRONIC dressing. Spin balances: (1/2 (+) 1/2 = 0,1) both sides (+ orbital). Confirms
  P22's "neutrino byproduct" over a naive pion, via spin-statistics.
- **TWIST / Calugareanu ledger [E data, N picture] -- confirms the user's "twisted out of symmetry".**
  Lk=Wr+Tw (Paper XXIII data): initial 2x Q_H=2 Hopf links are PURE MUTUAL LINKING (Wr=0, Tw=0, 2Lk=Q_H);
  final trefoil is WRITHE-dominated (Wr_self=3.77, Tw=Q_H-Wr=-0.77) + pion/nu is PURE TWIST (Tw=1, Wr=0). So
  the reconnection CONVERTS mutual linking -> self-writhe + framing TWIST: twist is GENERATED from zero (net
  final Tw = -0.77 + 1 = +0.23). Framing twist IS internal angular momentum -> its generation = deposition of
  the parents' rotational angular momentum (user's picture). ORDER-CONSISTENT: parents' combined spin <= hbar
  (triplet) <-> the pion's Tw=1 (~one quantum ~ hbar) as the natural repository, trefoil Tw=-0.77 = the
  residual that twists it off the pure-writhe (perfect-static) ideal = plausibly the O3 ~2.5% / isospin sign.
- **CHARGE / magnetic-moment ledger [O -- surfaces an UNPINNED constraint].** Electric charge must also
  balance across 2+2->3+1, but the ELECTRIC charges of the two initial Q_H=2 objects are NOT pinned in the
  papers: "two charged leptons (-1 each = -2) -> baryon (+1 or 0) + neutrino (0)" does NOT balance (-2 != +1).
  So the initial state is NOT two asymptotic charged leptons; it is condensate Q_H=2 excitations whose electric
  charge assignment (triality/I_3) the reconnection must fix -- unspecified. The spinning-charged-knot magnetic
  moment ledger therefore waits on that assignment. Real gap the ledger surfaced. [[magnetism_moment_2I_vacuum]]
- **REMAINING ALGEBRA [O]:** (1) the exact framing-twist <-> angular-momentum quantum dictionary via the
  topological spins e^{2pi i h} (h: Q_H=1 nu, trefoil), to test whether spin-addition EXACTLY matches the Tw
  partition (-0.77,+1); (2) whether the twist SIGN (parents' rotation sense) sets the isospin/CP sign -- the
  o2 "formation writhe injection with definite handedness" chain, now with parent rotation as the source.
  [[o2_gen1_phi_derivation]], [[o3_isospin_residual]].

## UPDATE 2026-11-10 -- pc/moving-knot gap: WHICH momentum? kinetic (Abraham-like) vs canonical (Minkowski-like)  [O]
Prompted by an Abraham-Minkowski post (photon in a dielectric: kinetic momentum h nu/(n c) acts on the medium, canonical
n h nu/c sets refraction; both correct, different questions -- standard resolution). Not evidence for the framework.
OPEN QUESTION [O]: a knot moving through the condensate drags a comoving distortion (cf. the director polaron mass,
P7:rem:polaron). Such a dressed object has two momenta -- the knot's own (kinetic) and knot + dressing (canonical). For
each framework formula that uses p (the pc side of E^2 = (pc)^2 + (mc^2)^2, de Broglie lambda = h/p, the semi-Dirac k), state
which one is meant. Sharpens the pc/moving-knot gap of the OPEN list and UPDATE (aa); nothing computed.
RELATED [I], not results: (1) the semi-Dirac easy-axis velocity operator v sigma_y has eigenvalues +-v with a net
expectation between them -- the same "average of +-c" structure, true of any two-band Hamiltonian; (2) a uniform
environment density rescales the knot's couplings like a refractive index (notes/two_tube_swap_solver.md (bb); the
alpha^-1(beta) dielectric note); a real test needs the emergent photon's propagation defined (still open).
CAUTION: do not set n = phi from c_s = c/phi without a derivation.
