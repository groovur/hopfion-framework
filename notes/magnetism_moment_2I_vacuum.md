# Magnetism / EM in the framework -- status, g=2, a_e, emergent photon
Opened 2026-10-23. Tags per CLAUDE.md sec.6. Authoritative: Paper XIII (spin J=Q/4, photon Q=4 J=1,
P13:prop:gyromagnetic, P13:prop:mass_anisotropy), Paper XX (charge Q=I_3+Y/2, P20:rem:charge_cs), Paper IV
(alpha four-term formula), Paper III (orbifold phase lattice). Siblings: [[tube_mode_leads_kelvin_sg_casimir]],
[[o2_gen1_phi_derivation]], [[o3_isospin_residual]]. NB the Q=2 lepton is TWO TUBES (claude-hopfion sec.8): any
EM computation on a lepton field must use the two-tube object.

## STATUS
- The magnetic moment / a_e is NOT derived in the papers before this program; a_e appears only as the point where
  alpha is measured (P4) and in the Penning-trap anisotropy proposal (P13). [was O]
- **g = 2 is now in Paper XIII** (P13:prop:gyromagnetic). [E as written; see split below]
- a_e = alpha/2pi: scoped, not built. [O]

## g = 2 (in Paper XIII)
- Mechanism: the knot is a 2I spinor (Q=2, central element z=-1 under 2pi, P13:thm:spin_half). Spinor kinetic
  operator (sigma.p)^2/2m_e + minimal coupling (charge -e) + the Pauli identity (sigma.pi)^2 = pi^2 + (e hbar/c)
  sigma.B -> mu_e = -g mu_B S/hbar with g=2, moment antiparallel to spin. The condensate term (eps/r^2) L^2 is
  orbital-only, so spin coupling is untouched. Pauli identity verified symbolically (generic gauge, generic spinor).
- P13:rem:delta_n_half_origin extended: Pauli exclusion, colour delta_n=1/2, and the electron magnetic moment share
  the single z=-1 root. Contributions + resolved lists carry a g=2 bullet.
- Honest split: spinor nature DERIVED from 2I [E]; the Pauli kinetic form (sigma.p)^2 is ADOPTED (both p^2 and
  (sigma.p)^2 are rotation-covariant; the choice is the g=2 content); deriving the first-order (Levy-Leblond/
  Dirac-type) equation from the knot's collective dynamics is OPEN [O]. The paper states this scope.
- Classical co-distributed charge+mass would give g=1; the factor 2 is the spinor structure.

## TWO sigma-structures -- do not conflate
1. 2I REAL-SPIN spinor (Paper XIII) -> spin moment, g=2.
2. semi-Dirac BAND PSEUDOSPIN (Paper VII two-band condensate-fluctuation H = A k_perp^2 sigma_x + v k_par sigma_y)
   -> orbital/cyclotron anisotropy.
Total response = spin (g=2) + orbital (anisotropic) + a_e.

## Orbital / cyclotron anisotropy
- **Free electron [E]:** P13:prop:mass_anisotropy -- the condensate subtracts eps sin^4(theta) p^2/2m_e from the
  angular kinetic term (cf. P13 l.95 `-(hbar^2/2m_e)(eps/r^2) L^2`; note P13 l.822-827 proof has a sign slip writing
  `+eps` and `m_e/(1+eps)` while stating `m_tangential = m_e(1+1/phi^8)`), with eps = 1/[phi^6(1+beta_* rho_inf)] =
  1/phi^8 (S_eff at the attractor; unaffected by beta* = 0.452 -> 0.6944 since beta_* rho_inf = phi is preserved).
  m_radial = m_e, m_tangential = m_e(1+1/phi^8) (at linear order in eps; exact 1/(1-eps)), Delta m/m = 2.13%. So
  omega_c = eB/m_eff is orientation-modulated by 2.13% in field-free intergalactic space (retracted for lab Penning
  traps by P13:prop:trap_screening; see below). The moving electron inherits the semi-Dirac angular form PERTURBATIVELY
  (weak limit).
- **Medium, strong limit [E, engine]:** `src_paper13/semidirac_landau.py` + `data/semidirac_landau.json` (Peierls-
  coupled semi-Dirac H, Landau gauge, validated: 7/8 exponent fits + all convergence; Dirac and Schrodinger
  controls clean). B || easy axis: E_n = A(2n+1)B (exp 1.000 in B, uniform spacing). B perp easy: E_n ∝ B^{2/3}
  for EVERY level (exact scaling, verified level-by-level to 1e-5), shrinking spacing; the (n+1/2)^{2/3} form is
  WKB-asymptotic (fit over n=0..8 gives 0.73, -> 0.667 by n~11). This is the CONDENSATE's own magnetic band
  structure -- relevant to the emergent EM mode / a_e, not the free electron's 2% anisotropy.

## Quark sector
- Fractional charge Q={+2/3,-1/3} from SU(3)_1 triality [E]; it is carried by the chiral CS/Hall EDGE CURRENT
  (P20:rem:charge_cs) -- a circulating chiral structure, so quark charge and quark moment share one geometry. [E/N]
- Quarks are spin-1/2: P13 Table tab:spin_assignments lists e,mu,tau,nu AND quarks at spin-tower Q=2, J=1/2. The
  ladder index Q_H=3 is a different quantum number; the trefoil is a 3-quark composite (baryon J=1/2 or 3/2).
  Minor labeling gap: the papers don't state "Q_H=3 is not the J=Q/4 argument" in words. [E / O-labeling]
- Baryon moments mu_p/mu_n ~ -3/2 from the trefoil: untested. [O]
- Formation coupling: the formation ledger (tube_mode_leads bb) must track spin + charge-current; magnetic moment
  = angular momentum x charge geometry.

## Emergent photon (the U(1))
- Structure [E, mathematics]: in CP^1 form, the condensate spinor z (n = z^dag sigma z) carries the Hopf-fibre
  connection A_mu = i z^dag d_mu z; its curvature = c n.(d_mu n x d_nu n) with **c = -1/2** (sympy, exact, generic
  spinor). So the Faddeev F^2 term is the magnetic energy int|B|^2 of this U(1) (B = curl A), and the Hopf charge
  = its helicity (1/4pi^2) int A.B. This is the "Q=4 spin-1 condensate-bundle connection" of P13.
- These are IDENTITIES -- they hold for any unit spinor and do NOT test that this U(1) is the physical photon.
  The real tests (all OPEN): (1) delta-A propagates at exactly c; (2) the F^2 normalization reproduces alpha;
  (3) charge universality incl. the Q_H=3 fractional ratios; (4) the electric sector F_0i.
- **Decisive test = propagation at c [O].** The papers write only the static functional (J4 = int F_ij^2, P1
  l.168) and never a covariant F_{mu nu}F^{mu nu}; no paper assigns the photon a speed. The framework has three
  speeds (c_s = c/phi magnitude; c_dir -> 0 director; c as input), and the fibre photon is placed among none.
  Hinge -- a framework-level choice for the author: (a) adopt the plain relativistic FN F^2 for the fibre sector
  -> photon at c automatically (safe but assumed); (b) a chi/rho-modified completion consistent with the other
  sectors -> speed is an output (testable, needs the time-kinetic input). Not built until chosen.
- **alpha link [N, scoped].** alpha^-1 = k|2I| Tr[rho U_mono] (P3 l.725-740): the 2I orbifold refines the phase
  lattice Z_40 -> Z_360 = Z_{k|2I|}, so the fibre phase quantum is 1/360 of a cycle. The Hopf-fibre holonomy is
  the monodromy: helicity counts fibre linking in full cycles, alpha^-1 counts the same holonomy in orbifold
  quanta. Charge quantization = the 2I orbifold acting on the fibre U(1). Quantitative step: express
  Tr[rho U_mono] as a holonomy functional of A_mu on the TWO-TUBE lepton field.

## a_e = (g-2)/2 -- scope
- No Q=2<->Q=4 vertex exists in the papers. Existing one-loop machinery: Delta_2 = -k/2pi (WZW, KZ-exact
  coupling running, P4 l.139-146, 795, 847); +1/(9 phi^6) Abelian QED screening (P4 l.769, 797); CS Wilson-loop
  self-energy (P7 l.1453-1464).
- Delta_2 is coupling RUNNING, not the VERTEX (F_2(0)); the shared 1/2pi is suggestive only.
- The Schwinger term is universal at one loop: needs a spinor with tree-level g=2 (now in P13), minimal coupling,
  and a propagating photon. So a_e = alpha/2pi = 0.0011614 on the derived alpha follows as standard QED ONCE the
  emergent U(1) is shown to propagate as Maxwell at low energy (the propagation test above = the missing vertex).
- Falsifiable content: composite-photon corrections ~(m_e/Lambda_comp)^2 vs a_e known to ~1e-12 bounds
  Lambda_comp >~ ~500 GeV (order of magnitude, to be made precise). [N]

## The photon as a ripple in the fabric (brainstorm 2026-10-23, with the author's refinements)
Three fabric ripple channels: magnitude rho (c_s = c/phi, DE); director n (c_dir -> 0, DM); FIBRE phase (the
Hopf-fibre U(1)) -- the only unassigned slot -> the photon.
1. **Light needs a STRUCTURED vacuum [E, sympy 2026-10-23].** Linearize the area 2-form h_ij = n.(d_i n x d_j n)
   (the Hopf-fibre curvature is F_ij = -(1/2) h_ij per line 56, so the fibre potential carries an extra factor -1/2)
   with n = (n0 + eps dn)/|...|, dn generic: UNIFORM vacuum n0=(0,0,1) -> O(eps) part of h = 0 in every component
   (no linear photon). Helically WOUND vacuum n0=(cos kz, sin kz, 0) -> delta h_xz = -k d_x c, delta h_yz = -k d_y c
   (c = the dn component out of the twist plane), i.e. delta A_h = -k c z-hat (fibre delta A = +(1/2) k c z-hat),
   delta B TRANSVERSE to the winding axis, amplitude proportional to the WINDING DENSITY k. So a linear EM ripple
   exists ONLY because the vacuum is wound (claude-hopfion sec.8: Q_H=0 is the wound vacuum), and its coupling scales
   with the vacuum texture. Caveat: one helical background activates ONE dn component (one polarization); a 3D 2I
   texture (winding in several directions) is needed for two -- next check. Speculative [N]: the coupling e scaling
   with vacuum winding density may tie to the Z_360 orbifold quantum. Author lead [I]: this may bear on the DOUBLE
   SLIT -- the photon is a ripple of a shared, structured fabric, so interference is fabric geometry (cf. claude-hopfion
   sec.7 shared geometry; pilot-wave / walking-droplet analogues).
2. **Two polarizations / helicity = Hopf linking handedness.** CITE (no existing citation in the papers; verify
   DOIs before adding a bibitem): A. F. Ranada, "A topological theory of the electromagnetic field," Lett. Math.
   Phys. 18, 97 (1989); A. F. Ranada, "Knotted solutions of the Maxwell equations in vacuum," J. Phys. A 23, L815
   (1990); H. Kedia, I. Bialynicki-Birula, D. Peralta-Salas, W. T. M. Irvine, "Tying knots in light fields,"
   PRL 111, 150404 (2013). Ranada gets electric-charge quantization from the Hopf index -- the closest analogue to
   alpha from the Z_360 orbifold. Cite, don't claim novelty.
3. **Light is faster than any matter (density ripple) can propagate** (author). c is the fibre mode; c_s = c/phi is
   the density mode; 1/phi = ratio of two stiffnesses of one fabric -> c becomes a fabric property. Consistent with
   the Cherenkov threshold at c/phi (P18). [N]
4. **Light takes the locally EASIEST path** (author): the semi-Dirac easy axis is literally the LINEAR branch
   E = v k (the light-like dispersion); light rides the locally easiest direction. Lensing reads as this: it is
   easier for light to go around the density than through it (Fermat least time in a density-dependent index).
   [I] OPEN TENSION to compute, not assume: vacuum light-speed isotropy is bounded at ~1e-17, so the "easiest path"
   must be the local least-time path (an index n(rho)), not a fixed e_r axis -- light passing a source tangentially
   (the hard direction relative to n = e_r) must still see isotropic c in vacuum.
5. **Masslessness = geometric change WITHOUT local permanence** (author). Mass is a coherent, localized, permanent
   geometric stress (claude-hopfion sec.2); the photon is change that propagates without a permanent local lump ->
   massless. Gauge reading: the fibre phase is invisible to n (z -> e^{i lambda} z leaves n unchanged); a mass would
   need density feedback to couple to the fibre phase directly (bound m_gamma < ~1e-18 eV). [I]
6. **Lensing = refraction in the fabric** (same as 4). Matching GR needs n - 1 = 2|Phi|/c^2 -- the factor 2 is the
   test of the framework's flux-primary gravity. [N, O]
7. **Redshift = fabric stretching** under isotropic expansion (scale ~ a, 2I preserved, Phase 0); radiation ~ a^-4
   matches Gate 1. [E-consistent]
**Two-polarization test [E, sympy 2026-10-23].** (A) Planar helix: the IN-PLANE mode (a phase ripple of the twist)
gives h = 0 identically -- exactly invisible; a planar texture supports ONE polarization. (B) Genuine 3D texture
n0(theta=k1 x, phi=k2 z) (background h_xz = k1 k2 sin(k1 x) != 0), dn = u e_theta + w e_phi: the linear 2-form is an
exact curl, **delta A_h = (-k1 w, 0, k2 sin(k1 x) u)** (fibre potential delta A = -(1/2) delta A_h) -- TWO independent
polarizations. Each tangent mode couples through the winding density along the OTHER axis and is polarized along that
axis (w via k1, along x; u via k2 sin theta, along z). => two photon polarizations need the vacuum to wind in at least
two directions; the photon's effective constitutive tensor is built from the vacuum winding densities.
**Isotropy lead [N, verify]:** that constitutive tensor inherits the vacuum's symmetry. Icosahedral symmetry makes
rank-2 AND rank-4 invariant tensors isotropic (icosahedral quasicrystals are elastically isotropic -- verify the
citation). So a 2I-symmetric vacuum texture would give an ISOTROPIC photon despite the local semi-Dirac anisotropy
(which lives around sources, where n = e_r breaks 2I locally). Candidate geometric resolution of the item-4
tension (vacuum light-speed isotropy ~1e-17).
**Author refinement (lensing):** GR assumes mass acts on light; here the ripple is routed by the density, like a
ripple around a rock in a stream. SIGN CHECK for the factor-2 test: observed lensing CONVERGES (bends toward the
mass), so the ripple must be SLOWER near density (higher index) -- wrapping around and converging behind (wave
focusing behind an island), not deflecting away.
**Factor-2 lensing (2026-10-23) -- author's picture + verified geometry.**
- Author: light propagates at the SAME speed and takes the path of least resistance AROUND the density, unless it
  is "trapped" (lab slow light). Consistent with GR: every local observer measures c; bending is geometric.
- VERIFIED (sympy): weak-field deflection splits into a CLOCK part 2GM/(bc^2) (g00; = Newtonian corpuscle) and a
  SPATIAL part 2 gamma GM/(bc^2) (g_ij); total 2(1+gamma)GM/(bc^2) = 4GM/(bc^2) at gamma=1. A PURE CONFORMAL change
  (density rescales clocks and rulers by the same factor) gives ZERO deflection -- null rays are conformally
  invariant. So "least resistance" must mean the fabric changes clocks and rulers by DIFFERENT amounts; the factor
  2 = equal clock and spatial contributions (gamma=1).
- Framework value: Paper VII gives |gamma_PPN - 1| ~ 2.2e-5 near the Sun (P7:eq:gamma_PPN, Cassini resolved;
  chameleon secures it frame-robustly, [[vainshtein_frame_finding]]); unscreened gamma = (1+omega)/(2+omega) with
  omega_BD in [108,1076] -> gamma ~ 0.991-0.999. Cassini itself is a LIGHT-propagation test (Shapiro delay ~ 1+gamma).
  => the framework's metric already gives the factor 2. THE RIPPLE TEST reduces to UNIVERSALITY: does the fibre
  ripple see the SAME effective metric the fabric's gravity produces (an equivalence principle for the photon
  ripple)? With option (a) (plain covariant FN in the emergent metric) gamma is inherited -> factor 2 ~ automatic.
  The other fabric ripple (density, c/phi) has its own acoustic metric; the photon must not inherit THAT one.
- Mass, not density: deflection ~ enclosed M / impact parameter; a compact and a diffuse body of equal mass deflect
  a ray passing outside both identically. "Large bodies divert more" = more MASS. [E]
- Slow light (EIT, ~17 m/s, Hau et al. 1999) = light coupled into and temporarily stored by matter (a polariton):
  "trapped" = partial local permanence -> reduced group velocity and an effective mass. Fits item 5 (masslessness =
  no local permanence). [I]
**Author correction (2026-10-23): time IS the measure of movement through space.** Movement (and so "time")
passes more quickly in less dense regions -- atomic clocks run faster in orbit than at Earth's surface (GPS:
+45.7 us/day gravitational, -7.2 us/day velocity, net +38 us/day; optical clocks resolve a 33 cm height difference,
Chou et al. 2010). Reframes the factor 2: the "clock half" is NOT a separate time effect -- it is the fabric density
slowing ALL movement, including a clock's own oscillations; the "spatial half" is the density reshaping the paths.
Both halves are the density acting on movement; the factor 2 = the two responses being equal (gamma=1). [I, framework
reading; consistent with the measured clock data]
Consequences [I]: (i) local c is invariant because an observer's clock and ruler are themselves movement through the
same fabric -- a distant observer sees slower movement near density (lower coordinate light speed -> lensing).
(ii) Velocity time dilation fits the same definition: a body's movement is shared between internal motion (its
clock) and motion through space; more of one leaves less of the other. (iii) The photon is pure motion through
space with no internal movement -> no internal clock (zero proper time) -> no local permanence -> massless (item 5).
Mass = permanent internal movement (a coherent local knot); light = none.
**FIBRE-RIPPLE COMPUTATION [E, sympy, `src_paper13/fibre_ripple_metric.py`, 2026-10-23].** Static isotropic fabric
geometry ds^2 = -N^2 c^2 dt^2 + A^2 dx^2 with N(x) = movement (clock) rate, A(x) = path (ruler) scale, BOTH ARBITRARY
functions. Covariant fibre ripple (Maxwell) reduces EXACTLY to a medium with **eps = mu = A/N**:
- index n = A/N = (path stretch)/(movement rate); impedance sqrt(mu/eps) = 1 EXACTLY -> no reflection off density
  gradients; eps = mu scalar -> both polarizations identical (no birefringence).
- conformal rescaling (N, A -> W N, W A) leaves eps, mu unchanged -> light is BLIND to any pure conformal factor,
  incl. the chameleon / NMC phi-power factors (frame-robust, consistent with claude-hopfion sec.6).
- deflection: equal responses (A = 1/N to 1st order, gamma=1) -> 4GM/(bc^2) (GR); movement slows only (A=1) -> 2GM/(bc^2)
  (half); paths reshape only (N=1) -> half; general -> 2(1+gamma)GM/(bc^2).
- **NON-covariant alternative is EXCLUDED**: if density enters only the static magnetic term (the only part the papers
  write; eps=1, 1/mu = 1-2U) -> HALF the bending AND impedance != 1 (light would partially REFLECT/scatter off every
  mass's density gradient -- not observed). So the movement (electric / time) coefficient MUST respond to density,
  and EQUALLY with the static one (eps = mu). That is the author's "density slows all movement" made precise.
=> Option (a) (covariant fibre sector in the fabric geometry) is effectively FORCED by observation, and light then
inherits gamma from the fabric's gravity: factor 2 <=> gamma = 1 <=> density reshapes paths as much as it slows
movement. Paper VII: gamma ~ 1 (Cassini); unscreened gamma = (1+omega)/(2+omega), omega in [108,1076] -> lensing
(1+gamma)/2 = 0.9955-0.9995 of GR in UNSCREENED regions -- a <0.5% deficit, a small falsifiable deviation [N].
Remaining [O]: show at the ripple level that the fabric gives A = 1/N (gamma = 1) -- i.e. derive the fabric's
weak-field N(rho) and A(rho) from density feedback, rather than importing gamma from Paper VII.
**NATIVE SPLIT: how much of the fabric's gravity LIGHT sees [E, `src_paper13/density_lensing_split.py`, 2026-10-23].**
Paper VII action (P7:eq:Seff) = tensor geometry + the density rho as a scalar (xi rho R, density-feedback kinetic
term), omega_BD = phi^12/(3 beta). Weak field, scalar unscreened: tensor part h00 = hij = 2U0; the density scalar
enters as a CONFORMAL factor (rescales clocks and rulers together: h00 += 2sU0, hij -= 2sU0, s = 1/(3+2 omega)).
Results: gamma = (1+omega)/(2+omega) and G_dyn/G0 = (2 omega+4)/(2 omega+3) (standard BD, reproduced from the split);
**G_lens/G0 = 1 EXACTLY -- the density scalar's CONFORMAL channel drops out of light's PATH** (the photon ripple's
index is n = A/N and a common factor on paths and movement cancels, fibre_ripple_metric.py). Precise reading (author
query 2026-10-23): light DOES see the density -- (1) the object's density SOURCES the tensor geometry, which light
sees fully (bending ~ M); (2) light's FREQUENCY sees the scalar via the emitting/receiving clocks: gravitational
redshift tracks h00, i.e. G_dyn (scalar included), while bending tracks G_lens; (3) the scalar's own energy sources
extra geometry at second order (~(GM/rc^2)^2); (4) the scalar shapes the matter distribution light then responds
to. Only the conformal channel's direct effect on the PATH vanishes. Test in unscreened systems: bending-mass vs
redshift-mass differ by (1+gamma)/2. In the author's terms: density's effect on movement has a part that
ALSO reshapes paths equally (the tensor geometry -> light bends fully) and a part that rescales clocks AND rulers
together (the density scalar -> felt by slow matter as extra attraction, invisible to light). Lensing measures the
tensor mass; orbits measure tensor + density-scalar: **lensing/dynamical = (1+gamma)/2 = (omega+3/2)/(omega+2).**
Numbers (unscreened, using exact phi^12/3 = 107.33/beta): beta=0.1 -> omega=1073.3, deficit 0.046%; **beta* = 0.6944
(unweighted-J4 continuum, notes (nn)/(qq)) -> omega=154.57, gamma=0.99361, lensing/dynamical=0.99681, deficit 0.319%**
[old weighted-J4 beta=0.452 gave omega=237.5, gamma=0.99582, deficit 0.209%]; beta=1 -> omega=107.3, deficit 0.457%.
**SCREENING ADJUSTS THE PREDICTION.** The density scalar is screened inside r_V ~ M^{1/3} (Sun 45 pc Jordan-frame,
~1.6 kpc with the physical m_xi ~ H0): galaxy 1e12 Msun -> 450 kpc / 16 Mpc; cluster 1e15 Msun -> 4.5 Mpc / 160 Mpc.
Every lensing galaxy and cluster sits DEEP inside its own r_V -> gamma = 1 there -> **lensing of bound systems = GR,
4GM/(bc^2), no deficit.** The (1+gamma)/2 ~ 0.997 split survives only beyond r_V -- linear large-scale structure,
where it appears as a gravitational SLIP (Phi/Psi = gamma ~ 0.994); current/near-future slip constraints are at the
percent level, so this is a long-horizon test. [N]
Density-dependence lead [N, check before use]: the chameleon beta_eff(rho) = beta/(1+beta_* rho) would make
omega grow with density (omega ~ phi^12 (1+beta_* rho)/(3 beta)), so the split shrinks in denser regions; whether
P7's matching of omega_BD already includes the attractor factor must be read in Paper VII before quoting.
**Paper VII numeric flag (do not edit; for the author):** P7:eq:oBD writes omega_BD ~ 107.6/beta, but
phi^12/3 = 107.33 (0.25% difference).
Decision read-out: the fibre sector is internally Lorentz-covariant (isotropy + masslessness demand it, photon at
c), and couples to the vacuum only through the BACKGROUND (existence, item 1; refractive index n(rho), items 4/6).
**AUTHOR (2026-11-17): the photon is the ripple in the fabric the hopfion sits in -- NOT a Q=4 knot.** The "two Q=2
knots" of P13:rem:gauge_q4 would be the electron and positron (+2 and -2, total 0: annihilation into ripples), not a
Q=4 composite. Paper XIII still carries the Q=4 label alongside its own ripple section: rem:gauge_q4 (l.1707-1719,
"binding two Q=2 knots"), the opening line of sec:photon (l.1774), the a_e item (l.2040, "composite nature of the Q=4
photon"), l.2188 and the spin table. For the author when Paper XIII is next revised (no paper edit made). [I, author]
Same-day chain: a hopfion's charge flips under a mirror reflection of space, not under turning it over (rotation) or
n -> -n (degree^2 = 1); with Q = -(w1 + w2) + 2 Lk (unit-winding check below), the antilepton is the mirror link, Lk -> -Lk.

## Penning trap vs Paper XIII's own screening (2026-10-23, `src_paper13/penning_screening.py`)
P13 drives beta*rho by local EM energy density (l.103-106 summary, P13:eq:rho_atom / P13:eq:rho_atom_a0 at l.315-326;
beta*rho_atom ~ r^-4 = Coulomb energy profile, 2.57e25 at a0; independent of beta* = 0.452 -> 0.6944). Assumption: the
EM-driven part tracks u, added to the attractor floor phi. Results: 5 T trap -> beta*rho ~ 2.2e20 -> anisotropy
eps ~ 2.6e-22 (1 T: 6.4e-21); intergalactic 1 nG -> 0.0213 (= 1/phi^8); galactic 3 uG -> 0.0164.
=> by P13's OWN mechanism a Penning-trap electron is deeply screened: the trap would see a NULL, not 2.13%. That
null is CONSISTENT with Earth-lab electron Lorentz tests (Pruttivarasin 2015 ~1e-18; Sanner 2019 ~1e-21) -- P13's
screening explains why lab tests see nothing. The 2.13% applies to field-free electrons in intergalactic space.
(Update: Paper XIII has since incorporated this retraction in P13:prop:trap_screening / P13:rem:lorentz_tests / l.2014-2030.)

## Verified references (2026-10-23; none yet in any paper's bibliography)
- T. Pruttivarasin et al., "Michelson-Morley analogue for electrons using trapped ions to test Lorentz symmetry,"
  Nature 517, 592-595 (2015), doi:10.1038/nature14091.
- C. Sanner et al., "Optical clock comparison for Lorentz symmetry testing," Nature 567, 204-208 (2019),
  doi:10.1038/s41586-019-0972-2 (electron Lorentz-violation limits ~1e-21).
- A. F. Ranada, "A topological theory of the electromagnetic field," Lett. Math. Phys. 18, 97-106 (1989)
  [DOI not confirmed -- confirm before adding].
- A. F. Ranada, "Knotted solutions of the Maxwell equations in vacuum," J. Phys. A 23, L815 (1990),
  doi:10.1088/0305-4470/23/16/007.
- H. Kedia, I. Bialynicki-Birula, D. Peralta-Salas, W. T. M. Irvine, "Tying knots in light fields," Phys. Rev. Lett.
  111, 150404 (2013).
- P. Dietl, F. Piechon, G. Montambaux, "New magnetic field dependence of Landau levels in a graphenelike
  structure," Phys. Rev. Lett. 100, 236405 (2008) (E_n ~ [(n+gamma)B]^{2/3}; engine validation target).

## Scripts (`papers/src_paper13/`, all run and pass)
semidirac_landau.py (+data json) | fibre_ripple_metric.py | density_lensing_split.py | photon_linearization.py |
pauli_identity.py | penning_screening.py

## First-order spinor equation (2026-10-23, `src_paper13/dirac_pauli_reduction.py`)
Chain from ESTABLISHED P13 ingredients: (1) Lorentz covariance of the knot's centre-of-mass dynamics (P13
Schrodinger theorem Step 1: covariance of the parent Lagrangian fixes M_eff = E_static/c^2) -> E^2 = p^2c^2 + m^2c^4;
(2) the knot is a 2I subset SU(2) spinor (P13:thm:spin_half); covariance extends rotations to SL(2,C) -> Weyl
spinors; (3) massive AND charged -> no Majorana mass -> both chiralities -> the DIRAC equation (the unique
first-order covariant equation squaring to (1)); (4) fibre gauge invariance -> minimal coupling; (5) non-relativistic
block elimination -> (sigma.pi)^2/2m [verified], Pauli identity -> g = 2 [verified]. So the Pauli form is no longer
adopted: it is the non-relativistic square of the Dirac operator the knot must obey. [E given (1)-(4)]
**The real remaining condition: minimal coupling.** Lorentz + gauge invariance PERMIT a non-minimal Pauli term
kappa (e hbar/4mc) sigma^{mu nu}F_{mu nu}; verified g = 2(1+kappa), a = kappa. Composite fermions generically carry
kappa ~ O(1) (proton g ~ 5.59). The measured a_e agrees with QED to ~1e-12, so the electron knot's tree-level
structural moment must vanish to that level. Brodsky & Drell, "Anomalous magnetic moment and limits on fermion
substructure," Phys. Rev. D 22, 2236 (1980) [verified]: the internal-structure contribution vanishes as the
inverse size scale of the substructure becomes large; measured g severely restricts light-lepton substructure.
=> the open question is now SHARP: what makes the electron knot's structural (non-spinor) magnetic moment vanish
-- a small physical size, or a cancellation/protection in its structure (the two-tube object?). Author input
needed: the knot's physical size, and whether the inner/outer tubes' structural moments cancel. [O]
**LEAD (author + synthesis, 2026-10-23) [I/N]: g = 2 protected by the two-tube j_0 SINGLET.** Author: the lepton is the
smallest structure stable in the 2I vacuum (density feedback), and its size is EMERGENT, not a precondition -- so a
size bound is the wrong frame; what matters is the dimensionless ratio of structural to spin moment, fixed by
topology. Mechanism: the Q=2 lepton is the fusion of two Q=1 tubes into the j_0 SINGLET (j1/2 x j1/2 = j0 + j1,
P1:thm:vacuum (iii)). In a J=0 state the expectation of ANY vector operator vanishes (Wigner-Eckart), and <J_1>,
<J_2> vanish separately, so the inner and outer tubes' structural moments cancel EXACTLY even with different tube
sizes / structural g-factors. Only the 2I spinor moment survives -> g = 2 (Dirac argument). Structural anomaly then
arises only from j_0-j_1 MIXING; the a_e precision bounds the mixing, not the size (evades Brodsky-Drell, which
assumes generic substructure). CROSS-CHECK: the Q_H=3 trefoil (three strands, triality) has no singlet protection ->
large anomalous moments, as observed (kappa_p = +1.79, kappa_n = -1.91 vs a_e = 0.00116); test = trefoil CS edge
currents reproduce mu_p/mu_n ~ -3/2. TO CONFIRM: the fusion SU(2) (WZW SU(2)_3 in which the tubes fuse) must act on
the structural moment as SPATIAL rotation does (P13 ties spin to rotation via the 2I double cover). Author question.
**CHECKED against the papers (2026-10-23): the lead does NOT hold as stated.** P13 identifies physical spin J with the
SU(2)_3 primary label (P13:thm:spin_tower: J minimizes h(J)=J(J+1)/5; spin-1/2 from SO(3) rotation coordinates +
WZW holonomy, P13:thm:spin_half, P13:rem:hopf_phase). P1:thm:vacuum (iii) identifies the j_0 singlet of two
single-tube j_1/2 quanta as "the Q=2 condensate" (the vacuum). If spin = SU(2)_3 label, j_0 has J=0 (a boson) and
cannot be the electron, which P13 places at the j_1/2 primary (Q=2 -> J=1/2, h=3/20). The singlet-cancellation
argument put the electron in the vacuum's channel. This is the existing claude-hopfion sec.8 cross-paper label
tension (P1: Q=1 tube = j_1/2, two tubes -> j_0 = Q=2 condensate; P13: Q=2 electron = j_1/2). OPEN, author
question: how does the two-tube lepton carry spin 1/2 -- e.g. j_0 in its tube-fusion channel with spin 1/2 from the
FR fibre holonomy (two distinct SU(2)s -> a refined cancellation could survive), or one SU(2) (-> g=2 protection
needs a different mechanism)?
**AUTHOR LEAD (2026-10-23) [I]: the two tubes have OPPOSITE windings, and the OUTER tube carries the field interaction.**
Synthesis: (1) spin 1/2 = global FR holonomy e^{i pi Q/2} of the LINKED pair (Q=2 from mutual linking, P23: 2Lk=2);
opposite internal twists cancel (twist = internal angular momentum) without changing the linking -> P1's
j1/2 x j1/2 -> j0 = the tubes' INTERNAL twist quanta, P13's J=1/2 = global rotation: two distinct SU(2)s, tension
resolved. (2) outer tube faces the vacuum: inner tube in the dense core is density-feedback screened (S_eff -> 0);
the charge-source result (net Coulomb charge needs a long-range vacuum distortion) puts the charge tail on the outer
tube. (3) g=2 holds if the structural dipole cancels: poloidal winding (around the tube) -> toroidally confined
field, no external dipole; toroidal winding (around the ring) -> a dipole. Cancellation if the tubes' toroidal
components are opposite and balanced, or the inner is screened and the outer is purely poloidal. RISK: an
unbalanced toroidal component on the outer tube gives a structural dipole -> wrong g. Author questions: (a) opposite
twist sense with linking preserved? (b) outer tube's winding poloidal or toroidal? (c) inner shielding = density
screening in the dense core?
**REGULAR HOPFION WINDING [E, exact sympy, `src_paper13/hopf_winding_moments.py`, 2026-10-23].** Standard degree-1 Hopf
map, fibre field B = [-16(xz+y), 16(x-yz), 8(rho^2-z^2-1)]/(1+r^2)^3 (Ranada's Hopf field), helicity -1. Field lines
wind once around the ring and once around the tube; field energy splits EXACTLY: toroidal 4pi^2, poloidal 4pi^2.
On the core circle the field is purely toroidal (B_phi=2, B_z=0). **Magnetic dipole m_z = 0 EXACTLY** (far field
~ r^-4 with non-zero current tail J = curl B ~ r^-5, NOT a vacuum l=2 quadrupole: int_{r<R} B_z dV = -32pi R^3/[3(1+R^2)^2]
~ -32pi/(3R)); **toroidal (anapole) moment T_z = 4pi^2.** Reversed winding (one sense flipped, reflection):
helicity flips, poloidal field flips, toroidal field and T_z unchanged, dipole 0. (First numerical quadrature gave
spurious m_z ~ +-1.02, T_z ~ 38 from a finite box -- artifacts; exact values above.)
Implications [E/N, updated 2026-12-02]: (1) **Universal vanishing of the fibre-field dipole [E]:** m = 0 does NOT
depend on equal toroidal/poloidal balance or opposite-winding cancellation! For ANY finite-energy localized S^2 map
with f = o(r^{-1/2}) (in particular any physical FN soliton, where f ~ O(r^{-2}) => |A| = sin^2(f/2)|grad chi| ~ O(r^{-5})),
Stokes's theorem gives (2/3) m = lim_{R->oo} int_{r<R} B dV = lim_{R->oo} oint_{r=R} (r_hat x A) dS = 0 IDENTICALLY.
Confirmed on the converged 256^2 unweighted-J4 Q_DFH=2 (FN Q=1) soliton (`axi_s2_p4_0_vphi_N256.npz`): density feedback
breaks the 1:1 split (E_tor = 13.127, E_pol = 9.586, ratio 1.3694), yet mB_z still decays cleanly to 0 as O(R^{-3})
(-3.23 -> -0.398 -> -0.053 -> -0.0075 for R = 15..120), while T_z = -318.5. So no finite-energy Hopfion's static fibre
field B = curl A can carry a magnetic dipole (it cannot spoil g=2, and the physical dipole must come from the spinning/
charged Dirac collective coordinate). (2) opposite windings -> opposite self-helicities cancel; Q=2 then comes from
MUTUAL LINKING = P23's Q_H=2 link (pure linking) -- consistent. (3) anapole moments of two oppositely wound tubes ADD
(T_z unchanged under reversal) unless geometry/screening changes it; an uncancelled anapole is P-odd and bounded
by atomic parity-violation experiments; with the inner tube screened, only the outer tube's anapole is visible.
**AUTHOR QUESTION (2026-10-23): does the two-tube winding direction set the Q_H=3 trefoil's handedness? [I/N]**
(1) NET handedness: yes via helicity conservation in reconnection (Hopf charge conserved, 2+2->3+1). With opposite
windings the self-helicities cancel, so net handedness = the sense of the tubes' MUTUAL LINKING. Existing P23 data:
the Q=2 link (pure linking, 2Lk=+2) -> trefoil writhe +3.77, same sign -> handedness inherited from the linking. The
writhe is the baryon/antibaryon label (Q_H pseudoscalar; notes/writhe_cp_audit.md), so the parents' linking sense
selects matter vs antimatter. (2) The ARRANGEMENT (inner+/outer- vs inner-/outer+) is a second bit invisible to total
helicity; candidate to set the sign of the deposited framing twist (formation ledger bb: Tw=-0.77) = kink/antikink =
the PER-PARTICLE isospin label (o2) -- distinct from the GLOBAL gen-1 ordering sign (CS level, o2). TEST: run the P23
reconnection with the winding arrangement swapped -> predict writhe sign unchanged, twist sign flipped. Needs the
author's two-tube construction with explicit opposite windings (P23 uses the standard Hopf link).
**TWO-TUBE SIZES, from the papers + `src_paper18/hopf_link_construction_v2.py` (2026-10-23).** P18 l.839-851: Q_H=2 =
Hopf link T(2,2), components gamma_1 (outer), gamma_2 (inner), "energetically equivalent", split point a
calculational convenience; relaxed saddle C_2* = 3.4318. P3 l.579-581: cross-section radius 1/C_2* (both), separation
d = 2R0/C_2* = 1.748 (R0=3), ratio d/radius = 2R0 = 6. Script: both strands same profile f0(rho C*), C*=2.5062 (initial),
same torus R0=3.0, r0=0.874 (2r0 = 1.748 = P3's d), SAME phase winding Phi = chi + 2 tau (not opposite). => equal size,
same winding sense in the construction; "inner/outer" positional. Static outer-tube screening NOT supported (tubes
equivalent); the formation asymmetry (incoming Q_H=1 acts on the inner component, P18 Step 1) is dynamical.
**Construction property (VERIFIED, shell):** at q_pol=2 the script's two arcs COINCIDE exactly (max distance 5e-15;
the parametrization uses 2t toroidally and poloidally, period pi) -> the q=2 field is ONE (1,1) core curve with doubled
phase winding, not two separated tubes; at q_pol=2.3 they separate (0.79). P23's Brieskorn construction (a^2+b^2=0) is
a genuine two-component Hopf link -- unaffected. AUTHOR DECISION: coincident arcs intended, or second strand offset by
pi poloidally (P3 geometry, separation 1.748)? Determines the field for the dipole/anapole calculation.
**AUTHOR: two genuine tubes (not one core with two windings) -- matters for pion emission and trefoil handedness.**
**TWO-TUBE RESULT [`src_paper13/two_tube_moments.py` + json, subagent build, overseer-checked, 2026-10-23; UNRELAXED].**
Validation (exact Hopf map) PASSES with radius-extrapolated moments: Q 0.997, T_z 39.48 (4pi^2=39.478), m ~0.02.
Curves: uniform separation 1.748 = 2r0, linking -1. Hopf charge (helicity, extrapolated): A (w=+2,+2) ~-6 (-5.90 at N=256);
B (0,0) ~-2 (-1.97); C (+2,-2) ~-2 (-1.97); single tube w=+2 ~-2 (-1.97). => each tube's own winding contributes -w,
linking contributes 2 Lk = -2: same-sense windings stack to -6; OPPOSITE windings cancel self-helicities, leaving the
linking's -2 (= P23's pure-linking |Q_H|=2 link). The documented w=+2 per strand gives |Q|=6 on genuine two tubes;
|Q|=2 needs B or C (C = the author's opposite-windings lead).
Dipole: zero in ALL variants (<=0.05, below the validation residual) -> universal Stokes theorem above (note `mB = int B dV`
in `two_tube_moments.py` omits Jackson's 3/2 factor relative to `mJ = (1/2) int r x J dV`, harmless at m = 0). Anapole:
the tubes' T ADD along z (~370 vs ~186 per tube), in-plane parts (+-51) cancel; independent of winding (same in A,B,C).
NOT converged (T, energies shift 2-6% between grids; construction div B 4-20% from the two-tube stitching seams) ->
anapole magnitude qualitative only; dipole and Q robust.
Flags for the author (not escalated): (1) P18's q_pol=2 sweep start = the coincident-arc single-core field (variant D,
Q~2), the object ruled out as the lepton; q>2 separates the arcs. (2) repo `whitehead_from_n` (crop 6.5, z1>=0 gauge)
reads ~0.76 on the exact Hopf map; P23 uses its own extrapolated Whitehead (Q_inf=3.03), unaffected.
NEXT: author picks B or C as the lepton; smooth the construction's stitching seams for converged T; swapped-winding
(C vs C-swapped) reconnection test for writhe-vs-twist sign.
**UNIT-WINDING CHECK [E bookkeeping, `src_paper13/two_tube_unit_winding.py` + json, 2026-10-23; unrelaxed].** Extrapolated
helicity Q: single tube w=+1 -> -1.005, w=-1 -> +1.005; (+1,-1) linked (Lk=-1) -> -2.011; (+1,+1) linked -> -4.022;
(+1,-1) UNLINKED (Lk=0) -> ~0. => **Q = -(w1 + w2) + 2 Lk** holds at w = 0, +-1, +-2 (sign corrected 2026-12-02: with
w=+1 -> Q=-1 and Lk=-1 -> 2 Lk=-2, `+(w1+w2)+2 Lk` would give 0 rather than -4 for (+1,+1) linked). A unit-winding tube
is exactly a |Q|=1 quantum. Dipole of the (+1,-1) link: zero within validation noise (unlinked case's dipole unreliable:
off-centre, B/J forms disagree x10; not needed). AUTHOR intuition C (near-vacuum EM interaction); papers read together:
P1 (two single-tube Q=1 quanta) + P18/P23 (Hopf link) -> the ONLY two-tube configuration satisfying both is
OPPOSITE UNIT WINDINGS (+1,-1), LINKED once [N]. B (0,0) has Q=2 but its tubes are not Q=1 quanta; (+1,+1) unlinked
has Q=2 but is not a link. The lepton's charge IS its linking: unlinked, the same pair has Q=0. Opposite
self-helicities sum to 0 (internal j_0-like fusion) while the linking carries the charge and the FR spin-1/2
holonomy -- consistent with the "two SU(2)s" reading.
**DYNAMICAL STATUS UPDATE (2026-12-02, unweighted-J4 Steps 1–2, `notes/two_tube_swap_solver.md` (oo)–(rr)) [E]:**
The two-tube sections above used unrelaxed fields at the old weighted-J4 parameters (R0=3.0, C*=2.5062, C_2*=3.4318)
and mixed Paper I's `Q_DFH = 2` (`FN Q = 1`: inner + outer complementary tubes of one axisymmetric Hopfion) with
Paper XVIII/XXIII's `Q_H = 2` (`FN Q = 2`: a two-component Hopf link). Under the physical unweighted Skyrme term
`J4 = int F^2`:
- **Paper I `Q_DFH = 2 (FN Q = 1)` two-tube lepton (`R_core = 3.789`, `beta* = 0.6944`)** is a **genuine 3D linear
  local minimum** across all azimuthal sectors `m = 0..5` (note `(oo)`), with `m = 0` identically and `T_z = -318.5`.
- **FN `Q = 2` two-component Hopf links (`two_tube_link3d.py`, notes `(pp)`, `(rr)`):** variant B `(0, 0)` merges
  cleanly into the axisymmetric `A_{2,1}` torus (both with and without feedback); variant C `(+1, -1)` **cleanly
  unlinks** (`Lk: -1 -> 0` on all four preimages) into two separated `FN Q = -1` hopfions (both at `beta = 0` and with
  density feedback at `N = 256`, `p4_0_w1m1_fb_N256`). So the unrelaxed Lead C `(+1, -1)` link is NOT a static
  equilibrium of the unweighted-J4 functional.

## OPEN / next
1. Choice on the covariant completion (a) vs (b) -> then the propagation test.
2. alpha as a fibre-holonomy functional on the two-tube lepton field.
3. a_e = alpha/2pi and the Lambda_comp bound.
4. First-order spinor equation from knot dynamics (makes g=2 fully derived).
5. Baryon moments from the trefoil CS edge currents.
