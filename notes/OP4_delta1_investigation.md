# Open Problem 4 / Delta_1 (Paper III): the alpha endpoint near-coincidence -- consolidated
Consolidated 2026-10-20 from the dated thread. The full pre-consolidation thread is in this file's git history. The authoritative DETAILED state
(every solver, every route, numbers) is memory [[delta1-dielectric-program]]; this file keeps the committed
framing, what landed in the papers, the open piece, and the dead ends. Siblings: [[normalization_lemma]],
[[L3_coupling_monodromy]], [[linked_lattice_threshold]], [[beta_flow_derivation]].

## THE TARGET (current framing; the "running" framing is RETRACTED)
P3:prop:cascade:  phi^6/sin^4(pi/5) = 150.33  --Delta_1-->  360/phi^2 = 137.508  --Delta_2-->  137.036.
- Delta_2 = k/(2pi): DERIVED (WZW one-loop, exact via Knizhnik-Zamolodchikov).
- **Delta_1 = the EXACT algebraic difference (2136 phi - 3392)/5 = 12.824** between two INDEPENDENTLY-exact
  icosahedral phi-quantities (UV phi^6/sin^4(pi/5); IR 360/phi^2). It is NOT an energy-scale ratio: the old
  "log(mu_UV/mu_IR) = 26.86 running" framing is RETRACTED in main_paper3.tex (and Paper IV does NOT resolve
  it, contrary to the old open-problems appendix -- both corrected). OP4 is now: **does the endpoint
  near-coincidence have a deeper (exact, algebraic) origin?**

## CURRENT POSITION  [E unless marked]
- **The two endpoints live in DIFFERENT algebras** -> no single-algebra bridge:
  - IR 360/phi^2 = an ANYONIC MONODROMY observable, exact: k|2I| Tr[rho U_mono] = S_{1/2,1/2}S_{00}/S_{0,1/2}^2
    (the anyonic-interferometry scalar). FOLDED INTO Paper III ("the attractor as an anyonic observable"). [[L3_coupling_monodromy]]
  - UV endpoint (16 phi^8/5 = phi^6/sin^4) is a GEOMETRY quantity, provably OUTSIDE the modular vocabulary
    (73-form scan).
- **The 1/360 angular quantum is DERIVED** from the SU(2)_3/2I orbifold twisted-sector spectrum (m=7 primary,
  T-exponents (4m-27)/360; phase group Z_40 -> Z_360 = Z_{k|2I|}, needs the -c/24 shift). FOLDED INTO Paper III.
  [[normalization_lemma]]
- **STANDING CONCLUSION: OP4 is a NULL resolution for the vacuum-response route** -- Delta_1 is NOT a vacuum
  dielectric response. ALL computed carriers are dead (see Dead ends). The best computed candidate, the
  relaxation-path WZW action 4pi + (53 - 31 phi)/8 = 12.9215, misses by 0.76% and is TRANSCENDENTAL -- and both
  TRUE endpoints are algebraic, so NO 4pi-containing decomposition can be exact. Recorded as a CANDIDATE only
  (P3:rem:delta1_candidate), not a resolution.
- Side finding: nonlinear MEASUREMENT rectification is real but small (C_rect correct sign, needs A~0.0066
  perturbative; linear drift impossible by an exact martingale; no resonant runaway). [E, minor]

## OPEN  [O]
- Does the Delta_1 endpoint near-coincidence have a deeper, exact origin? The definitional step "coupling
  counts T-phase units" is unresolved -- the U(1)/fiber sector has NO level in the papers (j=0 boundary channel,
  4pi per-transition unit), and the true orbifold MTC data is undetermined BY the papers. A genuine carrier, if
  any, must involve the LATTICE geometry (golden-angle packing at 2R_0), not a one-integral cell average.

## DEAD ENDS -- do NOT re-chase (every computed carrier is dead)
- mu_UV/mu_IR RUNNING framing of Delta_1: RETRACTED (it is an algebraic difference, not a scale ratio).
- ALL 4pi-CONTAINING candidates are TRANSCENDENCE-EXCLUDED: the WZW action 4pi+(53-31 phi)/8 (0.76% miss) AND
  the very-close 4pi+(15/8-phi) (matches Delta_1 to ~6e-5) are both TRANSCENDENTAL (4pi + algebraic, Lindemann),
  while the true Delta_1 = (2136 phi - 3392)/5 is ALGEBRAIC (degree 2 over Q(sqrt5)). So NO 4pi form can equal
  Delta_1, no matter how close numerically -- that (NOT "within noise") is why the 4pi route is dead. The action
  value survives only as a recorded CANDIDATE (P3:rem:delta1_candidate).
- EXACT-AVERAGE search (35 medium averages at beta*, proof-grade): the ONLY x*-free identity is V(beta*)=phi;
  all others provably transcendental -> 112.5/phi^10 is NOT a one-integral cell average.
- TWO-CHANNEL dielectric at contact packing: REFUTED (+3.9/+7.0%). Paper IV holds the null position -- NO
  multiplicative vertex dressing of alpha exists; 1/(1+beta*rho) is a decoupling switch only.
- LINKED-LATTICE (a_c = 2R_0 topological pinning): the 2R_0 threshold is PROVED ([[linked_lattice_threshold]]),
  but 3D FFT homogenization gives P ~ 0.28 vs 0.9147 = FACTOR-3 MISS, stable in eta/spacing/grid. REFUTED.
- INDUCED-LEVEL: NEGATIVE -- all pre-registered twisted-dim candidates fail the Gauss-sum modularity gate
  (A3 dims live in a quartic field, not Q(sqrt5)).
- H1-H8 (static count 360=k|2I|; charge-carrier degeneracy; k-copies/generation; intrinsic 3-fold axes;
  RG/discrete-step; beta-flow within Q_H=2; chameleon Route A; theta' angle-correction): all tried, none derive Delta_1.
- PATTERN across routes: the dielectric response is MONOTONE in density -- dilute spacing-12 FITS (0.08%) but is
  underivable, contact-8 misses +4-7%, threshold-6 misses -69%. No framework-native density lands.
- NUMEROLOGY (do NOT pattern-match -- all within chance rates per the calibration lesson: ~40 hits vs ~36
  expected in a 1.9M-expression scan): 4pi sqrt3 (0.14%), pi phi^4 (1.2%), 1/phi (0.5%), 4R_0 (0.08%),
  2R_0-spacing (0.45%). [The 4pi forms are excluded by TRANSCENDENCE, not chance -- see the 4pi line above.]
- Equating Delta_1 to the recombination-CDM scale: NO -- a dimensionless EM-sector number is not a dimensionful
  DM-sector mass; beta is a SHARED ACTOR, not a bridge; the two open problems are independent.
