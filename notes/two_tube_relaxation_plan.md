# Two-tube Q=2 density-feedback 3D relaxation -- plan (2026-10-24, not yet built)

## The question (sharp, falsifiable)
In the plain Faddeev-Niemi model the two-tube opposite-unit-winding link (+1,-1, linked once, Q=2) is NOT stable:
Hietarinta & Salo found "1-1+2 (total Q=2) relaxes to single Q=2 un-knot", and the Q=2 global minimum is the axial
A_{2,1} (one tube, twist 2; Sutcliffe 2007). The framework claims the Q=2 lepton is two tubes, stabilised BECAUSE OF
density feedback (claude-hopfion sec.8; P18 l.839-851). So: **does the 2I density-feedback functional hold the
(+1,-1) link as two tubes, where plain Faddeev-Niemi collapses it to one?** Either outcome is a result.

**Author (2026-10-24):** "from paper 1, two tubes are needed to prevent collapse in 2I. This is the whole program.
Without density feedback Faddeev-Niemi Hopfion isn't stable." Plan approved as a start. So beta=0 is the CONTROL that
should fail; the framework test is feedback-on. Keep two kinds of gate distinct: (i) CODE validation against the
standard Faddeev-Niemi literature (sum-form quadratic+quartic: (+1,-1) link -> one tube; (+1,+1) stays linked);
(ii) FRAMEWORK runs with density feedback.

## Literature methods to integrate (verified sources)
- Hietarinta & Salo, "Faddeev-Hopf knots: dynamics of linked un-knots," Phys. Lett. B 451, 60 (1999),
  arXiv:hep-th/9811053. Analytic Q=1 un-knot (their eq. 1); charge-Q un-knots by x+iy -> (x+iy)^Q/r^{Q-1}; links by
  cut-and-paste of two perpendicular un-knots; total charge = sum of un-knot charges +-2 for linking; steepest descent
  on a 240^3 lattice, forward (link) differences, renormalise |n|=1, monitor topology. Results: 1+1+2 (Q=4) stays
  linked; 1+1-2 (Q=0) -> vacuum; 1-1+2 (Q=2) -> single Q=2 un-knot; 2+2+2 stable.
- Sutcliffe, "Knots in the Skyrme-Faddeev model," Proc. R. Soc. A 463, 3001 (2007), arXiv:0705.1468. Rational maps
  S^3 -> CP^1 as initial conditions: (Z1,Z0) = ((x1+ix2) sin f/r, cos f + i (sin f/r) x3); axial A_{n,m}: W = Z1^n/Z0^m,
  Q = nm; links e.g. W = Z1^{n+1}/(Z1^2 - Z0^2) (non-negative twists only). Relaxation: second-order dynamics with
  kinetic energy removed whenever the potential energy rises (arrested Newton flow), 151^3, dx = 0.1, L = 7.5,
  boundary n = e3. Q=2 minimum A_{2,1}.
- Battye & Sutcliffe, "Solitons, links and knots," Proc. R. Soc. A 455, 4305 (1999), arXiv:hep-th/9811077.
- Arrested Newton flow as the standard accelerated relaxation for hopfions (e.g. extended Skyrme-Faddeev hopfions,
  arXiv:1210.0926).
- Gauge-invariant Hopf index: Biot-Savart vector potential + variance correction, finite-element micromagnetics,
  arXiv:2505.07564 (optional cross-check of our FFT helicity).

## Existing repo machinery to reuse
- `src_paper13/two_tube_moments.py` / `two_tube_unit_winding.py`: validated two-tube construction (two (1,1) curves
  offset by pi poloidally, separation 1.748, Lk=-1), validated gauge-invariant helicity Q (FFT A = curl^-1 B), radius-
  extrapolated dipole. Gate already passed on the exact Hopf map.
- Paper I functional and self-consistency (V = J2iso_fb/J2a -> phi, sopt -> 1, beta* = 0.452 solver units).
  P18 states the functional as K_fb + phi^6 J4 (sum form) -> use it: the product K*J4 is scale-invariant and collapses
  under descent (qh3 note), the sum form has a Derrick scale.
- The topological-sector guard that held the trefoil windings (P23 `gradient_flow_constrained_q.py` j4k gate /
  `existence_saddle.py`): reuse ONLY as a guard against numerical escape from the Q sector (CLAUDE.md sec.4). It must
  NOT constrain the tube count: collapse to one tube keeps Q=2, so a Q guard leaves the physical question open.

## Discretization and the checkerboard question
Author is unsure the deliberate checkerboard (which keeps Paper I's axisymmetric saddle aligned) resolves two tubes and
their windings. Plan: run both (a) forward/link differences (Hietarinta-Salo; no odd/even null mode) and (b) the
framework's central stencil, and compare tube count, Q, V, sopt. If they agree, the checkerboard is inert for this
question; if not, that is itself the finding. Resolution: tube radius ~1/C* ~ 0.3-0.4 needs dx <~ 0.08; box must hold
the link (R0 = 3 -> |x| <~ 6-8). Rescale the initial link so the tubes span ~10 points across.

## Validation gates (before any density-feedback claim)
1. beta = 0 (plain Faddeev-Niemi): the (+1,-1) link must reproduce Hietarinta-Salo -- collapse to one Q=2 tube.
2. beta = 0: the (+1,+1) link (Q=4) must stay linked (Hietarinta-Salo 1+1+2).
3. Q held to the validated helicity accuracy throughout (guard trips -> run invalid, not physics).
Only then: beta = beta* with density feedback.

## Runs
- E: (+1,-1) link, density feedback on. Primary.
- B: (0,0) link, density feedback on (the other Q=2 two-tube candidate).
- A_{2,1}: single tube twist 2, density feedback on (the collapse product) -- energy reference.
Diagnostics each run: Q, number of tube components (connected regions of n_z < -0.9), core linking number, tube
separation, energy, V, sopt, and whether the end state is two tubes or one. Lower energy among surviving states +
self-consistency (V -> phi, sopt -> 1) decides.

## Cost discipline
Smoke test at N=96 for ~200 steps, time it, extrapolate to N=160-192 and ~1e4 arrested-Newton steps; report before
any long run. Long runs in the background, no polling.

## PHASE 1 RESULT (2026-10-24; `src_paper13/two_tube_relax.py` + `data/two_tube_relax_phase1.json`)
- Unit checks PASS: analytic gradients vs finite differences 1e-7 to 1e-10 (FN/DF x L/C); initial Q reproduces
  two_tube_unit_winding.json exactly.
- FN code gate (N=96, L=5.5, link differences, ~1900 steps, unconverged): (+1,-1) link -> ONE component, Q -1.93 -> -1.88;
  (+1,+1) link -> stays TWO large components, Q -3.86 -> -3.79. Qualitative match to Hietarinta-Salo. Caveats: cores
  fragment mid-run at this resolution (core radius ~0.22, h=0.115); F tripped the Q guard transiently (dip to -3.59,
  recovered) -- read as under-resolved Q noise.
- DF smoke: topology LOST (Q -> ~0) in both discretizations at N=96, slower at N=160 -> INVALID, no verdict.
  DIAGNOSIS: the constructed field is far from the DF balance point -- V = 0.21 (target phi), sopt ~ 10 (target 1),
  J4 ~ 5x K -> the flow tries to rescale ~10x, the box cannot hold it, the under-resolved cores unwind on the lattice.
  The construction's tubes (C* = 2.5062) are far too thin for the density-feedback balance; beta = 0.452 (axisymmetric
  solver units) is not calibrated for this 3D field.
- Checkerboard data point (NOT conclusive, both under-resolved): central stencil fragments the cores far more (~390
  components vs ~65 for link differences), non-monotone energy -> in 3D the null mode fragments the tubes rather than
  resolving them. Repeat on the calibrated, resolved field.
- Cost (fp32): 0.18 / 0.43 / 0.84 / 1.40 s/step at N = 96/128/160/192 -> ~2.3 h (N=160) / ~3.9 h (N=192) per 1e4 steps;
  stiff transients need adaptive dt.
## PHASE 1b (proposed): Paper I's self-consistency calibration in 3D
Per initial field: adjust tube width (C*) and overall scale to reach sopt ~ 1, scan beta to reach V = phi (Paper I's
definition of beta*); report the 3D beta* (whether it equals 0.452 is itself a check); size box/grid to the calibrated
field (>= 8 points across each core, box holding the tails); then relax E, B, A21 with the Q guard.

## PHASE 1b RESULT (2026-10-24; `src_paper13/two_tube_relax_phase1b.py` + `data/two_tube_relax_phase1b.json`)
No relaxation; fp64, link differences, N=192 (+ N=256 check, 1-4%). Exact scaling verified by direct re-evaluation.
- V_max > phi for every field and width (1.88-2.79) -> a self-consistent (scale, beta) exists for E, B and A21 at every
  C* in [1, 3.43]. Paper I's starting point IS reachable for the 3D two-tube field.
- Static self-consistency does NOT discriminate one tube from two: at fixed C*, E, B, A21 agree in beta*, s* to ~1-8%.
  => the discriminator is dynamical (do two tubes SURVIVE feedback relaxation), confirming the relaxation is necessary.
- TARGET CORRECTION (subagent identity check): V=phi with sopt=1 forces J4/J2a = 2/phi^5 = 0.180 (algebra), not the LSC
  0.2272. Paper I's converged saddle has V=phi with sopt = 2^(1/6) = 1.12 (as the earlier reproduction of Paper I's
  field found: V=1.618, sopt=1.12). Correct calibration = V=phi + LSC (sopt = 1.12): rescale s* by 2^(-1/6), beta* by
  2^(-1/3) (e.g. E at C*=1.0 -> beta* ~0.456; box-truncated point).
- Overseer error noted: comparing beta* with 0.452 is not dimensionally meaningful (beta ~ length^2; 0.452 is in Paper
  I's units). Scale-free comparison (beta/R0^2 at the self-consistent geometry): 3D fields ~10-80x below Paper I's value.
  Cause (geometry: 3D self-consists at 4-9x larger ring size relative to tube vs something deeper) OPEN, not interpreted.
## PHASE 2 (proposed): Paper I's route in 3D
C* = 2.0-2.5 (untruncated, ~13 pts/core), fields E and A21 (B optional): start at the LSC-calibrated scale; short
E_geom relaxation at FIXED scale; beta-continuation (each beta seeds the next) to the calibrated beta*; Q guard on.
Readout: does E remain two tubes under density feedback? Smoke-test first; ~1-2 h per field at N=160.

## PHASE 2 SMOKE RESULT (2026-10-24; `src_paper13/two_tube_relax_phase2.py` + `data/two_tube_relax_phase2_smoke.json`)
Product form K_fb*J4, link differences, fixed-scale (dilation projected out), beta_eff continuation, C*=2.5062, L=6,
N=128. Size equivalence (s, beta) <-> (1, beta/s^2) EXACT (1e-16, gradient cosine 1). Dilation guard works (r_bar drift
<1%). BOTH E and A21 INVALID: in the beta=0 stage Q -1.97 -> -1.35 (E) / -1.46 (A21), J4 down ~700x / 250x, K up, cores
fragment (~40 components); V reaches phi mid-continuation at sopt1 ~0.06-0.1 (LSC needs 1.12). Same failure for one tube
and two -> METHOD failure, no physics discrimination.
Diagnosis (untested hypothesis): Phase 1b says the balanced object has tubes much fatter relative to the ring; at fixed
scale the tubes fatten, their tails reach the frozen e3 boundary of the small box (|x|<=6), and the winding leaks out
there -- consistent with Q loss at stable r_bar. Paper I's grid extends to r ~ 30. Physical hint to VERIFY: at
self-consistency the two tubes may overlap heavily (two-tube = two linked preimage components, not two thin strings).
Timing: 0.54 / 1.02 / 1.86 s/step at N=128/160/192; stiff (dt ~1e-4).
## PHASE 2b (proposed)
Paper-I-like box (|x| ~ 15-20; faces vacuum to 1e-2), wider initial tubes (C* ~ 1-1.5) to start nearer balance,
>= 8 pts/core. GATE: beta=0 stage ~300 steps must hold Q (|dQ| < 0.15); if it holds, run the beta continuation;
if not, stop and rethink. ~10 min gate at N=192; ~4 h per field for the full continuation.

## PAPER XIV CHECK (2026-10-24) -- the initial field is the 1D thin-torus profile; XIV's extensions are not in it
Source read: main_paper14.tex l.182-300 (toroidal coords, 1/R0 expansion, P14:lem:O1R_vanishes), l.598-720
(P14:prop:exact_avg, P14:thm:toroidal_formula), l.1475-1650 (P14:thm:second_order); src_paper14/jacobi_bvp_solver.py;
src_paper18/hopf_link_construction_v2.py (the profile our builders inherit, l.293-296).
WHAT THE BUILDER USES: f0(C* rho) = 2 arctan((C* rho)^-C*), C* = 2.5062, per tube, joined by 1/rho^2-weighted CP1
superposition. No f1, no f2, no toroidal (sin^2 f / r^2) weighting. This is P1's 1D thin-torus saddle.
WHAT XIV ADDS [E, from the paper]:
- f = f0 + f1/R0 + f2/R0^2 + O(R0^-3). f0 at C* = 3.4318 (relaxed), not 2.5062.
- f1 = h(rho) cos chi. XIV proves it drops out of every chi-AVERAGED observable but never solves for h.
- f2: Jacobi BVP f2'' - C*^2 cos(2 f0)/rho^2 f2 = (C*/2R0^2) sin f0 (1 - C* cos f0); core flattened (f2<0, rho<~2.8),
  wings extended (f2>0 beyond, decay ~rho^-1.43, much slower than f0's ~2 rho^-C*). |f2|max = 0.212.
- Exact azimuthal weights <1/r> = 1/sqrt(R0^2-rho^2) (valid only for rho < R0) and the toroidal-winding term with
  coefficient phi^8+1 in J4^3D, J2a^3D. These moved delta v_EW from +0.69% to +0.015%: the thin-torus profile alone
  is ~0.7%-level wrong in the observable P1 calibrates on.
WHY THIS MATTERS MORE FOR TWO TUBES THAN FOR XIV'S ONE [N, reasoning, not computed]:
1. XIV's vanishing lemmas are chi-averages around an ISOLATED tube. In the two-tube field the partner tube breaks
   chi -> -chi: one wall of each tube faces the other. So h cos chi and the f2 cos(2 chi) term do NOT average out of
   the inter-tube energy; they are the leading facing-wall asymmetry. Uncomputed, this is an O(1/R0) error, the
   largest correction, entering exactly the cross-tube region that decides link vs collapse.
2. The f2 wing (rho^-1.43) reaches the partner tube and the box face. Supports the Phase 2 boundary-leak diagnosis
   and says the box must be sized to the f2 wing, not the f0 tail.
3. The rho < R0 validity of XIV's exact weights fails where the wings matter (the partner tube, the far field).
4. Phase 2b's "wider tubes, C* ~ 1-1.5" moves AWAY from XIV's relaxed C* = 3.4318. Reconsider before building.
OPEN / FLAGS [O]:
- XIV internal inconsistency: l.251/257 state f2 is chi-INDEPENDENT; l.1485/1498/1549 use f2(rho) cos(2 chi). Same BVP
  solution, two angular assignments. Needs the author's call; not edited.
  GIT (checked 2026-10-24): chi-independent wording entered c2dfc2f (2026-05-31); the cos(2 chi) form entered
  9694875 (2026-06-07) with the whole second-order section, and second_order_toroidal_correction.py (2f89503,
  2026-06-06) uses cos(2 chi). 96b7800 (2026-07-07) only renamed the label. So cos(2 chi) is the LATER addition; the
  May-31 wording was never updated. [N, reasoning, unverified] cos^2 chi = 1/2 + cos(2 chi)/2, so the 1/R0^2
  curvature source has a chi-independent part AND a cos(2 chi) part; the n=2 part's operator carries an extra
  -4/rho^2 term, so one BVP solution cannot serve both. The BVP as written uses the averaged source.
  AUDIT (2026-10-24; src_paper14/f2_bvp_audit.py, sympy + the repo script's own functions) [E, code-verified]:
  - Neither angular form is right as computed. Both scripts solve the SAME BVP, whose source is the chi-averaged
    (n=0) projection (P14 l.389-391, l.461). So f2 is chi-INDEPENDENT by construction; second_order_toroidal_
    correction.py's cos(2 chi) is inconsistent with how f2 was obtained.
  - Jacobi operator drops g'/rho: f0 solves f''+f'/rho = V'(f) exactly (residual 0) but not f'' = V'(f)
    (residual 3.43 at rho=1). L0 = g'' - V''g linearises an equation f0 does not satisfy. Correct operator
    g''+g'/rho-V''g; indicial exponents +-C* (3.43), not (1+sqrt(1+4C*^2))/2 (3.97).
  - Source derivation: the identity in P14:eq:el_correction is false (forms differ by 0.54 / -2.25 / 0.10 at
    rho=0.3/1/2.5), and P14:eq:source_derived adds an unexplained +C* sin f0/(2R0^2).
  - P14:eq:laplacian_split's chi-term -rho sin chi/r^2 f_chi is wrong (and dimensionally off); the correct term is
    -sin chi/(rho r) f_chi (Cartesian check 4.7414 vs 4.5047).
  - Exact 1/R0 expansion within the paper's own model EL: O(1/R0) is n=1 only (h''+h'/rho-h/rho^2-V''h = -f0').
    O(1/R0^2) sources BOTH n=0 (a) and n=2 (b, extra -4/rho^2), and both sources contain h, h', h^2:
      L[a] = rho f0'/2 - h'/2 - h/(2 rho) + V''' h^2/4 ;  L[b]-4b/rho^2 = rho f0'/2 - h'/2 + h/(2 rho) + V''' h^2/4.
    So the second-order profile cannot be computed without first solving h.
  - Double 1/R0^2: S2 already carries 1/R0^2, then f = f0 + f2/R0^2 divides again. r_WZW gap: f0 only -0.0175%;
    published (cos2chi, /R0^2) -0.0221%; chi-indep /R0^2 +0.483%; chi-indep no extra /R0^2 +3.93%. The published
    second-order number is an artifact of the cos(2chi) assumption (its first-order vanishing is what keeps it small).
  FIRST ORDER SOLVED (2026-10-24; src_paper14/first_order_profile.py + data/first_order_profile.json, subagent build,
  checked) [E within the model]: equation re-derived by sympy from the exact toroidal Laplacian, h''+h'/rho-h/rho^2
  -V''(f0)h = -f0' (difference from expected: 0). FD in ln rho (N=8001) vs scipy solve_bvp (Robin BCs): max rel diff
  6.4e-5 on 0.1<rho<10 (FD truncation; second-order convergence, ratio 5.00). 3D residual of Lap_tor f - V'(f) over
  0.2<rho<2: f0 alone slope -1.12 (local -> -1), f0 + h cos chi/R0 slope -2.01. h < 0 everywhere; peak |h| = 3.550 at
  rho = 1.005 (in units where the core is at rho = 1); h(1/C*) = -0.0938. Exponents: rho^{+3.5745} = sqrt(1+C*^2)
  at 0; -rho^{1-C*} (particular branch) at infinity. h ~ rho f0' near rho=1 but NOT exactly (residual 0.86 at 0.3).
  CONSEQUENCE [E, same data]: h/R0 at the peak is 1.18 rad at R0 = 3 in Paper XIV's units (R0/core = 3) -- the
  first-order term is O(1), comparable to f0 itself; the corrected field's EL residual only beats f0-alone at
  R0/core >~ 40 (coefficient ~140 at second order). Scaling: with core radius a, h_a(rho) = a h(rho/a), so h/R0 peak
  = 3.55 a/R0 = 0.345 rad in the P3/builder units (a = 1/C*, R0/a = 10.3). Either way the 1/R0 profile expansion is
  NOT perturbatively controlled at the physical geometry; a second-order perturbative fix of P14 sec:second_order
  cannot be trusted on its own -> a full 2D (non-perturbative) solve of the model EL on the torus is the check.
  SECOND ORDER (2026-10-24; src_paper14/second_order_profile.py + data/second_order_profile.json, subagent build)
  [E within the model]: both O(1/R0^2) equations re-derived by sympy, match. b (cos 2chi) solves cleanly (two methods
  agree 2e-5; exponents +-sqrt(C*^2+4) = 3.972, particular rho^{2-C*}); peak |b| = 2.540 at rho = 1.23.
  FREDHOLM OBSTRUCTION in the n=0 channel: z = rho f0' = -C* sin f0 is an exact zero mode of L (dilation symmetry
  of the scale-free model equation), decays at both ends, and <z, S_a>_rho = 3.701 != 0 -> NO solution a with
  a(0)=a(inf)=0. The curvature exerts a net O(1/R0^2) dilation force on the core (toward shrinking, kappa = 0.467);
  the model has no restoring scale. A regularised a_proj (kernel pinned, kappa z removed) gives residual slope -3
  only after adding kappa z/R0^2 back, confirming the equations; a_proj itself is arbitrary. So Paper XIV's
  chi-independent f2 cannot exist in this model; in the real functional the feedback-fixed scale would turn the
  obstruction into a core-radius shift of size set by the (unknown here) scale stiffness. Expansion control:
  max|h|/(pi R0) = 0.38 at R0=3, 0.11 at 10.3, 0.047 at 24.
  PAPER XIV ASSEMBLY FORMULA NOT SCALE-COVARIANT [E, agent + orchestrator]: r3D = (R0 I4 + Q I2ator)/(R0 I2a + Q I4tor)
  with fixed Q = phi^8+1 mixes terms of different length dimension; f0-alone gap to r_WZW: -0.0175% at R0 = 3,
  +207% at R0 = 10.3, +292% at 24, -> +320% (thin-torus I4/I2a = 0.953). The 0.2272 match holds only at R0 = 3 in
  units a = 1. Profile corrections shift the R0 = 3 value by +0.5 pp (h, with the new f_chi^2 term) -- larger than
  the whole 0.015% being chased.
  PAPER I THEOREM P1:thm:modBPS CLOSED FORM WRONG FOR C != 1 [E, orchestrator, scipy quad, 2026-10-24]: with
  Paper I's own integrands (l.1430-1434), a = 1: C=1 ratio 0.7500 (agrees); C=2: I2a = 2.6667 (closed form 5.8905),
  ratio 0.8836 (formula 0.4000); C=3.4318: I4 = 3.7857 (agrees), I2a = 3.9714 (closed form 16.661), ratio 0.9532
  (formula 0.2272). I4 ~ a^-2, I2a ~ a^0 -> ratio NOT scale-invariant (a = 2 gives 1/4). Paper XIV l.740-741, 767
  already carries 3.7857 / 3.9714 / 0.953. The I2a Beta function B(2+1/C, 4-1/C) is wrong (only coincides at C=1).
  CONSEQUENCE [O, under audit]: the analytic derivation of C* = 3.4318 (root of the cubic from the wrong formula)
  does not hold; whether 3.4318 survives as a numerical fact of Paper I's 3D solver is being checked
  (src_paper1/modbps_ratio_audit.py; src_paper14/toroidal_formula_audit.py tests thm:toroidal_formula against a
  direct 3D computation). C* = 3.4318 is used across Papers I, III, XIV-XVIII, XXIII. NOT edited anywhere.
  P1 AUDIT RESULT (2026-10-24; src_paper1/modbps_ratio_audit.py + data/modbps_ratio_audit.json; sympy + mpmath to
  1e-16) [E]: correct closed forms I4 = 64 C a^-2 (1/2) B(3+1/C, 3-1/C) (P1's I4 right at a=1 only; a-power wrong),
  I2a = (32/30)(C + 1/C) (a-independent; P1's B(2+1/C, 4-1/C) is wrong, the proof treats I2a as if it carried I4's
  rho^-3). Ratio = C^2 B(3+1/C,3-1/C)/[a^2 (C^2+1) B(3,3)]; at a=1 min 0.7396 at C=0.86, >= 3/4 for C >= 1, -> 1.
  The WZW target 0.22721 is UNREACHABLE by C alone; at C = 3.4318 it needs a = 2.048 (ratio ~ a^-2).
  ORIGIN OF C* = 3.4318 [E, file:line]: ONLY the root of the wrong cubic (P1 l.1496-1497; src_paper15/
  r0_candidate_solver.py:80 "root of thm:modBPS cubic"). Paper I's 3D solver (fn_hopfion_solver.py:279,:400) measures
  only the full-field J4/J2a = 0.227168 (the "0.020%" of l.1499 is THAT gap, not a measurement of C); no script in
  papers/ fits a profile exponent; the solver's initial ansatz is 2 arctan(C/d) with C = 0.6 R0 = 1.8 (a fat tube,
  consistent with a ~ 2 above and with Phase 1b's "tubes much fatter than thin-torus"). Paper XIV adopts the wrong
  cubic as the DEFINITION of C* (l.58-62, eq:cstar_def), lists the true 1D integrals (3.7857, 3.9714, 0.953 at
  l.740-767) beside F(C*) = 0.2272 without noting F(C*) != I4/I2a, and inverts the same wrong F for C*_3D = 3.432,
  C*_thin = 3.392 (l.817-821). SO: the number 3.4318 has no derivation; Paper I's 3D ratio 0.22717 stands as a
  numerical fact of its solver. P1 locations: l.88-89, 127, 1470-1500, 1532, 1656-1658, 1681.
  P14 THM:TOROIDAL_FORMULA NOT THE FUNCTIONAL (2026-10-24; src_paper14/toroidal_formula_audit.py + data/, subagent;
  orchestrator re-did the (3,1) point independently with scipy dblquad: J4/(2pi)^2 = 12.65466, J2a/(2pi)^2 = 12.02869,
  ratio 1.05204 -- agrees) [E]: Paper I's code (fn_hopfion_solver.py l.258-280: F13 = -s2 fDG/D0, F12 = s2 fr/R,
  F23 = s2 fz/R; kern = fr^2+fz^2+s2(1/D0+1/R^2)) reduces for f(rho) to J4 = 2pi int rho r s4 f'^2 (1/rho^2+1/r^2),
  J2a = 2pi int rho r s4 [f'^2 + s2(1/rho^2+1/r^2)]. Exactly: J4/(2pi)^2 = R0 I4 + I4tor, J2a/(2pi)^2 = R0 I2a +
  I2ator -- coefficient 1 (not phi^8+1) and SAME-named (not crossed). Direct f0 ratio at a=1: 1.052 (R0=3), 0.977 (6),
  0.959 (12), 0.955 (24) -> 0.953 (thin-torus limit confirmed). P14's formula gives 0.22717 at (3,1) only because of
  the swap + the 47.98 weight; its J2a is ~6x the functional's. Ratio is dimensionful (J4 ~ L^-1, J2a ~ L^1):
  (3,1) 1.052 -> (6,2) 0.263. The code's targets: J4/J2a = 2^{4/3}/phi^5 (l.29, 112) and K_fb/J4 = lam/2^{1/3} (l.30,
  113); E_fb = (J2a + mu J2iso_fb) J4, mu = 3-phi. STANDING [E]: Paper I's 0.227168 is a property of the RELAXED
  saddle at beta* in the solver's units (R0 = 3, h = 0.12, 256^2), not of any 2 arctan((a/rho)^C) profile. OPEN [O]:
  the P14 electroweak closure (0.69% -> 0.015%, delta y_e = +0.675%, C*_3D = 3.432) rests on this formula and on the
  wrong F(C); cascades to reader guide, P5, P7 "closed by Paper XIV", open_problems.tex l.8-22.
  PAPER I SADDLE CHARACTERISED (2026-10-24; src_paper1/saddle_profile_characterisation.py + data/, subagent; field
  f_fb_beta0.45200.npy, grid r_i = h(i+1/2), z_j = h j, z>=0, h = 0.12, R0 = 3; checkerboard NOT smoothed, sublattices
  by r-parity treated separately) [E]: compute() replicated -> J4/J2a = 0.22716825 (paper 0.227168 exact), K_fb/J4 =
  14.2465 (target 14.2424), V = 1.61824 (phi), sopt^6 = 1.99827 (2). Single torus, core at (2.95-3.00, 0). Core radius
  (f = pi/2): outward 1.92-1.94, in z 1.88-1.90 (circular to 2%); inward 0.91 (even) / 1.86 (odd). So a ~ 1.9 at R0 = 3
  -- a FAT torus (a/R0 ~ 0.63; matches the solver's 0.6 R0 initial width and Phase 1b's "fat tubes"), NOT thin. Ray
  fits to 2 arctan((a/rho)^C) on the outward/+z/diagonal rays: C = 1.45-1.60 (both sublattices); fixing C = 3.4318
  triples the RMS (0.1 -> 0.3); the rational pi/(1+rho^2/a^2) fits as well as free-C. Only the odd-sublattice axis-ward
  ray (short, BC-contaminated) gives C = 3.19. The log-slope is not constant (profile non-monotone near the core on
  +z). => NO power-law 2 arctan((a/rho)^C) with C ~ 3.43 describes the saddle [E]. Azimuthal Fourier about the core:
  n=1 up to 34% of n=0 (even) / 11% (odd), n=2 up to 19% / 6% -- the real saddle is strongly chi-dependent (consistent
  with the O(1) h found above). Thin-torus decomposition on the chi-averaged profile: R0 I4 + I4tor over-predicts
  J4 by +57-68%, J2a by +5-18%; predicted ratio 0.30-0.36 vs actual 0.2272; full 2D quadrature of f_bar gives
  0.29-0.35. => the 0.2272 is a property of the full checkered, chi-dependent field; no chi-independent radial profile
  of the same radial structure reproduces it [E]. Checkerboard amplitude 0.157 rad in the core window, >1 rad between
  adjacent rows inside the core (author: deliberate, keeps geometry aligned on the saddle -- claude-hopfion s10); how
  much of the J4 gap is checkerboard-gradient vs genuine chi-dependence is NOT separated [O].
  - Model caveat [O]: D uses Paper XIV's effective EL (f''+f'/rho = V'(f)), not the full density-feedback FN
    functional; the phi^8+1 toroidal terms also change at thick-torus order. Paper XIV NOT edited; author's call.
- Unit mismatch: XIV's f0 has its core at rho=1 with R0=3 (R0/core = 3). The builder and P3 put the core at 1/C*
  (0.40 at 2.5062; 0.29 at 3.4318) with R0=3 (R0/core ~ 7.5-10). The 1/R0 expansion parameter differs by ~3x
  between the two. Which unit is the physical one for the lepton must come from the author.
- h(rho) has no solution anywhere in the repo. Its operator would need deriving from the full feedback EL equation
  and checking against code before use (CLAUDE.md s1); not inferred here.
STATUS: Phase 2b as proposed would start from a field ~1/R0-wrong in the region it is testing. Before any 3D run:
(a) settle the units and the f2 angular form with the author; (b) derive + verify h; (c) seed each tube with
f0 + h cos chi/R0 + f2(...)/R0^2 at C* = 3.4318; (d) size the box to the f2 wing. Nothing launched.

## Downstream (once the lepton's two-tube form is settled)
Swapped-winding reconnection test (P23) for trefoil writhe vs twist sign; converged anapole (smooth the stitching seams).

## SHAPE vs SIZE (2026-10-24, orchestrator, scipy Beta) [E arithmetic; thin-torus single-profile ansatz only]
a^2 I4/I2a = C^2 B(3+1/C,3-1/C)/((C^2+1)B(3,3)) is the pure shape number: 0.7396 (C=0.86, min), 0.75 (C=1),
0.884 (2), 0.953 (3.43), -> 1. The target then fixes the SIZE a = sqrt(shape/0.22721) = 1.80-2.10 for every C;
the target is nearly blind to shape. At C=1 this is a = 1.8168 = Paper II's C* (P2 l.96-101, 613-618:
I_b/I_a = 3/(4C^2), C*^2 = 3 phi^5/(8 2^{1/3}), C = the BPS core radius). Paper II read the condition correctly as
a size; P1 l.1501-1506 ("not directly comparable") is wrong: same condition, P1 misread it as a shape exponent.
Downstream r0 = R0/C2* (P15 l.647, P17 l.1854, P19 l.261) turns the exponent into a length.
CAVEATS [O]: thin-torus only (at R0=3 the exact f0 ratio is 1.052 vs 0.953); the physical object is two tubes, so
a here is an overall scale of the single-profile ansatz, not a tube radius.
