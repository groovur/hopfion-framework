# Paper XX O3: the M_dn/M_up ~1.2 residual -- consolidated
Consolidated 2026-10-21 from the dated thread (2026-09-29). The full pre-consolidation thread (mode
hunt, several superseded coefficients, DF/RG/bending tests) is in this file's git history.
Authoritative: Paper XX (P20:prop:isospin_scale = 0.189; P20:rem:isospin_breathing), which carries the
honest 0.153/~2% framing. Siblings: [[o2_gen1_phi_derivation]], [[quark_generation_e8_ribbon_twist]],
[[quark_sector_confinement_cherenkov]], memory [[o2-e6-cft-tower]].

Leading prediction (tangent geometry, P20:prop:isospin_scale): M_dn/M_up = 0.189. Measured: 0.157.
Residual factor ~1.2 (multiplier 0.157/0.189 = 0.831). O3 = account for that ~1.2.

## CURRENT POSITION  [E unless marked]
- **Coefficient ~CLOSED to ~2.5% [strong lead, not fully derived].** The confined-mass mode is the
  TRANSVERSE (Frenet-normal Nhat) oscillation restored by the tube's string tension in a LINEAR well ->
  AIRY (not harmonic). Two computed inputs, SAME-mode (both transverse Nhat):
  - FORCE F_up/F_down = 1.375 (`pin_displacement_direction.py`; the windowed-curvature ratio, direction-
    INDEPENDENT in the transverse plane -- the crossing tube is more curved -> stiffer string -> heavier up).
  - INERTIA mu_up/mu_down = 1.009 (`transverse_mode_inertia.py`; converged N=48/72/80).
  - Airy: M_dn/M_up mult = 1/(F^2/mu)^{1/3} = 1/(1.375^2/1.009)^{1/3} = 0.811 => 0.189 x 0.811 = **0.153**
    vs measured 0.157 => **2.4%**. (Paper XX's committed value: 0.153.)
  CLEAN READ: the residual is ESSENTIALLY the tangent/curvature geometry alone (mu~1 -> mult ~ F^{-2/3}
  = 0.810); inertia is a ~1% correction. ONE geometric quantity (windowed curvature ratio), the SAME tangent
  orientation that sets the leading 0.189, Airy-quantized against the jam wall. No free direction.
- **The MODE is pinned from first principles, not assumed** (`df_breathing_potential.py`): E_fb(lambda) is
  MONOTONIC at all beta, so DF AND the string sigma*L(lambda) BOTH drive to small lambda -> the confined size
  is set by the CORE/PACKING (JAM) WALL -> the breathing is AIRY-AGAINST-THE-WALL. Vindicates the Airy
  container (not a smooth harmonic well).
- **THE CORRECT FRAMING [I, user 2026-09-29]: the residual is STRUCTURAL, not a missing mechanism.** We
  compute the ISOLATED, STATIC WZW/tangent ideal (which for the quark is the saddle that collapses in free
  space -- feedback-saturated). The MEASURED masses are confined-QCD current-quark parameters (scheme + scale,
  extracted from bound quarks). So the 0.189->0.157 gap -- and every ~10-20% quark residual -- is the expected
  distance between "isolated topological ideal" and "confined running current value," size ~alpha_s (the
  dynamical layer). CLEAN MIRROR of the lepton: lepton static=physical (responsive feedback) -> 0.013%;
  quark static!=physical (confined, saturated) -> ~20% residual. The static-sector negatives below are
  POSITIVE evidence the residual IS the dynamical layer. (Explains the residual in KIND + sizes it; does NOT
  compute 0.157 exactly -- that needs the confined/formation dynamics.) P20:prop:isospin_scale + O3 sharpened
  to this framing.
- **O3 and the leading ratio UNIFY**: one tangent-orientation geometry carries BOTH the leading 0.189 and the
  ~1.2 residual (the paper's thesis).

## OPEN  [O]
- **The ~2.5% remainder is CUTOFF-SET, not a solved 0%.** The real second-order piece is the Bhat BENDING
  counter-force + torsion N-B mixing localized at the DOWN near-inflection (inner-midpoint, kappa~0, tau
  spike ~11), where the leading curvature/tension term is blind. It is REAL and RIGHT-SIGNED (raises M_down ->
  raises M_dn/M_up toward 0.157), but its MAGNITUDE needs sigma/K_Faddeev (cutoff-set -- same status as the
  acceleration scale / strain magnitude). Directionally derived, coefficient open.
- **Airy-vs-harmonic mix**: Airy-dominance holds only if the string tension sigma dominates the Faddeev bending
  term at the confined scale (sigma cutoff-set). A mix sits between Airy and harmonic.

## DEAD ENDS -- do NOT re-walk (each computed and closed)
- **Density feedback as the residual mechanism: RULED OUT statically AND dynamically.** Static
  (`isospin_feedback_residual.py`): feedback-softened g2 up/down at most ~1% differential vs the ~17% needed
  -- MISSED BY ~17x. Dynamic (`df_breathing_potential.py`): raw DF-potential slope up/down ~1.01; per-arc
  normalised ~0.60 goes the WRONG direction. REASON: g2 is TUBE-WALL-dominated (same C*=2.506 on both
  networks), NOT centerline curvature -> the networks saturate the feedback almost equally. DF governs the
  LEPTON (responsive), not the quark residual.
  - NB on WHICH density: both tests soften the Faddeev ENERGY density, g2/(1+beta*g2) -- i.e. the feedback
    ARGUMENT is g2, NOT the condensate density rho of the master form (1+beta_*rho). (rho=the tube-distance
    field DOES enter, but only to BUILD the director n -- the profile f(rho*C*) and weights 1/rho^2 -- not as
    the feedback argument.) The master-rho variant was not literally run, but the null extends to it a fortiori:
    both networks are the SAME tube cross-section on different centerlines, so rho (tube-radial) is
    network-INDEPENDENT by construction -> a rho-feedback up/down ratio would be ~1 even more cleanly than g2's
    ~1.01. The up/down differentiator is the centerline CURVATURE, which NEITHER g2 (tube-wall) nor rho
    (tube-radial) sees -> DF cannot differentiate the networks regardless of which density goes in the
    denominator. [confirmed by reading isospin_feedback_residual.py, 2026-10-21]
- **RG running as the residual: NO.** The mass anomalous dimension is FLAVOUR-UNIVERSAL -> running preserves
  ALL mass ratios (intra-triplet m_s/m_d, m_b/m_s AND M_dn/M_up) -> cannot produce a ratio residual. The TELL
  is the anti-correlation (down OVER-pred 1.145, up UNDER-pred 0.939 -- opposite deviations, which universal
  running cannot give). Genuine running = only b scale-quoting (~15%, b-specific, 1.21@m_b->1.05@2GeV) + a ~4%
  common anchor offset. (Paper XX table caption l.733 corrected to this; c~13%, b~5% at common 2 GeV.)
  => intra-triplet shape + c (E_6-native) + b (E_8-bridge) routes are UNAFFECTED by the breathing work.
- **Radial-BENDING (harmonic) mode as the mass mode: WRONG direction** (`local_bending_stiffness.py`:
  M_dn/M_up mult 1.055). It is a Faddeev EXCITATION, independent of confinement -- NOT the ground-state mass.
  The mass is the SCALE/breathing mode (Faddeev-scale-flat; physics = inertia + string). Do not identify the
  confined mass with radial rattling. (The old E_q~pi hbar c/R cavity picture is an excitation statement.)
- **Two-mode Bhat counter-force fitted to hit 0.157: NOT pursued** (`two_mode_confinement.py`). The Bhat
  bending mode is STIFF and down-heavy (near-inflection): computed directly it OVERSHOOTS (~10x), giving
  M_dn/M_up~0.65 (down far too heavy). Right mechanism, but naive addition RUINS 0.153; the coefficient cannot
  be pinned without the cutoff. Fitting Bhat variants to 0.157 would be fit-for-wrong-reason (CLAUDE.md sec.3).
- **SUPERSEDED intermediate coefficients** (do not re-quote): 0.147 (6%) wrongly mixed the transverse FORCE
  (1.375) with the DILATION inertia (0.886) -- different modes; 0.154/0.815 used the dilation inertia 0.886.
  Both are replaced by the consistent transverse-Nhat value 0.153 (force AND inertia both transverse, mu=1.009).
