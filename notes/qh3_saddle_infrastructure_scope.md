# Jammed Q_H=3 saddle: the tube-adapted solver -- consolidated
Consolidated 2026-10-21 from the scope+build thread (2026-09-27/28). The full pre-consolidation
thread (the pessimistic N~320 scoping, the C* escape check, the build phases) is in this file's git
history. Authoritative: Paper XX (P20:rem:feedback_saturation), Paper I (P1:thm:vacuum iii), scripts in
src_paper20 (tube_curvilinear/trefoil/relax, tube_saddle_search, qh3_feedback_saddle, bishop_frame_v2).
Heavy overlap with memory [[o2-feedback-saddle-solver]] (its FILE is current; the MEMORY.md INDEX line
still says "route abandoned" -> stale, fix to "revisited, gated on the tube-adapted build"). Siblings:
[[o1_algebraic_anchor]], [[o2_gen1_phi_derivation]], [[o3_isospin_residual]], [[o2-e6-cft-tower]].

The blocked Paper XX problems (O1 anchor, O2 gen-1 Phi, O3 tangent functional) and the Paper XXIII
physical-units saddle energy all need the converged jammed/self-consistent Q_H=3 saddle (n, tangent,
energy). The 3D Cartesian route (qh3_feedback_saddle.py) is RESOLUTION-WALLED (thin trefoil tube, core
~1/C*~0.40 = only ~2-6 pts across; uniform grid needs N~320 and J4 still drifts). This note is the FIX.

## CURRENT POSITION  [E unless marked]
- **The tube-adapted curvilinear solver is BUILT and VALIDATED through Phase 4** (`tube_curvilinear.py`,
  `tube_trefoil.py`, `tube_relax.py`). KEY enabler: in a BISHOP frame the tube metric is DIAGONAL
  (g=diag(h_s^2,1,rho^2), h_s=1-rho(k1 cos psi + k2 sin psi), no frame-twist cross term), so the Cartesian
  Faddeev energy carries over verbatim with scaled derivatives + the h_s*rho weight; n kept in the LAB
  frame so s4 and the Hopf 2-form are unchanged.
  - Phase 1 (straight tube) + Phase 2 (circular/unknot) + Phase 3 (trefoil + 3 crossings): all PASSED,
    each gated against an independent Cartesian engine on the same analytic field (2nd-order convergence).
  - **The crossings turned out to be a NON-ISSUE** (the feared hard part): the self-overlap is handled by a
    partition-of-unity blend (W_s = rho_s^-2/sum rho_i^-2); only **0.94% of K and 0.04% of J4** sit in the
    crossings (the Faddeev term lives in the smooth single-strand tube wall). So **Cartesian crossing
    patches are NOT worth building** -- the blend suffices.
  - **DOF-efficient**: curvilinear ~1M DOF is better-converged than Cartesian ~14M pts (~260x fewer DOF).
    Cost ~16 min/beta at the real 1.34M grid (420,40,80); a 4-beta scan ~1.2 hr -- **LOCAL-tractable**
    (rented HW only for a resolution push / wider scans). NOT the "weeks, moderate risk" of the original scope.
- **C* is THIN; the "fat tube -> cheap, build unnecessary" escape is CLOSED** (`qh3_feedback_saddle.py`
  fb_saddle_scan data). The relaxed FEEDBACK saddle's effective tube radius is ~0.36-0.37 at EVERY
  beta in {0..0.9} (0.90-0.93x the construction 0.399): the jam THINS the tube slightly, never fattens it
  (feedback drives V->isotropy, V:2.70->~1.1, but does not spread the poloidal profile). So the thin
  tube-adapted representation is genuinely required.
- **(a) Feedback-regime split: VALIDATED [E]** (`tube_q2_compare.py`; P20:rem:feedback_saturation). Each
  sector at its OWN self-consistent beta (V=phi, sopt=1): the TRUE two-tube/extended lepton has V_max=2.215,
  only ~13% saturated -> feedback RESPONSIVE (active stabilizer); the trefoil quark has V_max=1.907, ~93%
  saturated -> feedback PINNED at 1/beta (self-saturated, ineffective). The distinction is SPREAD (low g2,
  responsive) vs SHARP-KNOT (high g2, saturated) -- NOT tube-count (the tube-count label is itself open,
  claude-hopfion sec.8; the P20 remark says "extended, low-curvature torus", label-neutral). This is an
  ENERGETIC mechanism COMPLEMENTARY to Paper I's CONFORMAL single-tube instability, not redundant.
- **(b) Quark-saddle STABILITY: rests on Paper I, numerics inconclusive.** P1:thm:vacuum(iii) already
  establishes single-tube instability (Q=1 "not a stable ground state ... decays to Q=2", conformal
  argument), so the single-KNOTTED-tube trefoil inheriting instability -> confinement is largely
  PRE-ESTABLISHED; (a) supplies the energetic why (saturated feedback = no gradient-responsive restoring
  force). The direct numerical confirmation is INCONCLUSIVE (see Dead ends) and is only quantification of an
  already-established fact -- not worth chasing. The old "no self-consistent isolated quark" framing stays
  RETRACTED: a self-consistent saddle DOES exist (V_max>phi); only its stability was ever the question.

## OPEN  [O]
- **The Phase 4 physics relaxation RUN** (`tube_relax.py`; machinery validated, physics not run). On the
  RESOLVED grid feedback pushes sopt away from 1, so self-consistency must be reached by RELAXING n (not by
  beta alone); the empirical question is whether descent passes a metastable min-score PLATEAU before the
  saddle collapses (J4->0). Needs schedule tuning (the K-rise phase-2 trigger fired early); beta and the
  V/sopt TARGETS may be knot-specific. ~1.2 hr local for a 4-beta scan. THIS delivers the physical-units
  jammed-saddle ENERGY -- the common remaining blocker named in Papers XX (O1 anchor) and XXIII.
- J4 is still resolution-MARGINAL at the trefoil (~5.7 pts/tube at N~160, J4 drifting); rented HW must buy
  the DOF-EFFICIENT tube route (not a brute big-N run, which stays resolution-limited).

## RELATION to the O-problems (so this route is not mis-ranked as THE bottleneck)
O2 (sign CLOSED as a parity bit, magnitude compositional -- [[o2_gen1_phi_derivation]]) and O3 (residual
~closed to ~2.5% via tangent/string geometry -- [[o3_isospin_residual]]) were advanced ALGEBRAICALLY, and
Paper XXIII resolved saddle EXISTENCE via the reaction-coordinate transition state. So this direct
jammed-saddle route is NO LONGER the bottleneck for O2/O3; its remaining value is the converged jammed-saddle
GEOMETRY + physical-units ENERGY (O1 anchor / the XXIII common blocker).

## DEAD ENDS -- do NOT re-walk
- Brute-force uniform N~320 (~33M pts, days/scan) with marginal J4 convergence: superseded by the
  DOF-efficient tube-adapted solver (~1M DOF, local-tractable).
- Solid-angle (Berg-Luscher) J4 and high-order/spectral FD: WORSE / no help -- the field is genuinely
  UNDER-RESOLVED (few pts across the thin tube); no LOCAL estimator recovers continuum J4 from too few pts.
- "Jammed tube FATTENS -> resolvable at N~150 -> build unnecessary": CLOSED -- the jam thins, never fattens.
- UNKNOT proxy for the lepton/quark split: MISLEADING -- a single-tube unknot reads ~95% saturated
  (quark-like) and wrongly suggested "topology-blind"; the TRUE two-tube/extended lepton (13% sat) revives
  the split. Build the real geometry, not a proxy.
- |grad E|^2 saddle-search (`tube_saddle_search.py`): ILL-CONDITIONED -- minimising |grad E|^2 squares the
  conditioning of a brutally stiff landscape (lam_top~1.4e5); it stalls, the reported lam_min is far from any
  critical point (even FLIPPED SIGN) and is NOT a stability statement. INCONCLUSIVE, not evidence of
  stability. If ever revisited, use a FIXED-SCALE relaxation (descend E holding J4 or r_bar fixed -> removes
  the marginal scale-collapse mode, well-conditioned), NOT |grad E|^2 minimisation. (NB E=K*J4 is exactly
  scale-invariant, so descent collapses the size for ANY Q -- "it collapses" is not the quark-specific fact.)
