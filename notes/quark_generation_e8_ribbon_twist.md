# Quark sector: generation = ribbon twist, E_6/E_8 split, masses, charges -- consolidated
Consolidated 2026-10-20 from the dated thread (2026-09-03 -> 2026-09-22, 49 sections). The LATER closure
(2026-09-23/24) is in memory [[o2-e6-cft-tower]] + Paper XX and is MORE current than the sections here --
that supersedes this thread's "up-sector open" status. This file keeps the committed position, the open
items, the dead ends, and the geometric findings specific to this thread. The full pre-consolidation thread is in this file's git history.
Authoritative: Paper XX, Paper V (E_8 bridge), [[o2-e6-cft-tower]].

## CURRENT POSITION -- quark sector ESSENTIALLY CLOSED at current precision  [E unless marked]
- **E_6-NATIVE (up) / E_8-BRIDGE (down)** split (Paper XX). Paper V's whole-scale E_8 is SUPERSEDED.
  **Generation = ribbon twist** [N proposal, motivated by WZW T-matrix = framing; |Tw| = generation; mirror =
  twist reversal = isospin] -- a well-motivated proposal, not a derived identity.
- **Generation spacing is CFT-fixed:** m_u/m_c = e^{-2pi} (E_6 CFT tower, parameter-free, ~10%;
  P20:prop:up_ratio; n_u-n_c = 72(T_1-T_2)-2(7-8) = 8, x pi/4 = 2pi). Down: m = m_lepton * exp(n_q pi/9)
  (E_8 bridge, uniform ~1.2 RG running). Both are the GENERAL phase-unit form pi Q/(k h); the "master"
  exp(-2pi Q_gr T_g) is the LEPTON special case only (do NOT apply it to up Q_gr=3). [[o2-e6-cft-tower]]
- **Fractional charge** (static assignment) = colour SU(3)_1 Z_3 centre (triality): Y = triality/3 -> Q = I_3 +
  Y/2 = {2/3,-1/3}; leptons triality-0 -> integer (P20:rem:charge_cs; upgrades the P18 writhe conjecture).
  LIVE AVENUE [O] -- do NOT close: the CS-DYNAMICAL/edge route is unexplored and is the natural home for
  fractional charge as an edge/Hall phenomenon -- the "+1/3" may be the FQH edge charge nu=1/k (k=3 -> 1/3,2/3)
  rather than the static conformal weight; the condensate's CS-EOM / induced current / edge modes (and whether
  edge-current energy feeds the mass) are un-built (sec.41).
- **Isospin scale** M_dn/M_up: up = CROSSING network (z=+r0), down = MIDPOINT/distal network (z=0) of the SAME
  trefoil (P18:conj:isospin). It is TANGENT-ORIENTATION (in/out-of-plane exit), NOT a static energy difference
  (the Faddeev energy is z->-z symmetric). P18 out-of-plane fraction -> M_up/M_down = 5.29, x~1.2 running ->
  6.38 (P20:prop:isospin_scale = 0.189). [E]
- **Gen-1 flip Phi = m_d - m_u** = the QCD part of the neutron-proton mass difference (+2.5 MeV, lattice).
  Phi = alpha_em * Lam_formation ~ 1.7-2.3 MeV (jammed-proton/3 or constituent), no new coupling; magnitude +
  sign currently anchor-fixed [O]. The LINEAR Q*Phi (external-field) coupling is the live EM piece; the Q^2
  SELF-energy is ruled out (wrong sign, too small). [P20:rem:gen1_np]
- **Top = BARE / incomplete-formation** (not a tower rung): decays ~7x faster than it forms the trefoil; E_8
  full-formation 334 GeV, stops at v/sqrt2 = 173 -> deficit ~2x. The up triplet is INHOMOGENEOUS (u,c confined,
  t bare) -> no single tower fits u,c,t.
- **Absolute scales:** constituent = Lcond^baryon phi^6 e^{8pi} = 237 MeV; the confined u,c ANCHOR = the
  completion/localisation energy ~ proton-deficit/3 ~ 4.5-5 MeV (formation_balance_uc.py, ~10%). [E/O]
- **Residual diagnostic:** static = EXACT leading order; residuals = the dynamical layer (~alpha_s). The ~10%
  shape residual is the irreducible SHARED-JAM deviation -- the confined Q_H=3 object holds its shape only via
  shared lobes/crossings in the jam (never the isolated WZW ideal), while free Q_H=2 leptons do NOT carry it.
  (Residuals split ~40x by sector: static/EM <=0.5%; dynamical/quark >=20%.) [P20]
- **n_q^base = 6** via the CMB arithmetic (Lcond^baryon = T_CMB (pi^2/45)^{1/4}; m_e recovered to 0.2%).

## OPEN -- the 3 remaining Paper XX O's (ALL bottleneck on the same blocked computation)
All three wait on the density-feedback action / jammed Q_H=3 config (the resolution wall) -- reframed THIS
session as the PION-EMISSION TRANSITION STATE (existence now resolved, physical-units energy still open;
Paper XXIII, sibling note [[t22_t23_reconnection_barrier]]):
- **O1** = absolute anchor of the E_6 tower (completion energy ~4.5-5 MeV, semi-derived; needs the jammed config).
- **O2** = gen-1 field Phi (magnitude + sign from the action; the STATIC-ENERGY route is REFUTED -- z->-z symmetric).
- **O3** = M_dn/M_up tangent functional from the action (NOT the S_eff sin^4 weighting, which gives ~1).

## DEAD ENDS -- do NOT re-walk (each tried and closed)
- Quark mass as a Faddeev / geometric / phi^6 energy: DEAD -- the confined quark is saddle-less/algebraic;
  per-strand twist energy scales ~Tw^{1.5-2.8}, not the mass.
- m ~ |Tw|^4.2 as a WZW identity: EMERGENT numerical coincidence only; down = the E_8 route, no exponent meaning.
- Doublet sum-rule magnitude C ~ 13 (and the ~7 top-offset) as a DERIVED constant: all mechanistic routes
  exhausted (CS exp too big, vac-pol too small, solid-angle too small). "C ~ 4pi" is a CATEGORY ERROR (a mass
  ratio vs a bare action). Only +1/3 = SU(3) charge is principled. Do NOT pattern-match ~13 / ~7 to 4pi / phi^k
  / e^2 (all within the ~10% shape noise). [[o2-e6-cft-tower]] sec.3.
- O6 solid-angle "4pi jump": FALSIFIED (Q_H=2->3 director solid-angle grows 1.33, not 4pi).
- EM Q^2 self-energy as the isospin sign-flip: wrong sign + too small (the linear Q*Phi is the live one).
- Formation-energy sigma*R as the current-mass residual: FALSE on scale (sigma*R = the HADRON scale, ~278 MeV).
- Top as a tower anchor (the ~7/~13 "offset"): a mis-anchoring artifact (confined-vs-bare mismatch), DEAD.
- colour = generation: NO (colour = crossings/SU(3), generation = ribbon twist -- orthogonal quantum numbers).
- Density-feedback overlay for the residual: DEGENERATE with RG running (~0.84 at mu_f~1.2 GeV), not a handle.
- The z-asymmetry-energy angle for the Phi sign: DEAD (Faddeev energy is z->-z symmetric).

## SOLID GEOMETRIC LEDGER (specific to this thread)  [E]
- Calugareanu SL = Wr + Tw; WZW T-matrix = framing (standard CFT). Colour = crossings; isospin = Z_2 mirror.
- E_6 Coxeter exponents {1,4,5,7,8,11} mirror-pair to h=12 as the isospin doublets (d,u)=(5,7), (s,c)=(4,8),
  (b,t)=(1,11). E_6-native phase pi Q/(kh) = pi/4; ratio to the E_8-bridge pi/9 is 9/4 = 2.25 ~ the observed
  up/down generation-steepness 2.13.
- alpha_s(LUV) = C_F sin(pi/5)/(2 phi^{43/7}) ~ 0.0204 (Paper V/XVI), RG-run; perturbative alpha_s does NOT
  close the residuals -> they are non-perturbative formation/confinement.
