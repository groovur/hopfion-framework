# Paper XX O2: the gen-1 field Phi (isospin sign-flip) -- consolidated
Consolidated 2026-10-21 from the dated thread (2026-09-28). The full pre-consolidation thread
(sign-derivation hunt -> cable tests -> CS algebra -> parity no-go) is in this file's git history.
Authoritative: Paper XX (P20:prop:gen1_flip, P20:rem:gen1_sign, P20:rem:gen1_np, P20:rem:charge_cs),
Paper XVIII (P18:conj:isospin, P18:prop:twist_sinegordon). Sibling: [[quark_generation_e8_ribbon_twist]],
[[o3_isospin_residual]], memory [[o2-e6-cft-tower]].

O2 = the charge-linear field Phi that flips ONLY generation 1 (u<d, while c>s, t>b). This is the
GEN-1 ORDERING piece; the isospin SCALE (M_up/M_down=6.38, and the M_dn/M_up=0.189 residual) is the
separate O3 thread -- do not conflate.

## CURRENT POSITION  [E unless marked]
- **MECHANISM (gen1-only flip): [E] settled** (P20:prop:gen1_flip). dm = -Q*Phi; up(+2/3) shifts down,
  down(-1/3) shifts up, so dm_down-dm_up = +Phi > 0 (down heavier). Phi ~ few MeV, generation-INDEPENDENT
  -> ~50% of m_u at gen 1, negligible at GeV -> flips gen 1 only. Linear Q*Phi is the live EM piece; the
  Q^2 self-energy is ruled out (wrong sign, too small).
- **MAGNITUDE: [N] compositional, two DERIVED scales, no new parameter.** Phi = alpha_em * Lambda_jam
  (P20:rem:gen1_np): alpha_em^{-1}=360/phi^2=137.5 (icosahedral 2I/WZW) x Lambda_jam=sigma(3R0+R)/3=308.3 MeV
  (the jam per-quark = m_p^jam/3, the SAME scale anchoring O1). => Phi = 2.24 MeV = ~90% of observed
  m_d-m_u = 2.51 MeV. Residual ~10% = formation-scale/running ambiguity (jam 308 vs the ~344 that would
  saturate; no principled scale lands on 344 -> NOT number-matched). [O for the exact coupling, below].
- **SIGN: CLOSED [E] as ONE shared vacuum-chirality bit -- provably not an independent parameter and
  provably not derivable within the framework's chirality budget.** Chain (Phase 0 algebra, 2026-09-28):
  - Geometry gives only the z-asymmetry a signed field couples to (up-sites z=+r0, <z>=+0.87; down-sites
    z=0), NOT the sign. No parity-EVEN quantity can fix it (the isospin ordering is parity-ODD).
  - The -Q*Phi structure FALLS OUT of Chern-Simons [E]: formation = +1 writhe-injection = +1 CS flux quantum
    (the (2,3)-cable handedness); a charge Q in that flux gets a CS/Aharonov-Bohm energy ~ -Q*Phi,
    sign(Phi)=sign(injected flux)=sign(k). The parity-odd CS term is the SU(3)_1 edge sector already in the
    framework (P20:rem:charge_cs).
  - PARITY NO-GO on the absolute sign: SU(3)_{+1} and SU(3)_{-1} are EXACT mirror theories (equal action),
    so minimal-action cannot choose; the sign IS the vacuum-chirality input.
  - LOCK: isospin sign = sign(k) = sign(CS level) = topological-spin phase e^{+2pi i/3} = chiral-edge
    direction = fractional-charge sign (Y=t/3) = matter (Q_H>0). ONE signed datum, shared with charge/matter
    -- NOT a free bit. So the sector takes LESS input than the SM (one shared chirality bit vs a per-doublet
    Yukawa carrying sign AND magnitude). Committed statement: "sign = single isospin input" (P20:rem:gen1_sign).
- **isospin = twist-sign; generation = |Tw|** [N, geometrically correct] (maps to P18:prop:twist_sinegordon
  kink/antikink). The kink/antikink degeneracy is lifted ONLY by charge/parity, never by the elastic energy
  (see Dead ends) -- consistent with P18:conj:isospin ("isospin-symmetric without a field; the field selects").

## OPEN  [O]
- **The action-level COUPLING derivation** (the one genuine open piece): show the density-feedback action
  WITH the Paper XIII EM sector (photon = Q=4,J=1 composite) PRODUCES the charge-linear z-level coupling at
  strength alpha_em*Lambda -- i.e. DERIVE the coupling, not motivate it. Would fix the ~10% magnitude residual.
  Multi-paper, not attempted. (The absolute SIGN is NOT open -- it is the parity input, closed above.)
- **LEAD [O, speculative, unverified]:** the one chirality bit may not be independent of WEAK PARITY -- if the
  trefoil handedness is fixed by the same choice as left-handed doublets, m_d>m_u becomes a CONSEQUENCE of
  parity's direction, collapsing several SM sign-inputs into one Z_2. The framework does not currently connect
  handedness<->parity. Future work; do NOT overclaim in the papers.

## DEAD ENDS -- do NOT re-walk (each tried and closed)
- **Elastic writhe-twist splitting of kink/antikink: RULED OUT** (`cable_twist_chiral.py`). E=K*J4 is
  parity-invariant -> kink(q=+1)/antikink(q=-1) EXACTLY degenerate (split ~1e-16) even on a chiral cable;
  parity E(+tau,+q)=E(-tau,-q) to machine zero. The split is NOT elastic -- it needs charge/parity (CS).
- **The spiral CS/Hall SIMULATION (Phases 1-3 build): SKIP.** The CS algebra + parity no-go already close the
  sign (one shared, non-derivable bit); the sim could only reconfirm the lock. Not load-bearing.
- **Config-energy (curvature/bending) as the action-level magnitude:** goes the WRONG way (integrated bending
  0.44, inverted).
- **Semi-Dirac dispersion as the instrument:** WRONG tool (claude-hopfion sec.10) -- it bounds FLUCTUATIONS,
  not the coherent-configuration mass energy. Do not chase it.
- **T_z = -0.52 "definite sign" (first pass):** a biased distal-only sample; over all z=0 sites <T_z>~0.
- **Generation twist-sign as the isospin chirality** (`e8_handedness.py`): NO -- the generation twist sign is
  the mass hierarchy (gen1<->gen2 are twist-mirrors at the SAME isospin); isospin is the separate CS/writhe Z_2.
