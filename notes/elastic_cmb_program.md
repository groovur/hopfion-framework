# Elastic mechanism at recombination vs the CMB -- consolidated
Consolidated 2026-10-20 from the dated program (2026-08-31). The full pre-consolidation thread is in this file's git history. Committed outcome lives in
`claude-hopfion.md` sec.9 (CDM standing status) + [[fabric_cmb_hypothesis_and_plan]]; the cluster/halo physics
is in [[single_galaxy_winding_analysis]] + Paper VII. This file keeps the elastic-CMB-program-specific results.

## CENTRAL QUESTION
Can the framework's elastic (director-strain) mechanism, extended to recombination, supply the CDM the CMB
needs -- or does it replace CDM and change the peaks? Decided by a cheap magnitude gate (Phase 0) before any
Boltzmann run.

## CURRENT POSITION  [E unless marked]
- **PHASE 0 GATE: FAILED (structurally).** Strain energy is bounded u = (1/2)K|grad n|^2 <= rho_cond
  (K ~ Lam_cond^2, |grad n|_max ~ 1/xi_cond = Lam_cond -> u_max ~ Lam_cond^4 ~ rho_cond). At z_rec=1100
  rho_cond ~ rho_gamma ~ rho_b (radiation-like, Gate 1), so the strain ceiling ~ 1.2 rho_b, while CDM needs
  Omega_cdm/Omega_b = 5.4 rho_b -> even the absolute (S=1) ceiling is **>=4.5x SHORT**. The strain channel does
  NOT supply the recombination CDM budget. => OPTION 3 (the D-type dark Hopfion is the candidate, not the
  strain; [[fabric_cmb_hypothesis_and_plan]]).
- **It also fails on BEHAVIOR, not only magnitude:** the strain tracks/comoves with baryons -> oscillates IN
  PHASE with them (adds to baryon LOADING, not the non-oscillating CDM driving the 3rd peak needs); and
  near-critical fluctuations are incoherent -> a featureless hump unless globally phase-locked (Bell, sec.7).
  Wrong behaviour for the gap regardless of magnitude.
- **The medium is perpetually NEAR-CRITICAL** (T/Lam_cond ~ 2 at ALL epochs, since Lam_cond = 0.506 T_CMB
  tracks T). So transient/pretransitional order IS live at recombination, but long-range ordering is
  HUBBLE-gated (m_xi ~ H0 -> z~0): director-strain DM is LATE-time galactic. (The gap survives on ENERGY, not
  temperature.)
- **Falsifiable prediction (no-CDM CMB) = the THIRD PEAK.** Followed up as Gate 2 in
  [[fabric_cmb_hypothesis_and_plan]]: the no-CDM CMB is GROSSLY EXCLUDED by the 3rd peak -> the
  elastic-REPLACES-CDM hypothesis is refuted at the CMB.
- **Bullet Cluster** (independent of the CMB): LOCAL per-source strain (not collective) naturally gives the
  lensing/gas OFFSET + collisionlessness -- a genuine framework strength. BUT the Phase-2b amplitude optimism
  ("~25x headroom, ~23% efficiency closes the ~5.7x gap") was SUPERSEDED by the Phase-2c/A1 run (solver built
  AND run): collective baryon-sourced strain SCREENS (goes the WRONG way) for the isotropic + available
  (splay/bend) anisotropy, with the chi-anisotropy caveat (the full chi anisotropy / 2nd generator is the one
  untested reversal lever). So the cluster AMPLITUDE does NOT close via collective strain; the committed cluster
  answer is the TOPOLOGICAL disclination network (+ the D-type relic, conditional on it existing), NOT collective
  strain -- [[single_galaxy_winding_analysis]], [[fabric_cmb_hypothesis_and_plan]].

## OPEN  [O]
- The cluster AMPLITUDE (~5.7x gap): the committed answer is the topological disclination network (+ D-type
  relic), conditional on the dark sector existing -- [[single_galaxy_winding_analysis]],
  [[fabric_cmb_hypothesis_and_plan]]. The one untested collective-strain reversal lever is the full chi
  anisotropy (2nd generator, unconfirmed).
- The recombination CDM budget itself -> option 3 / the D-type lead ([[fabric_cmb_hypothesis_and_plan]]).

## DEAD ENDS -- do NOT re-walk
- Elastic strain supplying the recombination CDM budget: FAILED -- >=4.5x short, STRUCTURAL (strain <= rho_cond
  ~ rho_b, radiation-like). Full framework Boltzmann (Phases A/C/E) NOT warranted for a channel that misses the
  magnitude gate by ~5x.
- Oscillatory / transient strain rescuing the 3rd peak: NO -- in-phase with baryons (loading, not driving) and
  incoherent (featureless).
- "The medium is ~2000x too hot at recombination": WRONG -- it used Lam_cond TODAY; Lam_cond tracks T, so the
  ratio is ~2 at all epochs (near-critical).
- M~r halo as a MINIMUM of positive Frank energy: NO -- resolved by the POLARON picture (the gravitating mass
  is the comoving-momentum kinetic term; sign paradox dissolved; [[single_galaxy_winding_analysis]], P7:rem:polaron).
- Dimensionless eta for the halo amplitude: ILL-POSED (needs a calibrated mass profile).
