# Fabric / dark sector / baryogenesis -- consolidated position
Consolidated 2026-10-20 from the full dated log (2026-08-30 -> 2026-10-16, ~90 entries). The
route -> verdict -> correction chain is collapsed into CURRENT POSITION / LIVE LEADS / DEAD ENDS.
The full pre-consolidation thread (3073 lines) is in this file's git history.
AUTHORITATIVE cross-refs: `claude-hopfion.md` sec.9 (standing CDM status), Papers VII / XXI / XXII / XXIII,
and memory [[dark-hopfion-cdm-lead]], [[paper23-eta-betastar]], [[writhe-cp-audit]].
(This is the research-log skill's running log: APPEND new dated entries below the sections; next tag after (mmmmm).)

## CURRENT POSITION  [E unless marked]
**Two dark phenomena, two epochs, one condensate** -- two MODES of the one fabric, not two forces:

- **LATE (z~0-few) galactic DM = the director-strain / rotating-halo** (Frank elastic of n_hat): flat curves,
  RAR, a0~cH0/2pi, baryon-tracking. The gravitating mass is the rotating director's kinetic (comoving-momentum)
  term = Paper VII's polaron (P7:rem:active_mass). Derived; the a0 coefficient is cutoff-set [O].

- **EARLY (recombination) + CLUSTER CDM = the D-type dark Hopfion** (dicyclic 2D; sterile Dirac sector,
  Papers XXI/XXII) -- the CANDIDATE for Omega_DM~0.26.
  **Recombination budget STATUS.** Two framings, not in conflict: (a) Paper XXII (P22:sec:twoepoch) COMMITS the
  placement -- the D-type relic IS the missing recombination-CDM ingredient (the two-epoch picture); (b) Paper XXI
  hedges that the budget Omega_DM~0.26 "remains an input" (XXI l.460), and claude-hopfion sec.9 keeps the honest
  OPTION-3 label. Reconciled: the papers PLACE the D-type as the recombination CDM but do NOT yet DERIVE the
  budget -- the open piece is the D-type's EXISTENCE/realization, not the identification. The director strain is
  radiation-like/LATE at recombination (ordering epoch CLOSED: T_ord~Lcond~T_CMB, orders only at z~few), so it is
  NOT the early component. The D-type route-B leads: existence ALLOWED-not-FORCED, realization UNforced (index
  probe negative), numerical existence wall-gated, target knot = prism / D_n-graph-link (off the T(2,Q_H) ladder).
  Until existence is pinned, the budget is placed-not-derived (= option 3 in that precise sense). [O]

- **D-type sector** (Paper XXI): sterile, DIRAC (complex odd-rank spinor), stable by SO(10) spinor
  MATTER-PARITY (= the vector simple-current monodromy of SO(2r)_1; dynamical, not imposed). FORCED prediction:
  **no E_7/2O matter** (48 does not divide 120).

- **Baryogenesis** (Paper XXII): chiral reconnection at a **FIRST-ORDER confinement transition** -- first-order
  is DERIVED WITHIN A WINDOW (Z3 Polyakov-loop Weiss potential; semi-Dirac T^3 cubic Bernoulli; b3/b4~0.17;
  T_c~2 Lcond~T_QCD) -- at huge beta_eff it OVER-saturates to a crossover (entry (hh)), so the first-order
  region is an intermediate beta_*rho window.
  All 3 Sakharov conditions mapped (B-violation = the 2+2->3+1 reconnection with automatic shutoff in the
  confined phase; out-of-equilibrium = the first-order wall; C/CP = delta_CP + chiral writhe -- but see CP caveat).
  Co-genesis of baryon + dark asymmetries, ratio r = c_dark/c_baryon = 5/6 (2D_3); m_dark ~ 4-11 GeV (consistency).

- **eta MAGNITUDE = the one underived number.** BUDGET STRUCTURE (P22, l.314-345): reconnection baryogenesis is
  EFFICIENT -- maximal factors OVERPRODUCE eta by ~1e4-1e5 -- so eta's problem is a SUPPRESSION, not a smallness.
  The suppression is supplied by the ANISOTROPY, NOT by density feedback directly: the Q_H=3 baryon is the HEAVY
  BAND of the semi-Dirac dispersion and carries the directional factor S_eff = sin^4(theta)/[phi^6(1+beta_*rho)]
  (Paper VII Axiom A2); the light-band channels (elastic, Q_H=1 nu byproduct) do not. The 2+2->3+1 makes exactly
  ONE heavy-band object, so the amplitude carries one S_eff and eta (rate ~|amp|^2) carries S_eff^2: p=2 (P21).
  ANATOMY of the ~1e4-1e5 knockdown at p=2: a FIXED physical part phi^12~322 (~2.5 dex; the WZW/Bogomolny power,
  frame-robust) x a TUNABLE environment part (1+beta_*rho)^2~256 (~2.4 dex at beta_*rho~15) -- NOT phi^12 alone.
  beta_*rho is the SAME density-feedback variable that drives the first-order transition (one variable, two jobs)
  and is a chameleon ENVIRONMENT value (NOT the isolated knot ~0.5): it runs from phi (vacuum) up to ~1e6 (Solar),
  large/saturated at the QCD epoch, bounded to an INTERMEDIATE window (deep saturation softens Z3 away ->
  crossover). The first-order window [2,1000] brackets eta_obs at beta_*rho~15. Consistent and bracketed, NOT
  derived (the window location needs the relaxed-saddle E_fb in physical units). [[paper23-eta-betastar]]. [O]

- **CP-source status** (2026-10-20): the chiral writhe is a BARYON/ANTIBARYON LABEL only (no rate asymmetry by
  itself); CP must come from delta_CP, and whether the strong reconnection sees it as Jarlskog-suppressed
  (mass-matrix, J~3e-5) or O(1) (2I-vacuum WZW phase, [I]) is UNRESOLVED. P22 currently ASSERTS CP via delta_CP +
  chiral writhe; the explicit Jarlskog caveat was REMOVED from P22:sec:open (2026-10-20, user) pending further
  verification -- so do NOT re-add or strengthen a P22 caveat without the user. The open question now lives only
  in [[writhe-cp-audit]] / notes/writhe_cp_audit.md. [O]

- **Paper XXIII**: the Q_H=3 trefoil EXISTS as the index-1 **pion-emission TRANSITION STATE** (existence_saddle.py,
  converged N=128-192, lambda*=0.40, dQ_H->+1). Closes the "does a saddle exist / why gradient flow fails" layer
  of P15:OP1 / P18:OP6 / P21:OP1; the physical-UNITS saddle energy is the remaining common blocker. The trefoil is
  the OPTIMAL Q_H=3 shape, never isolated -- always forming/decaying via pion emission/absorption. Details + the
  pion twist-energy decomposition in [[t22_t23_reconnection_barrier]].

- **Bell geometry-gating**: the n_hat-mediated dark interaction is a confining LOG that would overclose
  cosmologically UNLESS geometry-gated (Bell, Papers VIII/IX: coherent/planar = active in galaxies, isotropic =
  washed out in cosmology). Resolves the overclosure dilemma; a shared falsifiable signature. Conditional [O].

- **Cluster mass (~28x lensing; ~5.6x beyond the baryon-tracking RAR)**: the D-type relic = merger-INDEPENDENT
  collisionless BULK [O, conditional on the D-type existing -- option 3]; the disclination network =
  merger-DEPENDENT modulation (the falsifiable signature). Discriminator M_excess(t) = 4/(1 + t/tau_coarsen)
  (MOND: none; LCDM: tracks the halo). The baryon-tracking strain SCREENS clusters (wrong sign) --
  [[single_galaxy_winding_analysis]].

## LIVE LEADS (genuinely open)
- D-type dark Hopfion REALIZATION / numerical existence (wall-gated; target knot = prism/D_n-graph-link). The
  recombination Omega_DM derivation hinges on this.
- eta magnitude: the beta_*rho window location (needs the relaxed-saddle E_fb in physical units) AND the CP
  source (Jarlskog vs vacuum phase, [[writhe-cp-audit]]).
- Galactic-overlap / exact RAR: the n_hat-SIDM galaxy/cluster split is robust in DIRECTION (log/vortex sigma(v),
  coupling window C~60-4000 eV), exact coefficient open; a0 cutoff-set.
- Within-halo energetics: Debye screening makes the log extensive (~N, not N^2); scaling checked, not derived.

## DEAD ENDS -- do NOT re-walk (each was tried and closed)
- **Route 1** (fabric bulk = CDM): no sub-component is 1/a^3 at recombination (Gate 1 EoS). FAILS.
- **Route 1'** (geometric CDM at the dispersion level): mass gate FAILS.
- **Route 2** (modified gravity, NO CDM -- the original "CMB peaks as the coherence transition" hypothesis):
  Gates 0/1/2; no-CDM CMB is GROSSLY EXCLUDED by the 3rd peak. Option 3 confirmed from the gravity side.
- Baryon-seeded topological amplification (turbulence engine is LATE); ADM m_dark~5 GeV via a dihedral byproduct
  (byproduct NOT forced; dilute AND saturated both fail).
- beta_* = phi^6 pattern-match for eta: rejected. 1D/torus beta_*rho reductions (0.54): INVALID for the trefoil
  (single-tube lower bound only). n_hat / solid-angle charge for eta: ruled out.
- Static-ansatz Q_H=3 saddle search: INCONCLUSIVE (ansatz dichotomy = the resolution wall) -> resolved instead
  by the reaction-coordinate transition state.
- Rescuing the DIRECTOR sector for recombination CDM (a 2nd non-DE-welded director scale + Bell-coherent
  transient order): CLOSED -- Part A BLOCKED (orientation UV cutoff = m_xi~H0 ∝ sqrt(Lambda_obs), structural),
  Part B killed on ENERGY (>=4.5x short) + BEHAVIOR (in-phase loading, not driving); Bell phase-lock fixes only
  coherence and decides nothing behind those. [[nondeweld_director_scale_program]], [[elastic_cmb_program]].
  Recombination CDM is placed instead in the D-type DARK sector (not the director sector).
- O2 Phi-sign via formation chirality: RETRACTED (compared trefoil vs anti-trefoil = a PARITY pair, not up/down).
- Top ~2x deficit via formation/decay timescale: dead end (a ratio of two independent scales).
- mu_B-dependent freeze-out / QCD critical-point prediction (RHIC-BES/FAIR/NICA): NO -- the framework has no
  mu_B dependence and its first-order mechanism anti-predicts the high-mu_B critical point; cosmology sits at mu_B~0.

## KEY THREAD FINDINGS (foundational, keep)
- Ordering epoch CLOSED (ordering_epoch.py): T_ord ~ Lam_cond ~ T_CMB(today) ~ 1e-4-1e-3 eV, ~200-2600x below
  T_rec~0.26 eV. Medium DISORDERED at recombination; orders at z~O(1)-few. Director-strain DM is LATE-time
  galactic only. Cutoff-independent (set by Lam_cond from T_CMB).
- Phase 0 (fabric under expansion): framework fixes the stretch via rho_CMB=10 Lam_cond^4 => Lam_cond~1/a,
  xi_cond~a, rho_cond~1/a^4. 2I PRESERVED under isotropic stretch (scale grows, symmetry intact).
- Gate 1 EoS (gate1_eos.py): thermal condensate ~1/a^4 (radiation); frozen vacuum ~const (DE); disordered
  director stress ~1/a^4 (radiation); galactic disclination strain ~1/a^3 (matter) but LATE.
- Fallback = OPTION 3: recombination Omega_DM is a genuine input the framework does not yet derive
  (the D-type dark Hopfion is the open candidate to close it).
