# Director-strain DM: single-galaxy halo + cluster defect-network -- consolidated
Consolidated 2026-10-20 from the dated thread (2026-08-31 -> 2026-09-02). The full pre-consolidation thread is in this file's git history. The committed
version of all of this is `claude-hopfion.md` sec.4 + Paper VII (P7:rem:polaron, P7:rem:cdm_ontology,
P7:rem:defect_network, P7:rem:active_mass). The LATER galactic synthesis (rotating-halo profile, lensing/
dynamics slip, n_hat-SIDM galaxy/cluster split) is in [[fabric_cmb_hypothesis_and_plan]] (Oct-11 entries).

## CURRENT POSITION  [E unless marked]
- **DM = director strain** (Frank elastic of n_hat). The gravitating/dynamical mass is the **polaron effective
  mass** m_eff = (chi/3) integral |grad n_hat|^2 -- POSITIVE by construction, so the K_splay<0 sign paradox
  never enters; |grad n_hat|^2 ~ 1/r^2 -> M_enc ~ r -> flat curves (P7:rem:polaron). Coldness is dynamical:
  c_dir^2 = K/chi -> 0.
- **GALAXIES / DWARFS / PLANETS = SUCCESS.** Density-feedback is ONE law, right direction across ~30 dex
  (solar-system no-DM, dwarf max-DM, RAR, cored profiles -- NOT the inverse of observed). The DOMINANT channel
  is baryon-tracking RAR; screening (S_eff denominator) is secondary -- it turns DM OFF in dense cores
  (planets, cluster cores). A genuine particle-free galaxy-scale account.
- **vs MOND**: the framework is a physical FIELD (inertia = polaron mass; topology = disclinations from
  K_splay<0; decoupling = relic/fossil strain; self-interaction; state-dependent response), NOT a force law. It
  coincides with MOND only in the deep-a0 baryon-tracking regime, so the baryon-tracking channels inherit MOND's
  deficits.
- **CLUSTERS (~5.6x total-mass deficit) = the shared MOND cluster problem on the baryon-tracking channel.**
  Density-feedback SCREENS clusters (wrong sign; S_eff = sin^4/[phi^6(1+beta*rho)] carries the sin^4 anisotropy
  and high rho switches it OFF -- claude-hopfion sec.4), and the wake does NOT accumulate (c_dir->0). Collective
  baryon-sourced strain also SCREENS -- but this was computed with ISOTROPIC sources + the AVAILABLE splay/bend
  anisotropy only (orientation worsens it; reversal would need chi_bend/chi_splay ~ 300, unreachable with
  current numerics). CAVEAT [O]: enhancement can come ONLY from ORIENTATION, and the FULL director (chi)
  anisotropy needs the framework's 2nd rotational generator, which is NOT confirmed -- so the collective-strain
  screening is SUGGESTIVE, not definitive; that chi anisotropy is the one lever that could flip it to enhancement.
  The committed cluster FIX is NOT a baryon-tracking channel but the dark/topological sector, in TWO pieces
  (reconciled in [[fabric_cmb_hypothesis_and_plan]], 2026-10-13, user-approved; conditional on the D-type
  existing -- option 3 open): (i) the **D-type dark-Hopfion relic** = the merger-INDEPENDENT collisionless BULK;
  (ii) the **MOND-impossible topologically-trapped disclination network** (this note's channel) = the
  merger-DEPENDENT modulation (the falsifiable signature). The network is a Kibble-Zurek fossil frozen by
  turbulent merging: topological (persistent as c_dir->0), gravitating (Frank energy = mass), NOT baryon-tracking,
  scaling with ASSEMBLY HISTORY (P7:rem:defect_network). NB baselines: ~5.6x is the shortfall BEYOND the
  baryon-tracking RAR (~5x stellar); the full cluster LENSING is ~28x -- different baselines, not a contradiction.
  **CONDITIONAL RECOVERY [O]:** in the correct INERTIAL dynamics the KZ tangle freezes at c = xi_net/xi_turb ~ 1
  (recovers ~4.6x) but only TRANSIENTLY -- it coarsens away at rate ~c_dir^{1.5-2}; there is NO true plateau
  (resolution-robust to 96^3). Survival over a cluster age needs c_dir << xi_turb/t_cl ~ 50 km/s -- which is the
  SAME coldness the sector already requires for the DM to cluster at all. So recovery holds IFF c_dir is below
  that threshold, and c_dir is a CUTOFF-SET magnitude the framework does NOT derive. Conditional, not settled.
- **THREE SPEEDS -- do NOT conflate**: (i) signal c_dir = sqrt(K/chi) -> 0; (ii) healing/ANNIHILATION rate
  (a mobility: line tension vs rotational viscosity + inertia -- THIS sets network survival, not the signal
  speed); (iii) magnitude/Bell mode c_s = c/phi (fast, smooth, global). Topological protection: the fast smooth
  Bell reconfiguration heals smooth strain but CANNOT annihilate a disclination.
- **FALSIFIABLE DISCRIMINATOR [E]**: because the network coarsens slowly, recently-DISTURBED/merged clusters ->
  denser (freshly re-quenched) network -> MORE mass excess; RELAXED old clusters -> coarsened -> LESS. MOND:
  no difference; LambdaCDM: excess tracks the virialized halo, not the merger state. Framework-distinct.

## OPEN  [O]
- The actual value of c_dir (cutoff-set, not derived) -- the cluster recovery is conditional on c_dir < ~50 km/s.
- The c_dir->0 advection-only annihilation scaling is NOT textbook self-moving-defect scaling -> a real
  defect-network coarsening question (the magnitude: defect density x Frank energy =? the ~2-3x deficit, UNCOMPUTED).
- The FULL director (chi) anisotropy as a possible collective-strain screening-reversal lever: needs the
  framework's 2nd rotational generator (UNCONFIRMED) -- the collective-strain screening is suggestive, not definitive.
- Recombination CDM budget = an INPUT (option 3) -- separate thread, [[fabric_cmb_hypothesis_and_plan]].

## DEAD ENDS -- do NOT re-walk
- Overdamped relaxation (c = 2.77) and 2D (c ~ 2): WRONG dynamics / ARTIFACTS. The sector is INERTIAL
  (chi d^2_t n_hat = K grad^2 n_hat), not overdamped/diffusive.
- "c ~ 1 recovers 4.6x" as a SETTLED result: RETRACTED (it assumed c~1; the sim shows no true freeze -- the
  conditional-recovery verdict supersedes both this and the c=2.77 "fails").
- Cluster recovery via the baryon-tracking levers (density-feedback SCREENS, wake does not accumulate, collective
  strain SCREENS for the available anisotropy): they inherit MOND's deficit -- the committed cluster fix is the
  TOPOLOGICAL disclination network, not a baryon-tracking channel. NOTE: this is NOT fully closed -- the full chi
  anisotropy (2nd generator, unconfirmed) is the one un-tested screening-reversal lever (see Open), so it is
  suggestive, not definitive. (The isotropized-INTERACTION reading is a separate matter: resolving the anisotropy
  in the n_hat-mediated dark interaction gives a log/vortex sigma(v) and the galaxy/cluster SIDM split --
  [[fabric_cmb_hypothesis_and_plan]] -- which is about collisionality, not the mass-budget screening here.)
- "Minimal relaxation is a hack": NO -- imposing the physical M~r (analytic hedgehog) config is CORRECT; a local
  solver can only distort the global-held configuration. The screening results from those imposed configs are robust.
- Edge/second-generator term stabilises M~r LOCALLY: NO -- stabilisation is GLOBAL (the edge term does not do it locally).
