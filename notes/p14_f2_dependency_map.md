# Paper XIV profile-correction (f2) dependency map -- 2026-10-24

Purpose: every location that depends on Paper XIV's f2 Sturm-Liouville result, so the repair
(see `two_tube_relaxation_plan.md`, PAPER XIV CHECK + AUDIT) is complete per CLAUDE.md s2.
Produced by an exploration subagent; line numbers as of 2026-10-24, unverified individually.

## main_paper14.tex
- Abstract/keywords: l.77-81 (BVP, Jacobi, thm:jacobi), l.92-93 (0.015% -> 0.012%), l.100 (keywords).
- Introduction: l.148-150 (sixth stage, 0.012%), l.163, l.166.
- Toroidal geometry: l.205 eq:laplacian_split (wrong chi term), l.251, l.256 (chi-independent), l.312.
- Profile BVP: l.367 (-0.37% volume, independent of f2), l.384-421 (sec:profile_bvp, thm:jacobi, eq:bvp,
  eq:source), l.467 eq:el_correction, l.484 eq:source_derived, l.500-513 (exponents 3.97, -2.97, -1.43),
  l.523, l.532 rem:numerical_solution, l.552-580 (f2 table, peak 0.212, sign change 2.5, asymptotics),
  l.587-593.
- Residuals/Yukawa: l.830-833 (0.015% -> 0.012%).
- sec:second_order l.1475-1678: l.1485/1498/1502/1509/1513 (cos 2chi), lem:first_order_vanish l.1491,
  rem:curvature_flattening l.1521-1523, l.1532-1539, thm:second_order l.1548-1598 (0.227164, -0.022%,
  1.8%), cor:yukawa_second l.1598-1631 (table 3.4324/3.4325, 0.015%/0.012%), rem:analytical_structure
  l.1634-1641, l.1676-1678.
- Summary: l.1705, l.1708, l.1712, l.1752-1760.
- NOT f2-dependent (stands): thm:toroidal_formula l.608-720, prop:exact_avg, the -0.37% volume term, the
  0.015% O(R0^-2) result.

## Other papers
- main_reader_guide.tex l.287, 798-809, 1379-1380, 1504 ("closes the electroweak residual to 0.04%" -- check).
- main_paper5.tex: "closed by Paper XIV", delta y_e/y_e = +0.68% (O(R0^-2) value; unaffected unless 0.012% quoted).
- main_paper7.tex: superseded notes; "reducing the v_EW residual from 0.69% to 0.01%" (rounds 0.012/0.015 -- check).
- main_paper15.tex: "structurally analogous to Paper XIV's f_2(rho) cos(2chi)"; inner/outer density ratio 3.6x
  at rho=1 (Paper XIV) -- DEPENDS on the cos(2chi) form; "same Jacobian ... 1/R_0 replaced by curvature kappa(s)".
- main_paper16.tex: C_3^*=2.5062 "physical saddle value, Paper XIV" (not f2).
- main_paper17.tex: "Jacobi BVP analysis analogous to Paper XIV, Theorem 7.3" -- DEPENDS (method analogy).
- main_paper23.tex: "geometric tightness of Paper XIV's thick-torus correction" (generic).
- open_problems.tex l.8, 12, 20-22 (0.015% then 0.012% via O(R0^-4)) -- do not edit (standing rule); flag.

## notes/
- two_tube_relaxation_plan.md (the audit itself); tube_mode_leads_kelvin_sg_casimir.md ("too big to be the
  0.012% residual" -- the comparison target changes).

## Scripts
- src_paper14/jacobi_bvp_solver.py, second_order_toroidal_correction.py (the flawed BVP; keep as record or
  retire -- author's call), f2_bvp_audit.py (audit), first_order_profile.py (correct O(1/R0) term),
  hopfion_torus.html (visualisation of the f2-corrected geometry -- check what it renders).
- src_paper15/*.py use C*=3.4318 only (not f2).

## C* = 3.4318 blast radius (exploration subagent, 2026-10-24; line numbers unverified individually)
The cubic C(2C+1)/((C^2+1)(3C-1)) = 2^{4/3}/phi^5 is WRONG (see two_tube_relaxation_plan.md, P1 AUDIT). Where it bites:
- Derivation/definition: P1 l.89, 1475, 1493, 1497; P2 l.100-101, 613, 617-618, 666-667 (algebraic forms, C*^2 =
  3 phi^5/(8 2^{1/3}) -- same formula family, check separately); P14 l.58-60 (eq:cstar_def); P19 l.290-294 (3.43182008).
- Quantitative uses of 3.4318 as a NUMBER: P14 (profile f0, exponents l.500, Yukawa chain l.805-819: F^{-1}(0.22717)
  = 3.432, F^{-1}(0.2301) = 3.392, delta y_e = +0.675%, l.1607-1608); P15 l.647 r0 = R0/C2* = 0.874; P17 l.1854-1858
  (r0 = 0.8742 "0.02% match"), l.1001-1202 tower/equilibrium formulas; P18 l.1038-2105 construction parameters;
  P19 l.261, 334 (wall thickness 0.2914); reader guide l.830, 835; open_problems.tex l.15-18.
- C_3* = 2.5062 (trefoil) is derived INDEPENDENTLY in P15 prop:kappa4 (l.1504-1569: BS profile, Beta integrals,
  3/(4C^2) = r3 - <k^2>/2 - delta) -- but via the SAME 3/(4C^2)-type thin-tube ratio logic (P2 l.613 "I_b/I_a =
  3/(4C^2) exactly"); needs its own audit before trusting. Used quantitatively throughout P16 (15+), P22 l.364, P23 l.72.
- Scripts: src_paper15/paper15_computations.py, r0_candidate_solver.py:80, trefoil_crossing_analysis.py;
  src_paper18 builders (C_star default 2.5062, r0 0.874); src_paper13 two_tube_* (inherit both numbers).
