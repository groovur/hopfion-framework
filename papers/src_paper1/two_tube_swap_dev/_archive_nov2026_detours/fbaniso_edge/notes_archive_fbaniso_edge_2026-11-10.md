# ARCHIVE (removed from notes/two_tube_swap_solver.md on 2026-11-10) -- the J2a-feedback edge / octagon / medium track
# Superseded: kept only as a record of the runs. Do not build on it. See the consolidated entry in the note.

## UPDATE 2026-11-02 (k) [E numbers / O cause] — 256² hump run sits on a TRUNCATED branch: one-cell edge in f at r ≈ 6.9
runs/hump256_fb_eps0.5 (ε = 0.5, anisotropic feedback, β_ref = 4.5, scan β = 1.5…8, balance β = 2.2818: V = 0.9837,
J4/J2a = 0.2925, Derrick residual 7e-4). Every field of this run (beta_ref, all scan β, balanced) ends in a jump of f from
≈ 0.7–0.79 to exactly 0 across ONE grid cell at r = 6.86 (local h = 0.174); beyond it f = 0 (held by the f ≥ 0 bound
penalty). Earlier 256² fields (data/two_tube_swap_eps0.5, _balanced_beta2.2795, _fba1_*, scan256_*) have smooth tails
(f = 0.05 at r ≈ 22–25). In the 64² quick runs the edge appears only at high β (4–32; jumps ≈ 1.0–1.1 at r ≈ 6–7) and
not at β ≤ 2.5. So a second, truncated branch exists at high β; the hump run entered it at β_ref = 4.5 and the downward
scan inherited it (warm starts). CAUSE [O, likely]: lattice artifact — the feedback caps the isotropic gradient energy
at 1/β, but J2a = sin⁴f |∇f|² is uncapped, so a true jump costs ∞ in the continuum and only O(1/h) on the grid.
CONSEQUENCE: the balanced numbers above and the stage-2 hump sweep running from that field are on this branch and are
NOT a statement about the continuum torus until the edge is resolved. Test: warm-start the balance at β ≈ 2.28 from a
smooth-tail 256² field (ε = 0.5, fb-aniso) and compare energies on the same grid; and refine h at the edge.

## UPDATE 2026-11-03 (l) [E numbers / O cause] — the edge is an attractor; not made by the f >= 0 bound; CORRECTION to (k)
runs/hump256_fb_eps0.5_smooth (warm start data/two_tube_swap_eps0.5.npz, eps 0.5, fb-aniso): beta 2.0 and 2.2818 stay
smooth (tail to r ~ 21) but are NOT Derrick-balanced (residual +0.1215, +0.0937; E 2180.0, 2135.0); beta 2.6 and 3.0
fall into the same one-cell edge at r = 6.86 (jump 0.75 / 0.74; residual -0.0039 / -0.055; J2iso jumps 718 -> 2419).
Balance stage stopped (it would interpolate across the branch jump). two_tube_swap_dev/edge_bound_test.py (64^2, beta 4,
eps 0.5, fb-aniso, warm start with the edge): full bound -> E 1915.93, jump 1.079 at r 6.69; lower bound OFF (solver
energy(..., bound_lower=False), only f <= pi) -> E 1913.60, jump 1.204 at the same r, f slightly negative beyond (-0.12
decaying). The f >= 0 bound does NOT make the edge.
CORRECTION to (k): with fb_aniso the J2a density is w kern/(1 + beta kern) -- capped at w/beta like J2iso_fb -- so J2a is
NOT the uncapped term. The only uncapped term is J4 (lam sin^4 f |grad f x grad Phi|^2): a jump costs ~1/h through J4
alone, with a small coefficient at the edge (sin^4 f ~ 0.01, |grad Phi|^2 ~ 0.08), so the cut is cheap on these grids
but still diverges as h -> 0 [O: likely resolution artifact]. Jump 1.08 at 64^2 (h ~ 0.7) vs 0.71-0.79 at 256^2
(h ~ 0.17), at about the same physical r (6.7-6.9) -- consistent with refinement suppressing it, not yet decisive.
The smooth-branch Derrick balance lies near beta ~ 2.6-3, exactly where this grid falls into the edge.
NEXT (proposed): refinement at the edge (N = 256 with smaller stretch a ~ 6-12, or N = 512) at beta = 2.6 from the smooth
beta = 2.28 field; edge weakens -> artifact, redo balance + hump on the finer grid; edge persists at fixed r -> real
free boundary of the saturated functional.

## UPDATE 2026-11-05 (m) [E] — the edge is a converged FREE BOUNDARY of the functional, not a lattice cut; RETRACTS the
## artifact readings in (k) and (l) and my 2026-11-04 claim that the outline is a stencil artifact
beta = 2.6, eps 0.5, fb-aniso, warm start = the smooth beta = 2.28 field, three grids (spacing at the edge h):
N256 a=29 (h 0.172): jump 0.749; N256 a=8 (h 0.106): jump 0.649; N512 a=29 (h 0.087, 45028 s): jump 0.603.
(1) The profile inside the edge is grid-independent: f(z=0) at r ~ 6.86 is 0.745 / 0.752; the 90% -> 10% drop spans
r ~ 6.35-7.04 on every grid. (2) f -> 0 CONTINUOUSLY at r_c ~ 6.95-7.0 with f ~ (r_c - r)^{0.2-0.25} just inside
(infinite slope at the edge); beyond it f = 0 to 1e-5. (3) The "jump" is the last cell sampling that cusp:
jump ~ h^0.31 across the three grids, as expected for f ~ (r_c - r)^nu. (4) The outline converges too: edge distance
from the core (3,0) at 0/15/30/45/60/75/90 deg = 4.03/4.17/4.24-4.27/4.24-4.32/4.32-4.37/4.39-4.44/4.43-4.46 on all
three grids (spread <= 0.07). CORRECTION (same day, from the f = 0.05 contour overlaid for the three grids): the (r, z)
cross-section of the boundary is NOT a smooth oval -- it has a flat top at r ~ 7.0 (|z| < 1.4), near-vertical sides at
|z| ~ 4.45, 45-degree shoulders, and meets the axis r = 0; the same on all three grids (so not a coarse-plot effect).
Around the z axis it is a circle by construction (axisymmetric solver). [O] The flats align with the grid axes and
diagonals (the criss-cross stencil's directions); for a non-smooth front, lattice faceting can survive refinement, so
the octagonal SHAPE is not yet shown physical. Test: rerun beta = 2.6 with a different stencil (plain central
differences): facets move or change angle -> lattice-pinned; stay -> physical. Energies: 2037.5 / 2033.27 / 2033.01; Derrick residual -0.004 / -0.012 /
-0.008.
STATUS [E]: with feedback on J2a and J2iso (fb-aniso), the energy profile has COMPACT SUPPORT with a cusp-like free
boundary (finite-size smoke ring). The EXISTENCE and size of the boundary are converged; its octagonal outline is open (see above).
[O]: whether J2a should carry the feedback (the cause of the saturation that permits a free boundary) is the author's
modelling question; the planned fb-aniso-OFF run at beta = 2.6 would show whether the boundary disappears without it.
The smooth branch (beta <= 2.28, tails to r ~ 21) and this compact branch are two solutions; at beta >= 2.6 relaxation
from the smooth field lands on the compact one on every grid.

## UPDATE 2026-11-05 (n) [E] — stencil test: the boundary's SHAPE is stencil-independent; the exact-zero exterior is not settled
two_tube_swap_dev/stencil_facet_test.py (Paper I's central stencil, uniform h = 0.05): INCONCLUSIVE -- the field fell into the
central stencil's checkerboard null mode (f alternating 0/pi node to node, E 2069 -> 5.7); central is an evaluator only.
two_tube_swap_dev/stencil_q1_test.py: new bilinear Q1 stencil (2x2 Gauss, no diagonal split, no hourglass mode; checkerboard
costs energy), SAME 256^2 a = 29 grid and settings as the P1 run, warm start = the P1 field, beta = 2.6. RESULT:
the f = 0.3 boundary is the same as P1's to 0.01-0.06 everywhere -- flat top r = 6.97/6.98 for |z| <= 1, shoulders,
sides |z| ~ 4.36-4.37 at r = 2-3 -- and matches the 512^2 P1 field to <= 0.1. So the octagonal shape is NOT pinned by P1's
diagonals (Q1 has none) and survives refinement: a property of the functional [E]. The steep front at r ~ 6.9-7.0 is there
too (Q1: f = 0.989 / 0.662 / 0.115 at r = 6.5 / 6.86 / 7.04; jump 0.58). DIFFERENCE: beyond the front Q1 keeps a low
smooth tail (f = 0.10 at 7.4 -> 0.008 at r = 20) where P1 has f = 0; Q1 not fully converged (rel grad 3.7e-3 at 6000 iters,
E 2058.85, Derrick +0.020 vs P1 -0.004). So "exactly zero outside" (compact support) is [O]; the front and its shape are [E].

## UPDATE 2026-11-05 (o) [E] — the steep front and its octagonal shape REQUIRE the feedback on J2a
runs/fbaniso_off_beta2.6: same 256^2 grid, P1, eps 0.5, beta = 2.6, warm start = the compact fb-aniso field, J2a feedback
OFF. Result after 6000 iterations: no front -- f(z=0) = 1.33/1.13/1.00/0.94/0.82/0.68/0.37/0.14/0.07 at r = 6/6.5/6.86/7.04/
7.4/8/10/15/20 (smooth decay); f = 0.3 boundary at r = 10.9/10.6/9.7 for z = 0/2/4 (rounded, no flats); E 2483.6 (vs 2037.5
with fb-aniso), V 0.485, J4/J2a 0.104, Derrick +0.173 (far from balance; may still be spreading). So the compact octagonal
profile is the consequence of saturating J2a as well as J2iso (only J4 then resists a sharp edge) -- a modelling choice,
not a grid effect. DECISION for the author: keep feedback on J2a (finite, sharp, octagonal smoke ring) or drop it (smooth
long-tailed profile; rebalance beta first).

## UPDATE 2026-11-06 (p) [design] — the self-consistent medium: option B adopted, option A noted
Physical picture (author): each tube creates its own density; their combined profile interacts with the feedback, which
reshapes the surrounding density, which re-acts on each tube -- the stability of that loop is what we want.
OPTION A (noted, not built): the medium is a separate amplitude, psi = sqrt(rho) n, |grad psi|^2 = (grad sqrt rho)^2 +
rho |grad n|^2 (Ginzburg-Landau): orientation stress dips rho near the tubes, a potential restores it over a healing length.
Two new parameters (potential stiffness, xi); its local limit is plain FN, not Paper I's feedback; the amplitude dip works
against the feedback (interesting, different theory).
OPTION B (adopted, author 2026-11-06): the density the feedback responds to is the field's own gradient-energy density
(Paper I: rho_field ~ kern), spread over a healing length xi: (1 - xi^2 lap) sigma = kern, feedback 1/(1 + beta sigma) on
J2iso and (kept for now) J2a. Sourced by the whole field (both tubes jointly). One parameter, xi/R0 (unfixed without a mass
input; the chameleon mass would fix it); xi -> 0 is Paper I's local feedback. Graph: layer 13 smoothed_feedback_medium.
Solver: two_tube_swap_solver.py medium()/_integrals_medium (kern projected to nodes, axisymmetric finite-volume Helmholtz
solve with a cached sparse LU, differentiable via one adjoint solve), energy(..., xi=...); pipeline --xi.
Checks: autograd vs finite difference at a node 7 digits (-0.2102322 / -0.2102324); constant source -> sigma = 1 exactly;
E(xi) at the compact beta = 2.6 field: local 2037.53; xi = 0.001: 2046.80 (0.45% grid-scale projection gap, largest at the
sharp front); 0.05: 2046.61; 0.15: 2063.14; 0.45: 2161.04; 1.2: 2462.86 (smooth in xi). Cost: 2x per step.
Running: beta = 2.6, xi = 0.45 (xi/R0 = 0.15), from the compact field: does the front survive a finite healing length?

## UPDATE 2026-11-06 (q) [E] — the front survives a finite healing length (xi = 0.45, xi/R0 = 0.15)
runs/medium_xi0.45_beta2.6 (beta 2.6, eps 0.5, fb-aniso, xi = 0.45, from the compact local-feedback field): converged at
2400 iterations (observables settled; rel grad 1.9e-3), 8878 s. E 2143.97, V 1.2986 (local: 0.98), J4/J2a 0.2930 (local
0.2977). Profile: f(z=0) = 1.339/1.055/0.712/0 at r = 6/6.5/6.86/7.04, f = 0 beyond (<= 1e-3); f = 0.3 boundary r =
6.96/6.96/6.61/5.94/4.65 at z = 0/1/2/3/4 -- the same as the local-feedback field to 0.01-0.02 (octagonal cross-section
unchanged); jump 0.706 at r = 6.86. So spreading the medium over xi/R0 = 0.15 leaves the steep front and its shape in place;
it raises V (0.98 -> 1.30) and E. CAVEAT: the reported Derrick residual (+0.061) uses the LOCAL-feedback virial formula,
not valid for the nonlocal medium; a proper dilation derivative is still to be written.

## UPDATE 2026-11-06 (r) [E] — the medium Derrick residual: the xi = 0.45 field is far from balance (+0.242)
two_tube_swap_solver.derrick_medium(): dilation x -> s x with beta, xi fixed. The dilated medium is sigma_s(x) =
s^-2 tau(x/s), tau the medium at healing length xi/s, so E(s) = s (J2a + mu J2iso_fb)[beta/s^2, xi/s] + lam J4/s on the
ORIGINAL field and grid; residual = (dE/ds at s = 1)/(lam J4) by central difference. CHECK: at xi = 0 it reproduces the
analytic derrick_residual() on the compact beta = 2.6 field (-0.003929 both). RESULT: on the xi = 0.45 field,
residual = +0.2422 (ds = 1e-3 and 1e-4 agree to 1e-6), replacing the invalid +0.061 in (q). So at xi = 0.45, beta = 2.6
the configuration wants to shrink (dE/ds > 0); the balanced beta at finite xi differs from the local one. Wired into the
pipeline (observables, scan/balance stage, hump stage) for xi > 0; the running xi = 1.2 job loaded the old code, so its
logged Derrick values will be recomputed afterwards.
STATUS: front and octagon survive xi/R0 = 0.15 [E]; Derrick balance at finite xi needs a beta scan per xi [O].

## UPDATE 2026-11-06 (s) [E] — at xi = 1.2 (xi/R0 = 0.4) the steep front DISSOLVES into a smooth tail
runs/medium_xi1.2_beta2.6 (beta 2.6, eps 0.5, fb-aniso, xi = 1.2, warm from the xi = 0.45 field): 6000 iterations, rel grad
1.1e-3, observables settled to 1e-6, 25830 s. E 2090.43 (xi 0.45: 2143.97), V 1.1493 (1.2986), J4/J2a 0.2599 (0.2930).
Medium Derrick residual (derrick_medium, (r)) +0.0598 (xi 0.45: +0.2422); the logged +0.0707 is the invalid local formula.
PROFILE: f(r, z=0) at r = 7..14: 0.89/0.59/0.42/0.32/0.25/0.20/0.16/0.14 (xi 0.45: 0.157 at r = 7, <= 1e-3 beyond); f r^2
drifts 34 -> 27 over r = 9..14 (roughly 1/r^2, not settled). Max |df/dr| for r > 5 on z = 0: 0.50 (xi 0.45: 4.06). f = 0.3
contour, distance from the core (R0, 0) at 0/22.5/45/67.5/90 deg (0 = outward along r): 7.21/7.17/7.03/6.72/6.12
(xi 0.45: 3.96/4.09/4.19/4.32/4.36). So the compact free boundary and its faceted cross-section are gone at xi/R0 = 0.4;
the energy profile is a smooth, extended ring, longer along r than along z.
CAVEATS [O]: single warm start (from xi = 0.45); not balanced (Derrick +0.06 at beta = 2.6); the transition xi between 0.45
and 1.2 is not located. The octagon question (is the eps icosahedral weight involved?) is untested: all octagon runs used
eps = 0.5; at gamma = 0 the weight's 5-fold part cancels exactly in the azimuthal quadrature (checked: E independent of
alpha at M = 8; M = 5 aliases), leaving only eps (1 - P6(cos f)).
STATUS: front + octagon [E] for local feedback and xi/R0 = 0.15; absent at xi/R0 = 0.4 [E]. So the front is a
short-healing-length feature of the medium, not robust to smoothing on the tube scale.

## UPDATE 2026-11-06 (t) [E/O] — Morse count of the energy density; it exposes a core defect in the xi = 1.2 field
two_tube_swap_dev/morse_count.py: e = the solver's local energy density (feedback as run), P1-projected to the nodes,
mirror-extended to the full meridian plane (r -> -r, z -> -z); discrete 8-ring classification plus 0-dim superlevel
persistence (union-find). Fields: xi = 0 (scan_beta2.6), 0.45, 1.2 (beta 2.6, eps 0.5, fb-aniso).
RESULT:
- Raw counts are grid-noise dominated (xi = 0: 16 max / 65 saddle / 12 min; 0.45: 11/37/5; 1.2: 5/10/3): most are
  max/saddle pairs strung along ridges.
- Global maximum in all three = the first row off the axis (r = 0.11, z = 0; f jumps 0 -> 0.28 over one cell): the known
  axis-row artifact class ((h)). Not physics.
- xi = 0 and 0.45: the persistent outer maxima sit ON the front: e is a ridge along the octagonal boundary (gradient energy
  of the jump), broken into maxima at (6.86, 0), (6.86, 1.43), (6.52, 2.06), (6.18, 2.59), (5.53, 3.28), (4.75, 3.85),
  (4.0, 4.29), (2.86, 4.29) at xi = 0.45 (persistence 0.4-1.6, e ~ 3). Whether those positions mean anything beyond the
  grid is not tested.
- NO two-tube signature in e at gamma = 0: along z = 0, e falls monotonically from the axis to the core and from the core
  outward; nothing marks the f = pi/2 interface (r ~ 1.5 and ~5.5). In this solver the two tubes at gamma = 0 are a nested
  partition by the sign of n3, not separate energy lumps; my "two maxima + a saddle" expectation was wrong for this
  construction (it assumed side-by-side tubes).
- xi = 1.2 CORE DEFECT: f sits at the upper bound (3.145-3.149 > pi, one-sided penalty active) on a 12-node plateau
  (r = 3.0-3.85, z <= 0.58), then drops 3.145 -> 2.680 in one cell at r = 3.85-4.0; e has its largest persistent maximum
  there (17.3, persistence 10). xi = 0 and 0.45 have only the pin node (and its z neighbour) at pi. The plateau formed
  by iteration 200 of the warm start. Same family as the earlier bound-driven lattice defect next to the pin (memory).
CORRECTION to (s): the "largest jump 0.465 at r = 3.85" there is this defect, not the normal core profile; the xi = 1.2
E/V/J4-J2a/Derrick numbers include it and are [O] until it is resolved. The outer-front dissolution itself (smooth tail
r = 7-14) is unaffected.
STATUS: Morse count on e does not see the two tubes at gamma = 0 [E]; the axis row and (at xi = 1.2) the bound-pinned core
plateau are the dominant critical structure [E]; whether the xi = 1.2 plateau is physical (fat core) or bound-driven [O].

## UPDATE 2026-11-07 (u) [E/O] — the xi = 1.2 core plateau is NOT warm-start history: it reappears from the local field
runs/medium_xi1.2_beta2.6_N128_fromlocal (N = 128, stretch 29, beta 2.6, eps 0.5, fb-aniso, xi = 1.2, warm = the LOCAL
feedback field scan_beta2.6, resampled): 5990 iterations, rel grad 3.5e-4, 4543 s. RESULT: f = pi plateau again (6 nodes,
r = 2.73-3.56, z <= 0.46, max f 3.1439 > pi, bound penalty active), ending in a one-cell drop of 0.526 at r = 3.56
(N = 256 warm start: r = 3.0-3.85, drop 0.465). Plateau width ~0.85 on both grids; its position relative to the pin shifts.
Outer tail reproduced to ~1%: f(r, 0) at r = 7..14 = 0.897/0.596/0.425/0.320/0.251/0.202/0.166/0.139 (N = 256:
0.890/.../0.137). Observables (N = 128): E 2109.44, V 1.1161, J4/J2a 0.2427, medium Derrick +0.0864 (N = 256: 2090.43,
1.1493, 0.2599, +0.0598).
READING: at xi = 1.2 the medium drives a fat f = pi core that presses on the f <= pi bound, from either start [E]. The
bound is a solver constraint, not a property of n (f > pi with Phi = chi + varphi fixed is a legitimate distinct
texture, equal to 2 pi - f only with Phi shifted by pi, which the ansatz does not allow), so pressing on it means the
unbounded ansatz wants to go past pi there; the plateau edge is a one-cell jump on both grids. Physical fat core vs bound/
parametrization artifact [O]; the earlier unbounded-f attempt gave a lattice phase defect next to the pin (N = 128).
STATUS: outer-tail dissolution at xi = 1.2 [E] (two grids, two starts); core structure and the xi = 1.2 observables [O].

## UPDATE 2026-11-07 (v) [decision] — xi = 1.2 set aside; the wide f = pi core PARKED for later exploration
Author decision: treat xi/R0 = 0.4 as past the useful range for now; work below the front-dissolution point (between
xi = 0.45 and 1.2, not yet located) and on what physically sets xi. PARKED [O] (explore later): the wide f = pi core at
xi = 1.2 ((t), (u)) -- reproducible across grids and starts, presses on the f <= pi bound, one-cell edge. Routes when
reopened: (1) relax with f allowed past pi (the bound is a solver constraint; earlier unbounded attempt gave a lattice
defect next to the pin at N = 128, so needs care); (2) N = 512 to see whether the edge resolves. Fields kept:
runs/medium_xi1.2_beta2.6, runs/medium_xi1.2_beta2.6_N128_fromlocal.

## UPDATE 2026-11-07 (w) [plan] — xi candidates (author): golden fraction first, then healing length, then free xi
Author: test (a) golden fraction xi/R0 = 1/phi^k, (b) condensate healing length, (c) xi free; bracket first, golden first.
With R0 = 3 the golden ladder nearly coincides with the runs already done: 3/phi^4 = 0.4377 (~ xi = 0.45, front survives),
3/phi^2 = 1.1459 (~ xi = 1.2, front gone + wide core); 3/phi^3 = 0.7082 is untested and is also the bracket midpoint.
Running: runs/medium_xi0.708_beta2.6 (N = 256, warm from xi = 0.45, beta 2.6, eps 0.5, fb-aniso). CAVEAT [O]: R0 = 3 is the
pinned core radius at fixed beta, not the Derrick-balanced radius; the golden ratio xi/R0 is only meaningful at balance.

## UPDATE 2026-11-07 (x) [E/O] — xi = R0/phi^3 = 0.708: front mostly dissolved, with bound-pinned notches on the old front
runs/medium_xi0.708_beta2.6 (N = 256, warm from xi = 0.45, beta 2.6, eps 0.5, fb-aniso): 5178 iterations, rel grad 1.2e-3,
observable-tolerance stop. E 2135.81, V 1.2958, J4/J2a 0.2770, medium Derrick +0.2651 (xi 0.45: 2143.97 / 1.2986 / 0.2930 /
+0.2422; xi 1.2: 2090.43 / 1.1493 / 0.2599 / +0.0598). Plot: two_tube_swap_dev/medium_xi_compare.png.
PROFILE: a smooth extended tail now fills the exterior (f(r, 0) = 0.375/0.314/0.227/0.171/0.107/0.072 at r = 7.5/8/9/10/12/14;
z = 5-6 rows smooth ~0.1-0.2), the core body is unchanged from xi = 0.45 (f = pi only at the pin; no wide core), BUT at
isolated places on the OLD front the field drops to ~0 in one cell (f(7, 0) = 0.177 between 1.09 at r = 6.5 and 0.375 at
7.5; f(6, 3) = 0.078; small closed f < 0.05 islands at (r, |z|) ~ (5.5, 3.5) and (7, 0)). These notches sit at the
warm-start front location and look like nodes held by the f >= 0 bound -- warm-start remnants, not resolved structure [O].
READING: the front dissolves between xi/R0 = 0.15 and 0.236; the golden 1/phi^3 is already past the dissolution point [E for
the tail; O for the notches]. Possible hysteresis (approach from the smooth side not yet tried).

## UPDATE 2026-11-07 (y) [E/O] — xi = R0/phi^3 from the smooth side: no notches, no front, LOWER energy; the wide core persists
runs/medium_xi0.708_beta2.6_from1.2 (N = 256, warm from the xi = 1.2 field, beta 2.6, eps 0.5, fb-aniso): hit the 6000-
iteration cap at rel grad 4.0e-3 (not fully converged; E changing < 1e-6 per obs interval). Plot:
two_tube_swap_dev/medium_xi0708_hysteresis.png.
RESULT: E 2072.754, V 1.1227, J4/J2a 0.2665, medium Derrick +0.0493 vs the start-from-0.45 field (x): 2135.813 / 1.2958 /
0.2770 / +0.2651. The smooth-side field is LOWER by 63.1 (3.0%). Profile smooth everywhere: f(r, 0) at r = 7/8/10/14 =
0.86/0.56/0.31/0.13; max |df/dr| for r > 4.5: 0.62 (z = 0), 0.28 (z = 3) vs 4.57/4.13; min f over 5 < r < 9, |z| < 4 =
0.29 (vs -0.001: the notches). The wide f = pi core of the xi = 1.2 start survives (12 nodes, r = 3.0-3.85, max f 3.1472).
READING: at xi = R0/phi^3 there are two distinct relaxed states depending on the start [E]: (A) from xi = 0.45, compact body
+ remnant front notches + pin-only core, E 2135.8; (B) from xi = 1.2, smooth extended ring + wide core, E 2072.8. (A) is
higher, so it is metastable or stuck (the notches are held by the f >= 0 bound); (B) is the lower state found so far.
The energy gap mixes two differences (notches/front vs smooth; pin-only vs wide core) that are not separated [O]. The wide
core is therefore not only a xi = 1.2 feature: it is in the lowest state found at xi = R0/phi^3 too [O, parked per (v)].
CONSEQUENCE for the xi bracket: the front-dissolution point measured from the compact side (between 0.15 and 0.236) is an
upper estimate; from the smooth side the front may already be absent lower down (hysteresis not yet bracketed).

## UPDATE 2026-11-08 (z) [E/O] — at xi = 0.45 the octagonal front is METASTABLE: the smooth state is lower by 66
runs/medium_xi0.45_beta2.6_from0.708smooth (N = 256, warm from the smooth xi = R0/phi^3 field of (y), beta 2.6, eps 0.5,
fb-aniso, xi = 0.45): 3600 iterations, rel grad 1.8e-3, observable-tolerance stop. Plot:
two_tube_swap_dev/medium_xi045_hysteresis.png.
RESULT: E 2077.749, V 1.0959, J4/J2a 0.2603, medium Derrick +0.0549 vs the compact (front) field of (q): 2143.968 / 1.2986 /
0.2930 / +0.2422. The smooth state is LOWER by 66.2 (3.1%). Smooth everywhere: f(r, 0) at r = 7/8/10/14 =
0.85/0.54/0.30/0.13; max |df/dr| for r > 4.5: 0.61 (z = 0), 0.29 (z = 3) vs 4.06/3.60; min f in 5 < r < 9, |z| < 4 = 0.28.
The wide f = pi core persists (12 nodes, r = 3.0-3.85, max f 3.1459).
READING: the steep octagonal front at xi = 0.45 is a higher stationary state, reached from the compact start [E]. Its
exterior sits on the f >= 0 bound (f = 0.000 +- 0.001 outside the front); where f = 0 the sin^2 f-weighted forces vanish, so
gradient relaxation can stall there -- a candidate mechanism for the front being reached and held [O, hypothesis].
CONSEQUENCES: (1) (q)'s "front survives xi = 0.45" stands only as "a front state exists"; the lowest state found at
xi = 0.45 has no front. (2) The xi bracket of (x) is moot from the smooth side: no front at 0.45, 0.708 or 1.2. (3) OPEN and
now decisive: is the ORIGINAL local-feedback (xi = 0) octagon also metastable? (k)-(o) established it is grid- and
stencil-independent, but every run reached it from the compact side. (4) The wide core is in the lowest state at both
xi = 0.45 and R0/phi^3; un-parking it is now warranted (author decision).

## UPDATE 2026-11-09 (aa) [E] — under LOCAL feedback the octagonal front is SELECTED: it re-forms from the smooth start
runs/local_beta2.6_from_smooth (N = 256, xi = 0 local feedback, beta 2.6, eps 0.5, fb-aniso, warm from the smooth xi = 0.45
field of (z) -- smooth tail, wide core): hit the 6000-iteration cap, rel grad 2.3e-3. Plot: two_tube_swap_dev/local_hysteresis.png.
RESULT: the tail collapses and the front re-forms in the same place: f(r, 0) = 1.279/1.022/0.166/0.0 at r = 6/6.5/7/7.5
(compact original: 1.282/1.025/0.166/0.0); max |df/dr| 4.27 at r = 6.86 (z = 0), 3.86 at r = 5.69 (z = 3) (original 4.28 at
6.86, 3.81 at 5.85); f = 0 outside. The wide core shrinks back to the pin (3 nodes > 3.13, r <= 3.14). E 2038.580 vs
2037.527 (+1.05, 0.05%, consistent with incomplete convergence), V 0.9783 vs 0.9789, J4/J2a 0.3039 vs 0.2977, Derrick -0.019
vs -0.004.
READING: with Paper I's local feedback on J2a, the compact octagonal-front profile is reached from both sides -- selected by
the functional, not a starting-field artifact [E] (adds start-independence to the grid/stencil independence of (k)-(o)).
With the smoothed medium (xi >= 0.45) the lowest state found is the smooth tail + wide core and the front is only metastable
((y), (z)). So the front is a property of LOCAL feedback; any finite healing length tested removes it from the ground state.
The stalling hypothesis of (z) is not needed for xi = 0. Wide core: absent at xi = 0 (reverts to the pin), present in the
lowest state at every xi >= 0.45 tested.

## UPDATE 2026-11-09 (bb) [E/I] — the ENVIRONMENT acts on the knot's own shape: rho_env = (beta_eff, lam_eff) exactly
Author (2026-11-09): feedback is local AND spread (planet analogy: density rising with depth + the field it sits in); the
relevant beta_*rho for the knot is the ENVIRONMENT value (cf. the Paper XXIII chameleon reading), and here it acts on the
knot's own shape. For a spread length >> the knot, the knot sees a uniform background: rho_eff = kern (local) + rho_env.
Solver: rho_env kwarg in _densities/integrals/energy (local feedback only), derrick_env() (x -> s x: kern -> kern/s^2,
rho_env fixed, so E(s) = s (J2a + mu J2iso_fb)[beta/s^2, s^2 rho_env] + lam J4/s); pipeline --rho-env.
IDENTITY [E]: 1 + beta (kern + rho_env) = (1 + beta rho_env)(1 + beta_eff kern), beta_eff = beta/(1 + beta rho_env); with
feedback on BOTH J2a and J2iso, E(beta, rho_env) = c [J2a + mu J2iso_fb](beta_eff) + lam J4, c = 1/(1 + beta rho_env):
an environment is exactly the local problem at beta_eff with lam_eff = lam (1 + beta rho_env) (up to the overall factor c).
CHECKS: rho_env = 0 reproduces E (2037.5275); derrick_env(0) = derrick_residual (-0.0039291 both); identity exact (diff 0.0)
at beta rho_env = 0.26/1.3/5.2.
FROZEN-FIELD PROBE (compact local field, beta 2.6, no relaxation): beta rho_env = 0/0.3/1/3/10 -> Derrick
-0.004/-0.139/-0.340/-0.588/-0.796; V 0.979/0.990/1.012/1.065/1.189; J4/J2a 0.298/0.332/0.409/0.613/1.230. A denser
environment makes the knot want to EXPAND (lam_eff up, beta_eff down) [E for the sign on this field].
Running: relaxations at beta rho_env = 0.3, 1, 3 (N = 256, warm from the compact local field, R0 pinned at 3), sequential,
~3.4 h each: does the front/octagon survive beta_eff < 2.6, and how does the profile respond?
CAVEAT [O]: R0 is pinned, so the size response shows only as the Derrick residual; the balanced size per environment needs
a beta/R0^2 scan. Equivalent to moving in (lam, beta) at fixed mu -- connects to the (mu, lam) golden-partition question.

## UPDATE 2026-11-09 (cc) [E/O] — environment scan: front intact at beta rho_env = 0.3, 1 (convergence doubtful); gone at 3
runs/env_bre{0.3,1,3}_beta2.6 (N = 256, local feedback + rho_env, beta 2.6, eps 0.5, fb-aniso, warm from the compact local
field, R0 pinned). Plot: two_tube_swap_dev/env_scan.png.
- beta rho_env = 0.3: observable-tolerance stop at 2200 iterations, rel grad 2.0e-2, 5617 s. E 1976.35, V 0.9880,
  J4/J2a 0.3313, Derrick -0.1391. Profile = the bare field to 0.003 (front at r = 6.86, f = 0 outside).
- beta rho_env = 1: stop at 2400, rel grad 8.7e-3, 6587 s. E 1875.66, V 1.0093, J4/J2a 0.4050, Derrick -0.3365. Profile =
  the bare field to 0.01.
- beta rho_env = 3: hit the 6000 cap, rel grad 7.1e-2 (NOT converged, still evolving), 10839 s. E 1508.73, V 1.0254,
  J4/J2a 0.3521, Derrick -0.4996. Front GONE: smooth extended profile, f(r, 0) = 1.79/1.53/1.29/0.87/0.41 at
  r = 6/7/8/10/14; f = 0.3 contour at 12.95/12.13/8.78 from the core (0/45/90 deg) vs 3.96/4.19/4.37 bare. No wide core
  (f = pi only at the pin).
READING [O]: at 0.3 and 1 the field barely moved from its start and the Derrick residual stayed at the frozen-probe values
((bb): -0.139, -0.340) -- the knot wants to expand but the profile did not respond. With f = 0 outside the front that is
consistent with the stall mechanism of (z); "front survives" there is NOT established until a smooth-start check is done.
At 3 the expansion went through: the profile spreads far beyond R0 and the front is gone, but the run is unconverged.
NEXT: (1) beta rho_env = 0.3 and 1 from a smooth start (the beta rho_env = 3 field) -- selected or stalled; (2) continue
beta rho_env = 3 to convergence.

## UPDATE 2026-11-10 (dd) [E/O] — reliability test (128^2): the front is LATTICE-PINNED; front state is lower at beta 2.0 AND 2.6
two_tube_swap_dev/reliability128.py (local feedback, eps 0.5, fb-aniso; stop only on |grad|_M < 1e-4, energy stall, or 6000
iterations; starts resampled from 256^2). No run reached 1e-4 (final |grad|_M 5e-3 .. 1.2e-1); all stopped at 6000.
beta = 2.6, four starts (front = largest one-cell slope on z = 0; nodes there: 6.35, 6.69, 7.04, 7.39):
  compact          E 2052.601  front 6.69  V 1.0069  J4/J2a 0.2921  Derrick +0.049
  smooth           E 2053.553  front 6.69  V 1.0072  J4/J2a 0.2944  Derrick +0.043  (front formed by it ~1400; E still falling)
  front moved OUT  E 2056.834  front 7.39  V 1.0176  J4/J2a 0.2653  Derrick +0.139  (front never moved)
  front moved IN   E 2061.365  front 6.35  V 1.0048  J4/J2a 0.3158  Derrick -0.017  (front never moved)
beta = 2.0, two starts:
  compact (front)  E 2166.903  front 6.69  V 1.0204  J4/J2a 0.2547  Derrick +0.167
  smooth           E 2183.392  no front (f(8, 0) = 0.553)  V 1.0524  J4/J2a 0.2209  Derrick +0.126  (|grad| 5e-3)
READING:
- [E] A displaced front stays on the node where it is put for 6000 iterations: the front is a one-cell jump and is
  lattice-pinned. A continuum of pinned-front states exists, with different E and different Derrick residuals (+0.14 .. -0.02).
- [E] Energies still rank them: the natural position (6.69) is lowest of the three tried at beta 2.6, and the smooth start
  falls onto it. So the front position is selected to within one node (0.35 at N = 128), found by energy comparison, not by
  relaxation.
- [E] At beta = 2.0 the FRONT state is LOWER than the smooth state by 16.5; the smooth branch is the metastable one there.
  CORRECTS the reading of the old scans (smooth V = 1.051 taken as the beta = 2.0 state) and (aa)'s implication that the
  front first appears at beta = 2.6.
- [O] Observables at pinned-R0 depend on the front node at the +-0.1 level in the Derrick residual: the balanced beta is
  not defined better than that until the front position is resolved (energy-vs-front-position scan, or a front-fitted
  parametrisation). L-BFGS does not converge to 1e-4 with a jump front.
- 128 vs 256: E differs by ~15 (2052.6 vs 2037.5) -- the front is under-resolved at 128; use 128 for logic, not numbers.
