# Curvature (second-derivative) test of the balanced two-tube knot — plan

Written 2026-11-16 (reconciled 2026-12-01 with `notes/two_tube_handoff_2026-11-16.md`). Author approved the original outline 2026-11-16 ("the plan sounds solid ... proceed with step A").
Results go to the running log `notes/two_tube_swap_solver.md` (next entry is `(nn)`); this file is the reference plan. See **Revision 2026-12-01** and **Status** below for the current standing of every stage.

## Why

- The solvers use L-BFGS: exact first derivative (autodiff), approximate curvature from the last 50 steps. The true second
  derivative is never computed. A converged run is therefore a stationary point of the solver's OWN space; nothing run so far
  tells a minimum from a saddle or from a nearly flat direction.
- The 2D solver is axisymmetric with a prescribed phase (Phi = chi + varphi) and a mirror plane z = 0. Bending, elliptical
  squeeze, ripples, tilt, twist along the tube, and any departure of the phase from chi + varphi are not in its space.
  "Stable" so far means "stable against mirror-symmetric, axisymmetric changes of the profile f".
- Author's point (2026-11-16): a real object would be mostly symmetric, but what an imperfect symmetry wants to do may be
  the important part (tokamak analogy: the plasma wants to deform and is held).
- Limit of the method: it sees local curvature only. It cannot see a lower state beyond a barrier (needs other starts), and
  it says whether the ring wants to deform, not where it ends (needs the 3D solver, `papers/src_paper20/tube_curvilinear.py`).

## Subject

Relaxed, Derrick-balanced V = phi state of the adopted functional (note (p)): `papers/src_paper1/two_tube_swap_dev/
vphi_mu1.3820.npz`, 128^2, stretch 29, R0 = 3, mu = 3 - phi, lam = 21.750, beta/lam = 0.024217, eps = 0, gamma = 0.
Adopted functional = feedback on J2iso only, J2a and J4 bare (note (k)-(m)); no `--fb-aniso`.
Later, if wanted: eps = 0.5 (five-fold term), the 256^2 field, the tilted states of notes (x), (y).

## Method

Eigenvalues of H = d^2E/du^2 in mass-normalised variables y = sqrt(m) u (m = node volume), so an eigenvalue is a
stiffness per unit L2 norm of the deformation and is grid-independent in the continuum limit. H is applied by autodiff
(Hessian-vector product = derivative of grad . v); lowest eigenpairs by Lanczos (scipy `eigsh`) or LOBPCG.
Reading: negative = wants to move that way; ~0 = free motion; positive = restoring.
For every reported mode: eigenvalue, where it lives (centroid, share of its norm within two nodes of the core pin), shape.

## Stage A — inside the solver's own space  (script `two_tube_swap_dev/hessian_axi.py`)

Variables: f on the free nodes (core node pinned at pi, axis / far rows fixed), gamma = 0, mirror-even, axisymmetric.
Uses `two_tube_swap_solver.energy` unchanged.
Gates:
- A1 Hessian-vector product agrees with a central finite difference of the gradient.
- A2 report the residual gradient norm of the base state (known floor 4e-3 .. 2e-2, concentrated at the pinned cusp node).
Outputs: the lowest ~8 eigenvalues and modes; the Rayleigh quotient of the dilation direction r f_r + z f_z (size mode;
it moves the core, so it is evaluated with the pin released and reported separately); a statement whether the state is a
minimum in the solver's space and how soft its softest direction is (bears on the runs that stall at the iteration cap).

## Stage B — general energy evaluator  (script `two_tube_swap_dev/fn3d_cyl.py`)

A plain evaluator for an arbitrary unit field n(r, z, varphi): same P1 elements in (r, z), a uniform ring of M_phi points
in varphi with the varphi-dependence of each sector entered analytically, same weights (w = 1 - n3^2), same feedback
(on kern in J2iso only), same mu, lam, beta, eps term.
Deformation variables are tangent to the sphere, n = normalise(n0 + u e_f + v e_Phi), so nothing is singular at f = 0, pi.
Gates (all must pass before any Stage C number is used):
- B1 with u = v = 0 it reproduces the solver's E, J2a, J2iso_fb, J4 to rounding.
- B2 its gradient along f equals the solver's gradient.
- B3 the motions that must cost nothing have eigenvalue 0 within the grid error: translation in x (1 lobe, mirror-even),
  tilt about a horizontal axis (1 lobe, mirror-odd), translation in z (0 lobes, mirror-odd), rotation of n about n3
  (0 lobes, phase; exact at eps = 0).

## Stage C — sectors

Deformation ~ a(r, z) cos(m varphi) + b(r, z) sin(m varphi) in (u, v); sectors decouple by m because the base state is
axisymmetric. Each m is run mirror-even and mirror-odd.

| m | meaning | expectation |
|---|---|---|
| 0, v freed | phase leaves chi + varphi (tests the ansatz every run has used) | unknown — run FIRST |
| 0, mirror-odd | z-shift, twist along the tube | zero mode + unknown |
| 1 | shift, tilt | zero (gate B3) + unknown |
| 2 | elliptical squeeze | unknown |
| 3, 4 | ripples | unknown |
| 5 | where the five-fold term acts (repeat at eps = 0.5) | unknown |

Expected cost at 128^2: minutes to an hour per sector.

## Decisions (author-approved defaults unless changed)

1. Core pin: kept for m = 0 mirror-even (Stage A and the phase-freed sector); RELEASED for every other sector, since a bend
   or shift moves the core circle and the pin would forbid it.
2. A negative eigenvalue is reported, not judged: the framework describes the lepton as a saddle (claude-hopfion.md s0 (3)),
   so one unstable direction may be the expected answer. Report how many and their shapes.
3. Modes living on the pinned cusp node are flagged as grid modes, not interpreted (the base state is not exactly
   stationary there).
4. Far field: the tail's phase is an ansatz property (note (w)); a soft or negative mode living in the tail (R > ~20) is
   flagged as ansatz-related.

## Order

A -> B (gates) -> C with the phase-freed m = 0 sector first -> m = 1 gates -> m = 2 -> the rest.
Escalate to the 3D solver only if a sector with m >= 2 shows a negative mode that is not a pin or tail artefact.

## Revision 2026-11-16 (after building Stage B; see note (aa))

- Parity: the base is invariant under (z, varphi, n2) -> (-z, -varphi, -n2). For m >= 1 the two parity sectors are rotations
  of each other (identical spectra): run '+' only. For m = 0 they differ: '+' = solver's f-space + phase (vc odd in z),
  '-' = z-shift, n3-rotation, twist along the tube.
- The base state is NOT stationary in the phase (force 38 vs 0.017 in f, grid-independent; phase-only trial gains ~3%).
  Zero-mode gate B3 and all of Stage C are meaningless until the base is relaxed in the phase.
- NEW Stage B' (prerequisite for C): phase-relaxed axisymmetric base.
  1. Add a topology monitor (Hopf charge of the discrete field, or at least the winding of Phi around the core circle and
     around the axis) and log it every check; a run whose charge changes is discarded.
  2. Relax (uc, vc) in m = 0 '+' with the core pin kept (`phase_relax.py`), first phase-only to convergence, then both.
     Watch the node above the pin (uc reached 1.65 there in the free trial): decide with the author how the core is held.
  3. Re-balance (Derrick) and report E, V, radius against the ansatz values; re-check V = phi / beta*.
  4. Gate B3 on that state (zero modes -> 0 with h). Only then Stage C.
- Stage A remains valid as a statement about the solver's own space (it includes the penalty curvature at one node).

## Revision 2026-12-01 (reconciled with `(bb)`–`(mm)` and fresh-eyes audit)

- **Stage A DROPPED `[E]`:** Stopped 2026-11-21 on author instruction after 5.4 days without finishing the first `eigsh` (note `(hh)`). Gates A1/A2 kept; do not rerun as written. Also largely superseded because the 2D `Phi = chi + varphi` base is not stationary in the phase (note `(aa)`).
- **Stage B' superseded twice `[E/O]`:** The tangent-frame `phase_relax.py` Stage B' was first superseded by the 3D phase-free relaxation (notes `(cc)`–`(ff)`, which dropped `E` by `-4.52%` and shifted balanced `V` to `1.6105`), and is now being replaced cleanly in 2D by the equivariant `m(r, z) \in S^2` solver `papers/src_paper1/two_tube_axi_s2.py` (no prescribed `Phi = chi + varphi` ansatz, no penalty-held single-node cusp pin).
- **`J4` weight audit `[E]`:** The extra `w = 1 - n_3^2` factor inside `J4` (which Stage B `fn3d_cyl.py` copied from the 2D solver) was traced on 2026-12-01 to a Session 14->21 coding typo (`proof/src_old2/fn_session14.py:180` and `proof/src_old2/hopfion_section.tex:30-34` had unweighted `J4 = \int F^2`; `proof/src_old2/fn_standard_minimise_v2.py:27` introduced the `s2` typo, retroactively named `J4_second_tube_factor` in `proof/layer10.py`). Combined with Born-Infeld saturation of `J2iso_fb`, `w` in `J4` removes core stiffness at `n_3 = -1` (producing the same-pole `\Delta\Phi \sim \pi` saturation breakdown in the `256^3` feedback link run, `n_saturated` up to `2327`, `149` core specks).
- **Stages B3 & C deferred `[O]`:** Gate B3 (zero modes) and Stage C (multi-lobe curvature sectors `m = 0..5`) are **deferred** until:
  1. `papers/src_paper1/two_tube_axi_s2.py` produces clean, stationary, Derrick-balanced equivariant base states comparing unweighted `J4 = \int F^2` vs `w`-weighted `J4 = \int w F^2` (keeping the underlying two-tube vortex field distinct from its resulting energy-density "smoke ring") and computes `E(A_{2,1})` vs `2 E(Q=1)`; and
  2. The author settles the `J4` choice (unweighted vs weighted), after which `fn3d_cyl.py` would be updated to match if unweighted `J4` is chosen.

## Status

- [x] **Stage A** — **DROPPED** 2026-11-21 (author): 5.4 days, first `eigsh` unconverged; gates A1/A2 kept only (note `(hh)`). Do not rerun as written.
- [x] **Stage B** — Evaluator `fn3d_cyl.py` built and gated (B1, B2, pointwise algebra pass; note `(aa)`). Note: currently uses `w`-weighted `J4`; update if unweighted `J4` is adopted.
- [~] **Stage B'** — **SUPERSEDED**: `phase_relax.py` was superseded by 3D relaxation (notes `(cc)`–`(ff)`) and is now being replaced cleanly by the 2D equivariant `m(r, z) \in S^2` solver `papers/src_paper1/two_tube_axi_s2.py`.
- [ ] **Gate B3** — **DEFERRED** pending a clean stationary equivariant base from `two_tube_axi_s2.py` and the author's unweighted vs weighted `J4` decision.
- [ ] **Stage C** — **DEFERRED** (`fn3d_cyl.py spec <m> <+|->` sectors) pending Gate B3 on the clean equivariant base and the `J4` choice.
