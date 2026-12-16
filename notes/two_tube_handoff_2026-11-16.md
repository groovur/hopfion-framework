# Two-tube swap / curvature work — handoff for the next session (written 2026-11-16, reconciled 2026-12-01)

Read this first, then `notes/two_tube_swap_solver.md` entries `(aa)`–`(mm)` (earlier background in `(k)`–`(z)`; next entry is `(nn)`) and `notes/two_tube_curvature_test_plan.md`.
Everything below is a pointer or a rule; the numbers live in the notes and the json files.

## Standing rules (do not relax these)

- No edits to papers. No git commits or staging. No `caffeinate`. Use `python3.11`.
- Do not restart a background job that was killed without asking the author.
- Discuss before building. Record only what the author says. Trust the author's direct observation over an inference.
- The lepton is TWO tubes; never reduce the field to one radial profile. The checkerboard in old saddle fields is deliberate.
- No `--fb-aniso` anywhere. Do not re-investigate the edge/"octagon", the xi medium, or the wide f = pi core (note (k)).
- Never start a production run from the rational profile. Flag any state with more than 2 nodes at f > 3.13.

## Where things stand

- Functional: `E = J2a + mu J2iso_fb + lam J4`, feedback on `J2iso` only, `eps = 0` baseline, `mu = 3 - phi`.
  - `[E]` **2026-12-01 audit:** the `w = 1 - n_3^2` factor inside `J4` used throughout `(a)`–`(mm)` was traced to a Session 14->21 coding typo (see audit section below). Unweighted `J4 = \int F^2` vs `w`-weighted `J4 = \int w F^2` is now the primary head-to-head test before any further 3D link runs.
- Prior 2D ansatz base state: `papers/src_paper1/two_tube_swap_dev/vphi_mu1.3820.npz` (128^2) and `vphi256_mu1.3820.npz`
  (256^2). Relaxed + Derrick-balanced within the prescribed `Phi = chi + varphi` ansatz, `V = phi`. `beta* = 0.430 +- 0.002`
  is FITTED by `V = phi`, not derived.
  - `[E]` Notes `(aa)`, `(cc)`–`(ff)`: this base is NOT stationary in the phase (phase force 38.8 vs 0.017 in `f`). Freeing the phase in 3D drops `E` by `-4.52%` and shifts balanced `V` to `1.6105` at the 2D `beta*`; every `(k)`–`(z)` number is ansatz-level.
- Swap (within the `Phi = chi + varphi` ansatz): a uniform `gamma_0 = pi` is exactly degenerate with `gamma_0 = 0` and equals
  the same knot turned over times `n -> -n` (note `(v)`). Relaxed rigid-tilt curve (notes `(x)`–`(z)`): `+2.0%` at `22.5 deg`,
  tops `~+3.9%` near `67/113 deg`, shallow well at `90 deg` (`+3.55%` at 256^2, dip `0.33%` on both grids).
- Two different "two-tube" pictures exist — do not mix them, and keep the underlying two-tube vortex field separate from its
  resulting energy-density "smoke ring":
  1. Solver / proof graph layers 3, 10, 13: inner (`n_3 < 0`) and outer (`n_3 > 0`) halves of ONE Hopf field (fibres all of one
     handedness). Measured (note `(bb)` `[E]`): FN Hopf charge 1 (`= Q_DFH 2` in the author's notation; the author holds that
     (1) is the intended two-tube lepton).
  2. `notes/magnetism_moment_2I_vacuum.md` (2026-10-23, author's lead C): two genuine linked tubes with OPPOSITE unit windings
     `(+1, -1)`, `Q = w_1 + w_2 + 2 Lk = 2` (FN charge 2, charge carried by linking). C is ALSO two tubes (`Q_DFH` counts
     tubes; never write `"Q_DFH 4"`; author prefers preimage-circle language). Author (2026-11-17): "without df they collapse,
     but the framework is density feedback" — in the weighted-`J4` 256^3 runs `(kk)`–`(mm)`, both `beta = 0` and feedback
     unlinked into two separate `-1` tubes by step 6000 `[E as run]`, but the 2026-12-01 audit traced a core-stiffness
     breakdown in the feedback run to the extra `w` in `J4` `[E]`.
- Postulates, NOT results `[O]`: `n` is a headless director; "measurement" = an interaction that supplies an axis. The author
  has not ruled on director vs vector. Do not write either as established.
- Far field (note `(w)` `[E]`): `cos(latitude)` pattern, power `~2.35`; the power is set by the solver's prescribed phase, so
  do not build two-knot interaction energies from it.

## Chronological status: `(aa)`–`(mm)` and 2026-12-01 audit

| Entry | Date | Tag | Summary & supersession |
|---|---|---|---|
| `(aa)` | 2026-11-16 | `[E/O]` | Stage B evaluator `fn3d_cyl.py` gated (B1/B2 pass). Base is NOT stationary in phase (force 38.8 vs 0.017 in `f`; phase-only trial `-2.93%`; free `uv` `-8.6%` is NOT a result, topology unchecked). Blocked Gate B3 / Stage C. |
| `(bb)` | 2026-11-17 | `[E]` | 2D solver field has FN Hopf charge `Q = 1` (`= Q_DFH 2`); lead-C link has `|Q| = 2`. 3D evaluator `papers/src_paper13/two_tube_link3d.py` gated against 2D field. |
| `(cc)` | 2026-11-17 | `[E/O]` | 3D relaxation of 2D knot (`N=128` stretched, 8-corner average — 8-corner average is to be KEPT, author 2026-11-21): 300 steps, `E -3.82%`, `Q` kept, axisymmetric. |
| `(dd)` | 2026-11-17 | `[E/O]` | 3000 more 3D steps of 2D knot: `E -4.45%` (`D = -0.024`), `Q = 0.9981` kept, axisymmetric from axisymmetric start. Superseded in `E`/`V` by `(ff)`. |
| `(ee)` | 2026-11-18 | `[E]` | Exact grid-rescale size balance (`h0 -> s h0`, FD matches `D lam J4` to 5 digits) + lead-C `(+1,-1)` link builder gated on stretched grid. |
| `(ff)` | 2026-11-18 | `[E/O]` | Size-balanced 3D knot (`128^3`): `V = 1.6105` at `D = 0` (2D: `phi = 1.6180`), `E = 2551.6` (`-4.52%` vs 2D), `Q = 0.9981`. Superseded Stage B' (`phase_relax.py`) as the phase-relaxed route; shows 2D `V = phi` / `beta*` is ansatz-level. |
| `(gg)` | 2026-11-18 | `[E]` | First `128^3` `(+1,-1)` link runs (`fb` and `beta = 0`): BOTH INVALID (`Q` leaked to `-1.75`/`-1.84`). Initial coarse-zone attribution revised by `(ii)`/`(jj)`. |
| `(hh)` | 2026-11-21 | `[E]` | Stage A (`hessian_axi.py`) DROPPED by the author after 5.4 days without finishing first `eigsh`; gates kept only. Do not rerun as written. |
| `(ii)` | 2026-11-26 | `[E]` | Node-weight lattice loophole found in 3D: one-cell pole flips (`+e_3 <-> -e_3`) had `w = 0` at both ends (`E/area ~ mu h / beta -> 0` under refinement). Explained `(gg)` `fb` escape (`583` pole links); `(cc)`–`(ff)` unaffected (`0` pole links). |
| `(jj)` | 2026-11-26 | `[E]` | Per-link weight `w_i = 1 - n_3(c) n_3(c+e_i)` adopted in `two_tube_link3d.py` (author-approved); pole-flip loophole closed, `(ff)` robust to it. `256^3` (`h0 = 0.15`, `A = 12.2`) lead-C pair launched. Rule: any checkpoint with `pole_links > 0` is invalid. |
| `(kk)` | 2026-11-27 | `[E/O]` | `256^3` lead-C pair at step 3000 (unconverged, `Q = -1.999`, `pole_links = 0`). Addendum (`preimage_links.py`): at step 3000, `beta = 0` had unlinked into two `-1` tubes (`Lk = 0`), while `fb` cores were fused with `S` preimages still linked (`Lk = -1`). Addendum status superseded by `(ll)`. |
| `(ll)` | 2026-11-28 | `[E/O]` | `fb` continuation (`step 4500`): `fb` ALSO unlinks into two separate `-1` tubes (`Lk = 0`, `share = -1, -1`), superseding `(kk)` addendum. `n_saturated` rose to `2182`, `n_core` up to `67`. |
| `(mm)` | 2026-11-29 | `[E/O]` | Continuations finished (total 6000 steps each): both `fb` and `beta = 0` end as two separate, unlinked `-1` tubes (`Lk = 0`). Confirms `(ll)`; `beta = 0` near stationary, `fb` still relaxing (`E = 6065.4`, `D = -0.071`). |
| `(nn)` | 2026-12-01 | `[E/O]` | Built & gated 2D equivariant `m(r,z) in S^2` solver (`two_tube_axi_s2.py`; Battye-Sutcliffe `Q=1` `1.2240`, `A_{2,1}` `1.9987`). Proved weighted `w J4` is pole-singular even at `Q=1` for `beta > 0` (`max beta g^2` 64–692, `jump > 1`), whereas unweighted `J4 = int F^2` is smooth to `N=256` (`jump` halves `0.095 -> 0.047`, `V = phi` at `beta* = 0.694 +- 0.001`, `J4/J2a = 0.22564`, `-0.69%` vs WZW). Exposed dimensionful-units bug in `(o)-(q)`'s "-18% LSC" claim. `E(A_{2,1}) / (2 E(Q=1)) = 0.815` (`p4=0`). Rabbit-hole scripts archived. |
| `(oo)` | 2026-12-01 | `[E]` | Built & gated exact sparse cylindrical 3D Hessian (`two_tube_axi_stability.py`; FD gate `rel ~ 1e-9`). Proved unweighted-`J4` `Q_DFH = 2 (FN Q = 1)` lepton is **linearly stable in full 3D across `m = 0..5`** at both `beta* = 0.697` and `beta = 0` (`m0_even` & `m2..5` strictly positive; `m0_odd`/`m1_I` Euclidean zero-mode shifts converge cleanly to 0 across `N = 64 -> 96 -> 128`; internal target tilt `R_2` positive `+8.14e-4`). Stale `-18%` LSC text cleaned in `(c),(o)-(q)`. |
| `(pp)` | 2026-12-01 | `[E/O]` | Upgraded & gated `two_tube_link3d.py` with unweighted `J4 = int F^2` (`p4 = 0`, FD `6.1e-10`, 4× `O(h^2)` convergence) and ran 2×2 `N = 128` link suite (`(0,0)` & `(+1,-1)` × `fb`/`beta=0`, `--snap 150`). Symmetric `(0,0)` links merge cleanly into `A_{2,1}` both with `fb` (`E=4712`, `Q=-1.998`, `mbg2=0.92`, `nsat=0`) and `beta=0` (`E=5121`, `Q=-1.998`). Opposite-winding `(+1,-1)` at `beta=0` unlinks cleanly into two separate `Q=-1` hopfions (`Lk=0.000`, `E=6301`, `Q=-1.990`). `(+1,-1)` with `fb` is **INVALID** at `N=128` (coarse-zone `h=0.48` antipodal pinch at `x=+-9.28`, `|Q-Q0|>0.15` guard tripped at step 300). |
| `(qq)` | 2026-12-01 | `[E/O]` | Step 3 (`two_tube_axi_step3.py`, Gate `I1` passed to `1e-15..1e-9`) on smooth unweighted-`J4` `Q_DFH = 2` lepton: (3A) tight `beta`-sweep + `N=256` verification pins `beta* = 0.6944` (`beta*/lam = 0.03870`, `V = 1.61802`, `J4/J2a = 0.22561`, `-0.70%`), revealing a saturation crossover in `beta in [0.38, 0.65]` (`R_core` min `-1.9%` at `~0.38`, `J4/J2a` max `-0.46%` at `~0.58`, `max(beta g^2)=1` at `~0.62`, `R_E` min `3.930` at `~0.63`); (3B) `mu`-sweep along `V = phi` shows near-universal `Jvir/Jfb = 1.358..1.369`, `mbg2 = 1.06..1.21`, with `J4/J2a` crossing exact LSC at `mu ~ 1.396` (`+1.0%` from `3 - phi`); (3C) `A_5` icosahedral term `eps*(1 - I_6)` gives immediate Yukawa tail localization, closes `-0.7%` LSC gap at `eps ~ 1.1e-4`, and drives a small, rigid 3D `m = 5` pentagonal outer-skirt tilt (`1.524 rad/eps` at `r = 10.2`, `0.87 deg` at `eps = 1e-2`). Production `N = 256` `w1m1_fb` launched (`1500` steps, `h0 = 0.1631`, `--snap 150`). |
| `(rr)` | 2026-12-02 | `[E/O]` | Production `N = 256` unweighted-`J4` `(+1, -1)` feedback run (`1500` steps, `4.09 h`): numerically spotless (`Q = -1.9805`, `pole_links = 0`, `n_saturated` peaked `221` and relaxed to `3`, `jump_max = 0.895`, `n_core = 2`, zero core shattering). Still mid-relaxation (`E = 9666`, `D = +0.608`, flow time `~3.8` since `dt ~ h^2`), and `preimage_links.py` at step 1500 matches `w1m1_b0` step 150 (`E = 9622`) one-for-one (`S` still `Lk = -1`, `q1` & `q3` already unlinked `Lk = 0`, `q2` 1 component, all cross `Lk = -2`, `branch = 0`, `odd = 0`). |
| `(ss)` | 2026-12-03 | `[E]` | Continuation `p4_0_w1m1_fb_N256_c2` (`3000` more steps, total `4500`, `--dtfac 0.028`, `8.49 h`, `nrej = 3`): **cleanly unlinks into two separated `Q = -1` hopfions** (`Lk = 0.000` on ALL 4 preimages `S, q1, q2, q3`, `branch = 0`, `odd = 0`, all 6 cross `Lk = -2.000`; `S` centers `(+6.18, 0, 0)` & `(-6.73, 0, 0)` with per-loop shares `-1.000, -1.000`; `E = 6350.4`, `V = 1.667`, `D = -0.072`, `Q = -1.9940`, `pole_links = 0`, `n_core = 2`, zero shattering). Unlinking bracketed in `c2` steps `300 -> 600` (`total 1800 -> 2100`). Closes the 2×2 unweighted-`J4` `FN Q = 2` link suite: `(0,0)` merges to `A_{2,1}`, `(+1,-1)` unlinks into two `Q = -1` hopfions (both with and without feedback). |
| `(tt)` | 2026-12-03 | `[E/O]` | Exact simultaneous `(V = phi, LSC)` continuum root (`N = 128` & `N = 256` agree to 4–5 digits) for the unique lowest `2I`-invariant potential `eps*(1 - I_6(n))` (Molien `dim(V_l^I) = 0` for `l = 1..5`, `1` for `l = 6`): `beta* = 0.6855 +- 0.0005` (`beta*/lam = 0.03820`), `eps* = (1.42 +- 0.03)e-4` (`eps* lam = 2.55e-3`), `eps* Jpot = 3.85` (`0.131%` of `E = 2939.8`), `xi_Yukawa = 30.44` (`8.06 R_core`), 3D `m = 5` tilt `0.012 deg`, locking `s_opt = 2^(1/6)` identically while leaving the Hopf-fibre photon massless (`tilde_eps*` is fitted, not derived). |

### 2026-12-01 fresh-eyes audit findings

1. **`w = 1 - n_3^2` in `J4` is a Session 14->21 coding typo `[E]`:** `proof/src_old2/fn_session14.py:180` and `proof/src_old2/hopfion_section.tex:30-34` used the unweighted Faddeev quartic `J4 = \int F^2`. The extra `s2 = 1 - n_3^2` factor appeared in `proof/src_old2/fn_standard_minimise_v2.py:27` (the same typo) and was retroactively named `J4_second_tube_factor` in `proof/layer10.py`.
2. **Core-stiffness breakdown under density feedback `[E]`:** Combined with Born-Infeld saturation of `J2iso_fb`, multiplying `J4` by `w = 1 - n_3^2` removes core stiffness at the south pole `n_3 = -1`. In the `256^3` feedback run `(kk)`–`(mm)`, this drove a same-pole `\Delta\Phi \sim \pi` saturation breakdown (`n_saturated` peaked at `2327` at step 4200, `n_core` peaked at `149` core specks at step 5000), which is completely invisible to `pole_links` (which detects only opposite-pole `+1 <-> -1` jumps).
3. **Curvature plan & 3D runs reconciled `[O]`:** Stage A is DROPPED (`(hh)`). Stage B' (`phase_relax.py`) was superseded by 3D `(cc)`–`(ff)` and is now being replaced cleanly by the 2D equivariant `m(r, z) \in S^2` solver. Gate B3, Stage C, and any further `256^3` 3D link runs are deferred until the clean equivariant base and the unweighted vs weighted `J4` question are resolved.

## Active next direction

- Clean 2D equivariant `m(r, z) \in S^2` solver: `papers/src_paper1/two_tube_axi_s2.py` (removes the prescribed `Phi = chi + varphi` ansatz and the penalty-held single-node core pin cleanly in 2D).
- Compare unweighted `J4 = \int F^2` vs `w`-weighted `J4 = \int w F^2` head-to-head on stationary, Derrick-balanced equivariant states.
- Separate the underlying two-tube vortex field cleanly from its resulting energy-density "smoke ring".
- Compute `E(A_{2,1})` vs `2 E(Q=1)` before launching any further `256^3` 3D link runs (when 3D runs resume in `papers/src_paper13/two_tube_link3d.py`, keep the 8-corner average per author 2026-11-21).
- Next log entry in `notes/two_tube_swap_solver.md` is `(uu)`.

## How to work on this without going wrong

1. One question per run. Before launching, write down what number would change your mind. If you cannot, do not launch.
2. Time 20–40 iterations first and extrapolate. 128^2 relaxations take ~1–2 h, 256^2 ~3–4 h per leg, and hit the 3000 cap;
   judge convergence by the stored energy history, never by the "converged" flag alone.
3. Every energy comparison must be like-for-like: same grid, same M, same (mu, beta/lam), each state Derrick-balanced
   (|D| < 1e-3), energies compared as E sqrt(lam_ref/lam). `rigid_relaxed.py` does this; copy its pattern.
4. A number at one grid is "128^2, as run". Call it firm only after a 256^2 point or a second start agrees.
5. An unrelaxed evaluation is an upper bound and can be far off (rigid tilt: 22% unrelaxed vs 3.8% relaxed). Say so.
6. Before quoting a match to phi, 1/phi, sqrt5, 4, ...: check whether it follows algebraically from V = phi or from how the
   field is built. Most have (notes (r), (s), (v)). Coincidence within a few % is not evidence.
7. Verify any hand algebra with a 5-line numeric check before writing it into a note.
8. New code needs a gate that it reproduces a known number (energy of the base field, a finite-difference check, a zero
   mode) BEFORE its first new result is read.
9. Known code traps: `_node_mass_cached` keys on `id(grid)` (stale across grids — call `integrals()` directly);
   `Grid.apply_bc` zeroes gamma on pinned rows (override it for uniform gamma, as `rigid_relaxed.py` does); the energy has a
   penalty outside 0 <= f <= pi, so finite-difference steps above ~1e-4 are unreliable; the json key `inner_volume` in the
   swap sweeps is K_0, not a volume.
10. Log each finished result as the next lettered entry in `notes/two_tube_swap_solver.md` (next is `(nn)`) in the existing
    format, with `[E]`/`[I]`/`[O]` tags and an explicit `CAVEATS` line. When a result replaces an earlier one, say which.
11. If a result looks surprising or too good, stop and report it with the raw numbers rather than building on it.
12. When unsure what the author means by a physical picture, ask one short question instead of choosing an interpretation.

## Open items the author has not decided

- Unweighted `J4 = \int F^2` vs `w`-weighted `J4 = \int w F^2` (to decide after the `two_tube_axi_s2.py` head-to-head comparison and `E(A_{2,1})` vs `2 E(Q=1)` check).
- Director vs vector for n. Whether the physical swap is the internal rotation or the spatial flip.
- Whether to record in the graph: the S_eff-vs-L_kin ambient-density note; the 33-sigma and 0.22% remarks on the alpha node;
  the 1/(3 pi) vs 2/(3 pi) running coefficient in Paper IV (needs the author's check).
- Author review of the three draft layer-14 nodes.
