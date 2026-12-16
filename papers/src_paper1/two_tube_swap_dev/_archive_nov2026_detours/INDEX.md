# Archive: Late-Oct / Nov 2026 Two-Tube Detours

Archived on 2026-12-01 from `papers/src_paper1/two_tube_swap_dev/` (114 files) and `papers/src_paper1/runs/` (20 run directories + 1 queue log). Nothing was deleted; all obsolete/retired rabbit-hole scripts, logs, plots, and run artifacts were moved here to keep the active workspace clean.

See `notes/two_tube_swap_solver.md` and `notes/two_tube_handoff_2026-11-16.md` for full context and dated logs.

---

## Archive Structure

### `fbaniso_edge/` (27 files — from `two_tube_swap_dev/`)
Retired `--fb-aniso` (anisotropic feedback on `J2a`), compact-edge/"octagon" lattice-pinning tests, stencil comparisons, and Morse critical-point counts (Oct 29 – Nov 10). Retired in note (k)/(l) when the author adopted feedback on `J2iso` only (`--fb-aniso` retired; edge shown to be a lattice-pinned one-cell artefact).
- `two_tube_swap_fbaniso.py` — initial anisotropic-feedback prototype.
- `edge_bound_test.py` — lower-bound (`f >= 0`) test on the high-`beta` one-cell edge.
- `stencil_facet_test.py`, `stencil_q1_test.py` — central vs bilinear Q1 stencil checks for P1 facet pinning.
- `morse_count.py`, `morse_count.npy` — meridian energy-density critical-point counts on `--fb-aniso`/`xi` fields.
- `reliability128.py`, `rel128_beta2_{compact,smooth}.{npz,json,log}`, `rel128_beta2.6_{compact,smooth,in,out}.{npz,json,log}` — 128² `fb-aniso, eps=0.5` multi-start reliability runs demonstrating hysteresis / lattice pinning.
- `local_hysteresis.png` — hysteresis comparison plot (`local_beta2.6_from_smooth`).
- `notes_archive_fbaniso_edge_2026-11-10.md` — archived lab notes from the retired `--fb-aniso` edge investigation.

### `medium_xi_env/` (5 files — from `two_tube_swap_dev/`)
Retired nonlocal medium (`xi > 0` screened kernel) and ambient-density (`rho_env`) environment-scan artifacts (Nov 6 – Nov 9).
- `two_tube_swap_solver.pre_rhoenv.py` — pre-`rho_env` backup snapshot of `two_tube_swap_solver.py`.
- `medium_xi_compare.png`, `medium_xi045_hysteresis.png`, `medium_xi0708_hysteresis.png` — nonlocal medium (`xi = 0.45, 0.708, 1.2`) plots.
- `env_scan.png` — `rho_env` environment-scan plot.
*(Corresponding run directories live in `runs/` below.)*

### `swap_and_hessian/` (36 files — from `two_tube_swap_dev/`)
Early Oct 26–29 `two_tube_swap_*` prototypes (fixed `lam = phi^6`, pre-adopted-functional scans), pinned-`gamma` swap sweeps (`swap_eps*`), and the dropped Stage A Lanczos Hessian (`hessian_axi*`).
- `two_tube_swap_{stage1,beta_scan,bound_check,stretched_run,continue,scan256,balanced,tube_modes,eps_queue,exchange,weighted}.py` (11 scripts) — early Oct 26–29 uniform/stretched-grid `gamma`-Hessian, `beta`-scan, `eps`-scan, and density-weighted inertia prototypes.
- `swap_sweep.py`, `swap_eps0.{json,log}`, `swap_eps0_k0..8.npz`, `swap_eps0.5.{json,log}`, `swap_eps0.5_k0..8.npz` (23 files) — Nov 14–15 pinned-`gamma` (`gamma = 0` at core pin) swap sweeps, superseded by rigid tilt (`rigid_relaxed.py`) and 3D work (`src_paper13/two_tube_link3d.py`).
- `hessian_axi.py`, `hessian_axi.log` (2 files) — Stage A 2D Lanczos Hessian; ran 5.4 days without converging and dropped by the author on 2026-11-21 (note (hh)).

### `numerology_scans/` (46 files — from `two_tube_swap_dev/`)
Nov 10–13 parameter-map, golden-torus/partition, selector-extremum (`S1`), and `V = phi` root-finding scans (plus the early fixed-`lam = phi^6` `baseline128` convergence runs that seeded `balanced_map.py`). Kept together here because `balanced_tied.py`, `balanced_vphi.py`, `balanced_vphi256.py`, and `extremum_scan.py` all import `balanced_map.py`.
- `baseline128.py`, `base128_beta2.2795_{in,out,rational,relaxed}.{npz,json,log}` (13 files) — Nov 10–11 128² convergence check at fixed `lam = phi^6, beta = 2.2795` (note (m)); warm start for `balanced_map.py`.
- `balanced_map.py`, `map_lam.{json,log}`, `map_lam_mu1.3820_lam*.npz` (5), `map_mu.{json,log}`, `map_mu_mu*_lam17.944.npz` (5) (15 files) — `(mu, lam)` map testing golden-torus and energy-partition targets (note (n); targets not met).
- `balanced_tied.py`, `tied_mu1.3820.{npz,json,log}` (4 files) — balanced state at Paper I's `beta*/phi^6` ratio (note (o)); warm start for `balanced_vphi.py`.
- `balanced_vphi.py`, `balanced_vphi256.py` (2 files) — `V = phi` root-finding scripts that generated the reference base states `vphi_mu1.3820.*` and `vphi256_mu1.3820.*` (those output files remain in place in `two_tube_swap_dev/`).
- `extremum_scan.py`, `extremum_{down,up}.{json,log}`, `extremum_down_r*.npz` (4), `extremum_up_r*.npz` (3) (12 files) — selector-extremum `S1` scan along `beta/lam` (note (r)).

### `runs/` (21 entries — from `papers/src_paper1/runs/`)
All `--fb-aniso`, `eps = 0.5`, nonlocal medium `xi`, `rho_env`, and stencil-facet run directories (plus queue log) from Oct 30 – Nov 9:
- `quick_fb_eps0/`, `quick_fb_eps0.5/`, `quick_fb_eps1/`, `stage2_quick_queue.out` — 64² `--fb-aniso` pipeline runs.
- `hump256_fb_eps0.5/`, `hump256_fb_eps0.5_smooth/`, `local_beta2.6_from_smooth/`, `fbaniso_off_beta2.6/` — 256² `eps = 0.5` edge/hump & control runs.
- `refine_N256_a8/`, `refine_N512_a29/` — 256²/512² `--fb-aniso` edge-refinement runs.
- `stencil_central_beta2.6/`, `stencil_q1_beta2.6/` — central and Q1 stencil facet-test runs.
- `medium_xi0.45_beta2.6/`, `medium_xi0.45_beta2.6_from0.708smooth/`, `medium_xi0.708_beta2.6/`, `medium_xi0.708_beta2.6_from1.2/`, `medium_xi1.2_beta2.6/`, `medium_xi1.2_beta2.6_N128_fromlocal/` — nonlocal medium `xi` runs.
- `env_bre0.3_beta2.6/`, `env_bre1_beta2.6/`, `env_bre3_beta2.6/` — `rho_env` environment-scan runs.

---

## What Stayed In Place

- **`papers/src_paper1/`**: All original Paper 1 reproduction scripts/data, `two_tube_swap_solver.py`, `two_tube_swap_sparse.py`, `two_tube_axi_s2.py`, and other top-level files untouched.
- **`papers/src_paper1/runs/quick/`**: Kept in place as the sole clean baseline (`fb_aniso=false, eps=0`) 64² pipeline run.
- **`papers/src_paper1/two_tube_swap_dev/`** (34 active/reference files):
  - `vphi_mu1.3820.{npz,json,log}` and `vphi256_mu1.3820.{npz,json,log}` — reference 128² / 256² balanced `V = phi` base states (used by `papers/src_paper13/two_tube_link3d.py` and the handoff).
  - `fn3d_cyl.py`, `fn3d_checks.py` — Stage B/C general 3D cylindrical tangent-frame evaluator (`notes/two_tube_curvature_test_plan.md`).
  - `phase_relax.py`, `phase_relax_N128_{v,uv}.{npz,log}` — note (aa) phase-relaxation check.
  - `rigid_relaxed.py`, `rigid_rotation.py`, `rigid_g{0.125,0.25,0.375,0.375_N256,0.5,0.5_N256}.{npz,json,log}` — adopted-functional relaxed rigid-tilt barrier curve (notes (v)–(z)).
  - `far_field.py` — adopted-functional far-field decay diagnostic (note (w)).
