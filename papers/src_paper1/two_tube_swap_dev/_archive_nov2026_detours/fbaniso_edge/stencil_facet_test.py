"""Are the flats of the compact boundary lattice-pinned? Relax beta = 2.6 (eps 0.5, fb-aniso) with Paper I's central
(np.gradient) stencil on a UNIFORM grid (h = 0.05, box 12.8, nodes r = h(i + 1/2) as in Paper I), warm-started from the 512^2 P1 field, and
compare the edge contour with the P1 runs. Facets that move or change angle -> pinned by the P1 stencil; facets that stay -> physical."""
import json, os, sys, time
import numpy as np, torch
sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
import two_tube_swap_solver as S
torch.set_num_threads(4)
OUT = 'runs/stencil_central_beta2.6'; os.makedirs(OUT, exist_ok=True)
G = S.Grid(256, h=0.05, R0=3.0, M=8, axis_node=False, gamma_pins=True)   # Paper I nodes r = h(i + 1/2): no node on the axis
W = np.load('runs/refine_N512_a29/beta_ref.npz')
f = S.resample(W['f'], W['r'], W['z'], G)
kw = dict(eps=0.5, fb_aniso=True)
f, g = G.apply_bc(f, 0 * f)
t0 = time.time(); log = open(f'{OUT}/relax.log', 'w')
f, _, hist = S.relax(G, f, g, 2.6, relax_gamma=False, max_iter=6000, tol=1e-9, every=500, stencil='central',
                     log=lambda s_: (log.write(s_ + '\n'), log.flush()), energy_kw=kw)
E, I = S.energy(G, f, 0 * f, 2.6, stencil='central', **kw)
F = f.numpy(); r, z = G.r.numpy(), G.z.numpy()
np.savez(f'{OUT}/field.npz', f=F, r=r, z=z, beta=2.6)
cb = float(np.abs(F[1:-1, 1:-1] - 0.25 * (F[2:, 1:-1] + F[:-2, 1:-1] + F[1:-1, 2:] + F[1:-1, :-2])).max())   # checkerboard indicator
res = dict(iters=int(hist[-1][0]), seconds=time.time() - t0, E=float(E), V=float(I['J2iso_fb'] / I['J2a']),
           J4_J2a=float(I['J4'] / I['J2a']), derrick=S.derrick_residual(I), max_local_roughness=cb)
json.dump(res, open(f'{OUT}/result.json', 'w'), indent=1); print(res, flush=True)
