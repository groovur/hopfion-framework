"""Are the flats of the compact boundary lattice-pinned? Same 256^2 stretched grid (a = 29) as the P1 run, same beta = 2.6,
eps 0.5, fb-aniso; only the stencil changes: bilinear Q1 with 2x2 Gauss quadrature (no diagonal split, no hourglass mode).
Warm start: the P1-relaxed field on this grid. Flats that move or change angle -> pinned by the P1 stencil; flats that stay -> physical."""
import json, os, sys, time
import numpy as np, torch
sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
import two_tube_swap_solver as S
torch.set_num_threads(4)
OUT = 'runs/stencil_q1_beta2.6'; os.makedirs(OUT, exist_ok=True)
G = S.Grid(256, R0=3.0, M=8, stretch=29.0, gamma_pins=True)
W = np.load('runs/hump256_fb_eps0.5_smooth/scan_beta2.6.npz')
kw = dict(eps=0.5, fb_aniso=True)
f, g = G.apply_bc(torch.from_numpy(W['f']), 0 * torch.from_numpy(W['f']))
t0 = time.time(); log = open(f'{OUT}/relax.log', 'w')
f, _, hist = S.relax(G, f, g, 2.6, relax_gamma=False, max_iter=6000, tol=1e-9, every=500, stencil='q1',
                     log=lambda s_: (log.write(s_ + '\n'), log.flush()), energy_kw=kw)
E, I = S.energy(G, f, 0 * f, 2.6, stencil='q1', **kw)
F = f.numpy(); r, z = G.r.numpy(), G.z.numpy()
np.savez(f'{OUT}/field.npz', f=F, r=r, z=z, beta=2.6)
res = dict(iters=int(hist[-1][0]), seconds=time.time() - t0, E=float(E), V=float(I['J2iso_fb'] / I['J2a']),
           J4_J2a=float(I['J4'] / I['J2a']), derrick=S.derrick_residual(I))
json.dump(res, open(f'{OUT}/result.json', 'w'), indent=1); print(res, flush=True)
