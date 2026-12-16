"""Static two-tube torus (gamma = 0) on the stretched, compactified 256x256 grid (r_i = a xi/(1 - xi), a = 29, R0 = 3 on node
24, last node r ~ 7400 = infinity), f bounded to [0, pi], warm-started from a bounded uniform-grid field.
Inputs (Paper I, not graph-derived): mu = 3 - phi, lam = phi^6. Usage: python3.11 two_tube_swap_stretched_run.py BETA WARM.npz"""
import json, sys, time
import numpy as np, torch
import two_tube_swap_solver as S
beta, warm = float(sys.argv[1]), sys.argv[2]
G = S.Grid(256, R0=3.0, M=8, stretch=29.0, gamma_pins=True)
d = np.load(warm)
f = S.resample(d['f'], d['r'], d['z'], G); f, _ = G.apply_bc(f, 0 * f)
t0 = time.time()
logf = open(f'data/two_tube_swap_stretched256_beta{beta:g}.log', 'w')
log = lambda s: (logf.write(s + '\n'), logf.flush())
f, _, hist = S.relax(G, f, 0 * f, beta, relax_gamma=False, max_iter=6000, tol=1e-7, log=log, every=200)
E, I = S.energy(G, f, 0 * f, beta); I = {k: float(v) for k, v in I.items()}
F = f.numpy(); R = G.r.numpy()
Rr, Zz = np.meshgrid(R, G.z.numpy(), indexing='ij'); Rs = np.sqrt(Rr ** 2 + Zz ** 2)
far = {f'f_at_R{int(x)}_10deg': float(np.interp(x, Rs[:, 0], F[:, 0])) for x in (8, 20, 50, 100)}
res = dict(beta=beta, E=float(E), **I, V=I['J2iso_fb'] / I['J2a'], J4_over_J2a=I['J4'] / I['J2a'],
           derrick_residual_fixedR0=(I['J2a'] + S.MU * I['Jvir'] - S.LAM * I['J4']) / (S.LAM * I['J4']),
           rel_grad=hist[-1][2] / hist[0][2], iters=hist[-1][0], f_range=[float(F.min()), float(F.max())],
           pin_neighbours_r=[float(F[G.iR0 - 1, 0]), float(F[G.iR0 + 1, 0])], far_field_midplane=far, t=time.time() - t0)
np.savez(f'data/two_tube_swap_stretched256_beta{beta:g}.npz', f=F, r=R, z=G.z.numpy(), beta=beta)
json.dump(res, open(f'data/two_tube_swap_stretched256_beta{beta:g}.json', 'w'), indent=1)
print(json.dumps(res, indent=1))
