"""Stage 1 of the swap experiment: does the stationary two-tube field develop gamma != 0 on its own?
Relax f at gamma = 0 (coarse-to-fine), then relax (f, gamma) from a small seed at the core, and report where gamma sits
and which integrals change. Inputs (Paper I, not graph-derived): mu = 3 - phi, lam = phi^6; beta given on the command line.
Usage: python3.11 two_tube_swap_stage1.py BETA NMAX   (NMAX = 64 or 128; box 32 in both)."""
import json
import sys
import time

import numpy as np
import torch

import two_tube_swap_solver as S

beta, NMAX = float(sys.argv[1]), int(sys.argv[2])
out = {'beta': beta, 'inputs': 'mu = 3 - phi, lam = phi^6 (Paper I, not graph-derived)', 'levels': []}
t0 = time.time()
G = S.Grid(64, 0.5, 3.0, 8, axis_node=True)
f, g = S.rational_ic(G)
f, _, h = S.relax(G, f, g, beta, relax_gamma=False, max_iter=1500, tol=1e-7, log=None)
while True:
    Ef0, I0 = S.energy(G, f, torch.zeros_like(f), beta)
    r, z = torch.meshgrid(G.r, G.z, indexing='ij')
    seed = 0.3 * torch.exp(-((r - 3) ** 2 + z ** 2) / 2)
    f2, g2, h2 = S.relax(G, f, seed, beta, relax_gamma=True, max_iter=3000, tol=1e-7, log=None)
    E2, I2 = S.energy(G, f2, g2, beta)
    F2, G2 = f2.numpy(), g2.numpy()
    rr, zz = np.meshgrid(G.r.numpy(), G.z.numpy(), indexing='ij')
    axis = rr < 0.5 * 3.0
    lev = dict(N=G.N, h=G.h, f_relax_rel_grad=h[-1][2] / h[0][2], f_iters=h[-1][0],
               seeded_rel_grad=h2[-1][2] / h2[0][2], seeded_iters=h2[-1][0],
               E_gamma0=float(Ef0), E_seeded=float(E2), dE=float(E2 - Ef0),
               dJ2a=float(I2['J2a'] - I0['J2a']), mu_dJ2iso_fb=float(S.MU * (I2['J2iso_fb'] - I0['J2iso_fb'])),
               lam_dJ4=float(S.LAM * (I2['J4'] - I0['J4'])),
               max_abs_gamma=float(np.abs(G2).max()), gamma_at_origin=float(G2[0, 0]), gamma_at_core=float(G2[G.iR0, 0]),
               max_abs_gamma_axis_region_r_lt_1p5=float(np.abs(G2[axis]).max()),
               mean_abs_gamma_core_f_gt_pi2=float(np.abs(G2[F2 > np.pi / 2]).mean()),
               max_df=float(np.abs(F2 - f.numpy()).max()), t=time.time() - t0)
    out['levels'].append(lev)
    np.savez(f'data/two_tube_swap_stage1_N{G.N}_beta{beta:g}.npz', f_gamma0=f.numpy(), f=F2, gamma=G2,
             r=G.r.numpy(), z=G.z.numpy(), h=G.h, R0=G.R0, M=G.M, beta=beta)
    json.dump(out, open(f'data/two_tube_swap_stage1_beta{beta:g}.json', 'w'), indent=1)
    if G.N >= NMAX:
        break
    Gf = S.Grid(2 * G.N, G.h / 2, 3.0, 8, axis_node=True)
    f = S.prolong(f, Gf)
    G = Gf
    f, _ = G.apply_bc(f, torch.zeros_like(f))
    f, _, h = S.relax(G, f, torch.zeros_like(f), beta, relax_gamma=False, max_iter=3000, tol=1e-7, log=None)
