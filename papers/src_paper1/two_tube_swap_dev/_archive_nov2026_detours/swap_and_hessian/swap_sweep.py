"""Step 3: the swap (gamma != 0) on the relaxed, Derrick-balanced V = phi state of the adopted functional.
128^2, M = 16 azimuthal points, mu = 3 - phi, (lam, beta) of vphi_mu1.3820.npz (lam = 21.750, beta/lam = 0.024217, R0 = 3 on
the grid = ring radius 2.725 in Paper I units). Unconstrained sweep: the tube-weighted mean of gamma (weight = node volume on
f > pi/2 of the start field) is held at gamma_c by a penalty; f and gamma relax; gamma = 0 at the pin, axis and infinity.
Stop per step: E unchanged to 1e-9 (relative) over two consecutive 200-iteration checks, or MAXIT.

usage: swap_sweep.py <eps> [nsteps=8] [maxit=3000] [alpha=0]
"""
import json
import math
import os
import sys
import time

import numpy as np
import torch

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, '..'))
import two_tube_swap_solver as S

torch.set_num_threads(4)
eps = float(sys.argv[1]); nsteps = int(sys.argv[2]) if len(sys.argv) > 2 else 8
maxit = int(sys.argv[3]) if len(sys.argv) > 3 else 3000; alpha = float(sys.argv[4]) if len(sys.argv) > 4 else 0.0
d = np.load(os.path.join(HERE, 'vphi_mu1.3820.npz')); mu, lam, beta = float(d['mu']), float(d['lam']), float(d['beta'])
G = S.Grid(128, R0=3.0, M=16, stretch=29.0, gamma_pins=True)
KW = dict(eps=eps, alpha=alpha, fb_aniso=False, mu=mu, lam=lam)
tag = f'swap_eps{eps:g}' + (f'_a{alpha:.4f}' if alpha else '')
lf = open(os.path.join(HERE, tag + '.log'), 'a'); log = lambda s: (lf.write(s + '\n'), lf.flush())
f0 = torch.from_numpy(d['f']); f, g = G.apply_bc(f0, torch.zeros_like(f0))
mnode = S.node_volume(G)
region = (f0 > math.pi / 2).double() * mnode; region = region / region.sum()
out_p = os.path.join(HERE, tag + '.json'); rows = []
log(f'swap sweep eps {eps} alpha {alpha} mu {mu:.5f} lam {lam:.4f} beta {beta:.5f}')
E0, k_done = None, -1
if os.path.exists(out_p):                                              # resume: reload finished steps and the last field
    rows = json.load(open(out_p))['rows']
    k_done = len(rows) - 1
    if k_done >= 0:
        dk = np.load(os.path.join(HERE, f'{tag}_k{k_done}.npz')); f, g = torch.from_numpy(dk['f']), torch.from_numpy(dk['gamma'])
        E0 = rows[0]['E']; log(f'resuming after step {k_done}')
for k in range(nsteps + 1):
    if k <= k_done:
        continue
    gc = math.pi * k / nsteps; t0 = time.time()
    extra = (lambda F, Gm, gc=gc: 1e6 * ((region * Gm).sum() - gc) ** 2)
    g = g + (gc - float((region * g).sum())) * (region > 0).double(); f, g = G.apply_bc(f, g)
    hist_E, calm = [], [0]

    def mon(F, Gm, it):
        Ev = float(S.energy(G, F.detach(), Gm.detach(), beta, **KW)[0]); hist_E.append(Ev)
        calm[0] = calm[0] + 1 if len(hist_E) > 1 and abs(hist_E[-1] - hist_E[-2]) <= 1e-9 * abs(hist_E[-2]) else 0
        return calm[0] >= 2
    f, g, hist = S.relax(G, f, g, beta, relax_gamma=(k > 0), max_iter=maxit, tol=0.0, log=None, energy_kw=KW,
                         extra=extra if k > 0 else None, monitor=mon, every=200)
    E, I = S.energy(G, f, g, beta, **KW); E = float(E); E0 = E if k == 0 else E0
    J = float(I['J2a'])
    row = dict(gamma_c=gc, E=E, dE=E - E0, dE_rel=(E - E0) / E0, gamma_mean=float((region * g).sum()), gamma_max=float(g.max()),
               gamma_min=float(g.min()), V=float(I['J2iso_fb']) / J, lamJ4_over_J2a=lam * float(I['J4']) / J,
               derrick=S.derrick_residual(I, mu, lam), inner_volume=float(I['K_0']), f_max=float(f.max()),
               nodes_pi=int((f > 3.13).sum()), iters=hist[-1][0], converged=calm[0] >= 2, t=time.time() - t0)
    rows.append(row); json.dump(dict(eps=eps, alpha=alpha, mu=mu, lam=lam, beta=beta, rows=rows), open(out_p, 'w'), indent=1)
    np.savez(os.path.join(HERE, f'{tag}_k{k}.npz'), f=f.numpy(), gamma=g.numpy(), r=G.r.numpy(), z=G.z.numpy())
    log(f'  gamma_c {gc:.4f}: dE {row["dE"]:+.5f} ({100 * row["dE_rel"]:+.3f}%) <gamma> {row["gamma_mean"]:.4f} range [{row["gamma_min"]:.3f}, {row["gamma_max"]:.3f}] '
        f'V {row["V"]:.4f} Derrick {row["derrick"]:+.4f} it {row["iters"]} conv {row["converged"]} t {row["t"]:.0f}s')
print('DONE', tag)
