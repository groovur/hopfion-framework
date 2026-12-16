"""beta scan of the static two-tube torus (gamma = 0, sum form, p1) with the gamma-Hessian at each beta.
Inputs (Paper I, not graph-derived): mu = 3 - phi, lam = phi^6. beta: scan variable (length^2, same units as R0 = 3).
Per beta: relax f at gamma = 0 (warm-started from the previous beta), then report E, the integrals, V = J2iso_fb/J2a,
J4/J2a, the fixed-beta Derrick residual (J2a + mu Jvir - lam J4)/(lam J4) -- NONZERO EXPECTED at fixed R0 (layer 10/12),
and the lowest eigenvalues of the gamma-block of the Hessian (generalised with the lumped node mass), with where the
lowest mode sits (axis region r < 1.5, core region f > pi/2).
Usage: python3.11 two_tube_swap_beta_scan.py N h beta1 beta2 ..."""
import json
import sys
import time

import numpy as np
import torch
from scipy.sparse.linalg import LinearOperator, lobpcg

import two_tube_swap_solver as S

N, h = int(sys.argv[1]), float(sys.argv[2])
betas = [float(b) for b in sys.argv[3:]]
G = S.Grid(N, h, 3.0, 8, axis_node=True)
f, g = S.rational_ic(G)
out = {'N': N, 'h': h, 'R0': 3.0, 'M': 8, 'inputs': 'mu = 3 - phi, lam = phi^6 (Paper I, not graph-derived)', 'runs': []}
_, fg = G.masks(); free = ~fg; Mn = S.node_volume(G)[free]; sM = torch.sqrt(Mn); nfree = int(free.sum())
rr, zz = np.meshgrid(G.r.numpy(), G.z.numpy(), indexing='ij')
tag = f'N{N}'
for beta in betas:
    t0 = time.time()
    f, _, hist = S.relax(G, f, torch.zeros_like(f), beta, relax_gamma=False, max_iter=4000, tol=1e-7, log=None)
    E, I = S.energy(G, f, torch.zeros_like(f), beta)
    I = {k: float(v) for k, v in I.items()}
    t_relax = time.time() - t0

    def hvp(V):
        V = np.asarray(V); V = V[:, None] if V.ndim == 1 else V
        res = []
        for c in range(V.shape[1]):
            v = torch.from_numpy(V[:, c].copy()) / sM
            x = torch.zeros(nfree, requires_grad=True)
            Eg = S.energy(G, f, torch.zeros_like(f).masked_scatter(free, x), beta)[0]
            gx, = torch.autograd.grad(Eg, x, create_graph=True)
            Hv, = torch.autograd.grad(gx @ v, x)
            res.append((Hv / sM).numpy())
        return np.stack(res, 1)
    op = LinearOperator((nfree, nfree), matvec=lambda v: hvp(v)[:, 0], matmat=hvp, dtype=np.float64)
    X = np.random.default_rng(0).normal(size=(nfree, 3))
    vals, vecs = lobpcg(op, X, largest=False, maxiter=400, tol=1e-5)
    k = int(np.argmin(vals)); v = vecs[:, k]
    w2 = np.zeros_like(rr); w2[free.numpy()] = v ** 2                      # mass-weighted mode density (sums to 1)
    F = f.numpy()
    run = dict(beta=beta, E=float(E), **I, V=I['J2iso_fb'] / I['J2a'], J4_over_J2a=I['J4'] / I['J2a'],
               derrick_residual_fixedR0=(I['J2a'] + S.MU * I['Jvir'] - S.LAM * I['J4']) / (S.LAM * I['J4']),
               relax_rel_grad=hist[-1][2] / hist[0][2], relax_iters=hist[-1][0],
               gamma_hessian_lowest=[float(x) for x in np.sort(vals)],
               lowest_mode_weight_axis_r_lt_1p5=float(w2[rr < 1.5].sum()),
               lowest_mode_weight_core_f_gt_pi2=float(w2[F > np.pi / 2].sum()),
               lowest_mode_peak_rz=[float(rr.flat[np.argmax(w2)]), float(zz.flat[np.argmax(w2)])],
               t_relax=t_relax, t_total=time.time() - t0)
    out['runs'].append(run)
    np.savez(f'data/two_tube_swap_beta_scan_{tag}_beta{beta:g}.npz', f=F, mode=w2, r=G.r.numpy(), z=G.z.numpy(), beta=beta)
    json.dump(out, open(f'data/two_tube_swap_beta_scan_{tag}.json', 'w'), indent=1)
