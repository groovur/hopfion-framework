"""Relax the Derrick-balanced torus (beta_eff from the 256² scan, R0 = 3), then the gamma spectrum there with gamma = 0 at
infinity, on the axis and at the core pin (agreed BCs). Reports the lowest gamma modes and how much of each lives in the tube
(f > pi/2), on the f = pi/2 interface band, and in the far vacuum, so the tube-localised swap mode can be separated from
vacuum box modes. Usage: python3.11 two_tube_swap_balanced.py BETA_EFF WARM.npz K"""
import json, sys, time
import numpy as np, torch
from scipy.sparse.linalg import LinearOperator, lobpcg
import two_tube_swap_solver as S
beta, warm, K = float(sys.argv[1]), sys.argv[2], int(sys.argv[3])
G = S.Grid(256, R0=3.0, M=8, stretch=29.0, gamma_pins=True)
f = torch.from_numpy(np.load(warm)['f']); f, _ = G.apply_bc(f, 0 * f)
logf = open(f'data/two_tube_swap_balanced_beta{beta:g}.log', 'w'); log = lambda s: (logf.write(s + '\n'), logf.flush())
prev = {}
def obs(F):
    E, I = S.energy(G, F, 0 * F, beta)
    return dict(E=float(E), V=float(I['J2iso_fb'] / I['J2a']), J4_J2a=float(I['J4'] / I['J2a']),
                derrick=float((I['J2a'] + S.MU * I['Jvir'] - S.LAM * I['J4']) / (S.LAM * I['J4'])))
def monitor(F, Gm, it):
    o = obs(F.detach()); log(f'  obs @ {it}: ' + '  '.join(f'{k}={v:.8f}' for k, v in o.items()))
    stop = bool(prev) and all(abs(o[k] - prev[k]) <= 1e-5 * max(abs(prev[k]), 1e-3) for k in ('V', 'J4_J2a', 'derrick'))
    prev.update(o); return stop
t0 = time.time()
f, _, hist = S.relax(G, f, 0 * f, beta, relax_gamma=False, max_iter=6000, tol=1e-9, log=log, every=200, monitor=monitor)
res = dict(beta_eff=beta, **obs(f), iters=hist[-1][0], t_relax=time.time() - t0)
np.savez(f'data/two_tube_swap_balanced_beta{beta:g}.npz', f=f.numpy(), r=G.r.numpy(), z=G.z.numpy(), beta=beta)
json.dump(res, open(f'data/two_tube_swap_balanced_beta{beta:g}.json', 'w'), indent=1); log(json.dumps(res))
_, fg = G.masks(); free = ~fg; Mn = S.node_volume(G)[free]; sM = torch.sqrt(Mn); n = int(free.sum())
def hvp(V):
    V = np.asarray(V); V = V[:, None] if V.ndim == 1 else V; out = []
    for c in range(V.shape[1]):
        v = torch.from_numpy(V[:, c].copy()) / sM; x = torch.zeros(n, requires_grad=True)
        E = S.energy(G, f, torch.zeros_like(f).masked_scatter(free, x), beta)[0]
        gx, = torch.autograd.grad(E, x, create_graph=True); Hv, = torch.autograd.grad(gx @ v, x); out.append((Hv / sM).numpy())
    return np.stack(out, 1)
op = LinearOperator((n, n), matvec=lambda v: hvp(v)[:, 0], matmat=hvp, dtype=np.float64)
vals, vecs = lobpcg(op, np.random.default_rng(0).normal(size=(n, K)), largest=False, maxiter=500, tol=1e-6)
o = np.argsort(vals); F = f.numpy(); R, Z = np.meshgrid(G.r.numpy(), G.z.numpy(), indexing='ij'); Rs = np.sqrt(R ** 2 + Z ** 2)
modes = []
for k in o:
    w = np.zeros_like(R); w[free.numpy()] = vecs[:, k] ** 2
    modes.append(dict(eig=float(vals[k]), tube_f_gt_pi2=float(w[F > np.pi / 2].sum()),
                      interface_0p3_lt_f_lt_pi2=float(w[(F > 0.3) & (F <= np.pi / 2)].sum()), vacuum_f_lt_0p3=float(w[F <= 0.3].sum()),
                      centroid_rz=[float((w * R).sum()), float((w * Z).sum())], weight_R_gt_40=float(w[Rs > 40].sum())))
res['gamma_modes'] = modes; res['t_total'] = time.time() - t0
json.dump(res, open(f'data/two_tube_swap_balanced_beta{beta:g}.json', 'w'), indent=1)
print(json.dumps(res, indent=1))
