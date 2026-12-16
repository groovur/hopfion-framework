"""Tube-localised gamma modes at the Derrick-balanced torus: gamma restricted to the region f > FCUT (gamma = 0 elsewhere,
plus the agreed axis / pin / infinity zeros), which removes the massless vacuum continuum. Also the rigid-swap curvature:
Rayleigh quotient of a uniform gamma over the tube region. Usage: python3.11 two_tube_swap_tube_modes.py BETA FIELD.npz FCUT K"""
import json, sys, time
import numpy as np, torch
from scipy.sparse.linalg import LinearOperator, lobpcg
import two_tube_swap_solver as S
beta, field, fcut, K = float(sys.argv[1]), sys.argv[2], float(sys.argv[3]), int(sys.argv[4])
G = S.Grid(256, R0=3.0, M=8, stretch=29.0, gamma_pins=True)
f = torch.from_numpy(np.load(field)['f'])
_, fg = G.masks(); free = (~fg) & (f > fcut)
Mn = S.node_volume(G)[free]; sM = torch.sqrt(Mn); n = int(free.sum())
cnt = [0]
def Hraw(u):          # Hessian of E in gamma (physical units) applied to u on the free nodes
    x = torch.zeros(n, requires_grad=True)
    E = S.energy(G, f, torch.zeros_like(f).masked_scatter(free, x), beta)[0]
    gx, = torch.autograd.grad(E, x, create_graph=True); Hu, = torch.autograd.grad(gx @ u, x); cnt[0] += 1
    return Hu
def hvp(V):
    V = np.asarray(V); V = V[:, None] if V.ndim == 1 else V
    return np.stack([(Hraw(torch.from_numpy(V[:, c].copy()) / sM) / sM).numpy() for c in range(V.shape[1])], 1)
t0 = time.time()
one = torch.ones(n)
rigid = float(one @ Hraw(one)) / float(Mn.sum())                         # uniform-gamma Rayleigh quotient over the tube region
op = LinearOperator((n, n), matvec=lambda v: hvp(v)[:, 0], matmat=hvp, dtype=np.float64)
vals, vecs, rnorms = lobpcg(op, np.random.default_rng(0).normal(size=(n, K)), largest=False, maxiter=600, tol=1e-7,
                            retResidualNormsHistory=True)[:3]
o = np.argsort(vals); F = f.numpy(); R, Z = np.meshgrid(G.r.numpy(), G.z.numpy(), indexing='ij')
modes = []
for k in o:
    w = np.zeros_like(R); w[free.numpy()] = vecs[:, k] ** 2
    u = np.zeros_like(R); u[free.numpy()] = vecs[:, k] / sM.numpy()
    modes.append(dict(eig=float(vals[k]), core_f_gt_2p5=float(w[F > 2.5].sum()), f_pi2_to_2p5=float(w[(F > np.pi / 2) & (F <= 2.5)].sum()),
                      f_fcut_to_pi2=float(w[(F > fcut) & (F <= np.pi / 2)].sum()), centroid_rz=[float((w * R).sum()), float((w * Z).sum())],
                      sign_changes_along_midplane=int((np.diff(np.sign(u[:, 0][np.abs(u[:, 0]) > 1e-12])) != 0).sum())))
res = dict(beta=beta, fcut=fcut, free_nodes=n, rigid_swap_curvature=rigid, modes=modes,
           final_residual_norms=[float(x) for x in np.asarray(rnorms[-1])], hvps=cnt[0], t=time.time() - t0)
json.dump(res, open(f'data/two_tube_swap_tube_modes_beta{beta:g}_fcut{fcut:g}.json', 'w'), indent=1)
print(json.dumps(res, indent=1))
