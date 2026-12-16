"""Volume-constrained swap ("exchange") modes: lowest of R(gamma) = gamma^T H gamma / gamma^T M gamma on the cone
gamma^T C gamma = 0 (inner-tube volume held fixed to second order), via lambda_c = max_kappa lambda_min(H - kappa C, M)
(concave dual; at the optimum the eigenvector satisfies v^T C v = 0). Also the unconstrained lowest eigenvalues.
Usage: python3.11 two_tube_swap_exchange.py FIELD.npz BETA [EPS FBANISO]"""
import json, sys, time
import numpy as np, torch
from scipy.sparse.linalg import eigsh
from scipy.optimize import minimize_scalar
import two_tube_swap_solver as S, two_tube_swap_sparse as SP
torch.set_num_threads(2)
field, beta = sys.argv[1], float(sys.argv[2])
eps = float(sys.argv[3]) if len(sys.argv) > 3 else 0.0
fba = (sys.argv[4] == '1') if len(sys.argv) > 4 else False
G = S.Grid(256, R0=3.0, M=8, stretch=29.0, gamma_pins=True)
f = torch.from_numpy(np.load(field)['f'])
t0 = time.time()
H, Mm, C, idx = SP.assemble(G, f, beta, eps, fba)
H = (H + H.T) / 2
F = f.numpy().ravel()[idx]
R, Z = (x.ravel()[idx] for x in np.meshgrid(G.r.numpy(), G.z.numpy(), indexing='ij'))
def lowest(A, k=3, sigma=-1e-2):
    vals, vecs = eigsh(A, k=k, M=Mm, sigma=sigma, which='LM')
    o = np.argsort(vals); return vals[o], vecs[:, o]
def where(v):
    w = v * (Mm @ v); w = w / w.sum()
    return dict(core_f_gt_2p5=float(w[F > 2.5].sum()), inner_pi2_2p5=float(w[(F > np.pi / 2) & (F <= 2.5)].sum()),
                outer_0p3_pi2=float(w[(F > 0.3) & (F <= np.pi / 2)].sum()), halo_vac_lt_0p3=float(w[F <= 0.3].sum()),
                centroid_rz=[float((w * R).sum()), float((w * Z).sum())], R_rms=float(np.sqrt((w * (R ** 2 + Z ** 2)).sum())))
res = dict(field=field, beta=beta, eps=eps, fb_aniso=fba)
tag = field.replace('.npz', '') + '_exchange.json'
save = lambda: json.dump(res, open(tag, 'w'), indent=1)
u_vals, u_vecs = lowest(H, k=4)
res['unconstrained'] = [dict(eig=float(l), **where(u_vecs[:, i])) for i, l in enumerate(u_vals)]; save()
print('unconstrained', [round(float(x), 6) for x in u_vals], flush=True)
lam = lambda kap: float(lowest(H - kap * C, k=1)[0][0])
scan = {}
for k in (-40, -20, -10, -5, -2, -1, 0, 1, 2, 5, 10, 20, 40):
    scan[float(k)] = lam(k); print('kappa', k, scan[float(k)], flush=True)
ks = sorted(scan)
while max(scan, key=scan.get) in (ks[0], ks[-1]):                 # extend the scan past an end-point maximum
    k = 2 * ks[0] if max(scan, key=scan.get) == ks[0] else 2 * ks[-1]
    scan[float(k)] = lam(k); print('kappa', k, scan[float(k)], flush=True); ks = sorted(scan)
res['lambda_min_vs_kappa'] = {str(k): scan[k] for k in ks}; save()
i = ks.index(max(scan, key=scan.get))
opt = minimize_scalar(lambda k: -lam(k), bounds=(ks[i - 1], ks[i + 1]), method='bounded', options=dict(xatol=1e-4))
kap = float(opt.x); vals, vecs = lowest(H - kap * C, k=3); v = vecs[:, 0]
res['constrained'] = dict(kappa=kap, lambda_c=float(vals[0]), vCv_over_vMv=float(v @ (C @ v)) / float(v @ (Mm @ v)), **where(v),
                          next=[float(x) for x in vals[1:]])
res['t'] = time.time() - t0
save(); print(json.dumps(res, indent=1))
