"""Five-fold (icosahedral) weight scan, option A (author 2026-10-28): J2a weight = w'^2 + eps (1 - I6(n')), I6 the A5 invariant
with a five-fold axis on e3. For each eps: (1) static torus (gamma = 0) relaxed at the eps = 0 Derrick-balanced beta_eff =
2.2795 (R0 = 3, compactified 256²), warm-started from the eps = 0 balanced field; observables + the fixed-R0 Derrick residual
(so the balance shift with eps is visible); (2) tube-localised swap modes (gamma restricted to f > 0.3). At gamma = 0 only the
P6(n3) part of I6 acts; the azimuth alpha of the swap axis enters at O(gamma^5) (checked), so not in the Hessian; alpha = 0.
Inputs (Paper I, not graph-derived): mu = 3 - phi, lam = phi^6. Results: data/two_tube_swap_eps_scan.json."""
import json, time
import numpy as np, torch
from scipy.sparse.linalg import LinearOperator, lobpcg
import two_tube_swap_solver as S
beta = 2.2795
G = S.Grid(256, R0=3.0, M=8, stretch=29.0, gamma_pins=True)
OUT = 'data/two_tube_swap_eps_scan.json'; results = []
f0 = torch.from_numpy(np.load('data/two_tube_swap_balanced_beta2.2795.npz')['f'])
for eps in (0.25, 0.5, 1.0):
    t0 = time.time()
    logf = open(f'data/two_tube_swap_eps{eps:g}.log', 'w'); log = lambda s: (logf.write(s + '\n'), logf.flush())
    prev = {}
    def obs(F):
        E, I = S.energy(G, F, 0 * F, beta, eps=eps)
        return dict(E=float(E), V=float(I['J2iso_fb'] / I['J2a']), J4_J2a=float(I['J4'] / I['J2a']),
                    derrick=float((I['J2a'] + S.MU * I['Jvir'] - S.LAM * I['J4']) / (S.LAM * I['J4'])), J2a=float(I['J2a']))
    def monitor(F, Gm, it):
        o = obs(F.detach()); log(f'  obs @ {it}: ' + '  '.join(f'{k}={v:.8f}' for k, v in o.items()))
        stop = bool(prev) and all(abs(o[k] - prev[k]) <= 1e-5 * max(abs(prev[k]), 1e-3) for k in ('V', 'J4_J2a', 'derrick'))
        prev.update(o); return stop
    S_energy = S.energy
    S.energy = lambda *a, **k: S_energy(*a, **{**k, 'eps': eps})          # relax() calls energy(); pass eps through
    f, _, hist = S.relax(G, f0.clone(), 0 * f0, beta, relax_gamma=False, max_iter=6000, tol=1e-9, log=log, every=200, monitor=monitor)
    S.energy = S_energy
    res = dict(eps=eps, beta_eff=beta, **obs(f), iters=hist[-1][0], t_relax=time.time() - t0)
    np.savez(f'data/two_tube_swap_eps{eps:g}.npz', f=f.numpy(), r=G.r.numpy(), z=G.z.numpy(), eps=eps)
    _, fg = G.masks(); free = (~fg) & (f > 0.3); Mn = S.node_volume(G)[free]; sM = torch.sqrt(Mn); n = int(free.sum())
    def Hraw(u):
        x = torch.zeros(n, requires_grad=True)
        E = S.energy(G, f, torch.zeros_like(f).masked_scatter(free, x), beta, eps=eps)[0]
        gx, = torch.autograd.grad(E, x, create_graph=True); Hu, = torch.autograd.grad(gx @ u, x); return Hu
    def hvp(V):
        V = np.asarray(V); V = V[:, None] if V.ndim == 1 else V
        return np.stack([(Hraw(torch.from_numpy(V[:, c].copy()) / sM) / sM).numpy() for c in range(V.shape[1])], 1)
    one = torch.ones(n); res['rigid_swap_curvature'] = float(one @ Hraw(one)) / float(Mn.sum())
    op = LinearOperator((n, n), matvec=lambda v: hvp(v)[:, 0], matmat=hvp, dtype=np.float64)
    vals, vecs = lobpcg(op, np.random.default_rng(0).normal(size=(n, 6)), largest=False, maxiter=600, tol=1e-7)
    F = f.numpy(); R, Z = np.meshgrid(G.r.numpy(), G.z.numpy(), indexing='ij'); res['modes'] = []
    for k in np.argsort(vals):
        w = np.zeros_like(R); w[free.numpy()] = vecs[:, k] ** 2
        res['modes'].append(dict(eig=float(vals[k]), core_f_gt_2p5=float(w[F > 2.5].sum()), f_pi2_to_2p5=float(w[(F > np.pi / 2) & (F <= 2.5)].sum()),
                                 f_0p3_to_pi2=float(w[(F > 0.3) & (F <= np.pi / 2)].sum()), centroid_rz=[float((w * R).sum()), float((w * Z).sum())]))
    res['t_total'] = time.time() - t0
    results.append(res); json.dump(results, open(OUT, 'w'), indent=1)
    print(f"eps={eps}: V={res['V']:.6f} J4/J2a={res['J4_J2a']:.6f} derrick={res['derrick']:+.6f} rigid={res['rigid_swap_curvature']:.4f} "
          f"lowest swap eig={res['modes'][0]['eig']:.5f} ({res['t_total'] / 3600:.1f} h)", flush=True)
