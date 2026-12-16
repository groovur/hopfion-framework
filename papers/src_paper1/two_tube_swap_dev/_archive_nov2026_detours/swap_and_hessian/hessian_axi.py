"""Stage A of notes/two_tube_curvature_test_plan.md: curvature of the energy in the 2D solver's own space.
Base: vphi_mu1.3820.npz (balanced V = phi state, 128^2, eps 0, gamma 0, adopted functional). Variables: f on the free nodes
(core pinned, axis/far rows fixed), mass-normalised y = sqrt(m) f, so H_y = m^-1/2 H m^-1/2 and an eigenvalue is a stiffness
per unit L2 norm. H v by autodiff (double backward). Gate A1: H v against a central difference of the gradient.

usage: hessian_axi.py [k=8] [threads=2]
"""
import json, math, os, sys, time
import numpy as np, torch
from scipy.sparse.linalg import LinearOperator, eigsh
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, os.path.join(HERE, '..'))
import two_tube_swap_solver as S
kk = int(sys.argv[1]) if len(sys.argv) > 1 else 8
torch.set_num_threads(int(sys.argv[2]) if len(sys.argv) > 2 else 2)
d = np.load(os.path.join(HERE, 'vphi_mu1.3820.npz')); mu, lam, beta = float(d['mu']), float(d['lam']), float(d['beta'])
G = S.Grid(128, R0=3.0, M=16, stretch=29.0, gamma_pins=True)
KW = dict(eps=0.0, fb_aniso=False, mu=mu, lam=lam)
f0, g0 = G.apply_bc(torch.from_numpy(d['f']), torch.zeros(128, 128))
m = S.node_volume(G); r, z = G.r.numpy(), G.z.numpy()
log = lambda s: print(s, flush=True)


def grad(f):
    F = f.clone().requires_grad_(True)
    return torch.autograd.grad(S.energy(G, F, g0, beta, **KW)[0], F)[0]


def hvp(f, v):
    F = f.clone().requires_grad_(True)
    gr, = torch.autograd.grad(S.energy(G, F, g0, beta, **KW)[0], F, create_graph=True)
    return torch.autograd.grad((gr * v).sum(), F)[0]


def spectrum(free, label, k=kk):
    sq = torch.sqrt(m[free]); n = int(free.sum()); cnt = [0]

    def mv(y):
        cnt[0] += 1
        v = torch.zeros_like(f0); v[free] = torch.from_numpy(np.asarray(y, dtype=float).ravel()) / sq
        return (hvp(f0, v)[free] / sq).numpy()
    t0 = time.time()
    w, V = eigsh(LinearOperator((n, n), matvec=mv, dtype=float), k=k, which='SA', tol=1e-7, ncv=max(4 * k, 40), maxiter=20000)
    log(f'{label}: {n} unknowns, {cnt[0]} H-products, {time.time() - t0:.0f} s')
    rows = []
    R, Z = np.meshgrid(r, z, indexing='ij'); pin = np.hypot(R - r[G.iR0], Z) <= 2.5 * (r[G.iR0 + 1] - r[G.iR0])
    for i in np.argsort(w):
        y = torch.zeros_like(f0); y[free] = torch.from_numpy(V[:, i]); p = (y ** 2).numpy(); p /= p.sum()
        u = (y / torch.sqrt(m)).numpy(); ip = np.unravel_index(abs(u).argmax(), u.shape)
        row = dict(eig=float(w[i]), r_mean=float((p * R).sum()), z_mean=float((p * Z).sum()), share_near_pin=float(p[pin].sum()),
                   share_R_gt_20=float(p[np.hypot(R, Z) > 20].sum()), peak_r=float(r[ip[0]]), peak_z=float(z[ip[1]]),
                   sign_changes_z0=int((np.diff(np.sign(u[1:-1, 0][abs(u[1:-1, 0]) > 1e-3 * abs(u).max()])) != 0).sum()))
        rows.append(row); log('  ' + json.dumps({a: (round(b, 6) if isinstance(b, float) else b) for a, b in row.items()}))
    return w, V, rows


if __name__ == '__main__':
    ff, _ = G.masks(); free = ~ff
    g = grad(f0); E0 = float(S.energy(G, f0, g0, beta, **KW)[0])
    gn = float(torch.sqrt((g ** 2 / m)[free].sum())); ig = np.unravel_index(((g ** 2 / m) * free).numpy().argmax(), g.shape)
    log(f'E0 {E0:.6f}  |grad|_M {gn:.3e}  largest at r {r[ig[0]]:.3f} z {z[ig[1]]:.3f} (pin at r {r[G.iR0]:.3f})')
    # gate A1
    torch.manual_seed(0); v = torch.randn_like(f0) * free * torch.exp(-((torch.from_numpy(np.hypot(*np.meshgrid(r - 3, z, indexing='ij')))) / 4) ** 2)
    t0 = time.time(); Hv = hvp(f0, v); th = time.time() - t0
    for e in (1e-3, 1e-4):
        fd = (grad(f0 + e * v) - grad(f0 - e * v)) / (2 * e)
        log(f'gate A1 eps {e:g}: |Hv - FD| / |Hv| = {float(((Hv - fd)[free]).norm() / Hv[free].norm()):.3e}')
    log(f'one H-product {th:.2f} s')
    out = {}
    w, V, out['pinned'] = spectrum(free, 'core pinned (solver space)')
    free2 = free.clone(); free2[G.iR0, 0] = True
    w2, V2, out['pin_released'] = spectrum(free2, 'core pin released')
    # dilation direction r f_r + z f_z (moves the core): Rayleigh quotient with the pin released
    F = f0.numpy(); D = torch.from_numpy(R_ := np.gradient(F, r, axis=0) * r[:, None] + np.gradient(F, z, axis=1) * z[None, :]) * free2
    HD = hvp(f0, D); rq = float((D * HD).sum() / (m * D * D).sum())
    log(f'dilation direction: Rayleigh quotient {rq:.6f}  (D.grad = {float((D * g).sum()):.4f})')
    out.update(E0=E0, grad_norm=gn, dilation_rayleigh=rq)
    json.dump(out, open(os.path.join(HERE, 'hessian_axi.json'), 'w'), indent=1)
    np.savez(os.path.join(HERE, 'hessian_axi.npz'), w=w, V=V, w2=w2, V2=V2, r=r, z=z)
