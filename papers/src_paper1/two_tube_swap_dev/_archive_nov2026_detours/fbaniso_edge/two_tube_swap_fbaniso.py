"""Anisotropic density feedback (author 2026-10-29): J2a' = int w'^2 kern'/(1 + beta kern'), as Paper I's S_eff = S/(1 + beta rho).
Static torus (gamma = 0, eps = 0) on the compactified 256² grid at the given beta_eff (R0 = 3), then: the local twisting
resistance V2(r,z) (second gamma-derivative of the Phi-averaged density at uniform gamma) by region, and a variational
bound-state test (Rayleigh quotients of gamma-bumps; any negative value proves a bound swap mode).
Inputs (Paper I, not graph-derived): mu = 3 - phi, lam = phi^6. Usage: python3.11 two_tube_swap_fbaniso.py BETA WARM.npz [EPS FBANISO]"""
import json, sys, time
import numpy as np, torch
import two_tube_swap_solver as S
beta, warm = float(sys.argv[1]), sys.argv[2]
eps = float(sys.argv[3]) if len(sys.argv) > 3 else 0.0
fba = (sys.argv[4] == '1') if len(sys.argv) > 4 else True
G = S.Grid(256, R0=3.0, M=8, stretch=29.0, gamma_pins=True)
f = torch.from_numpy(np.load(warm)['f']); f, _ = G.apply_bc(f, 0 * f)
tag = f'data/two_tube_swap_fba{int(fba)}_eps{eps:g}_beta{beta:g}'
logf = open(tag + '.log', 'w'); log = lambda s: (logf.write(s + '\n'), logf.flush())
kw = dict(eps=eps, fb_aniso=fba)
def obs(F):
    E, I = S.energy(G, F, 0 * F, beta, **kw)
    return dict(E=float(E), V=float(I['J2iso_fb'] / I['J2a']), J4_J2a=float(I['J4'] / I['J2a']), derrick=S.derrick_residual(I),
                J2a=float(I['J2a']), J2iso_fb=float(I['J2iso_fb']), J4=float(I['J4']))
prev = {}
def monitor(F, Gm, it):
    o = obs(F.detach()); log(f'  obs @ {it}: ' + '  '.join(f'{k}={v:.8f}' for k, v in o.items()))
    stop = bool(prev) and all(abs(o[k] - prev[k]) <= 1e-5 * max(abs(prev[k]), 1e-3) for k in ('V', 'J4_J2a', 'derrick'))
    prev.update(o); return stop
t0 = time.time()
E0 = S.energy
S.energy = lambda *a, **k: E0(*a, **{**k, **kw})
f, _, hist = S.relax(G, f, 0 * f, beta, relax_gamma=False, max_iter=6000, tol=1e-9, log=log, every=200, monitor=monitor)
S.energy = E0
res = dict(beta_eff=beta, eps=eps, fb_aniso=fba, **obs(f), iters=hist[-1][0], t_relax=time.time() - t0)
np.savez(tag + '.npz', f=f.numpy(), r=G.r.numpy(), z=G.z.numpy())
F = f.numpy(); vs, fs, ws = [], [], []
for fv, gv, fr, fz, gr, gz, rc, zc, vol in S.p1_pieces(G, f, torch.zeros_like(f)):
    gam = torch.zeros_like(fv, requires_grad=True)
    d = S._densities(fv, gam, fr, fz, 0 * fr, 0 * fz, rc, zc, 3.0, G.Phi0, beta, True, eps, 0.0, fba)
    e = d['J2a'] + S.MU * d['J2iso_fb'] + S.LAM * d['J4']
    g1, = torch.autograd.grad(e.sum(), gam, create_graph=True); g2, = torch.autograd.grad(g1.sum(), gam)
    vs.append(g2.numpy().ravel()); fs.append(fv.detach().numpy().ravel()); ws.append(vol.numpy().ravel())
v, fv, vol = map(np.concatenate, (vs, fs, ws))
res['V2'] = {lab: dict(mean=float(np.average(v[s], weights=vol[s])), min=float(v[s].min()))
             for lo, hi, lab in [(2.5, 4, 'core'), (np.pi / 2, 2.5, 'inner_wall'), (0.3, np.pi / 2, 'outer_wall'), (0.05, 0.3, 'halo')]
             for s in [(fv >= lo) & (fv < hi)]}
_, fg = G.masks(); free = ~fg; n = int(free.sum()); Mn = S.node_volume(G)[free]
r, z = torch.meshgrid(G.r, G.z, indexing='ij'); res['rayleigh'] = {}
for rc, w in [(1.38, 0.3), (1.38, 0.6), (1.38, 1.0), (1.8, 0.6), (3.0, 0.6), (4.5, 0.6), (4.5, 1.0), (6.0, 1.5)]:
    u = torch.exp(-((r - rc) ** 2 + z ** 2) / (2 * w * w))[free]; x = torch.zeros(n, requires_grad=True)
    E = S.energy(G, f, torch.zeros_like(f).masked_scatter(free, x), beta, **kw)[0]
    gx, = torch.autograd.grad(E, x, create_graph=True); Hu, = torch.autograd.grad(gx @ u, x)
    res['rayleigh'][f'r{rc}_w{w}'] = float(u @ Hu) / float(u @ (Mn * u))
res['t_total'] = time.time() - t0
json.dump(res, open(tag + '.json', 'w'), indent=1)
print(f"fb_aniso={fba} eps={eps} beta={beta}: V={res['V']:.6f} J4/J2a={res['J4_J2a']:.6f} derrick={res['derrick']:+.6f} "
      f"V2 inner_wall mean {res['V2']['inner_wall']['mean']:+.3f} min {res['V2']['inner_wall']['min']:+.3f}; "
      f"min Rayleigh {min(res['rayleigh'].values()):+.4f} ({res['t_total'] / 3600:.1f} h)", flush=True)
