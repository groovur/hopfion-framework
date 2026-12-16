"""Barrier of the rigid swap: uniform gamma_0 (no pins on gamma, gamma not relaxed), f relaxed, then Derrick-rebalanced.
Start: vphi_mu1.3820.npz (balanced V = phi state, lam_ref = 21.750, beta/lam = 0.024217), eps = 0, adopted functional.
Rebalance: R0 = 3 stays pinned, (lam, beta) scaled together at fixed beta/lam until |Derrick| < 1e-3 (secant, <= 5 steps);
equivalent to fixed (lam_ref, beta_ref) with ring radius 3 sqrt(lam_ref/lam); energies compare as E * sqrt(lam_ref/lam).
Stop per relaxation: E unchanged to 1e-9 relative over two consecutive 200-iteration checks, or MAXIT. E history is stored.

N = 256: base = vphi256_mu1.3820.npz (its own lam_ref); f starts from the relaxed 128^2 rigid field of the same gamma_0,
resampled, when that file exists. The gamma_0 = 0 energy of the base field on the same grid/M is logged as E_base.

usage: rigid_relaxed.py <gamma0/pi> [maxit=3000] [eps=0] [N=128] [threads=4]
"""
import json, math, os, sys, time
import numpy as np, torch
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, os.path.join(HERE, '..'))
import two_tube_swap_solver as S
gfrac = float(sys.argv[1]); maxit = int(sys.argv[2]) if len(sys.argv) > 2 else 3000
eps = float(sys.argv[3]) if len(sys.argv) > 3 else 0.0
N = int(sys.argv[4]) if len(sys.argv) > 4 else 128
torch.set_num_threads(int(sys.argv[5]) if len(sys.argv) > 5 else 4)
g0 = math.pi * gfrac
d = np.load(os.path.join(HERE, 'vphi_mu1.3820.npz' if N == 128 else f'vphi{N}_mu1.3820.npz')); mu, lam_ref, beta_ref = float(d['mu']), float(d['lam']), float(d['beta'])
RATIO = beta_ref / lam_ref
G = S.Grid(N, R0=3.0, M=16, stretch=29.0, gamma_pins=True)
_bc = G.apply_bc
G.apply_bc = lambda f, g: (_bc(f, g)[0], g)                          # gamma is uniform everywhere: no gamma pins
tag = f'rigid_g{gfrac:g}' + (f'_eps{eps:g}' if eps else '') + (f'_N{N}' if N != 128 else '')
lf = open(os.path.join(HERE, tag + '.log'), 'a'); log = lambda s: (lf.write(s + '\n'), lf.flush())
f = torch.from_numpy(d['f']); g = torch.full_like(f, g0)
E_base = float(S.energy(G, f, 0 * f, beta_ref, eps=eps, fb_aniso=False, mu=mu, lam=lam_ref)[0])
warm = os.path.join(HERE, f'rigid_g{gfrac:g}.npz')
if N != 128 and os.path.exists(warm):
    w = np.load(warm); f = S.resample(w['f'], w['r'], w['z'], G); f = _bc(f, 0 * f)[0]


def relax_at(f, lam):
    beta, kw, hist, calm, t0 = RATIO * lam, dict(eps=eps, fb_aniso=False, mu=mu, lam=lam), [], [0], time.time()

    def mon(F, Gm, it):
        E = float(S.energy(G, F.detach(), g, beta, **kw)[0]); hist.append((it, E))
        calm[0] = calm[0] + 1 if len(hist) > 1 and abs(hist[-1][1] - hist[-2][1]) <= 1e-9 * abs(E) else 0
        return calm[0] >= 2
    f, _, h = S.relax(G, f, g, beta, relax_gamma=False, max_iter=maxit, tol=0.0, every=200, log=None, monitor=mon, energy_kw=kw)
    E, I = S.energy(G, f, g, beta, **kw)
    o = dict(lam=lam, beta=beta, E=float(E), E_ref_units=float(E) * math.sqrt(lam_ref / lam), D=S.derrick_residual(I, mu, lam),
             J2a=float(I['J2a']), muJ2iso_fb=mu * float(I['J2iso_fb']), lamJ4=lam * float(I['J4']),
             V=float(I['J2iso_fb'] / I['J2a']), radius_ref_units=3 * math.sqrt(lam_ref / lam), nodes_pi=int((f > 3.13).sum()),
             iters=h[-1][0], plateau=calm[0] >= 2, t=time.time() - t0, hist=hist)
    log('  ' + json.dumps({k: v for k, v in o.items() if k != 'hist'})
        + (f'  last dE {hist[-1][1] - hist[-2][1]:.3e}' if len(hist) > 1 else ''))
    return f, o


log(f'N {N} E_base(gamma 0) {E_base:.6f}'); log(f'rigid gamma0 = {gfrac} pi, eps {eps}, mu {mu:.5f}, lam_ref {lam_ref:.4f}, beta/lam {RATIO:.6f}')
runs = []
f, o = relax_at(f, lam_ref); runs.append(o)
lam = lam_ref * (1 + o['D'])                                         # D > 0: wants to shrink <=> larger lam at fixed R0
for _ in range(5):
    if abs(runs[-1]['D']) < 1e-3:
        break
    f, o = relax_at(f, lam); runs.append(o)
    a, b = runs[-2], runs[-1]
    if a['D'] == b['D']:
        break
    lam = float(np.clip(b['lam'] - b['D'] * (b['lam'] - a['lam']) / (b['D'] - a['D']), 0.6 * b['lam'], 1.6 * b['lam']))
np.savez(os.path.join(HERE, tag + '.npz'), f=f.numpy(), r=G.r.numpy(), z=G.z.numpy(), gamma0=g0, mu=mu, lam=runs[-1]['lam'],
         beta=runs[-1]['beta'])
json.dump(dict(N=N, E_base=E_base, gamma0_over_pi=gfrac, eps=eps, mu=mu, lam_ref=lam_ref, ratio=RATIO, runs=runs), open(os.path.join(HERE, tag + '.json'), 'w'), indent=1)
log('DONE'); print('DONE', tag)
