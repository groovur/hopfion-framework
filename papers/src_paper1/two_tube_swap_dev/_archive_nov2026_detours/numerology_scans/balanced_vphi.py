"""Self-consistent beta*: at mu = 3 - phi, the ratio beta/lam at which the RELAXED, DERRICK-BALANCED state has V = phi.
Three nested loops: relax (inner), balance by scaling (lam, beta) together at R0 = 3 (middle, secant on the Derrick residual,
|D| < 1e-3), secant on beta/lam for V = phi (outer, |V - phi| < 5e-4). 128^2, adopted functional, gamma = 0.
Warm start: the balanced field at Paper I's ratio (tied_mu1.3820.npz). Output: vphi_mu<mu>.json / .npz / .log.
"""
import importlib.util
import json
import os
import sys

import numpy as np
import torch

HERE = os.path.dirname(os.path.abspath(__file__))
sys.argv = ['x', 'lam']
sp_ = importlib.util.spec_from_file_location('bm', os.path.join(HERE, 'balanced_map.py')); bm = importlib.util.module_from_spec(sp_); sp_.loader.exec_module(bm)
S = bm.S
mu = S.MU
tag = f'vphi_mu{mu:.4f}'
lf = open(os.path.join(HERE, tag + '.log'), 'a'); log = lambda s: (lf.write(s + '\n'), lf.flush())
t0 = json.load(open(os.path.join(HERE, 'tied_mu1.3820.json')))
f = torch.from_numpy(np.load(os.path.join(HERE, 'tied_mu1.3820.npz'))['f'])


def balance(f, ratio, lam0, dlam):
    """secant on lam at fixed beta/lam; dlam = first step guess"""
    f, o = bm.relax_to(f, ratio * lam0, mu, lam0, log); h = [(lam0, o['D'], o['V'])]
    l1 = lam0 + dlam if abs(dlam) > 1e-6 else lam0 * (1 - 1.5 * o['D'])
    for _ in range(6):
        if abs(h[-1][1]) < 1e-3:
            break
        f, o = bm.relax_to(f, ratio * l1, mu, l1, log); h.append((l1, o['D'], o['V']))
        (la, Da, _), (lb, Db, _) = h[-2], h[-1]
        if abs(Db) < 1e-3 or Da == Db:
            break
        l1 = float(np.clip(lb - Db * (lb - la) / (Db - Da), 0.7 * lb, 1.4 * lb))
    return f, h[-1][0], h[-1][1], h[-1][2], h


pts = [dict(ratio=t0['beta_over_lam'], lam=t0['lam'], D=t0['derrick'], V=t0['V'])]
log(f'start: ratio {pts[0]["ratio"]:.6f} lam {pts[0]["lam"]:.5f} V {pts[0]["V"]:.5f}')
ratio = 0.0246
for _ in range(5):
    lam_prev = pts[-1]['lam']
    f, lam, D, V, h = balance(f, ratio, lam_prev, 0.0)
    pts.append(dict(ratio=ratio, lam=lam, D=D, V=V, secant=h))
    log(f'POINT ratio {ratio:.6f} (beta at lam = phi^6: {ratio * S.LAM:.5f})  lam_bal {lam:.5f}  D {D:+.5f}  V {V:.5f}  V/phi - 1 {V / S.PHI - 1:+.5f}')
    if abs(V - S.PHI) < 5e-4:
        break
    a, b = pts[-2], pts[-1]
    ratio = float(np.clip(b['ratio'] + (S.PHI - b['V']) * (b['ratio'] - a['ratio']) / (b['V'] - a['V']), 0.8 * b['ratio'], 1.2 * b['ratio']))
p = pts[-1]; beta = p['ratio'] * p['lam']
E, I = S.energy(bm.G, f, 0 * f, beta, eps=0.0, fb_aniso=False, mu=mu, lam=p['lam'])
row = dict(mu=mu, beta_over_lam=p['ratio'], beta_at_lam_phi6=p['ratio'] * S.LAM, lam=p['lam'], beta=beta,
           R0_bal_in_paper_units=float(3 * np.sqrt(S.LAM / p['lam'])), beta_over_R0bal_sq=p['ratio'] * S.LAM / (9 * S.LAM / p['lam']),
           derrick=S.derrick_residual(I, mu, p['lam']), E=float(E), V=float(I['J2iso_fb'] / I['J2a']),
           J4_J2a=float(I['J4'] / I['J2a']), J2iso_over_J2a=float(I['J2iso'] / I['J2a']), nodes_pi=int((f > 3.13).sum()),
           points=pts, **bm.shape(f, beta, mu, p['lam']))
np.savez(os.path.join(HERE, tag + '.npz'), f=f.numpy(), r=bm.G.r.numpy(), z=bm.G.z.numpy(), beta=beta, mu=mu, lam=p['lam'])
json.dump(row, open(os.path.join(HERE, tag + '.json'), 'w'), indent=1, default=float)
log('DONE ' + json.dumps({k: v for k, v in row.items() if k != 'points'}, default=float))
print('DONE', tag)
