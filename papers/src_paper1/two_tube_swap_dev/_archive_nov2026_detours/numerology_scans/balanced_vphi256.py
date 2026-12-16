"""256^2 confirmation of the self-consistent beta* point (balanced_vphi.py, note (p)): mu = 3 - phi, beta/lam = 0.0242165
(the 128^2 V = phi ratio). Relax + balance (secant on lam at fixed beta/lam, |D| < 1e-3) on the 256^2 grid, warm-started from
the 128^2 field resampled. Reports V there; the V = phi ratio at 256^2 follows from dV/d(beta/lam) of the 128^2 points.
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
bm.G = S.Grid(256, R0=3.0, M=8, stretch=29.0, gamma_pins=True)
mu = S.MU
ref = json.load(open(os.path.join(HERE, 'vphi_mu1.3820.json')))
ratio = ref['beta_over_lam']
tag = 'vphi256_mu1.3820'
lf = open(os.path.join(HERE, tag + '.log'), 'a'); log = lambda s: (lf.write(s + '\n'), lf.flush())
d = np.load(os.path.join(HERE, 'vphi_mu1.3820.npz'))
f = S.resample(d['f'], d['r'], d['z'], bm.G)
log(f'256^2 run: mu {mu:.6f} beta/lam {ratio:.7f}, start lam {ref["lam"]:.5f}')
lam0 = ref['lam']
f, o = bm.relax_to(f, ratio * lam0, mu, lam0, log); h = [(lam0, o['D'], o['V'])]
l1 = lam0 * (1 - 1.5 * o['D'])
for _ in range(5):
    if abs(h[-1][1]) < 1e-3:
        break
    f, o = bm.relax_to(f, ratio * l1, mu, l1, log); h.append((l1, o['D'], o['V']))
    (la, Da, _), (lb, Db, _) = h[-2], h[-1]
    if abs(Db) < 1e-3 or Da == Db:
        break
    l1 = float(np.clip(lb - Db * (lb - la) / (Db - Da), 0.7 * lb, 1.4 * lb))
lam = h[-1][0]; beta = ratio * lam
E, I = S.energy(bm.G, f, 0 * f, beta, eps=0.0, fb_aniso=False, mu=mu, lam=lam)
row = dict(N=256, mu=mu, beta_over_lam=ratio, beta_at_lam_phi6=ratio * S.LAM, lam=lam, beta=beta,
           R0_bal_in_paper_units=float(3 * np.sqrt(S.LAM / lam)), derrick=S.derrick_residual(I, mu, lam), E=float(E),
           V=float(I['J2iso_fb'] / I['J2a']), J4_J2a=float(I['J4'] / I['J2a']), J2iso_over_J2a=float(I['J2iso'] / I['J2a']),
           nodes_pi=int((f > 3.13).sum()), secant=h, **bm.shape(f, beta, mu, lam))
np.savez(os.path.join(HERE, tag + '.npz'), f=f.numpy(), r=bm.G.r.numpy(), z=bm.G.z.numpy(), beta=beta, mu=mu, lam=lam)
json.dump(row, open(os.path.join(HERE, tag + '.json'), 'w'), indent=1, default=float)
log('DONE ' + json.dumps({k: v for k, v in row.items() if k != 'secant'}, default=float))
print('DONE', tag)
