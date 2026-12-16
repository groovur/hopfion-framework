"""Paper I's point, properly balanced. E = J2a + mu J2iso_fb[beta] + lam J4 has TWO lengths^2 (beta, lam): the scale-free
content of (lam = phi^6, beta* = 0.45224514) is the ratio beta/lam; the ring radius is then fixed by the Derrick balance.
Here R0 = 3 stays pinned and (lam, beta) are scaled together, beta = (beta*/phi^6) lam, until the Derrick residual vanishes:
equivalent to keeping lam = phi^6, beta = beta* and relaxing R0 to R0_bal = 3 sqrt(phi^6/lam_bal).

usage: balanced_tied.py [mu]      (default 3 - phi)
"""
import importlib.util
import json
import os
import sys

import numpy as np
import torch

HERE = os.path.dirname(os.path.abspath(__file__))
mu = float(sys.argv[1]) if len(sys.argv) > 1 else None
sys.argv = ['x', 'lam']
sp_ = importlib.util.spec_from_file_location('bm', os.path.join(HERE, 'balanced_map.py')); bm = importlib.util.module_from_spec(sp_); sp_.loader.exec_module(bm)
S = bm.S
mu = S.MU if mu is None else mu
RATIO = 0.45224514 / S.LAM
tag = f'tied_mu{mu:.4f}'
lf = open(os.path.join(HERE, tag + '.log'), 'a'); log = lambda s: (lf.write(s + '\n'), lf.flush())
f = torch.from_numpy(np.load(os.path.join(HERE, f'map_lam_mu{S.MU:.4f}_lam{S.LAM:.3f}.npz'))['f'])
log(f'tied run mu = {mu:.6f}, beta/lam = {RATIO:.6f}')
hist, l0, l1 = [], S.LAM, S.LAM * 1.25
f, o = bm.relax_to(f, RATIO * l0, mu, l0, log); hist.append((l0, o['D'], o['V']))
for _ in range(8):
    f, o = bm.relax_to(f, RATIO * l1, mu, l1, log); hist.append((l1, o['D'], o['V']))
    (la, Da, _), (lb, Db, _) = hist[-2], hist[-1]
    log(f'  lam {lb:.5f} (phi^{np.log(lb) / np.log(S.PHI):.3f}) Derrick {Db:+.5f} V {o["V"]:.5f}')
    if abs(Db) < 1e-3 or Da == Db:
        break
    l1 = float(np.clip(lb - Db * (lb - la) / (Db - Da), 0.6 * lb, 1.6 * lb))
lam = hist[-1][0]; beta = RATIO * lam
E, I = S.energy(bm.G, f, 0 * f, beta, eps=0.0, fb_aniso=False, mu=mu, lam=lam)
row = dict(mu=mu, lam=lam, lam_phi_power=float(np.log(lam) / np.log(S.PHI)), beta=beta, beta_over_lam=RATIO,
           R0_bal_in_paper_units=float(3 * np.sqrt(S.LAM / lam)), derrick=S.derrick_residual(I, mu, lam), E=float(E),
           V=float(I['J2iso_fb'] / I['J2a']), J4_J2a=float(I['J4'] / I['J2a']), J2iso_over_J2a=float(I['J2iso'] / I['J2a']),
           nodes_pi=int((f > 3.13).sum()), hist=hist, **bm.shape(f, beta, mu, lam))
row = {k: (float(v) if isinstance(v, (np.floating, float)) else v) for k, v in row.items()}
np.savez(os.path.join(HERE, tag + '.npz'), f=f.numpy(), r=bm.G.r.numpy(), z=bm.G.z.numpy(), beta=beta, mu=mu, lam=lam)
json.dump(row, open(os.path.join(HERE, tag + '.json'), 'w'), indent=1, default=float)
log('DONE ' + json.dumps({k: v for k, v in row.items() if k != 'hist'}, default=float))
print('DONE', tag)
