"""Selector test (S1, note (r)): along beta/lam at fixed mu, balanced states (relax + secant on lam, |D| < 1e-3, R0 = 3,
128^2, adopted functional). Records V and the energy-term ratios; looks for the maximum of lam J4/J2a (= 1 + mu Jvir/J2a).

usage: extremum_scan.py <tag> <start.npz> <ratio> [<ratio> ...]     (ratios visited in the given order, warm-chained)
"""
import importlib.util
import json
import os
import sys

import numpy as np
import torch

HERE = os.path.dirname(os.path.abspath(__file__))
tag, start, ratios = sys.argv[1], sys.argv[2], [float(x) for x in sys.argv[3:]]
sys.argv = ['x', 'lam']
sp_ = importlib.util.spec_from_file_location('bm', os.path.join(HERE, 'balanced_map.py')); bm = importlib.util.module_from_spec(sp_); sp_.loader.exec_module(bm)
S = bm.S
d0 = np.load(os.path.join(HERE, start)); mu = float(d0['mu']); f = torch.from_numpy(d0['f']); lam = float(d0['lam'])
out = os.path.join(HERE, f'extremum_{tag}.json')
rows = json.load(open(out)) if os.path.exists(out) else []
lf = open(os.path.join(HERE, f'extremum_{tag}.log'), 'a'); log = lambda s: (lf.write(s + '\n'), lf.flush())
for ratio in ratios:
    if any(abs(r['beta_over_lam'] - ratio) < 1e-9 for r in rows):
        continue
    log(f'ratio {ratio:.5f} (mu {mu:.5f}), start lam {lam:.4f}')
    f, o = bm.relax_to(f, ratio * lam, mu, lam, log); h = [(lam, o['D'])]
    l1 = lam * (1 - 1.5 * o['D'])
    for _ in range(6):
        if abs(h[-1][1]) < 1e-3:
            break
        f, o = bm.relax_to(f, ratio * l1, mu, l1, log); h.append((l1, o['D']))
        (la, Da), (lb, Db) = h[-2], h[-1]
        if abs(Db) < 1e-3 or Da == Db:
            break
        l1 = float(np.clip(lb - Db * (lb - la) / (Db - Da), 0.7 * lb, 1.4 * lb))
    lam = h[-1][0]; beta = ratio * lam
    I = S.integrals(bm.G, f, 0 * f, beta, 'p1', True, 0.0, 0.0, False); J = float(I['J2a'])
    row = dict(mu=mu, beta_over_lam=ratio, lam=lam, beta=beta, derrick=S.derrick_residual(I, mu, lam), V=float(I['J2iso_fb']) / J,
               muJ2isofb_over_J2a=mu * float(I['J2iso_fb']) / J, lamJ4_over_J2a=lam * float(I['J4']) / J,
               muJvir_over_J2a=mu * float(I['Jvir']) / J, J4_J2a=float(I['J4']) / J, J2iso_over_J2a=float(I['J2iso']) / J,
               R0_bal=float(3 * np.sqrt(S.LAM / lam)), nodes_pi=int((f > 3.13).sum()), secant=h)
    rows.append(row); json.dump(rows, open(out, 'w'), indent=1, default=float)
    np.savez(os.path.join(HERE, f'extremum_{tag}_r{ratio:.5f}.npz'), f=f.numpy(), r=bm.G.r.numpy(), z=bm.G.z.numpy(), beta=beta, mu=mu, lam=lam)
    log('  ROW ' + json.dumps({k: v for k, v in row.items() if k != 'secant'}, default=float))
print('DONE', tag)
