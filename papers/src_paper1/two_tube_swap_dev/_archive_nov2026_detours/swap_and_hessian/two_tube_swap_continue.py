"""Continue a stretched-256 relaxation from its saved field (same grid, no resampling), preconditioned L-BFGS
(stiffness scaling), logging the observables; stop when V, J4/J2a and the Derrick residual change by < 1e-5 relative over
200 iterations, or at max_iter. Usage: python3.11 two_tube_swap_continue.py BETA SAVED.npz MAX_ITER"""
import json, sys, time
import numpy as np, torch
import two_tube_swap_solver as S
beta, saved, max_iter = float(sys.argv[1]), sys.argv[2], int(sys.argv[3])
G = S.Grid(256, R0=3.0, M=8, stretch=29.0, gamma_pins=True)
f = torch.from_numpy(np.load(saved)['f']); f, _ = G.apply_bc(f, 0 * f)
tag = f'data/two_tube_swap_stretched256_beta{beta:g}_cont'
logf = open(tag + '.log', 'w')
log = lambda s: (logf.write(s + '\n'), logf.flush())
prev = {}
def obs(F):
    E, I = S.energy(G, F, 0 * F, beta)
    return dict(E=float(E), V=float(I['J2iso_fb'] / I['J2a']), J4_J2a=float(I['J4'] / I['J2a']),
                derrick=float((I['J2a'] + S.MU * I['Jvir'] - S.LAM * I['J4']) / (S.LAM * I['J4'])))
def monitor(F, Gm, it):
    o = obs(F.detach())
    log(f'  obs @ {it}: ' + '  '.join(f'{k}={v:.8f}' for k, v in o.items()))
    stop = bool(prev) and all(abs(o[k] - prev[k]) <= 1e-5 * abs(prev[k]) for k in ('V', 'J4_J2a', 'derrick'))
    prev.update(o)
    return stop
t0 = time.time()
f, _, hist = S.relax(G, f, 0 * f, beta, relax_gamma=False, max_iter=max_iter, tol=1e-9, log=log, every=200,
                     precond='stiffness', monitor=monitor)
o = obs(f); F = f.numpy()
res = dict(beta=beta, **o, iters=hist[-1][0], rel_grad_this_run=hist[-1][2] / hist[0][2], t=time.time() - t0,
           pin_neighbours_r=[float(F[G.iR0 - 1, 0]), float(F[G.iR0 + 1, 0])])
np.savez(tag + '.npz', f=F, r=G.r.numpy(), z=G.z.numpy(), beta=beta)
json.dump(res, open(tag + '.json', 'w'), indent=1); print(json.dumps(res, indent=1))
