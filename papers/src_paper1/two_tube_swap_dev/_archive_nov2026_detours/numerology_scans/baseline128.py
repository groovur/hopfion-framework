"""Baseline validation of the ADOPTED functional (author 2026-11-10): local feedback on J2iso only, J2a and J4 bare, eps = 0.
128^2, gamma = 0. Strict stop: |grad|_M < GTOL, or energy unchanged to 1e-13 over 400 iterations (stall), or MAXIT.
Starts: relaxed (stored 256^2 balanced field), rational (narrow rational profile, C = 0.6 R0), out / in (relaxed with its
outer half stretched by 1.25 / compressed by 0.8 about the core). Pass = all starts reach GTOL on the same field.

usage: baseline128.py <beta> <start> [maxit]
"""
import json
import os
import sys
import time

import numpy as np
import torch
from scipy.interpolate import RegularGridInterpolator as RGI

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), '..'))
import two_tube_swap_solver as S

torch.set_num_threads(4)
GTOL = 1e-4
KW = dict(eps=0.0, fb_aniso=False)
HERE = os.path.dirname(os.path.abspath(__file__))
SRC = os.path.join(HERE, '..', 'data', 'two_tube_swap_balanced_beta2.2795.npz')


def start_field(G, kind):
    if kind == 'rational':
        return S.rational_ic(G)[0]
    d = np.load(SRC)
    I = RGI((d['r'], d['z']), d['f'], bounds_error=False, fill_value=0.0)
    R, Z = np.meshgrid(G.r.numpy(), G.z.numpy(), indexing='ij')
    if kind in ('out', 'in'):
        s = 1.25 if kind == 'out' else 0.8
        rho, chi = np.hypot(R - G.R0, Z), np.arctan2(Z, R - G.R0)
        se = 1 + (s - 1) * np.maximum(np.cos(chi), 0) ** 2
        rs = np.where(rho > 2, 2 + (rho - 2) / se, rho)
        R, Z = G.R0 + rs * np.cos(chi), rs * np.sin(chi)
    return torch.from_numpy(I(np.stack([R.ravel(), Z.ravel()], 1)).reshape(R.shape))


def grad_norm(G, f, beta):
    ff, _ = G.masks()
    F = f.clone().requires_grad_(True)
    E = S.energy(G, F, 0 * f, beta, **KW)[0]
    g, = torch.autograd.grad(E, F)
    return float(E), float(torch.sqrt(((g ** 2 / S.node_volume(G))[~ff]).sum()))


def shape(G, f):
    r, z = G.r.numpy(), G.z.numpy(); F = f.numpy()
    out = {f'f{x}': float(np.interp(x, r, F[:, 0])) for x in (5, 8, 12, 20)}
    k = (r > 4.5) & (r < 14); d = np.abs(np.diff(F[k, 0])) / np.diff(r[k])
    out['slope'] = float(d.max())
    return out


if __name__ == '__main__':
    beta, kind = float(sys.argv[1]), sys.argv[2]
    maxit = int(sys.argv[3]) if len(sys.argv) > 3 else 20000
    G = S.Grid(128, R0=3.0, M=8, stretch=29.0, gamma_pins=True)
    f, _ = G.apply_bc(start_field(G, kind), torch.zeros(128, 128))
    tag = f'base128_beta{beta:g}_{kind}'
    lf = open(os.path.join(HERE, tag + '.log'), 'w')
    say = lambda s: (lf.write(s + '\n'), lf.flush())
    E0, g0 = grad_norm(G, f, beta); say(f'start {kind}: E = {E0:.6f} |grad|_M = {g0:.3e}  {shape(G, f)}')
    t0, state = time.time(), dict(E=[], why='maxit')

    def monitor(F, Gm, it):
        E, gn = grad_norm(G, F.detach(), beta); state['E'].append(E)
        say(f'  it {it:6d}  E = {E:.9f}  |grad|_M = {gn:.3e}  t = {time.time() - t0:.0f}s  {shape(G, F.detach())}')
        if gn < GTOL:
            state['why'] = 'gtol'; return True
        if len(state['E']) > 2 and abs(state['E'][-1] - state['E'][-3]) <= 1e-13 * abs(E):
            state['why'] = 'stall'; return True
        return False
    f, _, hist = S.relax(G, f, 0 * f, beta, relax_gamma=False, max_iter=maxit, tol=0.0, every=200, log=None, monitor=monitor,
                         energy_kw=KW)
    E, I = S.energy(G, f, 0 * f, beta, **KW); _, gn = grad_norm(G, f, beta)
    res = dict(beta=beta, start=kind, stop=state['why'], iters=hist[-1][0], t=time.time() - t0, E=float(E), grad=gn,
               V=float(I['J2iso_fb'] / I['J2a']), J4_J2a=float(I['J4'] / I['J2a']), derrick=S.derrick_residual(I),
               fmin=float(f.min()), fmax=float(f.max()), **shape(G, f))
    say('RESULT ' + json.dumps(res))
    np.savez(os.path.join(HERE, tag + '.npz'), f=f.numpy(), r=G.r.numpy(), z=G.z.numpy())
    json.dump(res, open(os.path.join(HERE, tag + '.json'), 'w'), indent=1)
    print('RESULT', json.dumps(res))
