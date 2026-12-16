#!/usr/bin/env python3
"""Two-tube Hopfion with the swap angle gamma: reproducible pipeline, from the rational initial field to the exchange spectra.

Model (proof/ layers 10, 12, 13; notes/two_tube_swap_solver.md):
    n' = R1(gamma(r,z)) n,  n = (sin f cos Phi, sin f sin Phi, cos f),  Phi = chi + varphi  (axisymmetric, z >= 0 mirror)
    E  = J2a' + mu J2iso_fb' + lam J4'   (sum form), mu = 3 - phi, lam = phi^6  [Paper I inputs, NOT derived in the graph]
    J2a' weight w'^2 [+ eps (1 - I6(n'))]  (five-fold A5 term, option A);  optional density feedback on J2a (fb_aniso)
    f in [0, pi] (one-sided penalty); f = pi at the core node (R0, 0); f = 0 on the axis and at infinity;
    gamma = 0 at infinity, on the axis and at the core pin. Stretched, compactified grid r = a xi/(1 - xi).
Library: two_tube_swap_solver.py (functional, P1 stencil, relaxation), two_tube_swap_sparse.py (sparse gamma-Hessian,
inertia/constraint matrices, guaranteed lowest eigenvalues by Sylvester inertia counts). Gates: two_tube_swap_gates.py.

Stages (each writes OUT/<stage>.json and fields OUT/*.npz; later stages read earlier outputs):
    chain     rational IC -> uniform N/4 box -> uniform N/2 box -> stretched N (warm starts), at beta_ref, converged
    scan      static torus (gamma = 0) at each beta in --betas, warm-started in chains outward from beta_ref
    balance   Derrick-balanced torus: PCHIP root of the fixed-beta Derrick residual in log beta, relaxed there
    spectra   at the balanced torus: (i) unconstrained gamma spectrum (uniform inertia), (ii) volume-constrained exchange
              mode, (iii) density-weighted inertia (rho0 + e) with the (rho0 + e)-weighted exchange constraint, per rho0,
              and resonance windows
Convergence: L-BFGS (exact autodiff gradient) until V, J4/J2a and the Derrick residual change by < tol_obs (relative)
over 200 iterations, or max_iter.

Usage:
    python3.11 two_tube_swap_pipeline.py --out runs/full                      # everything, 256^2 (~1-2 days on a laptop)
    python3.11 two_tube_swap_pipeline.py --out runs/quick --quick             # whole chain on 64^2 in tens of minutes
    python3.11 two_tube_swap_pipeline.py --out runs/full --stages spectra     # rerun one stage from saved outputs
Options: --fb-aniso, --eps E, --betas ..., --rho0 ..., --beta-ref B, --N N
"""
import argparse
import json
import os
import time

import numpy as np
import torch
from scipy.interpolate import PchipInterpolator
from scipy.optimize import brentq, minimize_scalar
from scipy.sparse.linalg import eigsh

import two_tube_swap_solver as S
import two_tube_swap_sparse as SP

ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
ap.add_argument('--out', required=True)
ap.add_argument('--stages', default='chain,scan,balance,spectra', help='any of chain,scan,balance,spectra,stage2')
ap.add_argument('--quick', action='store_true', help='64^2 stretched grid, fewer betas and iterations (smoke test)')
ap.add_argument('--N', type=int, default=256)
ap.add_argument('--stretch', type=float, default=29.0)
ap.add_argument('--R0', type=float, default=3.0)
ap.add_argument('--M', type=int, default=8, help='azimuthal quadrature points (even; 16 when eps != 0 and gamma != 0)')
ap.add_argument('--beta-ref', type=float, default=0.45224514)
ap.add_argument('--betas', type=float, nargs='*', default=[0.3, 0.6, 1.0, 1.6, 2.5, 4.0])
ap.add_argument('--rho0', type=float, nargs='*', default=[1e-3, 1e-2, 1e-1], help='background inertia / e_core')
ap.add_argument('--eps', type=float, default=0.0)
ap.add_argument('--fb-aniso', action='store_true')
ap.add_argument('--rho-env', type=float, default=0.0, help='uniform environment density added to the local feedback (author 2026-11-09)')
ap.add_argument('--xi', type=float, default=0.0, help='healing length of the smoothed feedback medium (option B); 0 = local feedback')
ap.add_argument('--max-iter', type=int, default=6000)
ap.add_argument('--tol-obs', type=float, default=1e-5)
ap.add_argument('--threads', type=int, default=4)
ap.add_argument('--gamma-steps', type=int, default=10, help='stage 2: gamma_c from 0 to pi in this many steps')
ap.add_argument('--alphas', type=float, nargs='*', default=[0.0], help='stage 2: swap-axis azimuths (0 and pi/10 = 0.31416)')
ap.add_argument('--constraints', default='none,mass', help='stage 2: none and/or mass ((rho0 + e)-weighted inner mass held)')
ap.add_argument('--rho0-stage2', type=float, default=1e-2, help='stage 2: rho0 / e_core in the mass constraint')
ap.add_argument('--release-pin', action='store_true', help='stage 2: gamma free at the core pin (default: gamma = 0 there)')
ap.add_argument('--stage2-iter', type=int, default=2000)
ap.add_argument('--warm', default=None, help='chain: start from this saved field (same grid) instead of the rational initial field')
ap.add_argument('--gamma-list', type=float, nargs='*', default=None, help='stage 2: explicit gamma_c values (overrides --gamma-steps)')
a = ap.parse_args()
if a.quick:
    import sys
    a.N, a.max_iter = 64, 1500
    if '--betas' not in sys.argv:
        a.betas = [1.0, 2.5, 4.0]
torch.set_num_threads(a.threads)
os.makedirs(a.out, exist_ok=True)
KW = dict(eps=a.eps, fb_aniso=a.fb_aniso, xi=a.xi, rho_env=a.rho_env)
G = S.Grid(a.N, R0=a.R0, M=a.M, stretch=a.stretch, gamma_pins=True)
P = lambda name: os.path.join(a.out, name)
LOG = open(P('pipeline.log'), 'a')


def log(s):
    print(s, flush=True); LOG.write(s + '\n'); LOG.flush()


def save_json(name, obj):
    json.dump(obj, open(P(name), 'w'), indent=1)


def derrick(grid, f, beta, I, g=None, kw=None):
    kw = KW if kw is None else kw
    if kw.get('rho_env', 0):
        return S.derrick_env(grid, f, beta, kw['rho_env'], eps=kw['eps'], alpha=kw.get('alpha', 0.0), fb_aniso=kw['fb_aniso'], g=g)
    if kw.get('xi', 0) > 0:
        return S.derrick_medium(grid, f, beta, kw['xi'], eps=kw['eps'], alpha=kw.get('alpha', 0.0), fb_aniso=kw['fb_aniso'], g=g)
    return S.derrick_residual(I)


def observables(grid, f, beta):
    E, I = S.energy(grid, f, 0 * f, beta, **KW)
    return dict(E=float(E), V=float(I['J2iso_fb'] / I['J2a']), J4_J2a=float(I['J4'] / I['J2a']),
                derrick=derrick(grid, f, beta, I), J2a=float(I['J2a']), J2iso=float(I['J2iso']),
                J2iso_fb=float(I['J2iso_fb']), J4=float(I['J4']))


def converge(grid, f, beta, tag, max_iter=None):
    """Relax f (gamma = 0) until the observables settle; returns (field, observables, iterations)."""
    prev = {}
    lf = open(P(f'{tag}.log'), 'w')

    def monitor(F, Gm, it):
        o = observables(grid, F.detach(), beta)
        lf.write(f'  obs @ {it}: ' + '  '.join(f'{k}={v:.8f}' for k, v in o.items()) + '\n'); lf.flush()
        stop = bool(prev) and all(abs(o[k] - prev[k]) <= a.tol_obs * max(abs(prev[k]), 1e-3) for k in ('V', 'J4_J2a', 'derrick'))
        prev.update(o)
        return stop
    f, g = grid.apply_bc(f, 0 * f)
    f, _, hist = S.relax(grid, f, g, beta, relax_gamma=False, max_iter=max_iter or a.max_iter, tol=1e-9, every=200,
                         log=lambda s: (lf.write(s + '\n'), lf.flush()), monitor=monitor, energy_kw=KW)
    return f, observables(grid, f, beta), hist[-1][0]


def load_field(name):
    return torch.from_numpy(np.load(P(name))['f'])


def save_field(name, grid, f, **extra):
    np.savez(P(name), f=f.numpy(), r=grid.r.numpy(), z=grid.z.numpy(), **extra)


stages = a.stages.split(',')
t_all = time.time()
cfg = dict(N=a.N, stretch=a.stretch, R0=a.R0, M=a.M, eps=a.eps, fb_aniso=a.fb_aniso, xi=a.xi, rho_env=a.rho_env, beta_ref=a.beta_ref,
           inputs='mu = 3 - phi, lam = phi^6 (Paper I, not graph-derived)', torch=torch.__version__)
save_json('config.json', cfg)

# ------------------------------------------------------------------ chain: from the rational initial field
if 'chain' in stages:
    t0 = time.time(); res = {}
    f_prev, grid_prev = None, None
    if a.warm:                                                       # warm start: relax a saved field directly on G
        Wd = np.load(a.warm)
        same = Wd['f'].shape == (a.N, a.N) and np.allclose(Wd['r'], G.r.numpy())
        fw = torch.from_numpy(Wd['f']) if same else S.resample(Wd['f'], Wd['r'], Wd['z'], G)   # other grid: interpolate
        f, o, it = converge(G, fw, a.beta_ref, 'chain_warm')
        res = dict(warm=a.warm, iters=it, t=time.time() - t0, **o)
        save_field('beta_ref.npz', G, f, beta=a.beta_ref); save_json('chain.json', res); log(f'chain warm ({a.warm}): {o}')
    for N_u in (() if a.warm else (32,) if a.quick else (64, 128)):
        h = 32.0 / N_u                                                   # uniform axis-node box of size 32
        assert abs(a.R0 / h - round(a.R0 / h)) < 1e-12, 'R0 must sit on a node of the uniform grid'
        Gu = S.Grid(N_u, h, a.R0, a.M, axis_node=True, gamma_pins=True)
        f = S.rational_ic(Gu)[0] if f_prev is None else S.resample(f_prev.numpy(), grid_prev.r.numpy(), grid_prev.z.numpy(), Gu)
        f, o, it = converge(Gu, f, a.beta_ref, f'chain_uniform{N_u}')
        res[f'uniform{N_u}'] = dict(h=h, iters=it, **o); log(f'chain uniform {N_u}: {o}')
        f_prev, grid_prev = f, Gu
    if not a.warm:
        f = S.resample(f_prev.numpy(), grid_prev.r.numpy(), grid_prev.z.numpy(), G)
        f, o, it = converge(G, f, a.beta_ref, 'chain_stretched')
        res['stretched'] = dict(iters=it, **o); res['t'] = time.time() - t0
        save_field('beta_ref.npz', G, f, beta=a.beta_ref); save_json('chain.json', res); log(f'chain stretched: {o}')

# ------------------------------------------------------------------ scan
if 'scan' in stages:
    t0 = time.time(); f_ref = load_field('beta_ref.npz')
    # extend an existing scan: keep its rows and warm-start each chain from the nearest converged field
    rows = json.load(open(P('scan.json'))) if os.path.exists(P('scan.json')) else [dict(beta=a.beta_ref, **observables(G, f_ref, a.beta_ref))]
    done_b = {r['beta'] for r in rows}
    up = sorted(b for b in a.betas if b > a.beta_ref and b not in done_b)
    down = sorted((b for b in a.betas if b < a.beta_ref and b not in done_b), reverse=True)

    def nearest_field(b, side):
        cand = [c for c in done_b if (c > b if side < 0 else c < b) and (c >= a.beta_ref if side > 0 else c <= a.beta_ref)]
        if not cand: return f_ref.clone()
        c = min(cand, key=lambda c: abs(c - b))
        return f_ref.clone() if abs(c - a.beta_ref) < 1e-12 else load_field(f'scan_beta{c:g}.npz')

    for chain, side in ((up, +1), (down, -1)):
        if not chain: continue
        f = nearest_field(chain[0], side)
        for b in chain:
            f, o, it = converge(G, f, b, f'scan_beta{b:g}')
            save_field(f'scan_beta{b:g}.npz', G, f, beta=b)
            rows.append(dict(beta=b, iters=it, **o)); log(f'scan beta={b:g}: V={o["V"]:.6f} J4/J2a={o["J4_J2a"]:.6f} derrick={o["derrick"]:+.6f}')
            save_json('scan.json', sorted(rows, key=lambda r: r['beta']))
    save_json('scan.json', sorted(rows, key=lambda r: r['beta'])); log(f'scan done in {time.time() - t0:.0f}s')

# ------------------------------------------------------------------ balance
if 'balance' in stages:
    rows = json.load(open(P('scan.json')))
    b = np.array([r['beta'] for r in rows]); x = np.log(b)
    fD = PchipInterpolator(x, [r['derrick'] for r in rows]); fV = PchipInterpolator(x, [r['V'] for r in rows])
    fG = PchipInterpolator(x, [r['J4_J2a'] for r in rows])
    phi = (1 + 5 ** 0.5) / 2
    res = dict(scan_interp=dict(beta_V_eq_phi=float(np.exp(brentq(lambda t: fV(t) - phi, x[0], x[-1])))
                                if (min(r['V'] for r in rows) < phi < max(r['V'] for r in rows)) else None))
    bD = float(np.exp(brentq(lambda t: fD(t), x[0], x[-1])))
    res['scan_interp'].update(beta_balance=bD, V=float(fV(np.log(bD))), J4_J2a=float(fG(np.log(bD))), beta_over_R0sq=bD / a.R0 ** 2)
    i = int(np.argmin(abs(b - bD))); warm = 'beta_ref.npz' if abs(b[i] - a.beta_ref) < 1e-12 else f'scan_beta{b[i]:g}.npz'
    f, o, it = converge(G, load_field(warm), bD, 'balance')
    save_field('balanced.npz', G, f, beta=bD)
    res['relaxed'] = dict(beta=bD, iters=it, **o); save_json('balance.json', res); log(f'balance: {res}')

# ------------------------------------------------------------------ spectra
if 'spectra' in stages:
    bal = json.load(open(P('balance.json')))['relaxed']; beta = bal['beta']; f = load_field('balanced.npz')
    res = dict(beta=beta)
    # (i)-(ii) uniform inertia: unconstrained spectrum and volume-constrained exchange
    H, Mm, C, idx = SP.assemble(G, f, beta, **KW); H = (H + H.T) / 2
    F = f.numpy().ravel()[idx]

    def share(v, M_):
        w = v * (M_ @ v); w = w / w.sum()
        return dict(torus_f_gt_0p3=float(w[F > 0.3].sum()), inner_gt_pi2=float(w[F > np.pi / 2].sum()))

    def exchange(H_, M_, C_):
        # feasibility: the cone v^T C v = 0 has non-trivial points only if C has directions of both signs
        n_neg, n_pos = SP.count_below(C_, M_, 0.0), SP.count_below(-C_, M_, 0.0)
        if n_neg == 0 or n_pos == 0:
            return dict(feasible=False, C_negative_directions=n_neg, C_positive_directions=n_pos,
                        note='constraint admits no swap: every gamma changes the conserved quantity with one sign')
        lam = lambda k: float(SP.lowest_eig(H_ - k * C_, M_, lo=-1e3, hi=1e3, tol=1e-8)[0][0])
        scan = {float(k): lam(k) for k in (-100, -30, -10, -3, -1, -0.3, 0, 0.3, 1, 3, 10, 30, 100)}
        ks = sorted(scan)
        while max(scan, key=scan.get) in (ks[0], ks[-1]):
            k = 3 * (ks[0] if max(scan, key=scan.get) == ks[0] else ks[-1]); scan[float(k)] = lam(k); ks = sorted(scan)
        i = ks.index(max(scan, key=scan.get))
        kap = float(minimize_scalar(lambda k: -lam(k), bounds=(ks[i - 1], ks[i + 1]), method='bounded',
                                    options=dict(xatol=1e-6)).x)
        vals, vecs = SP.lowest_eig(H_ - kap * C_, M_, lo=-1e3, hi=1e3, tol=1e-9); v = vecs[:, 0]
        return dict(feasible=True, C_negative_directions=n_neg, kappa=kap, lambda_c=float(vals[0]), vCv_over_vMv=float(v @ (C_ @ v)) / float(v @ (M_ @ v)), **share(v, M_),
                    lambda_min_vs_kappa={str(k): scan[k] for k in ks})
    res['negative_count_H'] = SP.count_below(H, Mm, 0.0)
    vals, vecs = eigsh(H, k=6, M=Mm, sigma=-1e-6, which='LM'); o = np.argsort(vals)
    res['uniform_unconstrained'] = [dict(eig=float(vals[i]), **share(vecs[:, i], Mm)) for i in o]
    res['uniform_volume_exchange'] = exchange(H, Mm, C); save_json('spectra.json', res)
    log(f"spectra uniform: lowest {res['uniform_unconstrained'][0]}; exchange {res['uniform_volume_exchange'].get('lambda_c', 'infeasible')}")
    # (iii) density-weighted inertia and (rho0 + e)-weighted exchange, per rho0
    es, fs, ws = [], [], []
    for fv, gv, fr, fz, gr, gz, rc, zc, vol in S.p1_pieces(G, f, torch.zeros_like(f)):
        d = S._densities(fv, gv, fr, fz, gr, gz, rc, zc, a.R0, G.Phi0, beta, True, a.eps, 0.0, a.fb_aniso)
        es.append(d['e'].numpy().ravel()); fs.append(fv.numpy().ravel()); ws.append(vol.numpy().ravel())
    e, fv_, vol_ = map(np.concatenate, (es, fs, ws)); sel = fv_ > np.pi / 2
    e_core = float(np.average(e[sel], weights=vol_[sel])); res['e_core'] = e_core; res['weighted'] = []
    for frac in a.rho0:
        Hw, Mw, Cw, _ = SP.assemble_weighted(G, f, beta, frac * e_core, eps=a.eps, fb_aniso=a.fb_aniso, c_rho0=True)
        row = dict(rho0_over_e_core=frac, negative_count=SP.count_below(Hw, Mw, 0.0))
        v_, ve = eigsh(Hw, k=6, M=Mw, sigma=-1e-9, which='LM'); o = np.argsort(v_)
        row['unconstrained'] = [dict(eig=float(v_[i]), **share(ve[:, i], Mw)) for i in o]
        row['resonance_windows'] = {}
        for sg in (0.3, 1.0, 3.0, 10.0):
            vv, vw = eigsh(Hw, k=30, M=Mw, sigma=sg, which='LM')
            sh = [share(vw[:, i], Mw)['torus_f_gt_0p3'] for i in range(len(vv))]; j = int(np.argmax(sh))
            row['resonance_windows'][str(sg)] = dict(max_torus_share=float(sh[j]), at_eig=float(vv[j]),
                                                     n_over_half=int(sum(x > 0.5 for x in sh)))
        row['mass_exchange'] = exchange(Hw, Mw, Cw)
        res['weighted'].append(row); save_json('spectra.json', res)
        mx = row['mass_exchange']
        log(f"spectra weighted rho0/e_core={frac:g}: " + (f"exchange lambda_c {mx['lambda_c']:.5f} torus {mx['torus_f_gt_0p3']:.3f}"
                                                           if mx['feasible'] else f"exchange infeasible ({mx})"))
# ------------------------------------------------------------------ stage 2: large-amplitude swap barrier E(gamma_c)
if 'stage2' in stages:
    import math
    bal = json.load(open(P('balance.json')))['relaxed']; beta = bal['beta']; f0 = load_field('balanced.npz')
    G2 = S.Grid(a.N, R0=a.R0, M=16, stretch=a.stretch, gamma_pins=not a.release_pin)   # M = 16: five-fold terms exact
    if a.release_pin:                                                                  # gamma free at the pin, zero on axis/infinity
        _m = G2.masks
        def masks_release():
            ff, fg = _m(); fg = fg.clone(); fg[G2.iR0, 0] = False; return ff, fg
        G2.masks = masks_release
    mnode = S.node_volume(G2)
    region = (f0 > math.pi / 2).double() * mnode; region = region / region.sum()      # fixed tube region (start field)
    E0, I0 = S.energy(G2, f0, 0 * f0, beta, **KW)
    # e_core for rho0
    es, fs, ws = [], [], []
    for fv, gv, fr, fz, gr, gz, rc, zc, vol in S.p1_pieces(G2, f0, torch.zeros_like(f0)):
        d = S._densities(fv, gv, fr, fz, gr, gz, rc, zc, a.R0, G2.Phi0, beta, True, a.eps, 0.0, a.fb_aniso)
        es.append(d['e'].numpy().ravel()); fs.append(fv.numpy().ravel()); ws.append(vol.numpy().ravel())
    e_, fv_, vol_ = map(np.concatenate, (es, fs, ws)); sel = fv_ > math.pi / 2
    rho0 = a.rho0_stage2 * float(np.average(e_[sel], weights=vol_[sel]))
    Kmass = lambda I: float(rho0 * I['K_0'] + I['K_e'])
    out = dict(beta=beta, eps=a.eps, fb_aniso=a.fb_aniso, release_pin=a.release_pin, rho0=rho0, E0=float(E0), K0=Kmass(I0), sweeps=[])
    tag2 = 'stage2' + ('_release' if a.release_pin else '')
    for cons in a.constraints.split(','):
        for alpha in (a.alphas if a.eps else [0.0]):
            kw2 = dict(KW, alpha=alpha); f, g = f0.clone(), torch.zeros_like(f0); rows = []
            gcs = a.gamma_list if a.gamma_list else [math.pi * k / a.gamma_steps for k in range(a.gamma_steps + 1)]
            for k, gc in enumerate(gcs):
                t_step = time.time()
                def extra(F, Gm, gc=gc):
                    pen = 1e6 * ((region * Gm).sum() - gc) ** 2
                    if cons == 'mass':
                        _, I = S.energy(G2, F, Gm, beta, **kw2)
                        pen = pen + 1e6 * ((rho0 * I['K_0'] + I['K_e']) / out['K0'] - 1) ** 2
                    return pen
                g = g + (gc - float((region * g).sum())) * (region > 0).double()               # nudge the region to gamma_c
                f, g = G2.apply_bc(f, g)
                prevE = []
                def mon2(F, Gm, it):                                       # stop when E changes < 1e-7 relative over 200 iterations
                    Ev = float(S.energy(G2, F.detach(), Gm.detach(), beta, **kw2)[0]); prevE.append(Ev)
                    return len(prevE) > 1 and abs(prevE[-1] - prevE[-2]) <= 1e-7 * abs(prevE[-2])
                f, g, hist = S.relax(G2, f, g, beta, relax_gamma=True, max_iter=a.stage2_iter, tol=1e-9, log=None,
                                     energy_kw=kw2, extra=extra, monitor=mon2, every=200)
                E, I = S.energy(G2, f, g, beta, **kw2)
                row = dict(gamma_c=gc, E=float(E), dE=float(E - E0), gamma_mean_region=float((region * g).sum()),
                           mass_rel_change=Kmass(I) / out['K0'] - 1, derrick=derrick(G2, f, beta, I, g, kw2),
                           V=float(I['J2iso_fb'] / I['J2a']), J4_J2a=float(I['J4'] / I['J2a']),
                           gamma_max=float(g.max()), gamma_min=float(g.min()), f_max=float(f.max()), iters=hist[-1][0],
                           t_step=time.time() - t_step)
                rows.append(row); log(f"{tag2} {cons} alpha={alpha:.4f} gamma_c={gc:.4f}: dE={row['dE']:+.5f} "
                                     f"<gamma>={row['gamma_mean_region']:.4f} dmass={row['mass_rel_change']:+.2e} derrick={row['derrick']:+.4f}")
                if k in (len(gcs) // 2, len(gcs) - 1):
                    np.savez(P(f'{tag2}_{cons}_a{alpha:.4f}_k{k}.npz'), f=f.numpy(), gamma=g.numpy(), r=G2.r.numpy(), z=G2.z.numpy())
                out_s = dict(constraint=cons, alpha=alpha, rows=rows)
                save_json(f'{tag2}.json', dict(out, sweeps=out['sweeps'] + [out_s]))
            out['sweeps'].append(dict(constraint=cons, alpha=alpha, rows=rows)); save_json(f'{tag2}.json', out)
log(f'pipeline stages {stages} done in {time.time() - t_all:.0f}s -> {a.out}')
