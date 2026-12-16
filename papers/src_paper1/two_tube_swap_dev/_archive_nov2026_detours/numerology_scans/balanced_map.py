"""Balanced-state map of the ADOPTED functional (author 2026-11-10): E = J2a + mu J2iso_fb[beta] + lam J4, eps = 0,
local feedback on J2iso only. 128^2, gamma = 0, R0 = 3 pinned. For each (mu, lam): the beta where the Derrick residual
vanishes (secant on beta, |residual| < 1e-3), then the observables on that field.

A uniform environment acting on both gradient terms (author) is the same problem at lam_eff = lam (1 + beta rho_env),
beta_eff = beta/(1 + beta rho_env): the lam line IS the environment line (golden environment 1 + beta rho_env = phi <->
lam_eff = phi lam).

Each relaxation is warm-started from the nearest finished point (never from the rational profile), runs until V, J4/J2a and
the Derrick residual each move < 2e-5 (relative; absolute for Derrick) over two consecutive 200-iteration checks, min 600,
max 4000; fields with more than 2 nodes at f > 3.13 are flagged (core defect).

usage: balanced_map.py mu|lam          (resumes from map_<line>.json)
"""
import json
import os
import sys
import time

import numpy as np
import torch
from scipy.interpolate import RegularGridInterpolator as RGI
from scipy.optimize import brentq, least_squares

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), '..'))
import two_tube_swap_solver as S

torch.set_num_threads(4)
PHI = S.PHI
HERE = os.path.dirname(os.path.abspath(__file__))
START = os.path.join(HERE, 'base128_beta2.2795_relaxed.npz')
G = S.Grid(128, R0=3.0, M=8, stretch=29.0, gamma_pins=True)
R0 = 3.0
LINES = {'mu': [(m, S.LAM) for m in (S.MU, 1 + PHI ** -3, 1.0, PHI, 2.0)],                 # 3 - phi first, then outward
         'lam': [(S.MU, PHI ** k) for k in (6, 5, 4, 7, 8)]}


def relax_to(f, beta, mu, lam, log):
    kw = dict(eps=0.0, fb_aniso=False, mu=mu, lam=lam)
    prev, calm, t0 = None, 0, time.time()

    def obs(F):
        E, I = S.energy(G, F, 0 * F, beta, **kw)
        return dict(E=float(E), V=float(I['J2iso_fb'] / I['J2a']), g=float(I['J4'] / I['J2a']), D=S.derrick_residual(I, mu, lam))

    def monitor(F, Gm, it):
        nonlocal prev, calm
        o = obs(F.detach())
        ok = prev is not None and abs(o['V'] / prev['V'] - 1) < 2e-5 and abs(o['g'] / prev['g'] - 1) < 2e-5 and abs(o['D'] - prev['D']) < 2e-5
        calm = calm + 1 if ok else 0
        prev = o
        return it >= 600 and calm >= 2
    f, _, hist = S.relax(G, f, 0 * f, beta, relax_gamma=False, max_iter=4000, tol=0.0, every=200, log=None, monitor=monitor,
                         energy_kw=kw)
    o = obs(f)
    log(f'    beta {beta:.6f}: it {hist[-1][0]} t {time.time() - t0:.0f}s  E {o["E"]:.5f} V {o["V"]:.5f} J4/J2a {o["g"]:.5f} '
        f'Derrick {o["D"]:+.5f}  nodes f>3.13: {int((f > 3.13).sum())}')
    return f, o


def shape(f, beta, mu, lam):
    r, z, F = G.r.numpy(), G.z.numpy(), f.numpy()
    I = RGI((r, z), F)
    pts = []
    for th in np.linspace(0, np.pi, 181):
        smax = 14.0 if np.cos(th) >= 0 else min(14.0, (R0 - r[1]) / max(-np.cos(th), 1e-9))
        g = lambda s: float(I((R0 + s * np.cos(th), s * np.sin(th)))) - np.pi / 2
        try:
            s = brentq(g, 0.3, smax); pts.append((R0 + s * np.cos(th), s * np.sin(th)))
        except ValueError:
            pass
    P = np.array(pts); P2 = np.r_[P, P * [1, -1]]
    c, rad = least_squares(lambda p: np.hypot(P2[:, 0] - p[0], P2[:, 1]) - p[1], [R0, 2]).x
    rin, rout, zt = P[:, 0].min(), P[:, 0].max(), P[:, 1].max()
    tot = {m: dict(J2a=0., J2iso_fb=0., J4=0.) for m in ('all', 'in')}
    for fv, gv, fr, fz, gr, gz, rc, zc, vol in S.p1_pieces(G, f, 0 * f):
        d = S._densities(fv, gv, fr, fz, gr, gz, rc, zc, R0, G.Phi0, beta, True, 0.0, 0.0, False)
        for k in ('J2a', 'J2iso_fb', 'J4'):
            tot['all'][k] += float((d[k] * vol).sum()); tot['in'][k] += float((d[k] * vol * (fv > np.pi / 2)).sum())
    en = lambda t: t['J2a'] + mu * t['J2iso_fb'] + lam * t['J4']
    a = tot['all']
    return dict(r_in=rin, r_out=rout, z_top=zt, asym=(R0 - rin) / (rout - R0), prod=rin * rout / R0 ** 2,
                fit_centre=c, fit_radius=rad, radius_over_centre=rad / c, fit_rms=float(np.sqrt(np.mean((np.hypot(P2[:, 0] - c, P2[:, 1]) - rad) ** 2))),
                a_over_R_extremes=(rout - rin) / (rout + rin), aspect_z_over_r=2 * zt / (rout - rin),
                share_in_E=en(tot['in']) / en(a), share_in_J2a=tot['in']['J2a'] / a['J2a'],
                share_in_J2iso_fb=tot['in']['J2iso_fb'] / a['J2iso_fb'], share_in_J4=tot['in']['J4'] / a['J4'],
                K_over_J2a=(a['J2a'] + mu * a['J2iso_fb']) / a['J2a'], lamJ4_over_E=lam * a['J4'] / en(a),
                J2a_over_E=a['J2a'] / en(a), muJ2iso_over_E=mu * a['J2iso_fb'] / en(a))


if __name__ == '__main__':
    line = sys.argv[1]
    out = os.path.join(HERE, f'map_{line}.json')
    done = json.load(open(out)) if os.path.exists(out) else []
    lf = open(os.path.join(HERE, f'map_{line}.log'), 'a')
    log = lambda s: (lf.write(s + '\n'), lf.flush())
    for mu, lam in LINES[line]:
        if any(abs(d['mu'] - mu) < 1e-9 and abs(d['lam'] - lam) < 1e-6 for d in done):
            continue
        t0 = time.time()
        if done:                                                             # nearest finished point in (ln mu, ln lam)
            near = min(done, key=lambda d: (np.log(d['mu'] / mu)) ** 2 + (np.log(d['lam'] / lam)) ** 2)
            f = torch.from_numpy(np.load(os.path.join(HERE, near['field']))['f']); b0 = near['beta']
        else:
            f = torch.from_numpy(np.load(START)['f']); b0 = 2.2795
        log(f'point mu = {mu:.6f} lam = {lam:.6f} (lam = phi^{np.log(lam) / np.log(PHI):.2f}), start beta {b0:.5f}')
        f, o0 = relax_to(f, b0, mu, lam, log)
        b1 = max(0.05, b0 * (1 + np.clip(4 * o0['D'], -0.5, 1.0)))            # larger beta lowers the residual
        hist = [(b0, o0['D'])]
        for _ in range(8):
            if abs(hist[-1][1]) < 1e-3:
                break
            f, o1 = relax_to(f, b1, mu, lam, log); hist.append((b1, o1['D']))
            (ba, Da), (bb, Db) = hist[-2], hist[-1]
            if abs(Db) < 1e-3 or Da == Db:
                break
            b1 = float(np.clip(bb - Db * (bb - ba) / (Db - Da), 0.4 * bb, 2.5 * bb))
        beta = hist[-1][0]
        E, I = S.energy(G, f, 0 * f, beta, eps=0.0, fb_aniso=False, mu=mu, lam=lam)
        name = f'map_{line}_mu{mu:.4f}_lam{lam:.3f}.npz'
        np.savez(os.path.join(HERE, name), f=f.numpy(), r=G.r.numpy(), z=G.z.numpy(), beta=beta, mu=mu, lam=lam)
        row = dict(mu=mu, lam=lam, lam_phi_power=float(np.log(lam) / np.log(PHI)), beta=beta, beta_over_R0sq=beta / R0 ** 2,
                   derrick=S.derrick_residual(I, mu, lam), E=float(E), V=float(I['J2iso_fb'] / I['J2a']),
                   J4_J2a=float(I['J4'] / I['J2a']), J2iso_over_J2a=float(I['J2iso'] / I['J2a']), nodes_pi=int((f > 3.13).sum()),
                   secant=hist, t=time.time() - t0, field=name, **shape(f, beta, mu, lam))
        row = {k: (float(v) if isinstance(v, (np.floating, float)) else v) for k, v in row.items()}
        done.append(row); json.dump(done, open(out, 'w'), indent=1, default=float)
        log('  DONE ' + json.dumps({k: (round(v, 5) if isinstance(v, float) else v) for k, v in row.items() if k != 'secant'}))
    print('map', line, 'finished:', len(done), 'points')
