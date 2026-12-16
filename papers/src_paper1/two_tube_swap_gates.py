"""Validation gates for two_tube_swap_solver.py (run before any relaxation).
G1 central stencil reproduces Paper I's compute() on the stored field (gamma = 0), for M = 2 and M = 16.
G2 the p1 stencil has no zero-energy checkerboard / hourglass mode; the central stencil does.
G3 the Phi-quadrature equals the exact (sympy) varphi-averages of layer 13 for the polynomial densities; M-convergence of
   the feedback term on a gamma != 0 field.
G4 discrete symmetries: E(gamma) = E(-gamma); M even.
G5 cost: energy + gradient timing at N = 64, 128, 256.
"""
import math
import os
import pickle
import sys
import time

import numpy as np
import sympy as sp
import torch

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import two_tube_swap_solver as S                                     # noqa: E402

f0 = torch.from_numpy(np.load(os.path.join(HERE, 'f_fb_beta0.45200.npy')))
z0 = torch.zeros_like(f0)

print('Paper I inputs (not graph-derived): mu = 3 - phi =', S.MU, ' lam = phi^6 =', S.LAM)
# ---------------- G1
for M in (2, 16):
    G = S.Grid(256, 0.12, 3.0, M)
    I = S.integrals(G, f0, z0, 0.45224514, 'central')
    print(f'G1 central M={M}: J2a={I["J2a"]:.6f} J2iso={I["J2iso"]:.6f} J4={I["J4"]:.6f} '
          f'J4/J2a={I["J4"] / I["J2a"]:.8f} V(beta=0.45224514)={I["J2iso_fb"] / I["J2a"]:.8f}')
print('   expected (recomputed earlier from compute()): J2a=305.5213 J2iso=678.5872 J4=69.4047 J4/J2a=0.22716825 V=phi=1.61803399')
G = S.Grid(256, 0.12, 3.0, 16)
Ip = S.integrals(G, f0, z0, 0.45224514, 'p1')
print(f'   same stored field, p1 stencil: J2a={Ip["J2a"]:.4f} J2iso={Ip["J2iso"]:.4f} J4={Ip["J4"]:.4f} '
      f'J4/J2a={Ip["J4"] / Ip["J2a"]:.6f} V={Ip["J2iso_fb"] / Ip["J2a"]:.6f}  (difference = energy the checkerboard hid)')

# ---------------- G2
g2 = S.Grid(16, 0.5, 3.0, 2)
ii, jj = torch.meshgrid(torch.arange(16), torch.arange(16), indexing='ij')
for nm, pat in [('(-1)^i', (-1.0) ** ii), ('(-1)^j', (-1.0) ** jj), ('(-1)^(i+j)', (-1.0) ** (ii + jj))]:
    pat = pat.to(torch.float64)
    p1 = sum((fr ** 2 + fz ** 2) * vol for _, _, fr, fz, _, _, _, _, vol in S.p1_pieces(g2, pat, 0 * pat)).sum()
    gr_, gz_ = torch.gradient(pat, spacing=0.5, dim=0)[0][1:-1, 1:-1], torch.gradient(pat, spacing=0.5, dim=1)[0][1:-1, 1:-1]
    print(f'G2 {nm:11s}: interior grad^2 energy  p1 = {float(p1):.4f}   central = {float((gr_ ** 2 + gz_ ** 2).sum()):.2e}')

# ---------------- G3
def exact_averages():
    """Exact varphi-averages of kern', w'^2 kern', w' F'^2 for n' = R1(gamma) n (proof/ layer 13, azimuthal_average_with_gamma),
    computed with sympy (~3 min) and cached in data/l13_averages.pkl."""
    cache = os.path.join(HERE, 'data', 'l13_averages.pkl')
    if os.path.exists(cache):
        return pickle.load(open(cache, 'rb'))
    f, g, P = sp.symbols('f gamma Phi', real=True)
    fr, fz, gr, gz, cr, cz = sp.symbols('f_r f_z g_r g_z chi_r chi_z', real=True)
    r = sp.symbols('r', positive=True)
    n_ = sp.Matrix([sp.sin(f) * sp.cos(P), sp.sin(f) * sp.sin(P), sp.cos(f)])
    m_ = sp.Matrix([[1, 0, 0], [0, sp.cos(g), -sp.sin(g)], [0, sp.sin(g), sp.cos(g)]]) * n_
    grads = {'f': [fr, fz, 0], 'g': [gr, gz, 0], 'P': [cr, cz, 1 / r]}
    dm = [m_.diff(f) * grads['f'][i] + m_.diff(g) * grads['g'][i] + m_.diff(P) * grads['P'][i] for i in range(3)]
    avg = lambda e: sp.simplify(sp.integrate(sp.expand(sp.expand_trig(e)), (P, 0, 2 * sp.pi)) / (2 * sp.pi))
    w_ = sp.expand(1 - m_[2] ** 2)
    kern_ = sp.expand(sum(v.dot(v) for v in dm))
    F2_ = sp.expand(sum(m_.dot(dm[i].cross(dm[j])) ** 2 for i, j in [(0, 1), (0, 2), (1, 2)]))
    out = (avg(kern_), avg(w_), avg(w_ ** 2 * kern_), avg(w_ * F2_))
    os.makedirs(os.path.dirname(cache), exist_ok=True)
    pickle.dump(out, open(cache, 'wb'))
    return out


K, W, J2a_s, J4_s = exact_averages()
syms = sp.symbols('f gamma f_r f_z g_r g_z chi_r chi_z r', real=True)
lam_ = {nm: sp.lambdify(syms, e, 'numpy') for nm, e in (('kern', K), ('J2a', J2a_s), ('J4', J4_s))}
rng = np.random.default_rng(1)
n = 200
vals = dict(f=rng.uniform(0, np.pi, n), g=rng.uniform(-np.pi, np.pi, n), fr=rng.normal(0, 1, n), fz=rng.normal(0, 1, n),
            gr=rng.normal(0, 1, n), gz=rng.normal(0, 1, n), r=rng.uniform(0.2, 8, n), z=rng.uniform(0, 8, n))
R0 = 3.0
D0 = (vals['r'] - R0) ** 2 + vals['z'] ** 2
cr, cz = -vals['z'] / D0, (vals['r'] - R0) / D0
T = {k: torch.from_numpy(v) for k, v in vals.items()}
for M in (8, 16):
    d = S._densities(T['f'], T['g'], T['fr'], T['fz'], T['gr'], T['gz'], T['r'], T['z'], R0,
                     2 * math.pi * torch.arange(M) / M, 0.0)
    errs = {nm: float(np.max(np.abs(d[nm].numpy() - lam_[nm](vals['f'], vals['g'], vals['fr'], vals['fz'], vals['gr'],
                                                               vals['gz'], cr, cz, vals['r'])))) for nm in lam_}
    print(f'G3 M={M:2d}: max |quadrature - exact average|  ' + '  '.join(f'{k}: {v:.1e}' for k, v in errs.items()))
gfield = 0.8 * torch.exp(-((torch.meshgrid(G.r, G.z, indexing='ij')[0] - 3) ** 2 + torch.meshgrid(G.r, G.z, indexing='ij')[1] ** 2) / 2)
for beta in (0.45, 5.0):
    vals_ = []
    for M in (4, 8, 16, 32, 64):
        Gm = S.Grid(256, 0.12, 3.0, M)
        vals_.append(float(S.integrals(Gm, f0, gfield, beta, 'p1')['J2iso_fb']))
    print(f'G3 feedback beta={beta}: J2iso_fb at M = 4, 8, 16, 32, 64: ' + ', '.join(f'{v:.10f}' for v in vals_))

# ---------------- G4
for st in ('p1', 'central'):
    Ea = S.energy(G, f0, gfield, 0.45, st)[0]; Eb = S.energy(G, f0, -gfield, 0.45, st)[0]
    print(f'G4 {st}: E(gamma) - E(-gamma) = {float(Ea - Eb):.2e}  (E = {float(Ea):.6f})')

# ---------------- G5
for N in (64, 128, 256):
    Gt = S.Grid(N, 0.12 * 256 / N, 3.0, 16)
    f = torch.nn.functional.interpolate(f0[None, None], size=(N, N), mode='bilinear')[0, 0].clone().requires_grad_(True)
    g = (0.1 * torch.ones(N, N)).requires_grad_(True)
    t0 = time.time()
    for _ in range(3):
        E = S.energy(Gt, f, g, 0.45, 'p1')[0]
        gf, gg = torch.autograd.grad(E, (f, g))
    print(f'G5 N={N}: {(time.time() - t0) / 3:.3f} s per energy+gradient (M=16)')
