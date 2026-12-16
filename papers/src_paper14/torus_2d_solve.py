#!/usr/bin/env python3.11
"""
torus_2d_solve.py -- non-perturbative 2D solve of Paper XIV's torus model equation.

MODEL (same effective model as first_order_profile.py; NOT the full functional):

    Lap f = V'(f),  V'(f) = C^2 sin f cos f / rho^2,  C = 3.4318,
    Lap f = f_rr + f_r/r + f_zz   (cylindrical, axisymmetric),
    rho = sqrt((r-R0)^2 + z^2)   (distance to the core circle r=R0, z=0).

Thin-torus exact solution f0(rho) = 2 arctan(rho^-C).

DISCRETISATION. Cell-centred finite volume on a uniform (r,z) grid, z>=0 only
(Neumann at z=0 by symmetry; the r=0 axis is a face with zero flux weight, which
is the regularity condition f_r=0).  Second-order.  No grid point lies on the core
circle.  For R0 < L the r-range is [0, R0+L]; for R0 >= L it is
[R0 - k dx, R0 + L] (k=floor(L/dx)) with Dirichlet f=f0 on the left face too,
so the core sits on a cell corner and the cost does not grow with R0.
Outer boundary: Dirichlet f = f0(rho) at the boundary faces.
Solver: Newton with sparse LU (scipy splu), backtracking line search, initial
guess f0.  Converged when max|Lap f - V'(f)| < 1e-9.

OBSERVABLES (Paper XIV l.660-720), evaluated by midpoint quadrature in (r,z),
dA = drho dchi = dr dz / rho:
    I4     = 1/(2 pi R0) int sin^4 f f_rho^2 (1/rho) r dA
    I2a    = 1/(2 pi R0) int sin^4 f [f_rho^2 + (f_chi/rho)^2 + sin^2 f/rho^2] rho r dA
    I4tor  = 1/(2 pi) int_{rho<R0} sin^4 f f_rho^2 (rho/r) dA
    I2ator = 1/(2 pi) int_{rho<R0} sin^6 f (rho/r) dA
    J4 = R0 I4 + Q I2ator, J2a = R0 I2a + Q I4tor, Q = phi^8+1, r3D = J4/J2a,
    gap = (r3D - r_WZW)/r_WZW.
Gradients are f0'(rho) (analytic) + central FD of u = f - f0 (4th order).

Usage:  python3.11 torus_2d_solve.py [--R0 3] [--dx 0.025] [--L 12] [--suite]
"""
import argparse
import json
import os
import time
import numpy as np
import scipy.sparse as sp
from scipy.sparse.linalg import splu
from scipy.interpolate import RectBivariateSpline, CubicSpline

C = 3.4318
PHI = (1 + np.sqrt(5)) / 2
R_WZW = 2 ** (4 / 3) / PHI ** 5
QT = PHI ** 8 + 1
HERE = os.path.dirname(os.path.abspath(__file__))


def f0_val(rho):
    return 2 * np.arctan(rho ** (-C))


def f0_prime(rho):
    return -2 * C * rho ** (C - 1) / (rho ** (2 * C) + 1)


# ------------------------------------------------------------------ grid
def make_grid(R0, dx, L):
    k = int(np.floor(L / dx + 1e-9))
    if R0 < L:
        rmin = 0.0
    else:
        rmin = R0 - k * dx
    nr = int(round((R0 + L - rmin) / dx))
    nz = int(round(L / dx))
    rc = rmin + (np.arange(nr) + 0.5) * dx
    zc = (np.arange(nz) + 0.5) * dx
    return dict(rmin=rmin, nr=nr, nz=nz, dx=dx, rc=rc, zc=zc, R0=R0, L=L)


def rho_of(g, rr, zz):
    return np.sqrt((rr - g['R0']) ** 2 + zz ** 2)


def build_linear(g):
    """Lap f = Lmat f + b (Dirichlet f=f0 at outer faces)."""
    nr, nz, dx, R0 = g['nr'], g['nz'], g['dx'], g['R0']
    rc, zc = g['rc'], g['zc']
    rE = (rc + dx / 2)[:, None] * np.ones((1, nz))
    rW = (rc - dx / 2)[:, None] * np.ones((1, nz))
    rC = rc[:, None] * np.ones((1, nz))
    aE = rE / (rC * dx ** 2)
    aW = rW / (rC * dx ** 2)
    aN = np.ones((nr, nz)) / dx ** 2
    aS = np.ones((nr, nz)) / dx ** 2
    aS[:, 0] = 0.0
    idx = np.arange(nr * nz).reshape(nr, nz)
    diag = -(aE + aW + aN + aS)
    b = np.zeros((nr, nz))
    rows, cols, vals = [], [], []
    # east
    m = np.ones((nr, nz), bool)
    m[-1, :] = False
    rows.append(idx[m]); cols.append(idx[np.roll(m, 0, 0)] + nz); vals.append(aE[m])
    # boundary east
    diag[-1, :] -= aE[-1, :]
    fbE = f0_val(rho_of(g, rc[-1] + dx / 2, zc))
    b[-1, :] += 2 * aE[-1, :] * fbE
    # west
    m = np.ones((nr, nz), bool)
    m[0, :] = False
    rows.append(idx[m]); cols.append(idx[m] - nz); vals.append(aW[m])
    if g['rmin'] > 0:
        diag[0, :] -= aW[0, :]
        fbW = f0_val(rho_of(g, g['rmin'], zc))
        b[0, :] += 2 * aW[0, :] * fbW
    # north
    m = np.ones((nr, nz), bool)
    m[:, -1] = False
    rows.append(idx[m]); cols.append(idx[m] + 1); vals.append(aN[m])
    diag[:, -1] -= aN[:, -1]
    fbN = f0_val(rho_of(g, rc, zc[-1] + dx / 2))
    b[:, -1] += 2 * aN[:, -1] * fbN
    # south
    m = np.ones((nr, nz), bool)
    m[:, 0] = False
    rows.append(idx[m]); cols.append(idx[m] - 1); vals.append(aS[m])
    rows.append(idx.ravel()); cols.append(idx.ravel()); vals.append(diag.ravel())
    N = nr * nz
    Lm = sp.csc_matrix((np.concatenate(vals), (np.concatenate(rows), np.concatenate(cols))),
                       shape=(N, N))
    return Lm, b.ravel()


def solve(R0, dx, L, tol=1e-9, maxit=60, f_init=None, verbose=True, constrained=True):
    """Newton solve.  constrained=True adds a Lagrange multiplier mu for the thin-torus
    scale (dilation) zero mode w = rho f0'(rho):  F(f) = mu w,  sum w (f - f0) = 0.
    (The unconstrained problem has a near-singular Jacobian and no solution near f0;
    see the report in the module docstring / JSON.)"""
    g = make_grid(R0, dx, L)
    nr, nz = g['nr'], g['nz']
    rr, zz = np.meshgrid(g['rc'], g['zc'], indexing='ij')
    rho = rho_of(g, rr, zz)
    rho_f = rho.ravel()
    Lm, b = build_linear(g)
    f0 = f0_val(rho_f)
    f = f0.copy() if f_init is None else f_init.ravel().copy()
    w = rho_f * f0_prime(rho_f)
    w = w / np.abs(w).max()
    N = nr * nz
    mu = 0.0

    def resid(f, mu):
        F = Lm @ f + b - C ** 2 * np.sin(f) * np.cos(f) / rho_f ** 2
        return F - mu * w if constrained else F

    def merit(f, mu):
        F = resid(f, mu)
        return max(np.max(np.abs(F)), abs(w @ (f - f0)) * 1e-3 if constrained else 0.0)

    hist = []
    for it in range(maxit):
        F = resid(f, mu)
        nF = merit(f, mu)
        hist.append(float(np.max(np.abs(F))))
        if verbose:
            print(f"  Newton it {it:2d}  max|F| = {np.max(np.abs(F)):.3e}  mu = {mu:.6e}", flush=True)
        if nF < tol:
            break
        Jm = Lm - sp.diags(C ** 2 * np.cos(2 * f) / rho_f ** 2)
        if constrained:
            K = sp.bmat([[Jm, -sp.csc_matrix(w[:, None])], [sp.csc_matrix(w[None, :]), None]], format='csc')
            rhs = np.concatenate([-F, [-(w @ (f - f0))]])
            sol = splu(K).solve(rhs)
            d, dmu = sol[:N], sol[N]
        else:
            d, dmu = splu(Jm.tocsc()).solve(-F), 0.0
        t = 1.0
        while True:
            fn, mun = f + t * d, mu + t * dmu
            if merit(fn, mun) < (1 - 1e-4 * t) * nF or t < 1e-3:
                break
            t *= 0.5
        f, mu = fn, mun
    Fz = resid(f, mu)
    conv = bool(merit(f, mu) < tol)
    return g, f.reshape(nr, nz), dict(newton_hist=hist, converged=conv, n_unknowns=int(N),
                                      mu=float(mu), mu_R0sq=float(mu * R0 ** 2),
                                      w_norm_note='w = rho f0\'/max|rho f0\'|',
                                      final_max_resid=float(np.max(np.abs(Fz))))


def solve_free(R0, dx, L, tol=1e-9, nmax=300, dt0=0.5, grow=1.15, verbose=True):
    """Unconstrained stationary solution reached by pseudo-transient continuation
    (implicit Euler gradient flow d_t f = Lap f - V', dt growing geometrically; converges to
    the stable stationary state reachable from f0).  Plain Newton from f0 does NOT converge."""
    g = make_grid(R0, dx, L)
    nr, nz = g['nr'], g['nz']
    rr, zz = np.meshgrid(g['rc'], g['zc'], indexing='ij')
    rho_f = rho_of(g, rr, zz).ravel()
    Lm, b = build_linear(g)
    f = f0_val(rho_f)
    dt = dt0
    I = sp.identity(nr * nz, format='csc')
    hist = []
    for n in range(nmax):
        F = Lm @ f + b - C ** 2 * np.sin(f) * np.cos(f) / rho_f ** 2
        hist.append(float(np.max(np.abs(F))))
        if verbose:
            print(f"  flow it {n:3d} dt={dt:9.3g} max|F| = {hist[-1]:.3e}", flush=True)
        if hist[-1] < tol:
            break
        J = Lm - sp.diags(C ** 2 * np.cos(2 * f) / rho_f ** 2)
        f = f + splu((I / dt - J).tocsc()).solve(F)
        dt = min(dt * grow, 1e6)
    return g, f.reshape(nr, nz), dict(newton_hist=hist, converged=bool(hist[-1] < tol),
                                      n_unknowns=int(nr * nz), mu=0.0, mu_R0sq=0.0,
                                      final_max_resid=hist[-1], mode='free (pseudo-transient)')


def rho_half(g, u):
    """rho where f crosses pi/2 on z=0, r>R0 (linear interpolation, using z=dz/2 line)."""
    R0 = g['R0']
    rc = g['rc']
    rho = np.abs(rc - R0)
    f = f0_val(np.sqrt((rc - R0) ** 2 + (g['zc'][0]) ** 2)) + u[:, 0]
    ir = np.where(rc > R0)[0][0]
    i = np.where(f[ir:] < np.pi / 2)[0][0] + ir
    return float(rc[i - 1] - R0 + (np.pi / 2 - f[i - 1]) * (rc[i] - rc[i - 1]) / (f[i] - f[i - 1]))


# --------------------------------------------------------------- analysis
def padded_u(g, u, npad=2):
    """u = f - f0 with ghost cells: mirror at axis / z=0, zero at Dirichlet sides."""
    nr, nz = u.shape
    P = np.zeros((nr + 2 * npad, nz + 2 * npad))
    P[npad:npad + nr, npad:npad + nz] = u
    # south mirror
    for k in range(npad):
        P[npad:npad + nr, npad - 1 - k] = u[:, k]
    if g['rmin'] == 0:
        for k in range(npad):
            P[npad - 1 - k, npad:npad + nz] = u[k, :]
        for k in range(npad):
            for l in range(npad):
                P[npad - 1 - k, npad - 1 - l] = u[k, l]
    return P


def grad4(P, dx, npad=2):
    """4th-order central gradient of padded array; returns interior (u_r, u_z)."""
    n0, n1 = P.shape
    c = np.s_[npad:n0 - npad, npad:n1 - npad]

    def sh(a, b):
        return P[npad + a:n0 - npad + a, npad + b:n1 - npad + b]
    ur = (-sh(2, 0) + 8 * sh(1, 0) - 8 * sh(-1, 0) + sh(-2, 0)) / (12 * dx)
    uz = (-sh(0, 2) + 8 * sh(0, 1) - 8 * sh(0, -1) + sh(0, -2)) / (12 * dx)
    return ur, uz


def observables(g, u):
    """Integrals on f = f0 + u (u may be zero array)."""
    R0, dx = g['R0'], g['dx']
    rr, zz = np.meshgrid(g['rc'], g['zc'], indexing='ij')
    rho = rho_of(g, rr, zz)
    cosc = (rr - R0) / rho
    sinc = zz / rho
    f = f0_val(rho) + u
    P = padded_u(g, u)
    ur, uz = grad4(P, dx)
    frho = f0_prime(rho) + ur * cosc + uz * sinc
    fchi = -ur * sinc + uz * cosc  # = f_chi / rho
    s = np.sin(f)
    dA = 2 * dx * dx  # factor 2: z<0 mirror
    out = {}
    for tag, mask in (('restricted', rho < R0), ('unrestricted', np.ones_like(rho, bool))):
        m = mask.astype(float)
        I4 = np.sum(m * s ** 4 * frho ** 2 * rr / rho ** 2) * dA / (2 * np.pi * R0)
        base = s ** 4 * (frho ** 2 + s ** 2 / rho ** 2)
        I2a = np.sum(m * base * rr) * dA / (2 * np.pi * R0)
        I2a_chi = np.sum(m * (base + s ** 4 * fchi ** 2) * rr) * dA / (2 * np.pi * R0)
        # toroidal integrals always on rho<R0 (paper's construction)
        mt = (rho < R0).astype(float)
        I4t = np.sum(mt * s ** 4 * frho ** 2 / rr) * dA / (2 * np.pi)
        I2at = np.sum(mt * s ** 6 / rr) * dA / (2 * np.pi)
        for name, I2 in (('nochi', I2a), ('withchi', I2a_chi)):
            J4 = R0 * I4 + QT * I2at
            J2 = R0 * I2 + QT * I4t
            r3 = J4 / J2
            out[f'{tag}_{name}'] = dict(I4=I4, I2a=I2, I4tor=I4t, I2ator=I2at, J4=J4, J2a=J2,
                                        r3D=r3, gap_pct=(r3 - R_WZW) / R_WZW * 100)
    return out


def make_spline(g, u):
    zfull = np.concatenate([-g['zc'][::-1], g['zc']])
    ufull = np.concatenate([u[:, ::-1], u], axis=1)
    return RectBivariateSpline(g['rc'], zfull, ufull, kx=3, ky=3)


def load_h():
    d = json.load(open(os.path.join(HERE, 'data', 'first_order_profile.json')))
    return CubicSpline(np.array(d['grid']['rho']), np.array(d['grid']['h']))


def analysis(g, u):
    R0 = g['R0']
    spl = make_spline(g, u)
    hspl = load_h()
    rho = np.linspace(0.3, 2.0, 69)
    hnum = R0 * (spl.ev(R0 + rho, 0 * rho) - spl.ev(R0 - rho, 0 * rho)) / 2
    href = hspl(rho)
    rel = np.abs(hnum - href) / np.abs(href)
    res = dict(h_maxrel_0p3_2=float(rel.max()), h_maxrel_at_rho=float(rho[rel.argmax()]),
               h_num_at_1=float(R0 * (spl.ev(R0 + 1.0, 0.0) - spl.ev(R0 - 1.0, 0.0)) / 2),
               h_ref_at_1=float(hspl(1.0)))
    M = 64
    chi = 2 * np.pi * np.arange(M) / M
    four = {}
    for rh in (0.5, 1.0, 1.5):
        ch = spl.ev(R0 + rh * np.cos(chi), rh * np.sin(chi))
        c = np.fft.rfft(ch) / M
        c0 = c[0].real
        cn = 2 * c[1:4].real
        four[str(rh)] = dict(c0=float(c0), c1=float(cn[0]), c2=float(cn[1]), c3=float(cn[2]),
                             c0_R0sq=float(c0 * R0 ** 2), c1_R0=float(cn[0] * R0),
                             c2_R0sq=float(cn[1] * R0 ** 2), c3_R0cu=float(cn[2] * R0 ** 3))
    res['fourier'] = four
    return res


def run(R0, dx, L, verbose=True, save_field=None, mode='constrained', prev=None, return_field=False):
    t0 = time.time()
    if mode == 'free':
        g, f, info = solve_free(R0, dx, L, verbose=verbose)
    else:
        f_init = None
        if prev is not None:   # continuation: shift previous u by the change in R0
            gp, up = prev
            gn = make_grid(R0, dx, L)
            sp_prev = make_spline(gp, up)
            rn, zn = np.meshgrid(gn['rc'], gn['zc'], indexing='ij')
            rs = rn - R0 + gp['R0']
            ok = (rs > gp['rc'][0]) & (rs < gp['rc'][-1])
            ui = np.where(ok, sp_prev.ev(np.clip(rs, gp['rc'][0], gp['rc'][-1]), zn), 0.0)
            f_init = f0_val(rho_of(gn, rn, zn)) + ui
        g, f, info = solve(R0, dx, L, verbose=verbose, constrained=True, f_init=f_init)
        info['mode'] = 'constrained (<w,f-f0>=0, w=rho f0\')'
    rr, zz = np.meshgrid(g['rc'], g['zc'], indexing='ij')
    rho = rho_of(g, rr, zz)
    u = f - f0_val(rho)
    info['time_s'] = time.time() - t0
    info['max_abs_f_minus_f0'] = float(np.abs(u).max())
    iu = np.unravel_index(np.abs(u).argmax(), u.shape)
    info['max_abs_f_minus_f0_at'] = dict(r=float(rr[iu]), z=float(zz[iu]), rho=float(rho[iu]))
    info['rho_half'] = rho_half(g, u)
    info.update(analysis(g, u))
    info['obs'] = observables(g, u)
    info['obs_f0_analytic'] = observables(g, np.zeros_like(u))
    info['R0'], info['dx'], info['L'] = R0, dx, L
    if save_field:
        np.savez_compressed(save_field, r=g['rc'], z=g['zc'], f=f, R0=R0, dx=dx, L=L)
    if return_field:
        return info, (g, u)
    return info


def second_order_ref(R0):
    """Paper's f0-only quadrature (1D) for validation."""
    import importlib.util
    spec = importlib.util.spec_from_file_location('sotc', os.path.join(HERE, 'second_order_toroidal_correction.py'))
    m = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(m)
    rho = np.exp(np.linspace(np.log(1e-4), np.log(50), 8000))
    ints = m.compute_integrals(rho, C, R0, f2=None)
    J4, J2a, r3 = m.assemble_3D(ints, R0)
    return dict(ints=ints, r3D=r3, gap_pct=(r3 - R_WZW) / R_WZW * 100)


def slim(info):
    d = dict(info)
    d.pop('newton_hist', None)
    return d


def suite():
    out = dict(C=C, r_WZW=R_WZW, Q=QT, notes={})
    t00 = time.time()
    # ---- A: f0 equation and quadrature validation
    rho = np.exp(np.linspace(np.log(0.05), np.log(20), 4001))
    f = f0_val(rho)
    fp = f0_prime(rho)
    fpp = np.gradient(fp, rho)
    res = fpp[5:-5] + fp[5:-5] / rho[5:-5] - C ** 2 * np.sin(f[5:-5]) * np.cos(f[5:-5]) / rho[5:-5] ** 2
    fpp_an = (-2 * C * ((C - 1) * rho ** (C - 2) * (rho ** (2 * C) + 1) - rho ** (C - 1) * 2 * C * rho ** (2 * C - 1))
              / (rho ** (2 * C) + 1) ** 2)
    res_an = fpp_an + fp / rho - C ** 2 * np.sin(f) * np.cos(f) / rho ** 2
    out['f0_equation_residual'] = dict(max_abs_analytic_f0pp=float(np.abs(res_an).max()),
                                       max_abs_fd_f0pp=float(np.abs(res).max()))
    ref = second_order_ref(3.0)
    out['paper_1D_f0_R0_3'] = dict(r3D=ref['r3D'], gap_pct=ref['gap_pct'],
                                    **{k: float(v) for k, v in ref['ints'].items()})
    val = {}
    for dx in (0.05, 0.025):
        g = make_grid(3.0, dx, 10.0)
        o = observables(g, np.zeros((g['nr'], g['nz'])))
        val[str(dx)] = o
    out['quadrature_validation_f0_R0_3'] = val
    print('A done', time.time() - t00, flush=True)

    # ---- B: constrained (scale-pinned) branch, continuation from large R0
    chain = {}
    prev = None
    for R0 in [48, 24, 12, 10.295, 8, 6, 4.5, 4, 3.5, 3.25, 3.0]:
        t0 = time.time()
        sf = os.path.join(HERE, 'data', 'torus_2d_solve_R0_3_constrained.npz') if R0 == 3.0 else None
        info, prev = run(R0, 0.025, 8.0, verbose=False, prev=prev, return_field=True, save_field=sf)
        info['wall_s'] = time.time() - t0
        chain[str(R0)] = info
        print('B', R0, 'its', len(info['newton_hist']), 'muR0^2', info['mu_R0sq'], 'hrel', info['h_maxrel_0p3_2'],
              'wall', info['wall_s'], flush=True)
    out['constrained_chain_dx0.025_L8'] = chain

    # grid convergence (L=6) and L sensitivity (dx=0.05), constrained branch
    gridc = {}
    for R0 in (12.0, 6.0, 3.5):
        gridc[str(R0)] = {}
        for dx in (0.05, 0.025, 0.0125):
            t0 = time.time()
            # continuation start from a coarse chain solved at the same dx
            pr = None
            for Rs in [12.0, 6.0, 4.5, 3.5]:
                if Rs < R0:
                    continue
                inf, pr = run(Rs, dx, 6.0, verbose=False, prev=pr, return_field=True)
            gridc[str(R0)][str(dx)] = slim(inf)
            gridc[str(R0)][str(dx)]['wall_s'] = time.time() - t0
            print('GC', R0, dx, inf['mu_R0sq'], inf['h_maxrel_0p3_2'], inf['obs']['restricted_nochi']['r3D'],
                  time.time() - t0, flush=True)
    out['constrained_grid_convergence_L6'] = gridc
    lsens = {}
    for R0 in (12.0, 6.0):
        lsens[str(R0)] = {}
        for L in (6.0, 8.0, 12.0, 16.0):
            pr = None
            for Rs in [12.0, 6.0]:
                if Rs < R0:
                    continue
                inf, pr = run(Rs, 0.05, L, verbose=False, prev=pr, return_field=True)
            lsens[str(R0)][str(L)] = slim(inf)
            print('LS', R0, L, inf['mu_R0sq'], inf['h_maxrel_0p3_2'], inf['obs']['restricted_nochi']['r3D'], flush=True)
    out['constrained_L_sensitivity_dx0.05'] = lsens

    # ---- C: free (unconstrained) stationary solutions by pseudo-transient flow
    free = {}
    for R0 in (3.0, 4.0, 6.0, 8.0, 10.295, 12.0):
        free[str(R0)] = {}
        for L in (8.0, 12.0, 16.0):
            t0 = time.time()
            try:
                sf = (os.path.join(HERE, 'data', 'torus_2d_solve_R0_3_free.npz')
                      if (R0 == 3.0 and L == 8.0) else None)
                inf = run(R0, 0.05, L, verbose=False, mode='free', save_field=sf)
                inf['wall_s'] = time.time() - t0
                free[str(R0)][str(L)] = slim(inf)
                print('F', R0, L, inf['converged'], inf['rho_half'], inf['obs']['restricted_nochi']['r3D'],
                      time.time() - t0, flush=True)
            except Exception as e:
                free[str(R0)][str(L)] = dict(error=str(e))
    out['free_stationary_dx0.05'] = free
    fg = {}
    for dx in (0.1, 0.05, 0.025):
        inf = run(3.0, dx, 10.0, verbose=False, mode='free')
        fg[str(dx)] = slim(inf)
        print('FG', dx, inf['rho_half'], inf['obs']['restricted_nochi']['r3D'], flush=True)
    out['free_grid_convergence_R0_3_L10'] = fg
    out['total_wall_s'] = time.time() - t00
    json.dump(out, open(os.path.join(HERE, 'data', 'torus_2d_solve.json'), 'w'), indent=1, default=float)
    print('saved; total', out['total_wall_s'])


if __name__ == '__main__':
    ap = argparse.ArgumentParser()
    ap.add_argument('--R0', type=float, default=3.0)
    ap.add_argument('--dx', type=float, default=0.025)
    ap.add_argument('--L', type=float, default=12.0)
    ap.add_argument('--suite', action='store_true')
    ap.add_argument('--save', action='store_true')
    ap.add_argument('--free', action='store_true', help='unconstrained pseudo-transient solve')
    a = ap.parse_args()
    if a.suite:
        suite()
    else:
        sf = os.path.join(HERE, 'data', 'torus_2d_solve_R0_3.npz') if a.save else None
        r = run(a.R0, a.dx, a.L, save_field=sf, mode='free' if a.free else 'constrained')
        print(json.dumps(r, indent=1, default=float))
