#!/usr/bin/env python3.11
"""
second_order_profile.py -- O(1/R0^2) toroidal profile terms a(rho), b(rho) of Paper XIV's
effective model  Lap_tor f = V'(f),  V'(f) = C^2 sin f cos f / rho^2,  f0 = 2 arctan(rho^-C).

    f = f0 + h cos(chi)/R0 + [a(rho) + b(rho) cos(2 chi)]/R0^2 + O(R0^-3)

TASK 1  sympy: O(e^2) coefficient of Lap_tor f - V'(f), projected on 1 and cos 2chi (e=1/R0).
TASK 2  a, b by FD in t=ln rho (N=8001, t in [-12,12]) with h from first_order_profile.solve_fd;
        cross-check scipy solve_bvp with Robin (asymptotic-branch) conditions.
TASK 3  exact 3D residual Lap_tor f - V'(f), 0.2<rho<2, profiles (i) f0, (ii) +h, (iii) +a,b.
TASK 4  generalised pointwise Paper-XIV integrals (azimuthal weight inside the chi integral),
        ratio r3D = J4/J2a vs r_WZW.  ALL four integrals are truncated at rho < R0 (the toroidal
        coordinates only cover rho<R0).  Gauss-Legendre 64 pts in chi, log grid in rho.
"""
import json, os, sys
import numpy as np
import sympy as sp
from scipy.sparse import diags
from scipy.sparse.linalg import spsolve
from scipy.interpolate import CubicSpline
from scipy.integrate import solve_bvp

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import first_order_profile as fo
import importlib.util
spec = importlib.util.spec_from_file_location('so2', os.path.join(HERE, 'second_order_toroidal_correction.py'))
old = importlib.util.module_from_spec(spec); spec.loader.exec_module(old)

C = fo.C
PHI = (1 + np.sqrt(5)) / 2
R_WZW = 2**(4 / 3) / PHI**5
QT2 = PHI**8 + 1
f0, f0p, f0pp = fo.f0, fo.f0p, fo.f0pp
out = {'C': C}


# ------------------------------------------------------------------ TASK 1
def derive():
    rho, chi, e = sp.symbols('rho chi e', positive=True)
    h, a, b, F0 = [sp.Function(n)(rho) for n in ('h', 'a', 'b', 'F0')]
    f = F0 + e * h * sp.cos(chi) + e**2 * (a + b * sp.cos(2 * chi))
    r = 1 / e + rho * sp.cos(chi)
    lap = (sp.diff(f, rho, 2) + sp.diff(f, rho) / rho + sp.diff(f, chi, 2) / rho**2
           + sp.cos(chi) / r * sp.diff(f, rho) - sp.sin(chi) / (rho * r) * sp.diff(f, chi))
    v1, v2, v3 = sp.symbols('v1 v2 v3')    # V'(F0), V''(F0), V'''(F0)
    d = f - F0
    pot = v1 + v2 * d + v3 * d**2 / 2
    full = sp.expand(sp.series(lap - pot, e, 0, 3).removeO())
    c2 = sp.expand(full.coeff(e, 2))
    res = {}
    for n in (0, 2):
        res[n] = sp.simplify(sp.integrate(c2 * sp.cos(n * chi), (chi, 0, 2 * sp.pi)) / (sp.pi * (2 if n == 0 else 1)))
    # claimed
    L = lambda g: sp.diff(g, rho, 2) + sp.diff(g, rho) / rho - v2 * g
    hp = sp.diff(h, rho)
    S0 = rho * sp.diff(F0, rho) / 2 - hp / 2 - h / (2 * rho) + v3 * h**2 / 4
    S2 = rho * sp.diff(F0, rho) / 2 - hp / 2 + h / (2 * rho) + v3 * h**2 / 4
    d0 = sp.simplify(res[0] - (L(a) - S0))        # projection should equal  L[a] - S0  (up to overall sign)
    d0m = sp.simplify(res[0] + (L(a) - S0))
    d2 = sp.simplify(res[2] - (L(b) - 4 * b / rho**2 - S2))
    d2m = sp.simplify(res[2] + (L(b) - 4 * b / rho**2 - S2))
    return res, (d0, d0m), (d2, d2m)

print('=' * 74); print('TASK 1: symbolic O(1/R0^2) equations')
res, (d0, d0m), (d2, d2m) = derive()
print('  n=0 projection :', res[0]); print('  n=2 projection :', res[2])
print('  n=0: proj - (L[a]-S_a) =', d0, '  | proj + (L[a]-S_a) =', d0m)
print('  n=2: proj - (L[b]-4b/rho^2-S_b) =', d2, ' | proj + (...) =', d2m)
ok = (d0 == 0 or d0m == 0) and (d2 == 0 or d2m == 0)
if not ok:
    print('  *** MISMATCH: stopping ***'); raise SystemExit(1)
print('  => MATCH: L[a] = rho f0\'/2 - h\'/2 - h/(2rho) + V\'\'\' h^2/4 ;  L[b]-4b/rho^2 = rho f0\'/2 - h\'/2 + h/(2rho) + V\'\'\' h^2/4')
out['task1'] = {'proj_n0': str(res[0]), 'proj_n2': str(res[2]), 'match': True}


# ------------------------------------------------------------------ TASK 2
# Dilation zero mode: f0 solves a scale-invariant equation, so z(rho) = rho f0'(rho) = -C sin f0 solves
# L[z] = 0 with z ~ rho^C (rho->0), rho^-C (rho->inf): the a-operator has a NORMALISABLE kernel
# compatible with a(0)=a(inf)=0.  Fredholm: L[a]=S_a solvable with these BCs iff  int rho z S_a drho = 0.
def parts(g, t, dt):
    rho = np.exp(t); N = t.size
    gt = np.zeros(N); gt[1:-1] = (g[2:] - g[:-2]) / (2 * dt)
    cs = np.cos(2 * f0(rho)); sn = np.sin(2 * f0(rho))
    base = rho**3 * f0p(rho) / 2 - rho * gt / 2
    Sa = base - rho * g / 2 - C**2 * sn * g**2 / 2        # rho^2 * S_a
    Sb = base + rho * g / 2 - C**2 * sn * g**2 / 2        # rho^2 * S_b
    return rho, cs, Sa, Sb

def Amat(mass, N, dt):
    n = N - 2; off = np.ones(n - 1) / dt**2
    return diags([off, -2 / dt**2 - mass[1:-1], off], [-1, 0, 1], format='csc')

def solve_ab(g, t, dt, naive_a=False):
    from scipy.sparse import bmat, csc_matrix
    from scipy.sparse.linalg import eigsh
    N = t.size
    rho, cs, Sa, Sb = parts(g, t, dt)
    z = rho * f0p(rho)
    Ab = Amat(4 + C**2 * cs, N, dt); xb = np.zeros(N); xb[1:-1] = spsolve(Ab, Sb[1:-1])
    Aa = Amat(C**2 * cs, N, dt)
    xa_naive = np.zeros(N); xa_naive[1:-1] = spsolve(Aa, Sa[1:-1])
    info = {}
    # smallest |eigenvalue| of Aa and its null vector (shift-invert about 0)
    ev, vec = eigsh(Aa, k=1, sigma=0.0, which='LM'); v0 = vec[:, 0]
    info['min_eig_Aa'] = float(ev[0])
    ev_b = eigsh(Ab, k=1, sigma=0.0, which='LM', return_eigenvectors=False)
    info['min_eig_Ab'] = float(ev_b[0])
    zi = z[1:-1] * rho[1:-1]**2                       # rho^2 z : the "forcing" shape (leftover residual = kappa z)
    rhs = Sa[1:-1]
    kappa_d = (v0 @ rhs) / (v0 @ zi)                  # discrete-consistent Fredholm coefficient
    rhs2 = rhs - kappa_d * zi
    w = zi.copy()                                      # <z,a>_rho = sum rho^2 z a dt = 0 pins the kernel direction
    n = N - 2
    B = bmat([[Aa, csc_matrix(v0.reshape(-1, 1))], [csc_matrix(w.reshape(1, -1)), None]], format='csc')
    sol = spsolve(B, np.concatenate([rhs2, [0.0]]))
    xa = np.zeros(N); xa[1:-1] = sol[:n]
    info['nu'] = float(sol[n])
    # continuum Fredholm numbers by trapezoid
    I_S = np.trapezoid(z * Sa, t)                      # int rho z S_a drho  (Sa already carries rho^2)
    nz = np.trapezoid(z * z * rho**2, t)
    info['I_S'] = float(I_S); info['nz'] = float(nz); info['kappa_cont'] = float(I_S / nz); info['kappa_disc'] = float(kappa_d)
    return xa, xb, xa_naive, info

print('=' * 74); print('TASK 2: solve a, b')
NMAIN = int(os.environ.get('HOP_N', '8001'))      # default 8001; HOP_N=32001 is a convergence check
t, rho, g, dt = fo.solve_fd(NMAIN, -12.0, 12.0)
ga, gb, ga_naive, info = solve_ab(g, t, dt)
z = rho * f0p(rho)
print('  zero mode: z = rho f0\' = -C sin f0 ?  max|z + C sin f0| = %.2e' % np.abs(z + C * np.sin(f0(rho))).max())
print('  Fredholm for L[a] = S_a, a(0)=a(inf)=0:  I_S = int rho z S_a drho = %.8f   (<z,z>_rho = %.8f)' % (info['I_S'], info['nz']))
print('  smallest eigenvalue of FD matrix for a: %.3e ;  for b: %.3e  (b has no kernel)' % (info['min_eig_Aa'], info['min_eig_Ab']))
print('  => I_S != 0: NO solution a with a(0)=a(inf)=0 exists.  naive FD "a": peak |a| = %.3e (garbage ~ I_S/lambda_min)' % np.abs(ga_naive).max())
# analytic-z quadrature of I_S, independent of FD (spline h)
hS = CubicSpline(t, g)
from scipy.integrate import quad
def IS_integrand(tt):
    r = np.exp(tt); h_ = hS(tt); ht = hS(tt, 1)
    zz = -C * np.sin(f0(r))
    S = r * f0p(r) / 2 - ht / (2 * r) - h_ / (2 * r) - C**2 * np.sin(2 * f0(r)) * h_**2 / (2 * r**2)
    return zz * S * r**2
IS_q = quad(IS_integrand, -11.9, 11.9, limit=800, epsabs=1e-13, epsrel=1e-13)[0]
print('  I_S by scipy.quad with analytic z = -C sin f0: %.8f' % IS_q)
parts_IS = {}
rr_, cc_, Sa_, Sb_ = parts(g, t, dt)
gt_ = np.zeros_like(g); gt_[1:-1] = (g[2:] - g[:-2]) / (2 * dt)
for nm, S in (('rho f0\'/2', rr_**3 * f0p(rr_) / 2), ('-h\'/2', -rr_ * gt_ / 2), ('-h/(2rho)', -rr_ * g / 2),
              ('V\'\'\' h^2/4', -C**2 * np.sin(2 * f0(rr_)) * g**2 / 2)):
    parts_IS[nm] = float(np.trapezoid(z * S, t)); print('     contribution %-12s = %+.8f' % (nm, parts_IS[nm]))
# convergence of I_S with grid
IS_N = {}
for NN in (4001, 16001):
    tt, _, gg, ddt = fo.solve_fd(NN, -12.0, 12.0); r_, c_, S_, Sb2 = parts(gg, tt, ddt)
    IS_N[NN] = float(np.trapezoid(r_ * fo.f0p(r_) * S_, tt))
print('  I_S vs grid: N=4001 %.8f, N=8001 %.8f, N=16001 %.8f' % (IS_N[4001], info['I_S'], IS_N[16001]))
out['fredholm'] = dict(info, I_S_quad=float(IS_q), contributions=parts_IS, I_S_vs_N=IS_N)
print('  Regularised a (a_proj): L[a] = S_a - kappa z, kappa = I_S/<z,z> = %.8f (discrete %.8f), <z,a>_rho = 0.' % (info['kappa_cont'], info['kappa_disc']))
print('  Peak |a_proj| = %.6e at rho=%.4f ; peak |b| = %.6e at rho=%.4f ; peak|h| = %.6e' %
      (np.abs(ga).max(), rho[np.abs(ga).argmax()], np.abs(gb).max(), rho[np.abs(gb).argmax()], np.abs(g).max()))
for NN in (NMAIN // 2 + 1, 2 * NMAIN - 1):
    tt, _, gg, ddt = fo.solve_fd(NN, -12.0, 12.0); xa, xb, _, _ = solve_ab(gg, tt, ddt)
    msk = (t > -3) & (t < 3)
    print('  N=%5d vs N=8001: max|d a_proj|=%.3e max|d b|=%.3e' % (NN, np.abs(CubicSpline(tt, xa)(t[msk]) - ga[msk]).max(),
          np.abs(CubicSpline(tt, xb)(t[msk]) - gb[msk]).max()))
aS = CubicSpline(t, ga); bS = CubicSpline(t, gb)
out['peaks'] = {'a_proj': float(np.abs(ga).max()), 'b': float(np.abs(gb).max()), 'h': float(np.abs(g).max())}
KAPPA = info['kappa_cont']

# method (b): solve_bvp in t = ln rho (4th-order collocation), Robin conditions on the decaying branch.
sb = np.sqrt(C**2 + 4.0)
def srcs(tt):
    r = np.exp(tt); h_ = hS(tt); ht = hS(tt, 1)
    base = r**3 * f0p(r) / 2 - r * ht / 2
    sing = -C**2 * np.sin(2 * f0(r)) * h_**2 / 2
    return base - r * h_ / 2 + sing, base + r * h_ / 2 + sing
def bvp_b():
    def fun(tt, y):
        r = np.exp(tt); Sb_ = srcs(tt)[1]
        return np.vstack([y[1], (4 + C**2 * np.cos(2 * f0(r))) * y[0] + Sb_])
    bc = lambda ya, yb: np.array([ya[1] - sb * ya[0], yb[1] - (2 - C) * yb[0]])
    x = np.linspace(-12, 12, 2001)
    return solve_bvp(fun, bc, x, np.zeros((2, x.size)), tol=1e-9, max_nodes=500000)
solB = bvp_b()
print('  solve_bvp(t) status b: %d, nodes %d' % (solB.status, solB.x.size))
# a: unknowns (g, g_t, I) with I' = rho^2 z g (the <z,a>_rho integral), parameter kappa; 4 BCs:
# left/right Robin on the decaying branch, I(-12)=0=I(12) (fixes the kernel component, so the BVP is not degenerate).
def bvp_a2():
    def fun(tt, y, p):
        r = np.exp(tt); Sa_ = srcs(tt)[0]; zz = -C * np.sin(f0(r))
        return np.vstack([y[1], C**2 * np.cos(2 * f0(r)) * y[0] + Sa_ - p[0] * r**2 * zz, r**2 * zz * y[0]])
    bc = lambda ya, yb, p: np.array([ya[1] - C * ya[0], yb[1] - (2 - C) * yb[0], ya[2], yb[2]])
    x = np.linspace(-12, 12, 2001)
    return solve_bvp(fun, bc, x, np.zeros((3, x.size)), p=[0.0], tol=1e-9, max_nodes=500000)
solA = bvp_a2()
print('  solve_bvp(t) status a (unknown kappa, left g=0 & Robin): %d, nodes %d, kappa_bvp = %.8f  (Fredholm %.8f)'
      % (solA.status, solA.x.size, solA.p[0], KAPPA))
out['kappa_bvp'] = float(solA.p[0])
tg = np.linspace(-5, 5, 4001)
fdb = bS(tg); bvb = solB.sol(tg)[0]
print('  b: max|FD-BVP|/peak = %.3e' % (np.abs(fdb - bvb).max() / np.abs(gb).max()))
# a: BVP solution is defined up to c*z ; remove the <z,a>_rho component in both before comparing
zt_ = lambda tt: -C * np.sin(f0(np.exp(tt)))
tq = np.linspace(-12, 12, 20001); rq = np.exp(tq)
def strip(fun_a):
    aa = fun_a(tq); c = np.trapezoid(rq**2 * zt_(tq) * aa, tq) / np.trapezoid(rq**2 * zt_(tq)**2, tq)
    return lambda tt: fun_a(tt) - c * zt_(tt)
a_fd_s = strip(lambda tt: aS(tt)); a_bv_s = strip(lambda tt: solA.sol(tt)[0])
print('  a_proj: max|FD-BVP|/peak = %.3e' % (np.abs(a_fd_s(tg) - a_bv_s(tg)).max() / np.abs(ga).max()))
out['bvp_vs_fd'] = {'b': float(np.abs(fdb - bvb).max() / np.abs(gb).max()),
                    'a': float(np.abs(a_fd_s(tg) - a_bv_s(tg)).max() / np.abs(ga).max())}

print('  Indicial exponents: L[a]: rho^(+-C) = +-%.6f ;  L[b]-4b/rho^2: rho^(+-sqrt(C^2+4)) = +-%.6f ;  (h: +-%.6f)' % (C, sb, fo.S))
print('  Small rho: homogeneous regular branch (rho^C for a, rho^sb for b) is LEADING over the particular rho^(C+2) = %.4f;' % (C + 2))
print('  large rho: particular rho^(2-C) = %.4f leads over the decaying homogeneous (rho^-C, rho^-sb).' % (2 - C))
Ks = {'b_large': 3 / 8, 'a_large': (1 - 1.5 * C - 0 * KAPPA) / (4 - 4 * C)}
rs = np.geomspace(1e-5, 1e-3, 200); rl = np.geomspace(1e2, 1e4, 200)
asy = {}
for nm, S_, ps_ in (('a_proj', aS, C), ('b', bS, sb)):
    ps = np.polyfit(np.log(rs), np.log(np.abs(S_(np.log(rs)))), 1); pl = np.polyfit(np.log(rl), np.log(np.abs(S_(np.log(rl)))), 1)
    print('  %-7s fit exponent rho->0: %.5f (homogeneous %.5f) ; rho->inf: %.5f (particular %.5f)' % (nm, ps[0], ps_, pl[0], 2 - C))
    asy[nm] = dict(fit_small=float(ps[0]), fit_large=float(pl[0]), hom_small=float(ps_), part_large=2 - C)
cl_b = bS(np.log(1e3)) / 1e3**(2 - C)
print('  b large-rho coefficient: b/rho^(2-C) at rho=1e3 = %.6f (leading-order hand estimate 3/8 = 0.375)' % cl_b)
# a_proj large rho: leading source (1-3C/2) rho^-C - kappa z (z~-2C rho^-C... ) -> coefficient check
zc = -C * 2.0          # z -> -2C rho^-C at large rho
Kapred = ((1 - 1.5 * C) - KAPPA * zc * 0 - KAPPA * zc) / (4 - 4 * C)
print('  a_proj large-rho coefficient: a/rho^(2-C) at rho=1e3 = %.6f (leading-order hand estimate with kappa-term: %.6f)' % (aS(np.log(1e3)) / 1e3**(2 - C), Kapred))
asy['b']['coeff_large'] = float(cl_b)
out['asymptotics'] = asy
for r_ in (0.1, 0.3, 0.5, 1.0, 2.0, 5.0):
    print('  rho=%.1f  h=%+.6e  a_proj=%+.6e  b=%+.6e' % (r_, hS(np.log(r_)), aS(np.log(r_)), bS(np.log(r_))))


# ------------------------------------------------------------------ TASK 3
def profile_fields(r_, R0, level):
    """f, f_rho, f_rhorho, f_chi, f_chichi arrays on (rho x chi); r_ = (rho vector, chi vector)."""
    rv, cv = r_
    tt = np.log(rv); e = 1.0 / R0
    H = hS(tt); Hp = hS(tt, 1) / rv; Hpp = (hS(tt, 2) - hS(tt, 1)) / rv**2
    A = aS(tt); Ap = aS(tt, 1) / rv; App = (aS(tt, 2) - aS(tt, 1)) / rv**2
    B = bS(tt); Bp = bS(tt, 1) / rv; Bpp = (bS(tt, 2) - bS(tt, 1)) / rv**2
    c1, s1, c2, s2 = np.cos(cv)[None, :], np.sin(cv)[None, :], np.cos(2 * cv)[None, :], np.sin(2 * cv)[None, :]
    col = lambda x: x[:, None]
    f = col(f0(rv)).copy(); fr = col(f0p(rv)).copy(); frr = col(f0pp(rv)).copy()
    fc = np.zeros_like(f); fcc = np.zeros_like(f)
    if level >= 1:
        f = f + e * col(H) * c1; fr = fr + e * col(Hp) * c1; frr = frr + e * col(Hpp) * c1
        fc = fc - e * col(H) * s1; fcc = fcc - e * col(H) * c1
    if level >= 2:
        if level == 3:          # b only: a omitted
            A = Ap = App = 0.0 * A
        f = f + e**2 * (col(A) + col(B) * c2); fr = fr + e**2 * (col(Ap) + col(Bp) * c2)
        frr = frr + e**2 * (col(App) + col(Bpp) * c2)
        fc = fc - 2 * e**2 * col(B) * s2; fcc = fcc - 4 * e**2 * col(B) * c2
    return f, fr, frr, fc, fcc

print('=' * 74); print('TASK 3: exact residual Lap_tor f - V\'(f), 0.2<rho<2')
rg2 = np.linspace(0.2, 2.0, 721); cg = np.linspace(0, 2 * np.pi, 361)
RH, CH = np.meshgrid(rg2, cg, indexing='ij')
R0s = np.array([3, 6, 12, 24, 48, 96], float)
zq = (rg2 * f0p(rg2))[:, None]
# columns: 0 f0 ; 1 +h ; 2 +a_proj+b ; 3 +b only ; 4 = col 2 plus e^2*kappa*z (analytic leftover of the unsolvable n=0 part removed) ;
# 5 = col 2 minus it (sign sanity)
M = np.zeros((6, R0s.size))
for j, R0 in enumerate(R0s):
    r = R0 + RH * np.cos(CH)
    for lev in range(4):
        f, fr, frr, fc, fcc = profile_fields((rg2, cg), R0, lev)
        lap = frr + fr / RH + fcc / RH**2 + np.cos(CH) / r * fr - np.sin(CH) / (RH * r) * fc
        Res = lap - C**2 * np.sin(f) * np.cos(f) / RH**2
        M[lev, j] = np.abs(Res).max()
        if lev == 2:
            M[4, j] = np.abs(Res + KAPPA * zq / R0**2).max(); M[5, j] = np.abs(Res - KAPPA * zq / R0**2).max()
names = ['(i) f0', '(ii) +h/R0', '(iii) +a_proj,b', '(iii-b) +b only', '(iii)+k e2 z', '(iii)-k e2 z']
print('    R0 ' + ''.join('%17s' % n for n in names))
for j, R0 in enumerate(R0s):
    print('  %4.0f ' % R0 + ''.join('%17.6e' % M[k, j] for k in range(6)))
sl = {}
for k, nm in enumerate(names):
    glob = np.polyfit(np.log(R0s), np.log(M[k]), 1)[0]; loc = np.diff(np.log(M[k])) / np.diff(np.log(R0s))
    sl[nm] = dict(global_=float(glob), local=loc.tolist())
    print('  %-17s global slope %9.5f ; local:' % (nm, glob), ' '.join('%.4f' % x for x in loc))
print('  expected: (i) -1, (ii) -2, (iii) -2 because of the unremovable Fredholm term kappa z/R0^2; (iii)+kappa z e^2 -> -3')
out['residual'] = {'R0': R0s.tolist(), 'columns': names, 'max_res': M.tolist(), 'slopes': sl, 'kappa': KAPPA}
print('  expansion control (max over all rho):')
ctrl = []
for R0 in (3, 6, 12, 24, 48, 96, 10.295):
    ch, ca, cb = np.abs(g).max() / R0 / np.pi, np.abs(ga).max() / R0**2 / np.pi, np.abs(gb).max() / R0**2 / np.pi
    ctrl.append(dict(R0=R0, h=ch, a=ca, b=cb))
    print('   R0=%7.3f  max|h|/(R0 pi)=%.4e  max|a_proj|/(R0^2 pi)=%.4e  max|b|/(R0^2 pi)=%.4e' % (R0, ch, ca, cb))
out['control'] = ctrl


# ------------------------------------------------------------------ TASK 4
NCH = 64
gp, gw = np.polynomial.legendre.leggauss(NCH); CHI = np.pi * (gp + 1); WCH = gw * np.pi / (2 * np.pi)   # includes 1/(2pi)

def integrals(R0, level, with_fchi=True, use_old_f0=False):
    m = rho < R0 * (1 - 1e-9)
    rv = rho[m]; w_rho = rv   # d rho = rho dt ; trapezoid in t
    f, fr, frr, fc, fcc = profile_fields((rv, CHI), R0, level)
    r = R0 + rv[:, None] * np.cos(CHI)[None, :]
    s = np.sin(f); R = rv[:, None]
    chiavg = lambda X: (X * WCH[None, :]).sum(axis=1)
    I4 = chiavg(s**4 * fr**2 / R * (r / R0))
    ang = fr**2 + s**2 / R**2 + (fc**2 / R**2 if with_fchi else 0.0)
    I2a = chiavg(s**4 * ang * R * (r / R0))
    I4t = chiavg(s**4 * fr**2 * R / r)
    I2at = chiavg(s**6 * R / r)
    tr = lambda y: np.trapezoid(y * w_rho, t[m])
    d = dict(I4=tr(I4), I2a=tr(I2a), I4_tor=tr(I4t), I2a_tor=tr(I2at))
    J4 = R0 * d['I4'] + QT2 * d['I2a_tor']; J2a = R0 * d['I2a'] + QT2 * d['I4_tor']
    d['r3D'] = J4 / J2a; d['gap_pct'] = (d['r3D'] - R_WZW) / R_WZW * 100
    return d

print('=' * 74); print('TASK 4: observables (all four integrals truncated at rho<R0)')
# reduction check vs the repo script
print('  reduction check, f0 only, R0=3: new = %+.6f %% ; old second_order_toroidal_correction (f0 only) = ' % integrals(3.0, 0)['gap_pct'], end='')
rg_old = np.exp(np.linspace(np.log(1e-4), np.log(50), 8000))
oi = old.compute_integrals(rg_old, C, 3.0, f2=None); og = (old.assemble_3D(oi, 3.0)[2] - R_WZW) / R_WZW * 100
print('%+.6f %%' % og)
new0 = integrals(3.0, 0)
for k in ('I4', 'I2a', 'I4_tor', 'I2a_tor'):
    print('     %-8s new %.10f  old %.10f  rel diff %.2e' % (k, new0[k], oi[k], abs(new0[k] / oi[k] - 1)))
out['reduction'] = {'new_gap_pct': new0['gap_pct'], 'old_gap_pct': float(og)}
R0list = [3.0, 10.295, 24.0, 48.0, 96.0]
tab = {}
print('  r_WZW = %.10f ; table = gap %% of r3D vs r_WZW' % R_WZW)
print('  columns: (i) f0 | (ii) +h  [with f_chi^2, without] | (iii) +a_proj,b [with, without] | (iii-b) b only [with, without]')
for R0 in R0list:
    row = {'i': integrals(R0, 0), 'ii_with': integrals(R0, 1, True), 'ii_without': integrals(R0, 1, False),
           'iii_with': integrals(R0, 2, True), 'iii_without': integrals(R0, 2, False),
           'iiib_with': integrals(R0, 3, True), 'iiib_without': integrals(R0, 3, False)}
    tab[str(R0)] = row
    print('  %7.3f  %+.6f | %+.6f %+.6f | %+.6f %+.6f | %+.6f %+.6f' % (R0, row['i']['gap_pct'], row['ii_with']['gap_pct'],
          row['ii_without']['gap_pct'], row['iii_with']['gap_pct'], row['iii_without']['gap_pct'],
          row['iiib_with']['gap_pct'], row['iiib_without']['gap_pct']))
out['observables'] = tab
print('  shifts of the gap relative to (i), percentage points:')
for R0 in R0list:
    r = tab[str(R0)]; d = lambda k: r[k]['gap_pct'] - r['i']['gap_pct']
    print('  %7.3f  (ii)w=%+.3e (ii)wo=%+.3e | (iii)w=%+.3e (iii)wo=%+.3e | (iii-b)w=%+.3e (iii-b)wo=%+.3e' % (
          R0, d('ii_with'), d('ii_without'), d('iii_with'), d('iii_without'), d('iiib_with'), d('iiib_without')))
print('  individual integrals at R0=3 (f0 | +h | +a_proj,b ; all with f_chi^2):')
for k in ('I4', 'I2a', 'I4_tor', 'I2a_tor'):
    print('   %-8s %.10f %.10f %.10f' % (k, tab['3.0']['i'][k], tab['3.0']['ii_with'][k], tab['3.0']['iii_with'][k]))

out['grid'] = {'t': t.tolist(), 'rho': rho.tolist(), 'h': g.tolist(), 'a': ga.tolist(), 'b': gb.tolist()}
os.makedirs(os.path.join(HERE, 'data'), exist_ok=True)
with open(os.path.join(HERE, 'data', 'second_order_profile.json' if NMAIN == 8001 else 'second_order_profile_N%d.json' % NMAIN), 'w') as fh:
    json.dump(out, fh)
print('saved data/second_order_profile.json')
