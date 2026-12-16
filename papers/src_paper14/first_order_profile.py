#!/usr/bin/env python3.11
"""
first_order_profile.py -- the O(1/R0) toroidal profile h(rho) of Paper XIV.

MODEL EQUATION (effective model used by Paper XIV; f0 is EXACT in this model,
it is NOT the full density-feedback functional):

    Lap_tor f = V'(f),   V'(f) = C^2 sin(f) cos(f) / rho^2,
    V''(f0)  = C^2 cos(2 f0) / rho^2,   f0(rho) = 2 arctan(rho^(-C)),  C = 3.4318.

Exact toroidal Laplacian for a field independent of the toroidal angle,
r = R0 + rho cos(chi):

    Lap_tor f = f_rr + f_r/rho + f_cc/rho^2 + (cos chi / r) f_r
                - (sin chi /(rho r)) f_c .

(Paper XIV l.204 has -rho sin(chi)/r^2 f_c instead; that is wrong -- see
f2_bvp_audit.py section F, checked against a Cartesian Laplacian.)

DERIVATION (done symbolically below, TASK 1): f = f0 + e h(rho) cos(chi),
e = 1/R0, expand to O(e), project on cos(chi):

    h'' + h'/rho - h/rho^2 - V''(f0) h = - f0'(rho),   h(0) = 0 = h(inf).

(The f_c term and the 1/r expansion beyond cos(chi)/R0 only enter at O(e^2).)
This is the O(1/R0) term that Paper XIV Lemma P14:lem:O1R_vanishes proves has
the cos(chi) form but never solved.

INDICIAL ANALYSIS (computed below): at rho->0 and rho->inf, cos(2 f0)->1, so
the homogeneous equation is h'' + h'/rho - (1+C^2) h/rho^2 = 0 with exponents
+-s, s = sqrt(1+C^2). Particular solutions: rho->0, f0' ~ -2C rho^(C-1),
h_p = +rho^(C+1); rho->inf, f0' ~ -2C rho^(-C-1), h_p = -rho^(1-C).

SOLVERS: (a) FD in t = ln rho, N = 8001 points on [-12,12], using
(h''+h'/rho-h/rho^2) = (g_tt - g)/rho^2, g(t)=h(e^t); (b) scipy solve_bvp in rho
on [1e-4, 50] with Robin conditions that exclude the unwanted homogeneous
branch at each end. Then the 3D check: exact residual Lap_tor f - V'(f) on a
(rho, chi) grid vs R0.

Verification results are printed when the script is run (no arguments) and
saved to data/first_order_profile.json.
"""
import json
import os
import numpy as np
import sympy as sp
from scipy.sparse import diags
from scipy.sparse.linalg import spsolve
from scipy.interpolate import CubicSpline
from scipy.integrate import solve_bvp

C = 3.4318
S = np.sqrt(1.0 + C**2)
HERE = os.path.dirname(os.path.abspath(__file__))


# ---------------------------------------------------------------- TASK 1
def derive_symbolic():
    rho, chi, R0, e, Cs = sp.symbols('rho chi R0 e C', positive=True)
    h = sp.Function('h')
    f0 = sp.Function('f0')
    r = R0 + rho * sp.cos(chi)
    f = f0(rho) + e * h(rho) * sp.cos(chi)
    lap = (sp.diff(f, rho, 2) + sp.diff(f, rho) / rho + sp.diff(f, chi, 2) / rho**2
           + sp.cos(chi) / r * sp.diff(f, rho) - sp.sin(chi) / (rho * r) * sp.diff(f, chi))
    # V'(f) = C^2 sin f cos f / rho^2 = C^2 sin(2f)/(2 rho^2)
    Vp = Cs**2 * sp.sin(2 * f) / (2 * rho**2)
    res = (lap - Vp).subs(R0, 1 / e)
    res1 = sp.series(res, e, 0, 2).removeO()
    o1 = sp.simplify(res1.coeff(e, 1))
    # O(e^0) part is the f0 equation; O(e) projected on cos(chi)
    o1 = sp.expand(o1)
    # projection: (1/pi) int_0^{2pi} o1 cos(chi) dchi
    proj = sp.simplify(sp.integrate(o1 * sp.cos(chi), (chi, 0, 2 * sp.pi)) / sp.pi)
    # Expected: h'' + h'/rho - h/rho^2 + f0' - C^2 cos(2 f0) h/rho^2   (= 0)
    expected = (sp.diff(h(rho), rho, 2) + sp.diff(h(rho), rho) / rho - h(rho) / rho**2
                + sp.diff(f0(rho), rho) - Cs**2 * sp.cos(2 * f0(rho)) * h(rho) / rho**2)
    # the sin(2 f0) term at O(e): d/df of sin(2f)/2 = cos(2f0), exact; also the O(e^0) part
    diffexp = sp.simplify(proj - expected)
    return proj, expected, diffexp


# ---------------------------------------------------------------- f0 helpers
def f0(rho):
    return 2 * np.arctan(rho**(-C))


def f0p(rho):
    return -2 * C * rho**(-C - 1) / (1 + rho**(-2 * C))


def f0pp(rho):
    # d/drho of f0p, via f_uu = C^2 sin f cos f (exact) and f_rr = (f_uu - f_u)/rho^2
    fu = rho * f0p(rho)
    fuu = C**2 * np.sin(f0(rho)) * np.cos(f0(rho))
    return (fuu - fu) / rho**2


# ---------------------------------------------------------------- method (a)
def solve_fd(N=8001, tmin=-12.0, tmax=12.0):
    t = np.linspace(tmin, tmax, N)
    dt = t[1] - t[0]
    rho = np.exp(t)
    n = N - 2
    # g_tt - g - C^2 cos(2 f0) g = - rho^2 f0'
    main = -2.0 / dt**2 - 1.0 - C**2 * np.cos(2 * f0(rho[1:-1]))
    off = np.ones(n - 1) / dt**2
    A = diags([off, main, off], [-1, 0, 1], format='csc')
    b = -rho[1:-1]**2 * f0p(rho[1:-1])
    g = np.zeros(N)
    g[1:-1] = spsolve(A, b)
    return t, rho, g, dt


# ---------------------------------------------------------------- method (b)
def solve_bvp_rho(a=1e-4, b=50.0):
    def fun(r, y):
        h, hp = y
        hpp = -hp / r + h / r**2 + C**2 * np.cos(2 * f0(r)) * h / r**2 - f0p(r)
        return np.vstack([hp, hpp])

    def bc(ya, yb):
        hpart = -b**(1 - C)
        hpart_p = -(1 - C) * b**(-C)
        # small-rho: exclude rho^-s branch  -> rho h' = +s h
        # large-rho: deviation from particular must be the decaying rho^-s branch
        return np.array([a * ya[1] - S * ya[0],
                         (yb[1] - hpart_p) * b + S * (yb[0] - hpart)])

    x = np.geomspace(a, b, 600)
    y0 = np.vstack([np.where(x < 1, x**(C + 1), -x**(1 - C)) * 0.5,
                    np.zeros_like(x)])
    sol = solve_bvp(fun, bc, x, y0, tol=1e-9, max_nodes=2_000_000)
    return sol


# ---------------------------------------------------------------- main
def main():
    out = {'C': C, 's_indicial': S}
    print('=' * 72)
    print('TASK 1: symbolic derivation of the O(1/R0) cos(chi) equation')
    proj, expected, diffexp = derive_symbolic()
    print('  projected O(e) coefficient on cos(chi):')
    print('   ', proj)
    print('  difference from  h\'\'+h\'/rho-h/rho^2 + f0\' - C^2 cos(2 f0) h/rho^2 :', diffexp)
    if diffexp != 0:
        print('  *** DISCREPANCY: stopping ***')
        raise SystemExit(1)
    print('  => h\'\' + h\'/rho - h/rho^2 - V\'\'(f0) h = -f0\'   CONFIRMED')
    out['derived_equation'] = "h'' + h'/rho - h/rho^2 - C^2 cos(2 f0) h/rho^2 = -f0'"
    out['derivation_diff_from_expected'] = str(diffexp)

    # sanity: f0 solves zeroth-order equation
    rr = np.geomspace(0.05, 20, 50)
    z0 = f0pp(rr) + f0p(rr) / rr - C**2 * np.sin(f0(rr)) * np.cos(f0(rr)) / rr**2
    # f0pp is built from the identity; check independently with finite differences
    eps = 2e-3 * rr
    fd2 = (f0(rr + eps) - 2 * f0(rr) + f0(rr - eps)) / eps**2
    z1 = fd2 + f0p(rr) / rr - C**2 * np.sin(f0(rr)) * np.cos(f0(rr)) / rr**2
    print('  f0 zeroth-order check (FD f0\'\'): max|f0\'\'+f0\'/rho-V\'(f0)| = %.3e' % np.abs(z1).max())

    print('=' * 72)
    print('TASK 2: BVP solutions')
    t, rho, g, dt = solve_fd()
    h_fd = CubicSpline(t, g)           # h as function of t
    sol = solve_bvp_rho()
    print('  solve_bvp status:', sol.status, sol.message, ' nodes:', sol.x.size)
    rg = np.geomspace(0.1, 10, 2000)
    hA = h_fd(np.log(rg))
    hB = sol.sol(rg)[0]
    rel = np.abs(hA - hB) / np.abs(hA)
    print('  (a) FD in ln(rho): N=%d, dt=%.5f' % (t.size, dt))
    print('  (b) solve_bvp in rho on [1e-4,50]')
    print('  max relative difference on 0.1<rho<10: %r' % rel.max())
    out['method_comparison'] = {'max_rel_diff_0.1_to_10': float(rel.max()),
                                'N_fd': int(t.size), 'dt': float(dt),
                                'solve_bvp_status': int(sol.status),
                                'solve_bvp_nodes': int(sol.x.size),
                                'argmax_rho': float(rg[rel.argmax()])}
    # zero crossings can inflate relative error; also report relative-to-peak
    peak_all = np.abs(hA).max()
    print('  max abs difference / peak|h|: %r' % (np.abs(hA - hB).max() / peak_all))
    out['method_comparison']['max_abs_diff_over_peak'] = float(np.abs(hA - hB).max() / peak_all)

    print('=' * 72)
    print('TASK 3(i): BVP residual of FD solution (interior, rho-form, spline derivs)')
    # discrete residual in t-form
    gtt = (g[2:] - 2 * g[1:-1] + g[:-2]) / dt**2
    resid_t = gtt - g[1:-1] - C**2 * np.cos(2 * f0(rho[1:-1])) * g[1:-1] + rho[1:-1]**2 * f0p(rho[1:-1])
    print('  max|discrete residual| (t-form, times rho^2) = %.3e' % np.abs(resid_t).max())
    # continuous residual of spline in rho form on 1e-3<rho<1e3
    rr = np.geomspace(1e-3, 1e3, 4000)
    gs = h_fd(np.log(rr)); gt = h_fd(np.log(rr), 1); gtt_s = h_fd(np.log(rr), 2)
    hp = gt / rr; hpp = (gtt_s - gt) / rr**2
    res_rho = hpp + hp / rr - gs / rr**2 - C**2 * np.cos(2 * f0(rr)) * gs / rr**2 + f0p(rr)
    scale = np.abs(f0p(rr)) + np.abs(hpp)
    print('  max|residual in rho-form| (spline, 1e-3<rho<1e3) = %.3e ; max relative to |f0\'|+|h\'\'| = %.3e'
          % (np.abs(res_rho).max(), (np.abs(res_rho) / scale).max()))
    print('  max|rho^2 * residual| (rho-form)               = %.3e' % np.abs(res_rho * rr**2).max())
    # grid convergence (second-order FD): truncation error explains the rho-form residual
    conv = {}
    hs = {}
    for NN in (4001, 8001, 16001):
        tt_, _, gg_, _ = solve_fd(NN)
        hs[NN] = CubicSpline(tt_, gg_)(np.log(rg))
    d1 = np.abs(hs[4001] - hs[16001]).max(); d2 = np.abs(hs[8001] - hs[16001]).max()
    print('  grid convergence (max abs diff to N=16001 on 0.1<rho<10): N=4001: %.3e, N=8001: %.3e (ratio %.2f; 2nd order -> ~5)'
          % (d1, d2, d1 / d2))
    print('  => rho-form residual above is FD truncation error O(dt^2), not an equation error;')
    print('     N=8001 vs N=16001 relative diff (max over 0.1<rho<10) = %.3e'
          % (np.abs(hs[8001] - hs[16001]) / np.abs(hs[16001])).max())
    conv = {'diff_N4001_to_16001': float(d1), 'diff_N8001_to_16001': float(d2)}
    out['grid_convergence'] = conv
    out['bvp_residual'] = {'discrete_t_form_max': float(np.abs(resid_t).max()),
                           'rho_form_max_abs': float(np.abs(res_rho).max()),
                           'rho_form_max_rel': float((np.abs(res_rho) / scale).max())}

    print('=' * 72)
    print('TASK 3(ii): power-law exponents (local d ln|h| / d ln rho = g_t/g)')
    print('  indicial: homogeneous +-s, s = sqrt(1+C^2) = %.6f' % S)
    print('  particular: rho->0 : C+1 = %.4f (coef +1) ; rho->inf : 1-C = %.4f (coef -1)' % (C + 1, 1 - C))
    expo = {}
    for r_ in [1e-4, 1e-3, 1e-2, 3e-2, 1e-1, 1e2, 1e3, 1e4, 1e5]:
        tt = np.log(r_)
        loc = h_fd(tt, 1) / h_fd(tt)
        expo[str(r_)] = float(loc)
        print('   rho=%8.0e  local exponent = %.6f   h = %.6e' % (r_, loc, h_fd(tt)))
    # fit amplitude at small and large
    rs = np.geomspace(1e-4, 1e-2, 200)
    p_small = np.polyfit(np.log(rs), np.log(np.abs(h_fd(np.log(rs)))), 1)
    rl = np.geomspace(1e2, 1e4, 200)
    p_large = np.polyfit(np.log(rl), np.log(np.abs(h_fd(np.log(rl)))), 1)
    print('  fit rho in [1e-4,1e-2]: exponent = %.6f (homogeneous +s = %.6f, particular C+1 = %.4f), prefactor = %.5f'
          % (p_small[0], S, C + 1, np.exp(p_small[1])))
    print('  fit rho in [1e2,1e4]  : exponent = %.6f (particular 1-C = %.4f, homogeneous -s = %.4f), |prefactor| = %.5f; h/(-rho^(1-C)) at 1e3 = %.6f'
          % (p_large[0], 1 - C, -S, np.exp(p_large[1]), h_fd(np.log(1e3)) / (-1e3**(1 - C))))
    out['exponents'] = {'local': expo, 'fit_small_rho': float(p_small[0]),
                        'prefactor_small': float(np.exp(p_small[1])),
                        'fit_large_rho': float(p_large[0]),
                        'prefactor_large': float(np.exp(p_large[1])),
                        'predicted_homog_s': float(S), 'predicted_particular_small': C + 1,
                        'predicted_particular_large': 1 - C}

    print('=' * 72)
    print('TASK 3(iii): exact 3D residual  Res = Lap_tor f - V\'(f),  0.2<rho<2, all chi')
    rg2 = np.linspace(0.2, 2.0, 721)
    cg = np.linspace(0, 2 * np.pi, 361)
    RH, CH = np.meshgrid(rg2, cg, indexing='ij')
    tt = np.log(rg2)
    H0 = h_fd(tt)
    Hp = h_fd(tt, 1) / rg2
    Hpp = (h_fd(tt, 2) - h_fd(tt, 1)) / rg2**2
    F0 = f0(rg2); F0p = f0p(rg2); F0pp = f0pp(rg2)

    def residual(R0, with_h):
        e = 1.0 / R0
        a = e if with_h else 0.0
        r = R0 + RH * np.cos(CH)
        f = F0[:, None] + a * H0[:, None] * np.cos(CH)
        fr = F0p[:, None] + a * Hp[:, None] * np.cos(CH)
        frr = F0pp[:, None] + a * Hpp[:, None] * np.cos(CH)
        fc = -a * H0[:, None] * np.sin(CH)
        fcc = -a * H0[:, None] * np.cos(CH)
        lap = frr + fr / RH + fcc / RH**2 + np.cos(CH) / r * fr - np.sin(CH) / (RH * r) * fc
        return lap - C**2 * np.sin(f) * np.cos(f) / RH**2

    R0s = np.array([3, 6, 12, 24, 48], float)
    m0 = []; m1 = []
    for R0 in R0s:
        m0.append(np.abs(residual(R0, False)).max())
        m1.append(np.abs(residual(R0, True)).max())
    m0 = np.array(m0); m1 = np.array(m1)
    print('   R0       max|Res| f0 alone     max|Res| f0+h cos/R0    ratio')
    for R0, a_, b_ in zip(R0s, m0, m1):
        print('  %5.0f   %.10e   %.10e   %.4f' % (R0, a_, b_, a_ / b_))
    sl0 = np.polyfit(np.log(R0s), np.log(m0), 1)[0]
    sl1 = np.polyfit(np.log(R0s), np.log(m1), 1)[0]
    loc0 = np.diff(np.log(m0)) / np.diff(np.log(R0s))
    loc1 = np.diff(np.log(m1)) / np.diff(np.log(R0s))
    print('  global log-log slope: f0 alone = %.6f (expect -1);  f0+h/R0 = %.6f (expect -2)' % (sl0, sl1))
    print('  successive local slopes f0 alone :', ' '.join('%.5f' % x for x in loc0))
    print('  successive local slopes f0+h/R0  :', ' '.join('%.5f' % x for x in loc1))
    out['residual_scaling'] = {'R0': R0s.tolist(), 'max_res_f0_alone': m0.tolist(),
                               'max_res_f0_plus_h': m1.tolist(),
                               'slope_f0_alone': float(sl0), 'slope_f0_plus_h': float(sl1),
                               'local_slopes_f0_alone': loc0.tolist(),
                               'local_slopes_f0_plus_h': loc1.tolist()}

    print('=' * 72)
    print('TASK 4: table of h(rho)')
    tab = {}
    for r_ in [0.1, 0.3, 0.5, 0.7, 1.0, 1.5, 2.0, 3.0, 5.0]:
        tab[str(r_)] = float(h_fd(np.log(r_)))
        print('  h(%.1f) = %.10e' % (r_, tab[str(r_)]))
    rfine = np.geomspace(1e-2, 1e3, 200001)
    hf = h_fd(np.log(rfine))
    k = np.abs(hf).argmax()
    print('  peak |h| = %.10e at rho = %.6f (h = %.10e)' % (abs(hf[k]), rfine[k], hf[k]))
    sc = np.where(np.sign(hf[1:]) != np.sign(hf[:-1]))[0]
    print('  sign changes at rho =', [float(rfine[i]) for i in sc] if len(sc) else 'none on (1e-2,1e3)')
    print('  sign of h: small rho (1e-2) = %+d, large rho (1e3) = %+d' % (np.sign(hf[0]), np.sign(hf[-1])))
    h1C = float(h_fd(np.log(1 / C))); h1 = float(h_fd(0.0))
    print('  h(1/C = %.6f) = %.10e' % (1 / C, h1C))
    print('  h(1)           = %.10e' % h1)
    out['table'] = tab
    out['peak'] = {'abs_h': float(abs(hf[k])), 'rho': float(rfine[k]), 'h': float(hf[k])}
    out['sign_changes_rho'] = [float(rfine[i]) for i in sc]
    out['h_at_1_over_C'] = h1C
    out['h_at_1'] = h1
    out['grid'] = {'t': t.tolist(), 'rho': rho.tolist(), 'h': g.tolist()}

    os.makedirs(os.path.join(HERE, 'data'), exist_ok=True)
    path = os.path.join(HERE, 'data', 'first_order_profile.json')
    with open(path, 'w') as fh:
        json.dump(out, fh)
    print('saved', path)


if __name__ == '__main__':
    main()
