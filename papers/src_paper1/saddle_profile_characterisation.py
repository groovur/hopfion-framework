#!/usr/bin/env python3
"""Characterise Paper I's converged density-feedback saddle field f_fb_beta0.45200.npy.

Grid convention (fn_hopfion_solver.py l.100-130): r_i = h(i+0.5), z_j = h j (z>=0 half-plane,
j=0 is the mirror plane z=0, f(r,-z)=f(r,z)), vol = 2pi*2R*h^2 (x0.5 on j=0),
D0=(R-R0)^2+Z^2+1e-14, BC f(r=0)=0.  Field carries a deliberate checkerboard: it is NEVER
smoothed.  Even and odd r-index sublattices (i%2) are interpolated (cubic spline) and analysed
separately.  Everything below is done per sublattice.
Usage: python3.11 saddle_profile_characterisation.py   (no args)
"""
import numpy as np, json, os
from scipy.interpolate import RectBivariateSpline
from scipy.optimize import curve_fit
from scipy.ndimage import label

HERE = os.path.dirname(os.path.abspath(__file__))
FN = os.path.join(HERE, 'f_fb_beta0.45200.npy')
OUT = os.path.join(HERE, 'data', 'saddle_profile_characterisation.json')

Nr = Nz = 256; h = 0.12; R0 = 3.0; beta = 0.452; ep = 1e-14
phi = (1 + 5 ** .5) / 2; lam = phi ** 6; mu = 3 - phi
WZW_g = 2 ** (4 / 3) / phi ** 5; WZW_leff = lam / 2 ** (1 / 3)
r_ = h * (np.arange(Nr) + .5); z_ = h * np.arange(Nz)
R, Z = np.meshgrid(r_, z_, indexing='ij')
vol = 2 * np.pi * 2 * R * h ** 2; vol[:, 0] *= .5
D0 = (R - R0) ** 2 + Z ** 2 + ep
res = {}
P = lambda *a: print(*a, flush=True)


def compute(f, beta):  # replicates fn_hopfion_solver.py l.258-285 (energy part only)
    f = np.clip(f, 0., np.pi)
    fr = np.gradient(f, h, axis=0); fz = np.gradient(f, h, axis=1); fz[:, 0] = 0.
    sf = np.sin(f); s2 = sf ** 2; s4 = s2 * s2
    A = 1. / D0 + 1. / R ** 2
    fDG = fr * (R - R0) + fz * Z
    F13 = -s2 / D0 * fDG; F12 = s2 / R * fr; F23 = s2 / R * fz
    kern = fr ** 2 + fz ** 2 + s2 * A
    J2a = float(np.sum(s4 * kern * vol)); J2iso = float(np.sum(kern * vol))
    J4 = float(np.sum((F13 ** 2 + F12 ** 2 + F23 ** 2) * vol))
    J2iso_fb = float(np.sum(kern / (1. + beta * kern) * vol))
    K_fb = J2a + mu * J2iso_fb
    return J2a, J2iso, J2iso_fb, J4, K_fb * J4, K_fb


f = np.load(FN)
P('=' * 78); P('TASK 1: energy integrals from stored field (compute() replicated, beta=%.3f, R0=%.1f)' % (beta, R0))
J2a, J2iso, J2isofb, J4, E, K_fb = compute(f, beta)
sopt = np.sqrt(lam * J4 / K_fb)
t1 = dict(J2a=J2a, J2iso=J2iso, J2iso_fb=J2isofb, J4=J4, K_fb=K_fb, E_fb=E,
          J4_over_J2a=J4 / J2a, paper_J4_over_J2a=0.227168, WZW_J4_over_J2a=WZW_g,
          Kfb_over_J4=K_fb / J4, WZW_Kfb_over_J4=WZW_leff, V=J2isofb / J2a, sopt=sopt, sopt6=sopt ** 6,
          J4_over_4pi2=J4 / (2 * np.pi) ** 2, J2a_over_4pi2=J2a / (2 * np.pi) ** 2)
res['task1'] = t1
for k, v in t1.items(): P('  %-20s %.8g' % (k, v))

# ---- checkerboard diagnostics (local second-difference amplitude of (-1)^i, (-1)^j, (-1)^(i+j))
P('=' * 78); P('Checkerboard amplitude in core window (|r-3|<1.5, z<1.5), pattern amp = mean[(-1)^n (f - nbr avg)] /... ')
w = (np.abs(R - R0) < 1.5) & (Z < 1.5)
sl = (slice(2, -2), slice(2, -2)); ii, jj = np.meshgrid(np.arange(Nr), np.arange(Nz), indexing='ij')
def pat_amp(sign, nb):
    d = f - nb
    m = w.copy(); m[:2] = m[-2:] = False; m[:, :2] = m[:, -2:] = False
    return float(np.mean(sign[m] * d[m]) / 1.0)
fi = np.zeros_like(f); fi[1:-1] = .5 * (f[:-2] + f[2:])
fj = np.zeros_like(f); fj[:, 1:-1] = .5 * (f[:, :-2] + f[:, 2:])
fij = np.zeros_like(f); fij[1:-1, 1:-1] = .25 * (f[:-2, 1:-1] + f[2:, 1:-1] + f[1:-1, :-2] + f[1:-1, 2:])
# for pure (-1)^n pattern of amplitude a: f-nbr_avg = a(-1)^n*2 (1D) so divide by 2; for 2D checker 4-nbr: by 2 also
ampI = pat_amp((-1.) ** ii, fi) / 2; ampJ = pat_amp((-1.) ** jj, fj) / 2; ampIJ = pat_amp((-1.) ** (ii + jj), fij) / 2
P('  amp of (-1)^i : %.4f   (-1)^j : %.4f   (-1)^(i+j): %.4f   [rad; f ranges 0..pi]' % (ampI, ampJ, ampIJ))
P('  even-minus-odd at z=0 rows near core (i, r, f_even-row, f_odd-row neighbours):')
for i in range(14, 40, 2):
    P('   i=%2d r=%.2f f=%.3f | i=%2d r=%.2f f=%.3f' % (i, r_[i], f[i, 0], i + 1, r_[i + 1], f[i + 1, 0]))
res['checkerboard'] = dict(amp_i=ampI, amp_j=ampJ, amp_ij=ampIJ,
                           note='sublattices defined by r-index parity i%2; cubic-spline interpolated; no smoothing')


# ---- sublattice spline interpolators (nodes: r=0 zero row added; z mirrored)
def make_spline(par):
    idx = np.arange(par, Nr, 2)
    rn = np.concatenate([[0.], r_[idx]])
    fz_pos = f[idx, :]
    fz_pos = np.vstack([np.zeros((1, Nz)), fz_pos])
    zn = np.concatenate([-z_[:0:-1], z_])
    fm = np.concatenate([fz_pos[:, :0:-1], fz_pos], axis=1)
    sp = RectBivariateSpline(rn, zn, fm, kx=3, ky=3)
    def ev(rr, zz):
        rr = np.asarray(rr, float); zz = np.asarray(zz, float)
        out = sp.ev(np.clip(rr, 0, rn[-1]), np.clip(zz, zn[0], zn[-1]))
        return np.clip(np.where(rr <= 0, 0., out), 0., np.pi)
    return ev

SP = {p: make_spline(p) for p in (0, 1)}
NAMES = {0: 'even-i', 1: 'odd-i'}

def crossings(fun, s, level):
    v = fun(s) - level
    k = np.where(np.sign(v[:-1]) * np.sign(v[1:]) < 0)[0]
    return [float(s[i] - v[i] * (s[i + 1] - s[i]) / (v[i + 1] - v[i])) for i in k]

mod_C = lambda rho, a, C: 2 * np.arctan((a / rho) ** C)
mod_bps = lambda rho, a: 2 * np.arctan(a / rho)
mod_rat = lambda rho, a: np.pi / (1 + rho ** 2 / a ** 2)

res['sublattice'] = {}
for par in (0, 1):
    ev = SP[par]; nm = NAMES[par]; S = {}
    P('=' * 78); P('SUBLATTICE %s' % nm)
    # ---- task 2: core
    rg = np.arange(1.5, 4.5, .005); zg = np.arange(0., 1.0, .005)
    G = ev(rg[:, None] * np.ones_like(zg), np.ones_like(rg)[:, None] * zg)
    i0, j0 = np.unravel_index(G.argmax(), G.shape); rc, zc, fmax = rg[i0], zg[j0], G[i0, j0]
    P('TASK 2: core (max of sublattice spline): r_c=%.3f z_c=%.3f f=%.4f   (raw grid max in sublattice: %.4f)' %
      (rc, zc, fmax, f[par::2].max()))
    # contour f=pi/2 : connected component containing core, on a fine grid
    dr = .03
    rr = np.arange(0, 14, dr); zz = np.arange(0, 10, dr)
    GG = ev(rr[:, None] * np.ones_like(zz), np.ones_like(rr)[:, None] * zz)
    lab, n = label(GG >= np.pi / 2)
    comp = lab == lab[int(round(rc / dr)), int(round(zc / dr))]
    rmin, rmax, zmax = rr[np.where(comp.any(1))[0][[0, -1]]].tolist() + [zz[np.where(comp.any(0))[0][-1]]]
    area = comp.sum() * dr * dr * 2  # both z halves
    a_eq = np.sqrt(area / np.pi)
    s = np.linspace(0, 14, 28001)
    inn = [c for c in crossings(lambda x: ev(x, 0 * x + zc), s, np.pi / 2) if c < rc]
    out = [c for c in crossings(lambda x: ev(x, 0 * x + zc), s, np.pi / 2) if c > rc]
    zs = np.linspace(0, 10, 20001)
    zcr = crossings(lambda x: ev(0 * x + rc, x), zs, np.pi / 2)
    a_in = rc - max(inn) if inn else float('nan'); a_out = min(out) - rc if out else float('nan')
    a_z = min(zcr) - zc if zcr else float('nan')
    P('  f=pi/2 along z=z_c: inward crossing r=%.3f (a_in=%.3f), outward r=%.3f (a_out=%.3f)' % (rc - a_in, a_in, rc + a_out, a_out))
    P('  along r=r_c: f=pi/2 at z=%.3f (a_z=%.3f);   component extents r in [%.2f,%.2f], z_max=%.2f; area-equivalent radius %.3f' %
      (zc + a_z, a_z, rmin, rmax, zmax, a_eq))
    P('  ratios: a_out/a_in=%.3f  a_z/a_out=%.3f  a_z/a_in=%.3f  (circle would be 1)' % (a_out / a_in, a_z / a_out, a_z / a_in))
    S['core'] = dict(r_c=rc, z_c=zc, fmax=fmax, a_in=a_in, a_out=a_out, a_z=a_z, r_in=rc - a_in, r_out=rc + a_out,
                     comp_rmin=rmin, comp_rmax=rmax, comp_zmax=zmax, a_equiv=a_eq,
                     ratio_out_in=a_out / a_in, ratio_z_out=a_z / a_out, ratio_z_in=a_z / a_in)

    # ---- task 3: ray fits
    s2 = np.sqrt(.5)
    rays = {'toward_axis': (-1., 0.), 'away_from_axis': (1., 0.), 'plus_z': (0., 1.), 'diag_out_up': (s2, s2),
            'diag_in_up': (-s2, s2)}
    S['rays'] = {}
    P('TASK 3: ray fits (range rho>=2h=%.2f up to first f<0.02, step h)' % (2 * h))
    P('  %-15s %-22s %5s %9s %9s %9s' % ('ray', 'model', 'n', 'a', 'C', 'rms'))
    for rn, (dr_, dz_) in rays.items():
        rho = np.arange(2 * h, 14, h)
        fv = ev(rc + dr_ * rho, zc + dz_ * rho)
        bad = np.where((fv < .02) | (rc + dr_ * rho <= 0))[0]
        m = bad[0] if len(bad) else len(rho)
        rho, fv = rho[:m], fv[:m]
        entry = dict(rho_min=float(rho[0]), rho_max=float(rho[-1]), n=int(len(rho)))
        a0 = rho[np.argmin(np.abs(fv - np.pi / 2))]
        best = None
        for C0 in (.5, 1., 2., 4.):
            try:
                p, _ = curve_fit(mod_C, rho, fv, p0=[a0, C0], bounds=([.05, .05], [30, 12]), maxfev=20000)
                rms = np.sqrt(np.mean((mod_C(rho, *p) - fv) ** 2))
                if best is None or rms < best[1]: best = (p, rms)
            except Exception: pass
        entry['free_C'] = dict(a=best[0][0], C=best[0][1], rms=best[1])
        p, _ = curve_fit(mod_bps, rho, fv, p0=[a0], maxfev=20000)
        entry['bps_C1'] = dict(a=p[0], rms=np.sqrt(np.mean((mod_bps(rho, *p) - fv) ** 2)))
        p, _ = curve_fit(mod_rat, rho, fv, p0=[a0], maxfev=20000)
        entry['rational'] = dict(a=p[0], rms=np.sqrt(np.mean((mod_rat(rho, *p) - fv) ** 2)))
        # fixed C=3.4318, free a
        p, _ = curve_fit(lambda x, a: mod_C(x, a, 3.4318), rho, fv, p0=[a0], maxfev=20000)
        entry['C3.4318_fixed'] = dict(a=p[0], rms=np.sqrt(np.mean((mod_C(rho, p[0], 3.4318) - fv) ** 2)))
        # local log-slope of f vs rho (d ln f / d ln rho) at a few rho
        ls = {}
        for rq in (.5, 1., 2., 3., 4.):
            if rq <= rho[-1] and rq >= rho[0]:
                e = 1e-3 * rq
                fa = ev(rc + dr_ * rq * (1 + 1e-2), zc + dz_ * rq * (1 + 1e-2)); fb = ev(rc + dr_ * rq * (1 - 1e-2), zc + dz_ * rq * (1 - 1e-2))
                ls[str(rq)] = float((np.log(fa) - np.log(fb)) / (np.log(1.01) - np.log(.99)))
        entry['loglog_slope'] = ls
        S['rays'][rn] = entry
        P('  %-15s %-22s %5d %9.4f %9.4f %9.5f   rho in [%.2f,%.2f]' % (rn, 'free (a,C)', len(rho), entry['free_C']['a'], entry['free_C']['C'], entry['free_C']['rms'], rho[0], rho[-1]))
        P('  %-15s %-22s %5s %9.4f %9s %9.5f' % ('', '2atan(a/rho) C=1', '', entry['bps_C1']['a'], '1', entry['bps_C1']['rms']))
        P('  %-15s %-22s %5s %9.4f %9s %9.5f' % ('', 'pi/(1+rho^2/a^2)', '', entry['rational']['a'], '-', entry['rational']['rms']))
        P('  %-15s %-22s %5s %9.4f %9s %9.5f' % ('', 'C=3.4318 fixed, free a', '', entry['C3.4318_fixed']['a'], '3.4318', entry['C3.4318_fixed']['rms']))
        P('  %-15s local dlnf/dlnrho at rho=%s' % ('', {k: round(v, 2) for k, v in ls.items()}))

    # ---- task 4: azimuthal Fourier about the core
    P('TASK 4: azimuthal Fourier about core (f = a0 + sum a_n cos n chi + b_n sin n chi), cos chi=(r-r_c)/rho')
    chi = (np.arange(512) + .5) * 2 * np.pi / 512
    S['fourier'] = {}
    for rho in (.5, 1., 1.5, 2.):
        fv = ev(rc + rho * np.cos(chi), zc + rho * np.sin(chi))
        a0 = fv.mean()
        row = dict(a0=a0)
        for n in (1, 2):
            an = 2 * np.mean(fv * np.cos(n * chi)); bn = 2 * np.mean(fv * np.sin(n * chi))
            row['a%d' % n] = an; row['b%d' % n] = bn; row['amp%d' % n] = np.hypot(an, bn); row['rel%d' % n] = np.hypot(an, bn) / a0
        S['fourier'][str(rho)] = row
        P('  rho=%.1f  a0=%.4f  n=1: a=%+.4f b=%+.4f |amp|=%.4f (rel %.3f)   n=2: a=%+.4f b=%+.4f |amp|=%.4f (rel %.3f)' %
          (rho, a0, row['a1'], row['b1'], row['amp1'], row['rel1'], row['a2'], row['b2'], row['amp2'], row['rel2']))

    # ---- task 5: thin-torus decomposition using chi-averaged profile about (R0,0)
    nchi = 720; chi5 = (np.arange(nchi) + .5) * 2 * np.pi / nchi
    def fbar(rho):
        rr_ = R0 + rho * np.cos(chi5); zz_ = rho * np.sin(chi5)
        v = ev(rr_, zz_); ok = rr_ > 0
        return v[ok].mean() if ok.any() else 0.
    rho_g = np.linspace(0, 12, 2401)   # 0.005
    fb = np.array([fbar(x) if x > 0 else fbar(1e-6) for x in rho_g])
    fbp = np.gradient(fb, rho_g)
    sfb = np.sin(fb); s4 = sfb ** 4
    m = (rho_g > 0) & (rho_g < R0)
    I4 = np.trapezoid(s4[m] * fbp[m] ** 2 / rho_g[m], rho_g[m])
    I2a = np.trapezoid(s4[m] * (fbp[m] ** 2 + sfb[m] ** 2 / rho_g[m] ** 2) * rho_g[m], rho_g[m])
    mfull = rho_g > 0
    I4_full = np.trapezoid(s4[mfull] * fbp[mfull] ** 2 / rho_g[mfull], rho_g[mfull])
    I2a_full = np.trapezoid(s4[mfull] * (fbp[mfull] ** 2 + sfb[mfull] ** 2 / rho_g[mfull] ** 2) * rho_g[mfull], rho_g[mfull])
    th = np.linspace(0, np.pi / 2, 20001)[:-1] + np.pi / 4 / 20000 * 0 ; th = np.linspace(0, np.pi / 2, 20001)
    rt = R0 * np.sin(th)
    fbt = np.interp(rt, rho_g, fb); dfb = np.interp(rt, rho_g, fbp); st = np.sin(fbt)
    # int g rho/sqrt(R0^2-rho^2) drho , rho=R0 sin th -> int g rho dth
    I4tor = np.trapezoid(st ** 4 * dfb ** 2 * rt, th); I2ator = np.trapezoid(st ** 6 * rt, th)
    n2 = (2 * np.pi) ** 2
    pr4 = R0 * I4 + I4tor; pr2 = R0 * I2a + I2ator
    t5 = dict(I4=I4, I2a=I2a, I4tor=I4tor, I2ator=I2ator, I4_to_rhomax12=I4_full, I2a_to_rhomax12=I2a_full,
              pred_J4_over_4pi2=pr4, pred_J2a_over_4pi2=pr2, actual_J4_over_4pi2=J4 / n2, actual_J2a_over_4pi2=J2a / n2,
              mismatch_J4=pr4 / (J4 / n2) - 1, mismatch_J2a=pr2 / (J2a / n2) - 1,
              pred_ratio=pr4 / pr2, actual_ratio=J4 / J2a, fbar_at_0=float(fb[0]), fbar_max=float(fb.max()))
    # extended (rho up to 12, rho>R0 circles truncated to r>0, with cutoff r>=r_[0]) exact 2D quadrature of the chi-averaged radial profile
    J4b = J2b = 0.
    for k in range(1, len(rho_g)):
        rho = rho_g[k]
        if rho < .01: continue
        rr_ = R0 + rho * np.cos(chi5); ok = rr_ >= r_[0]
        if not ok.any(): continue
        rr_ = rr_[ok]; dchi = 2 * np.pi / nchi
        fp2 = fbp[k] ** 2; s2k = np.sin(fb[k]) ** 2; s4k = s2k * s2k
        J4b += np.sum(rho * rr_ * s4k * fp2 * (1 / rho ** 2 + 1 / rr_ ** 2)) * dchi * (rho_g[1] - rho_g[0])
        J2b += np.sum(rho * rr_ * s4k * (fp2 + s2k * (1 / rho ** 2 + 1 / rr_ ** 2))) * dchi * (rho_g[1] - rho_g[0])
    t5['quad2D_fbar_J4_over_4pi2'] = J4b * 2 * np.pi / n2; t5['quad2D_fbar_J2a_over_4pi2'] = J2b * 2 * np.pi / n2
    t5['quad2D_fbar_ratio'] = J4b / J2b
    S['thin_torus'] = t5
    P('TASK 5: thin-torus integrals of chi-averaged profile about (R0,0), rho<R0')
    P('  fbar(0)=%.4f fbar_max=%.4f' % (fb[0], fb.max()))
    P('  I4=%.5f  I2a=%.5f  I4tor=%.5f  I2ator=%.5f   (I4,I2a to rho=12: %.5f, %.5f)' % (I4, I2a, I4tor, I2ator, I4_full, I2a_full))
    P('  R0*I4+I4tor = %.5f   vs J4/(2pi)^2 = %.5f   mismatch %+.2f%%' % (pr4, J4 / n2, 100 * t5['mismatch_J4']))
    P('  R0*I2a+I2ator = %.5f vs J2a/(2pi)^2 = %.5f  mismatch %+.2f%%' % (pr2, J2a / n2, 100 * t5['mismatch_J2a']))
    P('  predicted J4/J2a = %.6f  actual = %.6f' % (t5['pred_ratio'], J4 / J2a))
    P('  full 2D quadrature of fbar (rho to 12, r>=%.2f): J4/4pi2=%.5f J2a/4pi2=%.5f ratio %.6f' %
      (r_[0], t5['quad2D_fbar_J4_over_4pi2'], t5['quad2D_fbar_J2a_over_4pi2'], t5['quad2D_fbar_ratio']))
    res['sublattice'][nm] = S

with open(OUT, 'w') as fh:
    json.dump(res, fh, indent=1, default=float)
P('=' * 78); P('wrote', OUT)
