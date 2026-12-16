"""Stages B and C of notes/two_tube_curvature_test_plan.md: second variation of the energy about the axisymmetric base
state for deformations with m lobes around the axis, with the field direction free (not only the profile f).

Base (the 2D solver's field at gamma = 0):  n0 = (sin f cos Phi, sin f sin Phi, cos f),  Phi = chi + varphi,
f linear on the solver's P1 triangles, chi exact at the centroid (as in two_tube_swap_solver._densities).
Deformation, tangent to the sphere (regular at f = 0, pi):
    n = (n0 + u e_f + v e_P)/|n0 + u e_f + v e_P|,   e_f = d n0/d f,   e_P = (-sin Phi, cos Phi, 0),
    u = uc(r, z) cos(m varphi) + us(r, z) sin(m varphi),   v = vc cos(m varphi) + vs sin(m varphi),
uc, us, vc, vs nodal P1 fields. The frame components (u, v) are invariant under [rotation of space about z] x [rotation
of n about n3], so sectors decouple by m. To second order u coincides with a change of f, so the (m = 0, v = 0) block is the
2D solver's own Hessian (gate B2).
Energy: same densities, weights, feedback and measure as the solver (adopted functional: feedback on J2iso only):
    E = int w2a |dn|^2 + mu |dn|^2/(1 + beta |dn|^2) + lam w F^2,  w = 1 - n3^2,  w2a = w^2 (+ eps term).

Parity. The base is invariant under (z, varphi, n2) -> (-z, -varphi, -n2), which sends v -> -v. Sector '+':
uc even in z, us odd, vc odd, vs even; sector '-': the opposite. Odd components vanish on z = 0. For m >= 1 the two sectors
are rotations of each other by pi/(2m) (identical spectra): run '+' only. For m = 0 they are different:
    m = 0 '+': uc even (the solver's f-space) + vc odd (phase leaves chi + varphi);  core pin KEPT.
    m = 0 '-': uc odd (z-shift) + vc even (rotation of n about n3, twist along the tube);  pin released.
Axis row: u = v = 0 for m != 1; free for m = 1 (a sideways shift moves the axis value of n).
Mass: |dn|^2 = u^2 + v^2, node volume x (1 for m = 0, 1/2 for m >= 1): eigenvalues are stiffness per unit L2 norm of dn.

Known zero modes (gate B3; exact only in the continuum, except the n3-rotation at eps = 0):
    m = 0 '-': rotation about n3: vc = sin f;   z-shift: uc = f_z, vc = sin f chi_z.
    m = 1 '+': x-shift: uc = f_r, vc = sin f chi_r, vs = -sin f / r;
               tilt about x: us = z f_r - r f_z, vs = sin f (z chi_r - r chi_z), vc = z sin f / r.

usage: fn3d_cyl.py gates                         (B1, B2, B3)
       fn3d_cyl.py spec <m> <+|-> [k=8] [eps=0] [M=16 or 32 for m >= 4] [threads=2] [base=vphi_mu1.3820.npz]
"""
import json, math, os, sys, time
import numpy as np, torch
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, os.path.join(HERE, '..'))
import two_tube_swap_solver as S

COMP = ('uc', 'us', 'vc', 'vs')
_TRIS = [((0, 1, 3), lambda A, B, C, E, hr, hz: ((B - A) / hr, (E - B) / hz), (2 / 3, 1 / 3)),
         ((0, 3, 2), lambda A, B, C, E, hr, hz: ((E - C) / hr, (C - A) / hz), (1 / 3, 2 / 3)),
         ((0, 1, 2), lambda A, B, C, E, hr, hz: ((B - A) / hr, (C - A) / hz), (1 / 3, 1 / 3)),
         ((1, 3, 2), lambda A, B, C, E, hr, hz: ((E - C) / hr, (E - B) / hz), (2 / 3, 2 / 3))]   # = S.p1_pieces


def load_base(name='vphi_mu1.3820.npz', M=16):
    d = np.load(os.path.join(HERE, name)); N = d['f'].shape[0]
    G = S.Grid(N, R0=3.0, M=M, stretch=29.0, gamma_pins=True)
    f = G.apply_bc(torch.from_numpy(d['f']), torch.zeros(N, N))[0]
    return G, f, dict(mu=float(d['mu']), lam=float(d['lam']), beta=float(d['beta']))


def integrals(G, f, U, m, beta, eps=0.0):
    """J2a, J2iso_fb, J4 (and kern) for the deformed field; U = dict of nodal fields uc, us, vc, vs (missing = 0)."""
    cor = lambda a: (a[:-1, :-1], a[1:, :-1], a[:-1, 1:], a[1:, 1:])
    hr, hz = torch.meshgrid(G.hr, G.hz, indexing='ij'); r0, z0 = torch.meshgrid(G.r[:-1], G.z[:-1], indexing='ij')
    phi = G.Phi0; cm, sm = torch.cos(m * phi), torch.sin(m * phi)
    zero = torch.zeros_like(f); F = {k: cor(U.get(k, zero)) for k in COMP}; Fc = cor(f)
    tot = dict(J2a=0.0, J2iso_fb=0.0, J4=0.0, kern=0.0)
    for idx, grad, off in _TRIS:
        val = lambda Q: sum(Q[k] for k in idx) / 3
        rc, zc = r0 + off[0] * hr, z0 + off[1] * hz; vol = 2 * math.pi * 2 * rc * (hr * hz / 2) * 0.5
        fv = val(Fc)[..., None]; fr, fz = [a[..., None] for a in grad(*Fc, hr, hz)]
        D0 = (rc - G.R0) ** 2 + zc ** 2 + 1e-14
        Pr, Pz, Pp = (-zc / D0)[..., None], ((rc - G.R0) / D0)[..., None], (1 / rc)[..., None]     # grad Phi
        P = torch.atan2(zc, rc - G.R0)[..., None] + phi
        a = {k: (val(F[k])[..., None],) + tuple(x[..., None] for x in grad(*F[k], hr, hz)) for k in COMP}
        mix = lambda c, s, i: a[c][i] * cm + a[s][i] * sm
        u, ur, uz = (mix('uc', 'us', i) for i in range(3)); up = m * Pp * (-a['uc'][0] * sm + a['us'][0] * cm)
        v, vr, vz = (mix('vc', 'vs', i) for i in range(3)); vp = m * Pp * (-a['vc'][0] * sm + a['vs'][0] * cm)
        sf, cf, sP, cP = torch.sin(fv) + 0 * P, torch.cos(fv) + 0 * P, torch.sin(P), torch.cos(P)
        o = torch.zeros_like(P)
        n0 = torch.stack([sf * cP, sf * sP, cf]); ef = torch.stack([cf * cP, cf * sP, -sf])
        eP = torch.stack([-sP, cP, o]); er = torch.stack([cP, sP, o])
        Nv = n0 + u * ef + v * eP; nrm = torch.sqrt((Nv * Nv).sum(0)); n = Nv / nrm
        dn = []
        for fa, Pa, ua, va in ((fr, Pr, ur, vr), (fz, Pz, uz, vz), (0 * fr, Pp, up, vp)):
            dN = (ef * fa + sf * eP * Pa) + ua * ef + u * (-n0 * fa + cf * eP * Pa) + va * eP - v * er * Pa
            dn.append((dN - n * (n * dN).sum(0)) / nrm)
        kern = sum((x * x).sum(0) for x in dn)
        trip = lambda p, q: (n * torch.cross(p, q, dim=0)).sum(0)
        F2 = trip(dn[0], dn[1]) ** 2 + trip(dn[0], dn[2]) ** 2 + trip(dn[1], dn[2]) ** 2
        w = 1 - n[2] ** 2; w2a = w * w
        if eps:
            x3 = n[2]; P6 = (231 * x3 ** 6 - 315 * x3 ** 4 + 105 * x3 ** 2 - 5) / 16
            w2a = w2a + eps * (1 - (P6 + 21 / 8 * (torch.complex(n[0], n[1]) ** 5).real * x3))
        for k, dens in (('J2a', w2a * kern), ('J2iso_fb', kern / (1 + beta * kern)), ('J4', w * F2), ('kern', kern)):
            tot[k] = tot[k] + (dens.mean(-1) * vol).sum()
    return tot


def energy(G, f, U, m, par, eps=0.0):
    I = integrals(G, f, U, m, par['beta'], eps)
    return I['J2a'] + par['mu'] * I['J2iso_fb'] + par['lam'] * I['J4']


def sector(G, m, parity, pin=None):
    """free-node masks per component. parity '+': uc even, us odd, vc odd, vs even ('-' opposite); odd => 0 on z = 0."""
    N = G.N; even = {'uc': parity == '+', 'us': parity != '+', 'vc': parity != '+', 'vs': parity == '+'}
    pin = (m == 0 and parity == '+') if pin is None else pin
    out = {}
    for k in (COMP if m else ('uc', 'vc')):
        fr = torch.ones(N, N, dtype=torch.bool); fr[-1, :] = fr[:, -1] = False
        if m != 1:
            fr[0, :] = False
        if not even[k]:
            fr[:, 0] = False
        if pin:
            fr[G.iR0, 0] = False
        out[k] = fr
    return out


class Sector:
    def __init__(self, G, f, par, m, parity, eps=0.0, pin=None):
        self.G, self.f, self.par, self.m, self.eps = G, f, par, m, eps
        self.free = sector(G, m, parity, pin); self.keys = list(self.free)
        self.mass = S.node_volume(G) * (1.0 if m == 0 else 0.5)
        self.sizes = [int(self.free[k].sum()) for k in self.keys]; self.n = sum(self.sizes)
        self.sq = torch.cat([torch.sqrt(self.mass[self.free[k]]) for k in self.keys])

    def unpack(self, x):
        out, i = {}, 0
        for k, s in zip(self.keys, self.sizes):
            a = torch.zeros_like(self.f); a[self.free[k]] = x[i:i + s]; out[k] = a; i += s
        return out

    def pack(self, U):
        return torch.cat([U.get(k, torch.zeros_like(self.f))[self.free[k]] for k in self.keys])

    def grad_hvp(self, x):
        """gradient at zero deformation and H x, both in nodal (not mass-scaled) variables"""
        y = torch.zeros(self.n, requires_grad=True)
        g, = torch.autograd.grad(energy(self.G, self.f, self.unpack(y), self.m, self.par, self.eps), y, create_graph=True)
        return g.detach(), torch.autograd.grad((g * x).sum(), y)[0]

    def rayleigh(self, U):
        x = self.pack(U); g, Hx = self.grad_hvp(x)
        return float((x * Hx).sum() / (x * x * self.sq ** 2).sum()), float((g * x).sum() / torch.sqrt((x * x * self.sq ** 2).sum()))

    def spectrum(self, k=8, tol=1e-7, log=print):
        from scipy.sparse.linalg import LinearOperator, eigsh
        cnt, t0 = [0], time.time()

        def mv(y):
            cnt[0] += 1
            return (self.grad_hvp(torch.from_numpy(np.asarray(y, dtype=float).ravel()) / self.sq)[1] / self.sq).numpy()
        w, V = eigsh(LinearOperator((self.n, self.n), matvec=mv, dtype=float), k=k, which='SA', tol=tol, ncv=max(4 * k, 40),
                     maxiter=20000)
        log(f'{self.n} unknowns, {cnt[0]} H-products, {time.time() - t0:.0f} s')
        r, z = self.G.r.numpy(), self.G.z.numpy(); R, Z = np.meshgrid(r, z, indexing='ij'); rows = []
        near = np.hypot(R - r[self.G.iR0], Z) <= 2.5 * (r[self.G.iR0 + 1] - r[self.G.iR0])
        for i in np.argsort(w):
            Y = self.unpack(torch.from_numpy(V[:, i]))                       # mass-scaled amplitudes: sum of squares = 1
            p = sum((Y[c] ** 2).numpy() for c in self.keys); p = p / p.sum()
            share = {c: float((Y[c] ** 2).sum()) for c in self.keys}
            rows.append(dict(eig=float(w[i]), r_mean=float((p * R).sum()), z_mean=float((p * Z).sum()),
                             share_near_core=float(p[near].sum()), share_R_gt_20=float(p[np.hypot(R, Z) > 20].sum()),
                             share_axis_r_lt_0p5=float(p[R < 0.5].sum()), **{'share_' + c: share[c] for c in self.keys}))
            log('  ' + json.dumps({a: round(b, 6) for a, b in rows[-1].items()}))
        return w, V, rows


def zero_modes(G, f):
    """nodal fields of the continuum zero modes (finite-difference derivatives of f; approximate)"""
    r, z = G.r, G.z; R, Z = torch.meshgrid(r, z, indexing='ij'); F = f.numpy()
    fr = torch.from_numpy(np.gradient(F, r.numpy(), axis=0)); fz = torch.from_numpy(np.gradient(F, z.numpy(), axis=1)); fz[:, 0] = 0
    D = (R - G.R0) ** 2 + Z ** 2; D[G.iR0, 0] = 1.0
    cr, cz, sf = -Z / D, (R - G.R0) / D, torch.sin(f)
    Rs = R.clone(); Rs[0, :] = 1.0; sr = sf / Rs; sr[0, :] = fr[0, :]                # sin f / r -> f_r on the axis
    return {'n3_rotation (m 0 -)': (0, '-', dict(vc=sf)),
            'z_shift (m 0 -)': (0, '-', dict(uc=fz, vc=sf * cz)),
            'x_shift (m 1 +)': (1, '+', dict(uc=fr, vc=sf * cr, vs=-sr)),
            'x_tilt (m 1 +)': (1, '+', dict(us=Z * fr - R * fz, vs=sf * (Z * cr - R * cz), vc=Z * sr))}


def gates(log=print):
    G, f, par = load_base(); g0 = torch.zeros_like(f); kw = dict(eps=0.0, fb_aniso=False, mu=par['mu'], lam=par['lam'])
    E_s, I_s = S.energy(G, f, g0, par['beta'], **kw)
    I = integrals(G, f, {}, 0, par['beta'])
    log('B1 zero deformation vs solver: ' + ', '.join(f'{k} {float(I[k]):.9f} / {float(I_s[k]):.9f}' for k in ('J2a', 'J2iso_fb', 'J4'))
        + f'; E {float(energy(G, f, {}, 0, par)):.9f} / {float(E_s):.9f}')
    for eps in (0.5,):
        Ie = integrals(G, f, {}, 0, par['beta'], eps); Is = S.integrals(G, f, g0, par['beta'], eps=eps)
        log(f'B1 eps {eps}: J2a {float(Ie["J2a"]):.9f} / {float(Is["J2a"]):.9f}')
    # B2: gradient and H-product along uc (m = 0 '+', v = 0) against the solver's f-space
    sec = Sector(G, f, par, 0, '+'); ff, _ = G.masks(); free = ~ff
    Fq = f.clone().requires_grad_(True); gs, = torch.autograd.grad(S.energy(G, Fq, g0, par['beta'], **kw)[0], Fq, create_graph=True)
    torch.manual_seed(1); R, Z = torch.meshgrid(G.r, G.z, indexing='ij')
    v = torch.randn_like(f) * free * torch.exp(-((R - 3) ** 2 + Z ** 2) / 16)
    Hs = torch.autograd.grad((gs * v).sum(), Fq)[0]
    g, Hx = sec.grad_hvp(sec.pack(dict(uc=v))); Ug, UH = sec.unpack(g), sec.unpack(Hx)
    log(f'B2 gradient: |g_uc - g_f|/|g_f| = {float((Ug["uc"] - gs.detach())[free].norm() / gs.detach()[free].norm()):.3e}; '
        f'H-product: |H_uc v - H_f v|/|H_f v| = {float((UH["uc"] - Hs)[free].norm() / Hs[free].norm()):.3e}; '
        f'|g_vc|_M = {float(torch.sqrt((Ug["vc"] ** 2 / sec.mass)[sec.free["vc"]].sum())):.3e} (phase force on the base state)')
    # B3: Rayleigh quotients of the continuum zero modes
    for name, (m, parity, U) in zero_modes(G, f).items():
        sec = Sector(G, f, par, m, parity, pin=False); U = {k: a * sec.free[k] for k, a in U.items()}
        rq, gx = sec.rayleigh(U)
        log(f'B3 {name}: Rayleigh quotient {rq:+.3e}   (g.x/|x| = {gx:+.3e})')


if __name__ == '__main__':
    mode = sys.argv[1] if len(sys.argv) > 1 else 'gates'
    if mode == 'gates':
        torch.set_num_threads(2); gates(lambda s: print(s, flush=True))
    else:
        m, parity = int(sys.argv[2]), sys.argv[3]; k = int(sys.argv[4]) if len(sys.argv) > 4 else 8
        eps = float(sys.argv[5]) if len(sys.argv) > 5 else 0.0
        M = int(sys.argv[6]) if len(sys.argv) > 6 else (16 if m < 4 else 32)
        torch.set_num_threads(int(sys.argv[7]) if len(sys.argv) > 7 else 2)
        base = sys.argv[8] if len(sys.argv) > 8 else 'vphi_mu1.3820.npz'
        G, f, par = load_base(base, M); sec = Sector(G, f, par, m, parity, eps)
        tag = f'spec_m{m}{"p" if parity == "+" else "n"}' + (f'_eps{eps:g}' if eps else '') + ('' if base.startswith('vphi_mu') else '_' + base[:-4])
        lf = open(os.path.join(HERE, tag + '.log'), 'a'); log = lambda s: (lf.write(s + '\n'), lf.flush())
        log(f'sector m = {m} parity {parity} eps {eps} M {M} base {base} keys {sec.keys} pin kept {m == 0 and parity == "+"}')
        w, V, rows = sec.spectrum(k, log=log)
        json.dump(dict(m=m, parity=parity, eps=eps, M=M, base=base, par=par, rows=rows), open(os.path.join(HERE, tag + '.json'), 'w'), indent=1)
        np.savez(os.path.join(HERE, tag + '.npz'), w=w, V=V, r=G.r.numpy(), z=G.z.numpy(), sizes=sec.sizes, keys=sec.keys)
        log('DONE'); print('DONE', tag)
