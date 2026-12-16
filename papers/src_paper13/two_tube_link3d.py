#!/usr/bin/env python3.11
"""
two_tube_link3d.py -- 3D Cartesian evaluator/relaxer for two-tube fields with the ADOPTED functional
(notes/two_tube_swap_solver.md (k)-(p); plan notes/two_tube_relaxation_plan.md, 2026-11-17 revision).

    E = J2a + mu J2iso_fb + lam J4,   w = 1 - n3^2,   g2 = sum_i |d_i n|^2
    J2a = int w^2 g2,   J2iso_fb = int g2/(1 + beta g2),   J4 = int w sum_{i<j} [n.(d_i n x d_j n)]^2
mu = 3 - phi; (lam, beta) = the 2D balanced V = phi state (vphi_mu1.3820.npz: lam 21.750, beta/lam 0.024217).
Differences from two_tube_relax.py (Oct 2026): J4 carries the second-tube weight w (proof layer 10, J4_second_tube_factor;
Paper I's J4); lam and beta are the adopted balanced values, not phi^6 and 0.452. The ring size is NOT pinned in 3D: with
fixed (lam, beta) the knot finds its own size.
Derrick (dilation) residual, as the 2D solver: D = (J2a + mu Jvir - lam J4)/(lam J4), Jvir = int g2 (1+3 beta g2)/(1+beta g2)^2.

Subcommands:
  gate [N] [L]   G1: embed the 2D balanced field (Phi = chi + varphi) on the cube; compare E and terms with the 2D solver.
                 G2: autograd gradient vs central finite difference along a random tangent direction.
                 T1: helicity Hopf charge of the embedded field (test 1: picture 1's Q) and of the (+1,-1) link.
Forward (link) differences (Hietarinta-Salo), energy density at cell (i,j,k) from the corner node, cells 0..N-2.
"""
import os, sys, json, math, time
import numpy as np
import torch
from scipy.interpolate import RegularGridInterpolator as RGI

torch.set_default_dtype(torch.float64)
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
sys.path.insert(0, os.path.join(HERE, '..', 'src_paper1'))
import two_tube_moments as tm
import two_tube_relax as TR

PHI = (1 + 5 ** 0.5) / 2
MU = 3 - PHI
LAM_P1 = PHI ** 6
BETA_P4_0 = 0.696727   # unweighted J4 (p4=0) V ~ phi point at lam = phi^6 (note (nn))
BASE = os.path.join(HERE, '..', 'src_paper1', 'two_tube_swap_dev', 'vphi_mu1.3820.npz')
_b = np.load(BASE)
LAM, BETA = float(_b['lam']), float(_b['beta'])


def grid(L, N):
    h = 2 * L / N
    return (np.arange(N) + 0.5) * h - L, h


def energy(n, h, lam=LAM, beta=BETA, mu=MU):
    c = n[:, :-1, :-1, :-1]
    d = [(n[:, 1:, :-1, :-1] - c) / h, (n[:, :-1, 1:, :-1] - c) / h, (n[:, :-1, :-1, 1:] - c) / h]
    g2 = sum((di ** 2).sum(0) for di in d)
    w = 1 - c[2] ** 2
    F2 = sum(((c * torch.cross(d[i], d[j], dim=0)).sum(0)) ** 2 for i, j in ((0, 1), (0, 2), (1, 2)))
    dV = h ** 3
    J2a = (w * w * g2).sum() * dV
    J2iso = (g2 / (1 + beta * g2)).sum() * dV
    J4 = (w * F2).sum() * dV
    Jvir = (g2 * (1 + 3 * beta * g2) / (1 + beta * g2) ** 2).sum() * dV
    E = J2a + mu * J2iso + lam * J4
    p = dict(E=E, J2a=J2a, J2iso_fb=J2iso, J4=J4, Jvir=Jvir)
    p = {k: float(v) for k, v in p.items()}
    p['V'] = p['J2iso_fb'] / p['J2a']
    p['D'] = (p['J2a'] + mu * p['Jvir'] - lam * p['J4']) / (lam * p['J4'])
    return E, p


def energy_grad_core_node(n, h0, h1, h2, lam, beta, mu):
    """NODE-WEIGHT version (w at the anchor node), kept for reference: has the pole-flip loophole of note (ii).
    Hand-coded E and dE/dn. h = scalar (uniform grid) or a tuple (h0, h1, h2) of cell widths shaped (N-1,1,1), (1,N-1,1),
    (1,1,N-1) (stretched grid; cell volume h0 h1 h2). Returns E (float), parts, grad (like n).
    e = w^2 g2 + mu g2/(1+beta g2) + lam w S,  S = F01^2 + F02^2 + F12^2,  F_ij = c.(d_i x d_j),  w = 1 - c3^2.
    de/dd_i = 2 [w^2 + mu/(1+beta g2)^2] d_i + lam w dS/dd_i, with dF_ij/dd_i = d_j x c, dF_ij/dd_j = c x d_i;
    de/dc = lam w sum 2 F_ij (d_i x d_j) + e3 (-2 c3)(2 w g2 + lam S).  Chain rule: d_i = (n_{c+e_i} - n_c)/h_i."""
    cr = torch.linalg.cross
    dV = h0 * h1 * h2
    c = n[:, :-1, :-1, :-1]
    d = [(n[:, 1:, :-1, :-1] - c) / h0, (n[:, :-1, 1:, :-1] - c) / h1, (n[:, :-1, :-1, 1:] - c) / h2]
    g2 = (d[0] * d[0]).sum(0) + (d[1] * d[1]).sum(0) + (d[2] * d[2]).sum(0)
    w = 1 - c[2] * c[2]
    x01, x02, x12 = cr(d[0], d[1], dim=0), cr(d[0], d[2], dim=0), cr(d[1], d[2], dim=0)
    F01, F02, F12 = (c * x01).sum(0), (c * x02).sum(0), (c * x12).sum(0)
    S = F01 * F01 + F02 * F02 + F12 * F12
    den = 1 + beta * g2
    J2a = (w * w * g2 * dV).sum()
    J2iso = (g2 / den * dV).sum()
    J4 = (w * S * dV).sum()
    Jvir = (g2 * (1 + 3 * beta * g2) / den ** 2 * dV).sum()
    a2 = 2 * (w * w + mu / den ** 2) * dV
    lw2 = 2 * lam * w * dV
    cx0, cx1, cx2 = cr(c, d[0], dim=0), cr(c, d[1], dim=0), cr(c, d[2], dim=0)
    gd0 = (a2 * d[0] + lw2 * (-F01 * cx1 - F02 * cx2)) / h0              # d1 x c = -c x d1; already / h_i
    gd1 = (a2 * d[1] + lw2 * (F01 * cx0 - F12 * cx2)) / h1
    gd2 = (a2 * d[2] + lw2 * (F02 * cx0 + F12 * cx1)) / h2
    gc = lw2 * (F01 * x01 + F02 * x02 + F12 * x12)
    gc[2] = gc[2] - 2 * c[2] * (2 * w * g2 + lam * S) * dV
    gc = gc - (gd0 + gd1 + gd2)
    G = torch.zeros_like(n)
    G[:, :-1, :-1, :-1] += gc
    G[:, 1:, :-1, :-1] += gd0
    G[:, :-1, 1:, :-1] += gd1
    G[:, :-1, :-1, 1:] += gd2
    return torch.stack([J2a, J2iso, J4, Jvir]), G


def energy_grad_core(n, h0, h1, h2, lam, beta, mu):
    """LINK-WEIGHT discretisation (2026-11-26, note (ii)/(jj)): the weight is evaluated per link, w_i = 1 - c3 n_i3 with
    n_i = n_{c+e_i}, so a one-cell flip between n = -e3 and +e3 has w = 2 (node weight: 0, a lattice loophole). For smooth
    fields w_i = 1 - n3^2 + O(h): same continuum functional.
    e = sum_i w_i^2 |d_i|^2 + mu g2/(1+beta g2) + lam sum_{i<j} w_ij F_ij^2,  w_ij = (w_i + w_j)/2,  F_ij = c.(d_i x d_j).
    Derivatives (dV omitted): A_i = de/dd_i|_w = 2 (w_i^2 + mu/den^2) d_i + lam sum_j w_ij dF_ij^2/dd_i
    (dF_ij/dd_i = d_j x c, dF_ij/dd_j = c x d_i); q_i = de/dw_i = 2 w_i |d_i|^2 + (lam/2) sum_{j != i} F_ij^2;
    dw_i/dc = -n_i3 e3, dw_i/dn_i = -c3 e3. grad_c = -sum_i A_i/h_i + lam sum w_ij 2 F_ij (d_i x d_j) - e3 sum_i q_i n_i3;
    grad_{n_i} = A_i/h_i - e3 q_i c3. Jvir unchanged (w_i does not scale under x -> s x)."""
    cr = torch.linalg.cross
    dV = h0 * h1 * h2
    c = n[:, :-1, :-1, :-1]
    nb = [n[:, 1:, :-1, :-1], n[:, :-1, 1:, :-1], n[:, :-1, :-1, 1:]]
    d = [(nb[0] - c) / h0, (nb[1] - c) / h1, (nb[2] - c) / h2]
    s0, s1, s2 = (d[0] * d[0]).sum(0), (d[1] * d[1]).sum(0), (d[2] * d[2]).sum(0)
    g2 = s0 + s1 + s2
    w0, w1, w2 = 1 - c[2] * nb[0][2], 1 - c[2] * nb[1][2], 1 - c[2] * nb[2][2]
    w01, w02, w12 = 0.5 * (w0 + w1), 0.5 * (w0 + w2), 0.5 * (w1 + w2)
    x01, x02, x12 = cr(d[0], d[1], dim=0), cr(d[0], d[2], dim=0), cr(d[1], d[2], dim=0)
    F01, F02, F12 = (c * x01).sum(0), (c * x02).sum(0), (c * x12).sum(0)
    den = 1 + beta * g2
    J2a = ((w0 * w0 * s0 + w1 * w1 * s1 + w2 * w2 * s2) * dV).sum(dtype=torch.float64)
    J2iso = (g2 / den * dV).sum(dtype=torch.float64)
    J4 = ((w01 * F01 * F01 + w02 * F02 * F02 + w12 * F12 * F12) * dV).sum(dtype=torch.float64)
    Jvir = (g2 * (1 + 3 * beta * g2) / den ** 2 * dV).sum(dtype=torch.float64)
    m2 = mu / den ** 2
    l01, l02, l12 = 2 * lam * w01 * dV, 2 * lam * w02 * dV, 2 * lam * w12 * dV
    cx0, cx1, cx2 = cr(c, d[0], dim=0), cr(c, d[1], dim=0), cr(c, d[2], dim=0)
    gd0 = (2 * (w0 * w0 + m2) * dV * d[0] - l01 * F01 * cx1 - l02 * F02 * cx2) / h0
    gd1 = (2 * (w1 * w1 + m2) * dV * d[1] + l01 * F01 * cx0 - l12 * F12 * cx2) / h1
    gd2 = (2 * (w2 * w2 + m2) * dV * d[2] + l02 * F02 * cx0 + l12 * F12 * cx1) / h2
    q0 = (2 * w0 * s0 + 0.5 * lam * (F01 * F01 + F02 * F02)) * dV
    q1 = (2 * w1 * s1 + 0.5 * lam * (F01 * F01 + F12 * F12)) * dV
    q2 = (2 * w2 * s2 + 0.5 * lam * (F02 * F02 + F12 * F12)) * dV
    gc = l01 * F01 * x01 + l02 * F02 * x02 + l12 * F12 * x12 - (gd0 + gd1 + gd2)
    gc[2] = gc[2] - (q0 * nb[0][2] + q1 * nb[1][2] + q2 * nb[2][2])
    gd0[2] = gd0[2] - q0 * c[2]
    gd1[2] = gd1[2] - q1 * c[2]
    gd2[2] = gd2[2] - q2 * c[2]
    G = torch.zeros_like(n)
    G[:, :-1, :-1, :-1] += gc
    G[:, 1:, :-1, :-1] += gd0
    G[:, :-1, 1:, :-1] += gd1
    G[:, :-1, :-1, 1:] += gd2
    return torch.stack([J2a, J2iso, J4, Jvir]), G


def energy_grad_core_p4_0(n, h0, h1, h2, lam, beta, mu):
    """UNWEIGHTED J4 = int F^2 + MIDPOINT LINK-WEIGHT w_i = 1 - ((c3 + n_i3)/2)^2 in J2a (2026-12-01, note (nn)/(pp)).
    - Unweighted J4 = sum (F01^2 + F02^2 + F12^2) dV restores hard Skyrme core stiffness at n3 = -1 (closing the same-pole
      core-saturation breakdown of weighted w*J4).
    - Midpoint link weight w_i = 1 - m_i^2 in [0, 1] (m_i = 0.5*(c3 + n_i3)) closes opposite-pole flips (w_i = 1) without
      overshooting to 2 or introducing the +h^2/4 (n3')^2 upward bias on J2a.
    - Integrals reduced in float64 to eliminate fp32 summation noise against REJ = 1e-5."""
    cr = torch.linalg.cross
    dV = h0 * h1 * h2
    c = n[:, :-1, :-1, :-1]
    nb = [n[:, 1:, :-1, :-1], n[:, :-1, 1:, :-1], n[:, :-1, :-1, 1:]]
    d = [(nb[0] - c) / h0, (nb[1] - c) / h1, (nb[2] - c) / h2]
    s0, s1, s2 = (d[0] * d[0]).sum(0), (d[1] * d[1]).sum(0), (d[2] * d[2]).sum(0)
    g2 = s0 + s1 + s2
    m0, m1, m2_ = 0.5 * (c[2] + nb[0][2]), 0.5 * (c[2] + nb[1][2]), 0.5 * (c[2] + nb[2][2])
    w0, w1, w2 = 1.0 - m0 * m0, 1.0 - m1 * m1, 1.0 - m2_ * m2_
    x01, x02, x12 = cr(d[0], d[1], dim=0), cr(d[0], d[2], dim=0), cr(d[1], d[2], dim=0)
    F01, F02, F12 = (c * x01).sum(0), (c * x02).sum(0), (c * x12).sum(0)
    den = 1.0 + beta * g2
    J2a = ((w0 * w0 * s0 + w1 * w1 * s1 + w2 * w2 * s2) * dV).sum(dtype=torch.float64)
    J2iso = (g2 / den * dV).sum(dtype=torch.float64)
    J4 = ((F01 * F01 + F02 * F02 + F12 * F12) * dV).sum(dtype=torch.float64)
    Jvir = (g2 * (1.0 + 3.0 * beta * g2) / (den * den) * dV).sum(dtype=torch.float64)
    mu_d = mu / (den * den)
    l2 = 2.0 * lam * dV
    cx0, cx1, cx2 = cr(c, d[0], dim=0), cr(c, d[1], dim=0), cr(c, d[2], dim=0)
    gd0 = (2.0 * (w0 * w0 + mu_d) * dV * d[0] + l2 * (-F01 * cx1 - F02 * cx2)) / h0
    gd1 = (2.0 * (w1 * w1 + mu_d) * dV * d[1] + l2 * (F01 * cx0 - F12 * cx2)) / h1
    gd2 = (2.0 * (w2 * w2 + mu_d) * dV * d[2] + l2 * (F02 * cx0 + F12 * cx1)) / h2
    q0 = 2.0 * w0 * s0 * dV * m0
    q1 = 2.0 * w1 * s1 * dV * m1
    q2 = 2.0 * w2 * s2 * dV * m2_
    gc = l2 * (F01 * x01 + F02 * x02 + F12 * x12) - (gd0 + gd1 + gd2)
    gc[2] = gc[2] - (q0 + q1 + q2)
    gd0[2] = gd0[2] - q0
    gd1[2] = gd1[2] - q1
    gd2[2] = gd2[2] - q2
    G = torch.zeros_like(n)
    G[:, :-1, :-1, :-1] += gc
    G[:, 1:, :-1, :-1] += gd0
    G[:, :-1, 1:, :-1] += gd1
    G[:, :-1, :-1, 1:] += gd2
    return torch.stack([J2a, J2iso, J4, Jvir]), G


def _get_core(p4=1):
    return energy_grad_core_p4_0 if int(p4) == 0 else energy_grad_core


def energy_grad(n, h, lam=LAM, beta=BETA, mu=MU, core=None, p4=1):
    """wrapper: E (float), parts, grad. core = compiled core (tensor-only, no graph breaks) or None (eager)."""
    if not isinstance(h, tuple):
        h = (h, h, h)
    J, G = (core or _get_core(p4))(n.contiguous(), h[0], h[1], h[2], lam, beta, mu)
    J2a, J2iso, J4, Jvir = (float(v) for v in J)
    E = J2a + mu * J2iso + lam * J4
    p = dict(E=E, J2a=J2a, J2iso_fb=J2iso, J4=J4, Jvir=Jvir, V=J2iso / J2a, D=(J2a + mu * Jvir - lam * J4) / (lam * J4))
    return E, p, G


class SGrid:
    """symmetric stretched grid, same map on each axis: x = A tan(pi s / 2), s_i = (2i + 1 - N)/N (i = 0..N-1), so
    spacing ~ A pi / N near the origin, growing outward; the last node is at ~ 2 A N / pi ('infinity'). A from the central
    spacing h0: A = h0 N / pi. Symmetric about 0 (required by the 8-corner mirror average)."""
    def __init__(self, N, h0=0.15, dtype=torch.float32):
        self.N, self.h0 = N, h0
        s = (2 * np.arange(N) + 1 - N) / N
        self.A = h0 * N / np.pi
        self.x = self.A * np.tan(np.pi * s / 2)
        assert np.allclose(self.x, -self.x[::-1])
        hc = np.diff(self.x)
        self.hc = hc
        self.xc = 0.5 * (self.x[1:] + self.x[:-1])
        t = lambda a: torch.tensor(a, dtype=dtype)
        self.H = (t(hc)[:, None, None], t(hc)[None, :, None], t(hc)[None, None, :])
        dual = np.zeros(N); dual[:-1] += hc / 2; dual[1:] += hc / 2       # node (dual-cell) widths
        self.mass = t(dual)[:, None, None] * t(dual)[None, :, None] * t(dual)[None, None, :]

    def to(self, dtype):
        g = SGrid.__new__(SGrid); g.__dict__.update(self.__dict__)
        g.H = tuple(a.to(dtype) for a in self.H); g.mass = self.mass.to(dtype)
        return g


REJ = 1e-5   # reject a step that raises E by more than this fraction (was 0.2: let the 2026-11-17 gate blow up at step 275)
FLIPS = [(), (1,), (2,), (3,), (1, 2), (1, 3), (2, 3), (1, 2, 3)]


def energy_grad_avg(n, h, eg=None, lam=LAM, beta=BETA, mu=MU, p4=1):
    """8-corner average: the forward-difference density anchored at each of the 8 corners of every cell (implemented as
    the energy of the spatially mirrored field; the density is mirror-invariant). Removes the one-corner lattice cheat
    (2026-11-17 gate: forward-corner J4 12.7 vs opposite-corner 401 on the escaped field)."""
    Et, Gt, pt = 0.0, torch.zeros_like(n), None
    for fl in FLIPS:
        m = torch.flip(n, fl) if fl else n
        E, p, G = energy_grad(m, h, lam, beta, mu, core=eg, p4=p4)
        Et += E / 8
        Gt += (torch.flip(G, fl) if fl else G) / 8
        pt = {k: v / 8 for k, v in p.items()} if pt is None else {k: pt[k] + p[k] / 8 for k in p}
    pt['V'] = pt['J2iso_fb'] / pt['J2a']
    pt['D'] = (pt['J2a'] + mu * pt['Jvir'] - lam * pt['J4']) / (lam * pt['J4'])
    return Et, pt, Gt


def embed_2d(L, N, path=BASE, R0=3.0):
    """axisymmetric 2D field on the cube: n = (sin f cos Phi, sin f sin Phi, cos f), Phi = chi + varphi."""
    d = np.load(path)
    I = RGI((d['r'], d['z']), d['f'], bounds_error=False, fill_value=0.0)
    ax, h = grid(L, N)
    X, Y, Z = np.meshgrid(ax, ax, ax, indexing='ij')
    r = np.hypot(X, Y)
    f = I(np.stack([r.ravel(), np.abs(Z).ravel()], 1)).reshape(r.shape)
    Phi = np.arctan2(Z, r - R0) + np.arctan2(Y, X)
    return np.stack([np.sin(f) * np.cos(Phi), np.sin(f) * np.sin(Phi), np.cos(f)]), h


def link_field(L, N, w1=1, w2=-1):
    ax, h = grid(L, N)
    X, Y, Z = np.meshgrid(ax, ax, ax, indexing='ij')
    return tm.build_two_tube(X, Y, Z, w1, w2, (1, 2)), h


def energy_2d():
    import two_tube_swap_solver as S
    d = np.load(BASE)
    N = d['f'].shape[0]
    G = S.Grid(N, R0=3.0, M=16, stretch=29.0, gamma_pins=True)
    f = G.apply_bc(torch.from_numpy(d['f']), torch.zeros(N, N))[0]
    E, I = S.energy(G, f, 0 * f, BETA, mu=MU, lam=LAM, eps=0.0, bound=0.0)
    return dict(E=float(E), J2a=float(I['J2a']), J2iso_fb=float(I['J2iso_fb']), J4=float(I['J4']))


def gate(N=128, L=12.0):
    out = {}
    e2 = energy_2d()
    print('2D solver (128^2, compactified to R ~ 3700):', {k: round(v, 4) for k, v in e2.items()}, flush=True)
    for NN in (N // 2, N, int(N * 1.5)):
        n_np, h = embed_2d(L, NN)
        _, p = energy(torch.from_numpy(n_np), h)
        rel = {k: p[k] / e2[k] - 1 for k in ('E', 'J2a', 'J2iso_fb', 'J4')}
        print(f'G1 N={NN} L={L} h={h:.4f}: ' + '  '.join(f'{k} {p[k]:.3f} ({rel[k]:+.2%})' for k in rel)
              + f'  V {p["V"]:.4f}  D {p["D"]:+.4f}', flush=True)
        out[f'G1_N{NN}'] = dict(h=h, **p, rel=rel)
    # G2 gradient check on the N field
    n_np, h = embed_2d(L, N)
    n = torch.from_numpy(n_np).requires_grad_(True)
    E, _ = energy(n, h)
    g, = torch.autograd.grad(E, n)
    torch.manual_seed(0)
    v = TR.project(torch.randn_like(n), n.detach())
    for eps in (1e-4, 1e-5):
        Ep = energy(TR.renorm(n.detach() + eps * v), h)[0]
        Em = energy(TR.renorm(n.detach() - eps * v), h)[0]
        fd = float(Ep - Em) / (2 * eps)
        an = float((g * v).sum())
        print(f'G2 eps {eps:g}: FD {fd:.8e}  autograd {an:.8e}  rel {abs(fd - an) / abs(an):.2e}', flush=True)
        out[f'G2_eps{eps:g}'] = abs(fd - an) / abs(an)
    # T1: Hopf charge (helicity) of picture 1 and of the (+1,-1) link
    for lab, fn in (('picture1_embedded_2D', lambda: embed_2d(L, N)), ('link_+1-1', lambda: link_field(7.0, N))):
        t0 = time.time()
        n_np, hh = fn()
        LL = hh * N / 2
        Q = TR.helicity_Q(n_np, LL, N)
        print(f'T1 {lab}: Q = {Q:+.4f}  ({time.time() - t0:.0f}s)', flush=True)
        out[f'T1_{lab}'] = Q
    json.dump(out, open(os.path.join(HERE, 'data', 'two_tube_link3d_gate.json'), 'w'), indent=1)


def shape_diag(n, L):
    """topology + shape monitors (numpy, float64). e = energy-like weight g2 (cell density); inner tube = n3 < 0."""
    from scipy import ndimage
    N = n.shape[1]
    ax, h = grid(L, N)
    nn = n.astype(np.float64)
    Q = TR.helicity_Q(nn, L, N)
    c = nn[:, :-1, :-1, :-1]
    d = [nn[:, 1:, :-1, :-1] - c, nn[:, :-1, 1:, :-1] - c, nn[:, :-1, :-1, 1:] - c]
    wgt = sum((di ** 2).sum(0) for di in d) / h ** 2
    axc = ax[:-1] + h / 2
    X, Y, Z = np.meshgrid(axc, axc, axc, indexing='ij')
    W = wgt.sum()
    cen = [float((X * wgt).sum() / W), float((Y * wgt).sum() / W), float((Z * wgt).sum() / W)]
    Xc, Yc, Zc = X - cen[0], Y - cen[1], Z - cen[2]
    Ixx, Iyy, Izz = (Xc * Xc * wgt).sum() / W, (Yc * Yc * wgt).sum() / W, (Zc * Zc * wgt).sum() / W
    Ixy, Ixz, Iyz = (Xc * Yc * wgt).sum() / W, (Xc * Zc * wgt).sum() / W, (Yc * Zc * wgt).sum() / W
    lab, ninner = ndimage.label(c[2] < 0)
    labc, ncore = ndimage.label(c[2] < -0.9)
    core = c[2] < -0.9
    rcore = np.hypot(Xc, Yc)[core]
    return dict(Q=float(Q), centroid=cen, ellip_xy=float(np.hypot(Ixx - Iyy, 2 * Ixy) / (Ixx + Iyy)),
                tilt=float(np.hypot(Ixz, Iyz) / (Ixx + Iyy)), aspect_z=float(2 * Izz / (Ixx + Iyy)),
                n_inner=int(ninner), n_core=int(ncore), min_n3=float(c[2].min()),
                core_R=float(rcore.mean()) if rcore.size else None, core_R_spread=float(rcore.std()) if rcore.size else None,
                inner_vol=float((c[2] < 0).sum() * h ** 3))


def relax(N=128, L=20.0, steps=300, tag='embed2d', start=None, log_every=25, q_every=100, save_every=250, dtfac=0.15,
          compiled=True):
    """arrested Newton flow (velocity Verlet; v = 0 when E rises; step rejected + dt halved on a blow-up), unit-norm projected.
    Box faces frozen at the start field. Q guard: |Q - Q0| > 0.15 -> INVALID (numerical escape, not physics)."""
    ax, h = grid(L, N)
    if start is None:
        n0, _ = embed_2d(L, N)
    else:
        n0 = np.load(start)['n']
    n = torch.from_numpy(n0).float()
    fm = TR.frozen_mask(N)
    fmf = fm[None].expand(3, N, N, N)
    fz = n.clone()
    _c = torch.compile(energy_grad_core, dynamic=False) if compiled else None
    eg = lambda x, hh: energy_grad_avg(x, hh, _c)
    m = h ** 3
    dt = dtfac * h
    dt_max = dt
    E, p, G = eg(n, h)
    a = -TR.project(G, n).masked_fill(fmf, 0) / m
    v = torch.zeros_like(n)
    base = os.path.join(HERE, 'data', f'link3d_{tag}_N{N}_L{L:g}')
    logf = open(base + '.log', 'a')
    say = lambda s: (logf.write(s + '\n'), logf.flush(), print(s, flush=True))
    d0 = shape_diag(n.numpy(), L)
    Q0 = d0['Q']
    say(f'# {tag} N={N} L={L} h={h:.4f} lam={LAM:.4f} beta={BETA:.5f} mu={MU:.5f} dt={dt:.4f} start={start}')
    say(json.dumps(dict(step=0, **{k: p[k] for k in ('E', 'V', 'D', 'J2a', 'J2iso_fb', 'J4')}, **d0)))
    t0, nrej, Eprev, invalid = time.time(), 0, E, False
    for step in range(1, steps + 1):
        while True:
            x = TR.renorm(n + dt * v + 0.5 * dt * dt * a)
            x = torch.where(fmf, fz, x)
            E1, p1, G1 = eg(x, h)
            if (not math.isfinite(E1)) or E1 > Eprev * (1 + REJ):
                v = torch.zeros_like(v); dt *= 0.5; nrej += 1
                if dt < 1e-6 * h:
                    break
                continue
            break
        a1 = -TR.project(G1, x).masked_fill(fmf, 0) / m
        v = TR.project(v + 0.5 * dt * (a + a1), x)
        if E1 > Eprev:
            v = torch.zeros_like(v)
        n, a, E, p = x, a1, E1, p1
        dt = min(dt * 1.01, dt_max)
        Eprev = E
        if step % log_every == 0 or step == steps:
            gn = float(a.norm() * math.sqrt(m))
            row = dict(step=step, t=round(time.time() - t0, 1), dt=dt, nrej=nrej, gradM=gn,
                       **{k: p[k] for k in ('E', 'V', 'D', 'J2a', 'J2iso_fb', 'J4')})
            if step % q_every == 0 or step == steps:
                row.update(shape_diag(n.numpy(), L))
                if abs(row['Q'] - Q0) > 0.15:
                    row['INVALID'] = invalid = True
            say(json.dumps(row))
        if step % save_every == 0 or step == steps or invalid:
            np.savez(base + '.npz', n=n.numpy(), step=step, L=L, N=N)
        if invalid:
            say('*** |Q - Q0| > 0.15: INVALID (numerical escape) -- stopped ***')
            break
    say(f'# done steps={step} wall={time.time() - t0:.0f}s')


# ------------------------------------------------------------------ stretched-grid tools (2026-11-17)
def embed_axes(x, path=BASE, R0=3.0):
    """2D balanced field on the tensor grid x (1D node coordinates, same on each axis)."""
    d = np.load(path)
    I = RGI((d['r'], d['z']), d['f'], bounds_error=False, fill_value=0.0)
    X, Y, Z = np.meshgrid(x, x, x, indexing='ij')
    r = np.hypot(X, Y)
    f = I(np.stack([r.ravel(), np.abs(Z).ravel()], 1)).reshape(r.shape)
    Phi = np.arctan2(Z, r - R0) + np.arctan2(Y, X)
    return np.stack([np.sin(f) * np.cos(Phi), np.sin(f) * np.sin(Phi), np.cos(f)])


def embed_axi_s2(x, path):
    """Embed a 2D equivariant m(r, z) in S^2 field (from two_tube_axi_s2.py) onto 3D tensor grid x:
    n(x, y, z) = R_3(m_a varphi) (m1(r, |z|), sign(z) m2(r, |z|), m3(r, |z|))."""
    d = np.load(path)
    info = json.loads(str(d['info']))
    m_a = int(info['m_a'])
    r_ax, z_ax, m_arr = d['r'], d['z'], d['m']
    X, Y, Z = np.meshgrid(x, x, x, indexing='ij')
    r = np.hypot(X, Y)
    az = np.abs(Z)
    pts = np.stack([np.clip(r.ravel(), r_ax[0], r_ax[-1]), np.clip(az.ravel(), z_ax[0], z_ax[-1])], 1)
    m1 = RGI((r_ax, z_ax), m_arr[0], bounds_error=False, fill_value=0.0)(pts).reshape(r.shape)
    m2 = RGI((r_ax, z_ax), m_arr[1], bounds_error=False, fill_value=0.0)(pts).reshape(r.shape) * np.where(Z >= 0, 1.0, -1.0)
    m3 = RGI((r_ax, z_ax), m_arr[2], bounds_error=False, fill_value=1.0)(pts).reshape(r.shape)
    phi = m_a * np.arctan2(Y, X)
    cp, sp_ = np.cos(phi), np.sin(phi)
    n = np.stack([m1 * cp - m2 * sp_, m1 * sp_ + m2 * cp, m3])
    n /= np.sqrt((n * n).sum(0, keepdims=True)).clip(1e-12)
    return n, info


def Q_resampled(n, x, Lq=16.0, Nq=128):
    """helicity Hopf charge after resampling n (on tensor grid x) to a uniform cube |x| < Lq (the FFT needs a uniform grid)."""
    axq, hq = grid(Lq, Nq)
    P = np.stack(np.meshgrid(axq, axq, axq, indexing='ij'), -1).reshape(-1, 3)
    m = np.stack([RGI((x, x, x), n[k].astype(np.float64))(P).reshape(Nq, Nq, Nq) for k in range(3)])
    m /= np.sqrt((m * m).sum(0, keepdims=True)).clip(1e-12)
    return TR.helicity_Q(m, Lq, Nq)


def shape_diag_s(n, G, qL=16.0, qN=128, beta=BETA):
    """topology + shape monitors on the stretched grid; weight = g2 dV per cell; inner tube = n3 < 0."""
    from scipy import ndimage
    nn = n.astype(np.float64)
    hc, xc, xn = G.hc, G.xc, G.x[:-1]
    c = nn[:, :-1, :-1, :-1]
    d = [(nn[:, 1:, :-1, :-1] - c) / hc[:, None, None], (nn[:, :-1, 1:, :-1] - c) / hc[None, :, None],
         (nn[:, :-1, :-1, 1:] - c) / hc[None, None, :]]
    dV = hc[:, None, None] * hc[None, :, None] * hc[None, None, :]
    wgt = sum((di ** 2).sum(0) for di in d) * dV
    X, Y, Z = np.meshgrid(xc, xc, xc, indexing='ij')
    W = wgt.sum()
    cen = [float((X * wgt).sum() / W), float((Y * wgt).sum() / W), float((Z * wgt).sum() / W)]
    Xc, Yc, Zc = X - cen[0], Y - cen[1], Z - cen[2]
    I = {k: float((a * b * wgt).sum() / W) for k, (a, b) in
         dict(xx=(Xc, Xc), yy=(Yc, Yc), zz=(Zc, Zc), xy=(Xc, Yc), xz=(Xc, Zc), yz=(Yc, Zc)).items()}
    _, ninner = ndimage.label(c[2] < 0)
    lab, ncore = ndimage.label(c[2] < -0.9)
    core = c[2] < -0.9
    comp_vol = sorted((float(v) for v in ndimage.sum(dV, lab, range(1, ncore + 1))), reverse=True)[:4] if ncore else []
    Xn, Yn = np.meshgrid(xn - cen[0], xn - cen[1], indexing='ij')
    rcore = np.hypot(Xn[:, :, None], Yn[:, :, None]).repeat(len(xn), axis=2)[core]
    vcore = dV[core]
    return dict(Q=float(Q_resampled(nn, G.x, qL, qN)), centroid=cen,
                ellip_xy=float(np.hypot(I['xx'] - I['yy'], 2 * I['xy']) / (I['xx'] + I['yy'])),
                tilt=float(np.hypot(I['xz'], I['yz']) / (I['xx'] + I['yy'])), aspect_z=float(2 * I['zz'] / (I['xx'] + I['yy'])),
                n_inner=int(ninner), n_core=int(ncore), core_comp_vol=comp_vol, min_n3=float(c[2].min()),
                core_R=float((rcore * vcore).sum() / vcore.sum()) if rcore.size else None,
                core_vol=float(vcore.sum()), inner_vol=float(dV[c[2] < 0].sum()), **jump_diag(nn, G, beta=beta))


def jump_diag(nn, G, beta=BETA):
    """lattice-escape monitor (note (ii)/(nn)): largest neighbour jump |n_b - n_a| (2 = antipodal) with n3 at both ends,
    its position and local spacing; opposite-pole links; max(beta g2) and count of feedback-saturated cells (beta g2 > 10)
    using the run's actual beta."""
    c = nn[:, :-1, :-1, :-1]
    best, npole = (0.0, None, 0, 0.0, 0.0), 0
    g2 = 0
    for ax, nb in enumerate((nn[:, 1:, :-1, :-1], nn[:, :-1, 1:, :-1], nn[:, :-1, :-1, 1:])):
        dj = nb - c
        j = np.sqrt((dj * dj).sum(0))
        g2 = g2 + (dj * dj).sum(0) / [G.hc[:, None, None], G.hc[None, :, None], G.hc[None, None, :]][ax] ** 2
        npole += int(((np.abs(c[2]) > 0.9) & (np.abs(nb[2]) > 0.9) & (c[2] * nb[2] < 0)).sum())
        k = int(j.argmax())
        if j.flat[k] > best[0]:
            best = (float(j.flat[k]), np.unravel_index(k, j.shape), ax, float(c[2].flat[k]), float(nb[2].flat[k]))
    X = G.x[:-1]
    core = c[2] < -0.9
    if core.any():
        ii = np.nonzero(core)
        rmax = float(np.sqrt(X[ii[0]] ** 2 + X[ii[1]] ** 2 + X[ii[2]] ** 2).max())
    else:
        rmax = None
    if best[1] is None:
        jpos, jh = [0.0, 0.0, 0.0], float(G.hc[0])
    else:
        i = best[1]
        jpos = [round(float(X[i[0]]), 2), round(float(X[i[1]]), 2), round(float(X[i[2]]), 2)]
        jh = round(float(G.hc[i[best[2]]]), 3)
    bg2 = beta * g2 if beta > 0 else 0.0 * g2
    return dict(jump_max=best[0], jump_n3=[round(best[3], 3), round(best[4], 3)], jump_axis=best[2],
                jump_pos=jpos, jump_h=jh, pole_links=npole, core_rmax=rmax,
                max_beta_g2=round(float(bg2.max()), 3), n_saturated=int((bg2 > 10).sum()))


def gate_s(N=128, h0=0.15):
    """G1s: embedded 2D field on the stretched grid vs the 2D solver; G2s: gradient FD check on the stretched grid;
    T1s: Q by resampling."""
    e2 = energy_2d()
    print('2D solver:', {k: round(v, 4) for k, v in e2.items()}, flush=True)
    out = {}
    for NN in (N // 2, N):
        G = SGrid(NN, h0 * N / NN, torch.float64)
        n = torch.from_numpy(embed_axes(G.x))
        _, p, _ = energy_grad_avg(n, G.H)
        rel = {k: p[k] / e2[k] - 1 for k in ('E', 'J2a', 'J2iso_fb', 'J4')}
        print(f'G1s N={NN} h0={G.h0:.3f} xmax={G.x[-1]:.0f} spacing at |x|=3: {np.interp(3, G.xc, G.hc):.3f}: '
              + '  '.join(f'{k} {p[k]:.3f} ({rel[k]:+.3%})' for k in rel) + f'  V {p["V"]:.4f}  D {p["D"]:+.4f}', flush=True)
        out[f'G1s_N{NN}'] = dict(h0=G.h0, **p, rel=rel)
    G = SGrid(48, 0.4, torch.float64)
    n = torch.from_numpy(embed_axes(G.x)); torch.manual_seed(3); n = TR.renorm(n + 0.05 * torch.randn_like(n))
    E, p, g = energy_grad_avg(n, G.H)
    v = TR.project(torch.randn_like(n), n)
    e = 1e-5
    fd = (energy_grad_avg(TR.renorm(n + e * v), G.H)[0] - energy_grad_avg(TR.renorm(n - e * v), G.H)[0]) / (2 * e)
    out['G2s'] = abs(fd - float((g * v).sum())) / abs(fd)
    print(f'G2s stretched-grid gradient vs FD: rel {out["G2s"]:.2e}', flush=True)
    G = SGrid(N, h0, torch.float64)
    t0 = time.time(); out['T1s'] = Q_resampled(embed_axes(G.x), G.x)
    print(f'T1s Q of embedded field (resampled) {out["T1s"]:+.4f} ({time.time() - t0:.0f}s)', flush=True)
    json.dump(out, open(os.path.join(HERE, 'data', 'two_tube_link3d_gate_s.json'), 'w'), indent=1)


def gate_p4_0(N=128, h0=0.20):
    """Gate for unweighted J4 + midpoint J2a weight (p4=0):
    G1: embed converged 256^2 axi_s2_p4_0_vphi_N256.npz and compare E, J2a, J2iso_fb, J4, V, D, Q against 2D solver.
    G2: hand-coded gradient of energy_grad_avg(..., p4=0) vs central FD on a perturbed 48^3 stretched grid."""
    ref_path = os.path.join(HERE, '..', 'src_paper1', 'data', 'axi_s2_p4_0_vphi_N256.npz')
    out = {}
    # G2: FD gradient check first (fast)
    G = SGrid(48, 0.4, torch.float64)
    n0, info = embed_axi_s2(G.x, ref_path)
    lam, beta = float(info['lam']), float(info['beta'])
    torch.manual_seed(11)
    n = TR.renorm(torch.from_numpy(n0) + 0.05 * torch.randn(3, 48, 48, 48))
    E, p, g = energy_grad_avg(n, G.H, None, lam, beta, MU, p4=0)
    v = TR.project(torch.randn_like(n), n)
    e = 1e-5
    fd = (energy_grad_avg(TR.renorm(n + e * v), G.H, None, lam, beta, MU, p4=0)[0]
          - energy_grad_avg(TR.renorm(n - e * v), G.H, None, lam, beta, MU, p4=0)[0]) / (2 * e)
    an = float((g * v).sum())
    rel_g = abs(fd - an) / abs(fd)
    print(f'G2_p4_0 (8-corner avg, midpoint w, unweighted J4) FD={fd:.8e} an={an:.8e} rel={rel_g:.2e}', flush=True)
    out['G2_p4_0'] = rel_g

    # G1: Embed 256^2 equivariant soliton and compare against 2D solver
    print('2D equivariant (256^2, p4=0):', {k: round(info[k], 4) for k in ('E', 'J2a', 'J2iso_fb', 'J4', 'V', 'D', 'Q')}, flush=True)
    for NN in (N // 2, N):
        G = SGrid(NN, h0 * N / NN, torch.float64)
        n_np, _ = embed_axi_s2(G.x, ref_path)
        _, p, _ = energy_grad_avg(torch.from_numpy(n_np), G.H, None, lam, beta, MU, p4=0)
        rel = {k: p[k] / info[k] - 1 for k in ('E', 'J2a', 'J2iso_fb', 'J4')}
        print(f'G1_p4_0 N={NN} h0={G.h0:.3f}: ' + '  '.join(f'{k} {p[k]:.3f} ({rel[k]:+.3%})' for k in rel)
              + f'  V {p["V"]:.5f}  D {p["D"]:+.4f}', flush=True)
        out[f'G1_N{NN}'] = dict(h0=G.h0, **p, rel=rel)
    Q = Q_resampled(n_np, G.x, Lq=16.0, Nq=128)
    print(f'T1_p4_0 Q (resampled |x|<16, 128^3): {Q:+.4f}', flush=True)
    out['T1_p4_0'] = Q
    json.dump(out, open(os.path.join(HERE, 'data', 'two_tube_link3d_gate_p4_0.json'), 'w'), indent=1)
    return out


def relax_s(N=128, h0=0.15, steps=300, tag='embed2d_s', start=None, log_every=25, q_every=100, save_every=250, dtfac=0.15,
            lam=LAM, beta=BETA, fname=None, qL=16.0, qN=128, p4=1, snap_every=0):
    """arrested Newton on the stretched grid (node mass = dual-cell volume; dt from the central spacing). fp32 flow with
    fp64 energy reductions; every q_every steps recomputed in fp64 (fields *_64) with Q and shape monitors.
    p4 = 0: unweighted J4 = int F^2 + midpoint link weight on J2a; p4 = 1: legacy weighted w*J4.
    snap_every > 0: saves permanent numbered snapshots base_stepNNNNN.npz every snap_every steps (never overwritten)."""
    G = SGrid(N, h0, torch.float32)
    G64 = G.to(torch.float64)
    n = torch.from_numpy(embed_axes(G.x) if start is None else np.load(start)['n']).float()
    fm = TR.frozen_mask(N)
    fmf = fm[None].expand(3, N, N, N)
    fz = n.clone()
    _c = torch.compile(_get_core(p4), dynamic=False)
    eg = lambda x: energy_grad_avg(x, G.H, _c, lam, beta, MU, p4=p4)
    m = G.mass
    dt = dtfac * h0
    dt_max = dt
    E, p, Gr = eg(n)
    a = -TR.project(Gr, n).masked_fill(fmf, 0) / m
    v = torch.zeros_like(n)
    base = os.path.join(HERE, 'data', fname or f'link3d_{tag}_N{N}_h{h0:g}')
    logf = open(base + '.log', 'a')
    say = lambda s_: (logf.write(s_ + '\n'), logf.flush(), print(s_, flush=True))
    keys = ('E', 'V', 'D', 'J2a', 'J2iso_fb', 'J4')

    def full(nf):
        _, p64, _ = energy_grad_avg(nf.double(), G64.H, None, lam, beta, MU, p4=p4)
        return {k + '_64': p64[k] for k in keys} | shape_diag_s(nf.numpy(), G, qL, qN, beta=beta)
    d0 = full(n)
    Q0 = d0['Q']
    say(f'# {tag} stretched N={N} h0={h0} A={G.A:.3f} xmax={G.x[-1]:.0f} p4={p4} lam={lam:.4f} beta={beta:.5f} mu={MU:.5f} '
        f'dt={dt:.4f} snap={snap_every} start={start}')
    say(json.dumps(dict(step=0, **d0)))
    if snap_every > 0:
        np.savez(f'{base}_step00000.npz', n=n.numpy(), step=0, N=N, h0=h0, x=G.x)
    t0, nrej, Eprev, invalid, underflow = time.time(), 0, E, False, False
    row = dict(step=0, **d0)
    step = 0
    for step in range(1, steps + 1):
        while True:
            x = TR.renorm(n + dt * v + 0.5 * dt * dt * a)
            x = torch.where(fmf, fz, x)
            E1, p1, G1 = eg(x)
            if (not math.isfinite(E1)) or E1 > Eprev * (1 + REJ):
                v = torch.zeros_like(v); dt *= 0.5; nrej += 1
                if dt < 1e-6 * h0:
                    underflow = True
                    break
                continue
            break
        if underflow:
            say(f'*** dt underflow at step {step} (Eprev={Eprev:.4f}) -- stopped cleanly at last valid state ***')
            break
        a1 = -TR.project(G1, x).masked_fill(fmf, 0) / m
        v = TR.project(v + 0.5 * dt * (a + a1), x)
        if E1 > Eprev:
            v = torch.zeros_like(v)
        n, a, E, p = x, a1, E1, p1
        dt = min(dt * 1.01, dt_max)
        Eprev = E
        if step % log_every == 0 or step == steps:
            row = dict(step=step, t=round(time.time() - t0, 1), dt=dt, nrej=nrej, gradM=float((a * a * m).sum().sqrt()),
                       **{k: p[k] for k in keys})
            if step % q_every == 0 or step == steps:
                row.update(full(n))
                if abs(row['Q'] - Q0) > 0.15:
                    row['INVALID'] = invalid = True
            say(json.dumps(row))
        if invalid:                                   # keep base.npz = last VALID snapshot (checked at a Q checkpoint)
            np.savez(base + '.invalid.npz', n=n.numpy(), step=step, N=N, h0=h0, x=G.x)
        else:
            if step % q_every == 0 or step == steps:
                np.savez(base + '.npz', n=n.numpy(), step=step, N=N, h0=h0, x=G.x)
            if snap_every > 0 and (step % snap_every == 0 or step == steps):
                np.savez(f'{base}_step{step:05d}.npz', n=n.numpy(), step=step, N=N, h0=h0, x=G.x)
        if invalid:
            say('*** |Q - Q0| > 0.15: INVALID (numerical escape) -- stopped ***')
            break
    say(f'# done steps={step} wall={time.time() - t0:.0f}s')
    logf.close()
    return dict(row, Q0=Q0, path=base + '.npz', invalid=invalid, underflow=underflow)


# ------------------------------------------------------------------ size balance (2026-11-18)
def scale_balance(n, N, h0, lam=LAM, beta=BETA, mu=MU, tol=1e-5, maxit=8, p4=1):
    """solve D(s) = 0 for the grid scale s (array fixed) by guarded secant. Returns s, list of (s, E, D, V)."""
    nt = torch.from_numpy(n)
    def ev(s_):
        _, p, _ = energy_grad_avg(nt, SGrid(N, h0 * s_, torch.float64).H, None, lam, beta, mu, p4=p4)
        return p
    hist = []
    p0 = ev(1.0); hist.append((1.0, p0['E'], p0['D'], p0['V']))
    s0, f0 = 1.0, p0['D'] * lam * p0['J4']
    # Exact scaling for beta=0 is s = sqrt((J2a + mu J2iso)/(lam J4)) = sqrt(1 + D) when D > -1; clamp safely
    s1 = max(0.25, min(4.0, 1.0 / math.sqrt(max(0.0625, 1.0 + p0['D']))))
    if abs(s1 - s0) < 1e-4:
        s1 = 1.05
    for _ in range(maxit):
        p1 = ev(s1); hist.append((s1, p1['E'], p1['D'], p1['V']))
        if abs(p1['D']) < tol:
            break
        f1 = p1['D'] * lam * p1['J4']
        if abs(f1 - f0) < 1e-15:
            break
        s_next = s1 - f1 * (s1 - s0) / (f1 - f0)
        s_next = max(0.2 * s1, min(5.0 * s1, max(0.1, min(10.0, s_next))))
        s0, f0, s1 = s1, f1, s_next
    return s1, hist


def balance_s(N=128, h0=0.15, start=None, tag='balance', cycles=10, steps=300, tolD=1e-3, lam=LAM, beta=BETA, p4=1):
    """size balance: [exact grid rescale to D = 0 -> relax_s(steps) on the rescaled grid] x cycles, until |D| < tolD after
    the relaxation. The central spacing drifts h0 -> h0 s_1 s_2 ... (the knot keeps its size in cells). Every cycle
    appended to data/link3d_<tag>_N<N>.balance.jsonl."""
    base = os.path.join(HERE, 'data', f'link3d_{tag}_N{N}')
    jl = open(base + '.balance.jsonl', 'a')
    n = np.load(start)['n'].astype(np.float64)
    h = h0
    for cyc in range(1, cycles + 1):
        t0 = time.time()
        s_, hist = scale_balance(n, N, h, lam, beta, p4=p4)
        h *= s_
        info = dict(cycle=cyc, s=s_, h0_new=h, hist=hist, t_scale=round(time.time() - t0, 1))
        print('SCALE', json.dumps(info), flush=True)
        sp = base + f'.cyc{cyc}_start.npz'
        np.savez(sp, n=n.astype(np.float32), h0=h)
        r = relax_s(N, h, steps, tag, sp, lam=lam, beta=beta, fname=f'link3d_{tag}_N{N}', p4=p4)
        n = np.load(r['path'])['n'].astype(np.float64)
        rec = dict(scale=info, relax={k: r.get(k) for k in ('step', 'E_64', 'V_64', 'D_64', 'J2a_64', 'J2iso_fb_64', 'J4_64',
                   'Q', 'Q0', 'ellip_xy', 'tilt', 'aspect_z', 'core_R', 'n_core', 'invalid')}, h0=h)
        jl.write(json.dumps(rec) + '\n'); jl.flush()
        print('CYCLE', json.dumps(rec['relax']), flush=True)
        if r['invalid'] or abs(r['D_64']) < tolD:
            break
    jl.close()


# ------------------------------------------------------------------ opposite-winding / symmetric link on the stretched grid
def link_axes(x, w1=1, w2=-1, R0=3.0, r0=0.874, Cs=2.5062, a=None):
    """two (1,1) curves on the torus (R0, r0), offset by pi poloidally (linked once, Lk = -1), phases chi_i + w_i tau_i,
    inverse-square spinor superposition. (w1,w2) = (0,0) gives the symmetric Hopf link (shares -1,-1; Q = -2);
    (w1,w2) = (+1,-1) gives lead C (shares -2,0; Q = -2)."""
    from scipy.spatial import KDTree
    a = 1.0 / Cs if a is None else a
    old = tm.R0, tm.r0, tm.C_star
    tm.R0, tm.r0, tm.C_star = R0, r0, Cs
    try:
        X, Y, Z = np.meshgrid(x, x, x, indexing='ij')
        pts = np.stack([X.ravel(), Y.ravel(), Z.ravel()], 1)
        terms = []
        for c, w in ((1, w1), (2, w2)):
            sc, Gc, N1, N2 = tm.frenet(c)
            d, idx = KDTree(Gc).query(pts, workers=8)
            rel = pts - Gc[idx]
            chi = np.arctan2((rel * N2[idx]).sum(1), (rel * N1[idx]).sum(1))
            rho = np.clip(d, 1e-6, None)
            terms.append((1 / rho ** 2, 2 * np.arctan((rho / a) ** (-Cs)), chi + w * sc[idx]))
        z1 = sum(wt * np.cos(f / 2) for wt, f, P in terms).astype(complex)
        z2 = sum(wt * np.sin(f / 2) * np.exp(1j * P) for wt, f, P in terms)
        mag = np.sqrt(np.abs(z1) ** 2 + np.abs(z2) ** 2)
        n = tm.spinor_to_n((z1 / mag).reshape(X.shape), (z2 / mag).reshape(X.shape))
        lk = tm.linking_number()
    finally:
        tm.R0, tm.r0, tm.C_star = old
    return n, lk


def link_start(N=128, h0=0.15, w1=1, w2=-1, R0=3.0, r0=0.874, Cs=1.6, a=None, qL=16.0, qN=128,
               lam=LAM_P1, beta=BETA_P4_0, p4=0, bal=False):
    """write a link start field (optionally Derrick-rescaled to D=0 via bal=True) and print fp64 energy, D, V, Q, jumps."""
    G = SGrid(N, h0, torch.float64)
    t0 = time.time()
    a = 1.0 / Cs if a is None else a
    n, lk = link_axes(G.x, w1, w2, R0, r0, Cs, a)
    if bal:
        s_, _ = scale_balance(n, N, h0, lam=lam, beta=beta, mu=MU, p4=p4)
        h0 = h0 * s_
        R0, r0, a = R0 * s_, r0 * s_, a * s_
        G = SGrid(N, h0, torch.float64)
    _, p, _ = energy_grad_avg(torch.from_numpy(n), G.H, None, lam, beta, MU, p4=p4)
    d = shape_diag_s(n, G, qL, qN, beta=beta)
    out = os.path.join(HERE, 'data', f'link3d_start_p4_{int(p4)}_w{w1:+d}{w2:+d}_R{R0:.2f}_r{r0:.2f}_a{a:.2f}_C{Cs:g}_N{N}_h{h0:.4f}.npz')
    np.savez(out, n=n.astype(np.float32), x=G.x, h0=h0, w1=w1, w2=w2, R0=R0, r0=r0, Cs=Cs, a=a, p4=p4)
    print(json.dumps(dict(out=out, h0=round(h0, 5), Lk=lk, t=round(time.time() - t0, 1),
                          **{k: p[k] for k in ('E', 'J2a', 'J2iso_fb', 'J4', 'V', 'D')}, **d)), flush=True)
    return out


def _opts(a):
    """split argv into positionals and --key value options (floats)."""
    pos, kw, i = [], {}, 0
    while i < len(a):
        if a[i].startswith('--'):
            kw[a[i][2:]] = float(a[i + 1]); i += 2
        else:
            pos.append(a[i]); i += 1
    return pos, kw


if __name__ == '__main__':
    torch.set_num_threads(4)
    cmd = sys.argv[1] if len(sys.argv) > 1 else 'gate'
    if cmd == 'gate':
        gate(int(sys.argv[2]) if len(sys.argv) > 2 else 128, float(sys.argv[3]) if len(sys.argv) > 3 else 12.0)
    elif cmd == 'gate_p4_0':
        gate_p4_0(int(sys.argv[2]) if len(sys.argv) > 2 else 128, float(sys.argv[3]) if len(sys.argv) > 3 else 0.20)
    elif cmd == 'relax':
        # relax <N> <L> <steps> [tag] [start.npz]
        a = sys.argv[2:]
        relax(int(a[0]), float(a[1]), int(a[2]), a[3] if len(a) > 3 else 'embed2d', a[4] if len(a) > 4 else None)
    elif cmd == 'gate_s':
        gate_s(int(sys.argv[2]) if len(sys.argv) > 2 else 128, float(sys.argv[3]) if len(sys.argv) > 3 else 0.15)
    elif cmd == 'relax_s':
        # relax_s <N> <h0> <steps> [tag] [start.npz]
        a = sys.argv[2:]
        relax_s(int(a[0]), float(a[1]), int(a[2]), a[3] if len(a) > 3 else 'embed2d_s', a[4] if len(a) > 4 else None)
    elif cmd == 'balance_s':
        # balance_s <N> <h0> <start.npz> [tag] [--cycles C] [--steps S] [--lam L] [--beta B] [--p4 P]
        a, o = _opts(sys.argv[2:])
        balance_s(int(a[0]), float(a[1]), a[2], a[3] if len(a) > 3 else 'balance', int(o.get('cycles', 10)),
                  int(o.get('steps', 300)), o.get('tolD', 1e-3), o.get('lam', LAM), o.get('beta', BETA), int(o.get('p4', 1)))
    elif cmd == 'link_start':
        # link_start <N> <h0> [--w1 1] [--w2 -1] [--R0 3] [--r0 0.874] [--Cs 1.6] [--a 1.5] [--qL 16] [--qN 128] [--p4 0] [--bal 1]
        a, o = _opts(sys.argv[2:])
        p4 = int(o.get('p4', 0))
        lam_def = LAM_P1 if p4 == 0 else LAM
        beta_def = BETA_P4_0 if p4 == 0 else BETA
        link_start(int(a[0]), float(a[1]), int(o.get('w1', 1)), int(o.get('w2', -1)), o.get('R0', 3.0), o.get('r0', 0.874),
                   o.get('Cs', 1.6), o.get('a'), o.get('qL', 16.0), int(o.get('qN', 128)),
                   lam=o.get('lam', lam_def), beta=o.get('beta', beta_def), p4=p4, bal=bool(o.get('bal', 0)))
    elif cmd == 'relax_link':
        # relax_link <N> <h0> <steps> <tag> <start.npz> [--lam L] [--beta B] [--qL 16] [--qN 128] [--p4 0] [--snap 100] [--dtfac 0.15] [--q_every 100]
        a, o = _opts(sys.argv[2:])
        p4 = int(o.get('p4', 0))
        lam_def = LAM_P1 if p4 == 0 else LAM
        beta_def = BETA_P4_0 if p4 == 0 else BETA
        relax_s(int(a[0]), float(a[1]), int(a[2]), a[3], a[4], lam=o.get('lam', lam_def), beta=o.get('beta', beta_def),
                qL=o.get('qL', 16.0), qN=int(o.get('qN', 128)), p4=p4, snap_every=int(o.get('snap', 0)),
                dtfac=o.get('dtfac', 0.15), q_every=int(o.get('q_every', 100)))
