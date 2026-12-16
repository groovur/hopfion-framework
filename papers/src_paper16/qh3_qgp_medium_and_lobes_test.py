#!/usr/bin/env python3.11
"""qh3_qgp_medium_and_lobes_test.py -- Controlled 3D test of the QGP dense-medium & lobe-binding
hypothesis for the Q_H = 3 trefoil (3_1, det = 3) vs Q_H = 3 unknot ring vs 3 x Q_H = 1 lepton.

Uses a UNIFORM 3D cubic grid (high resolution h = 0.25..0.39 EVERYWHERE, including the trefoil's
outer distal lobes -- avoiding the SGrid r~10 h~1.37 outer-lobe coarsening artifact!) with exact
inversion-symmetric 2-corner averaging [(), (1,2,3)].

Tests TWO physical mechanisms directly in the dynamical C^2 radial-modulus EFT:
  (A) Ambient QGP condensate density feedback (rho_env >= 0):
      Exact Legendre dual of subtracted density feedback
        Delta E_fb(g^2; rho_env) = mu*(g^2+rho_env)/(1+beta*(g^2+rho_env)) - mu*rho_env/(1+beta*rho_env):
        E_L[n, u; rho_env] = int [ 4*mu*|grad u|^2 + w^2*|grad n|^2 + mu*u^2*|grad n|^2
                                   + (mu/beta)*(1 + beta*rho_env)*(u - u_inf)^2 + lam*|F|^2 ] d^3x,
        with u_inf = 1 / (1 + beta*rho_env),
      plus the melted-VEV limit u_inf = 0 (pure J_2a + lam*J_4, matching quartic MH at 2*beta*rho_env >= 1).
  (B) Dense multi-trefoil QGP soup / lobe-to-lobe binding in a uniform 3D periodic cubic box:
      - Standard periodic BC: n(x + L e_i) = n(x)  [same-phase neighbors]
      - Isophase-twisted periodic BC in x,y: n(x + L e_{x,y}) = (-n1, -n2, +n3)(x) [attractive lobe channel!]
      - Combined lobe-binding + ambient QGP density feedback.
      Compares E(Q3_trefoil, L), E(Q3_ring, L), and 3*E(Q1_lepton, L/3^(1/3)) at EQUAL Hopf-charge density!

Gates (ALL must pass before any relaxation):
  - Gate M1: Uniform Dirichlet ambient-density (G_n, G_u) vs central FD (rel < 1e-7).
  - Gate M2: Uniform Dirichlet ambient-density 3D Derrick virial vs dilation (rel < 1e-9).
  - Gate M3: Uniform periodic AND R_z(pi) xy-twisted periodic (G_n, G_u) vs central FD (rel < 1e-7).
  - Gate M4: Exact Berg-Luscher Yee-lattice FFT Whitehead Hopf charge Q_H for Q1, Q3_ring, Q3_trefoil.
"""

import math
import os
import sys
import time
import numpy as np
import torch

HERE = os.path.dirname(os.path.abspath(__file__))
PAPERS = os.path.dirname(HERE)
sys.path.insert(0, os.path.join(PAPERS, "src_paper13"))
sys.path.insert(0, os.path.join(PAPERS, "src_paper1"))
sys.path.insert(0, HERE)

import two_tube_relax as TR    # noqa: E402
import qh3_additive_2I_test as Q16  # noqa: E402

PHI = (1.0 + 5.0 ** 0.5) / 2.0
MU = 3.0 - PHI
LAM = PHI ** 6
BETA_MH = 0.7200
FLIPS4 = ((), (1, 2), (1, 3), (2, 3))


class UniformBox:
    """Uniform cubic box [-L/2, L/2]^3 compatible with diagnose_topology."""
    def __init__(self, N, L_box):
        h = L_box / N
        self.N = N
        self.h = h
        self.L = L_box
        self.x = (np.arange(N, dtype=np.float64) - 0.5 * (N - 1)) * h
        self.xc = 0.5 * (self.x[:-1] + self.x[1:])
        self.hc = np.full(N - 1, h, dtype=np.float64)
        self.H = (torch.full((N - 1, 1, 1), h, dtype=torch.float64),
                  torch.full((1, N - 1, 1), h, dtype=torch.float64),
                  torch.full((1, 1, N - 1), h, dtype=torch.float64))


# ==============================================================================
# 1. UNIFORM DIRICHLET AMBIENT-DENSITY LEGENDRE-DUAL / MELTED-MH SOLVER
# ==============================================================================
def energy_grad_dirichlet_core(n, u, h, lam, beta, mu, brho_env):
    cr = torch.linalg.cross
    dV = h * h * h
    inv_h = 1.0 / h
    c = n[:, :-1, :-1, :-1]
    nb0 = n[:, 1:, :-1, :-1]
    nb1 = n[:, :-1, 1:, :-1]
    nb2 = n[:, :-1, :-1, 1:]
    d0 = (nb0 - c) * inv_h
    d1 = (nb1 - c) * inv_h
    d2 = (nb2 - c) * inv_h
    s0, s1, s2 = (d0 * d0).sum(0), (d1 * d1).sum(0), (d2 * d2).sum(0)

    m0 = 0.5 * (c[2] + nb0[2])
    m1 = 0.5 * (c[2] + nb1[2])
    m2_ = 0.5 * (c[2] + nb2[2])
    w0, w1, w2 = 1.0 - m0 * m0, 1.0 - m1 * m1, 1.0 - m2_ * m2_

    x01, x02, x12 = cr(d0, d1, dim=0), cr(d0, d2, dim=0), cr(d1, d2, dim=0)
    F01, F02, F12 = (c * x01).sum(0), (c * x02).sum(0), (c * x12).sum(0)

    J2a = (w0 * w0 * s0 + w1 * w1 * s1 + w2 * w2 * s2).sum(dtype=torch.float64) * dV
    J4 = (F01 * F01 + F02 * F02 + F12 * F12).sum(dtype=torch.float64) * dV

    melted = (brho_env < 0.0)
    if melted:
        u2_0 = u2_1 = u2_2 = 0.0
        J2u = torch.tensor(0.0, dtype=torch.float64)
        Jgu = torch.tensor(0.0, dtype=torch.float64)
        JV = torch.tensor(0.0, dtype=torch.float64)
    else:
        u_inf = 1.0 / (1.0 + brho_env)
        v_fac = (mu / beta) * (1.0 + brho_env)
        uc = u[:-1, :-1, :-1]
        unb0 = u[1:, :-1, :-1]
        unb1 = u[:-1, 1:, :-1]
        unb2 = u[:-1, :-1, 1:]
        du0, du1, du2 = (unb0 - uc) * inv_h, (unb1 - uc) * inv_h, (unb2 - uc) * inv_h
        um0, um1, um2 = 0.5 * (uc + unb0), 0.5 * (uc + unb1), 0.5 * (uc + unb2)
        u2_0, u2_1, u2_2 = um0 * um0, um1 * um1, um2 * um2
        J2u = (u2_0 * s0 + u2_1 * s1 + u2_2 * s2).sum(dtype=torch.float64) * dV
        Jgu = (4.0 * mu * dV) * (du0 * du0 + du1 * du1 + du2 * du2).sum(dtype=torch.float64)
        du_inf = uc - u_inf
        JV = (v_fac * dV) * (du_inf * du_inf).sum(dtype=torch.float64)

    l2 = 2.0 * lam * dV
    cx0, cx1, cx2 = cr(c, d0, dim=0), cr(c, d1, dim=0), cr(c, d2, dim=0)
    gd0 = (2.0 * (w0 * w0 + mu * u2_0) * dV * d0 + l2 * (-F01 * cx1 - F02 * cx2)) * inv_h
    gd1 = (2.0 * (w1 * w1 + mu * u2_1) * dV * d1 + l2 * (F01 * cx0 - F12 * cx2)) * inv_h
    gd2 = (2.0 * (w2 * w2 + mu * u2_2) * dV * d2 + l2 * (F02 * cx0 + F12 * cx1)) * inv_h
    q0 = (2.0 * dV) * w0 * s0 * m0
    q1 = (2.0 * dV) * w1 * s1 * m1
    q2 = (2.0 * dV) * w2 * s2 * m2_
    gc = l2 * (F01 * x01 + F02 * x02 + F12 * x12) - (gd0 + gd1 + gd2)
    gc[2] = gc[2] - (q0 + q1 + q2)
    gd0[2] = gd0[2] - q0
    gd1[2] = gd1[2] - q1
    gd2[2] = gd2[2] - q2
    Gn = torch.zeros_like(n)
    Gn[:, :-1, :-1, :-1] += gc
    Gn[:, 1:, :-1, :-1] += gd0
    Gn[:, :-1, 1:, :-1] += gd1
    Gn[:, :-1, :-1, 1:] += gd2

    Gu = torch.zeros_like(u)
    if not melted:
        gu0_diff = (8.0 * mu * dV * inv_h) * du0
        gu1_diff = (8.0 * mu * dV * inv_h) * du1
        gu2_diff = (8.0 * mu * dV * inv_h) * du2
        gu0_mid = (mu * dV) * um0 * s0
        gu1_mid = (mu * dV) * um1 * s1
        gu2_mid = (mu * dV) * um2 * s2
        guc_pot = (2.0 * v_fac * dV) * du_inf
        Gu[:-1, :-1, :-1] += guc_pot + gu0_mid + gu1_mid + gu2_mid - (gu0_diff + gu1_diff + gu2_diff)
        Gu[1:, :-1, :-1] += gu0_mid + gu0_diff
        Gu[:-1, 1:, :-1] += gu1_mid + gu1_diff
        Gu[:-1, :-1, 1:] += gu2_mid + gu2_diff

    return torch.stack([J2a, J2u, Jgu, JV, J4]), Gn, Gu


def energy_grad_dirichlet_avg(n, u, h, lam=LAM, beta=BETA_MH, mu=MU, brho_env=0.0):
    Jtot = torch.zeros(5, dtype=torch.float64)
    Gntot = torch.zeros_like(n)
    Gutot = torch.zeros_like(u)
    for fl in FLIPS4:
        if fl:
            fl_u = tuple(ax - 1 for ax in fl)
            J, Gn, Gu = energy_grad_dirichlet_core(torch.flip(n, fl).contiguous(),
                                                   torch.flip(u, fl_u).contiguous(), h, lam, beta, mu, brho_env)
            Gntot += torch.flip(Gn, fl)
            Gutot += torch.flip(Gu, fl_u)
        else:
            J, Gn, Gu = energy_grad_dirichlet_core(n.contiguous(), u.contiguous(), h, lam, beta, mu, brho_env)
            Gntot += Gn
            Gutot += Gu
        Jtot += J
    Jtot *= 0.25
    Gntot *= 0.25
    Gutot *= 0.25
    J2a, J2u, Jgu, JV, J4 = (float(v) for v in Jtot)
    E = Jgu + J2a + mu * J2u + JV + lam * J4
    V_tot = (Jgu + mu * J2u + JV) / (mu * J2a + 1e-30)
    D = (Jgu + J2a + mu * J2u + 3.0 * JV - lam * J4) / (lam * J4 + 1e-30)
    return E, dict(E=E, J2a=J2a, J2u=J2u, Jgu=Jgu, JV=JV, J4=J4, V=V_tot, D=D), Gntot, Gutot


# ==============================================================================
# 2. UNIFORM 3D PERIODIC & R_z(pi) xy-TWISTED PERIODIC (LOBE-BINDING) SOLVER
# ==============================================================================
def shift_periodic_n(n, axis, twist_xy=False):
    nb = torch.roll(n, shifts=-1, dims=axis)
    if twist_xy and axis in (1, 2):
        nb = nb.clone()
        if axis == 1:
            nb[0, -1, :, :] = -nb[0, -1, :, :]
            nb[1, -1, :, :] = -nb[1, -1, :, :]
        elif axis == 2:
            nb[0, :, -1, :] = -nb[0, :, -1, :]
            nb[1, :, -1, :] = -nb[1, :, -1, :]
    return nb


def add_shifted_grad_n(Gn, g_nb, axis, twist_xy=False):
    if twist_xy and axis in (1, 2):
        g_adj = g_nb.clone()
        if axis == 1:
            g_adj[0, -1, :, :] = -g_adj[0, -1, :, :]
            g_adj[1, -1, :, :] = -g_adj[1, -1, :, :]
        elif axis == 2:
            g_adj[0, :, -1, :] = -g_adj[0, :, -1, :]
            g_adj[1, :, -1, :] = -g_adj[1, :, -1, :]
        Gn += torch.roll(g_adj, shifts=+1, dims=axis)
    else:
        Gn += torch.roll(g_nb, shifts=+1, dims=axis)


def energy_grad_periodic_core(n, u, h, lam, beta, mu, brho_env, twist_xy=False):
    cr = torch.linalg.cross
    dV = h * h * h
    inv_h = 1.0 / h
    c = n
    nb0 = shift_periodic_n(n, 1, twist_xy)
    nb1 = shift_periodic_n(n, 2, twist_xy)
    nb2 = shift_periodic_n(n, 3, False)
    d0 = (nb0 - c) * inv_h
    d1 = (nb1 - c) * inv_h
    d2 = (nb2 - c) * inv_h
    s0, s1, s2 = (d0 * d0).sum(0), (d1 * d1).sum(0), (d2 * d2).sum(0)

    m0 = 0.5 * (c[2] + nb0[2])
    m1 = 0.5 * (c[2] + nb1[2])
    m2_ = 0.5 * (c[2] + nb2[2])
    w0, w1, w2 = 1.0 - m0 * m0, 1.0 - m1 * m1, 1.0 - m2_ * m2_

    x01, x02, x12 = cr(d0, d1, dim=0), cr(d0, d2, dim=0), cr(d1, d2, dim=0)
    F01, F02, F12 = (c * x01).sum(0), (c * x02).sum(0), (c * x12).sum(0)

    J2a = (w0 * w0 * s0 + w1 * w1 * s1 + w2 * w2 * s2).sum(dtype=torch.float64) * dV
    J4 = (F01 * F01 + F02 * F02 + F12 * F12).sum(dtype=torch.float64) * dV

    melted = (brho_env < 0.0)
    if melted:
        u2_0 = u2_1 = u2_2 = 0.0
        J2u = torch.tensor(0.0, dtype=torch.float64)
        Jgu = torch.tensor(0.0, dtype=torch.float64)
        JV = torch.tensor(0.0, dtype=torch.float64)
    else:
        u_inf = 1.0 / (1.0 + brho_env)
        v_fac = (mu / beta) * (1.0 + brho_env)
        unb0 = torch.roll(u, shifts=-1, dims=0)
        unb1 = torch.roll(u, shifts=-1, dims=1)
        unb2 = torch.roll(u, shifts=-1, dims=2)
        du0, du1, du2 = (unb0 - u) * inv_h, (unb1 - u) * inv_h, (unb2 - u) * inv_h
        um0, um1, um2 = 0.5 * (u + unb0), 0.5 * (u + unb1), 0.5 * (u + unb2)
        u2_0, u2_1, u2_2 = um0 * um0, um1 * um1, um2 * um2
        J2u = (u2_0 * s0 + u2_1 * s1 + u2_2 * s2).sum(dtype=torch.float64) * dV
        Jgu = (4.0 * mu * dV) * (du0 * du0 + du1 * du1 + du2 * du2).sum(dtype=torch.float64)
        du_inf = u - u_inf
        JV = (v_fac * dV) * (du_inf * du_inf).sum(dtype=torch.float64)

    l2 = 2.0 * lam * dV
    cx0, cx1, cx2 = cr(c, d0, dim=0), cr(c, d1, dim=0), cr(c, d2, dim=0)
    gd0 = (2.0 * (w0 * w0 + mu * u2_0) * dV * d0 + l2 * (-F01 * cx1 - F02 * cx2)) * inv_h
    gd1 = (2.0 * (w1 * w1 + mu * u2_1) * dV * d1 + l2 * (F01 * cx0 - F12 * cx2)) * inv_h
    gd2 = (2.0 * (w2 * w2 + mu * u2_2) * dV * d2 + l2 * (F02 * cx0 + F12 * cx1)) * inv_h
    q0 = (2.0 * dV) * w0 * s0 * m0
    q1 = (2.0 * dV) * w1 * s1 * m1
    q2 = (2.0 * dV) * w2 * s2 * m2_
    gc = l2 * (F01 * x01 + F02 * x02 + F12 * x12) - (gd0 + gd1 + gd2)
    gc[2] = gc[2] - (q0 + q1 + q2)
    gd0[2] = gd0[2] - q0
    gd1[2] = gd1[2] - q1
    gd2[2] = gd2[2] - q2

    Gn = gc.clone()
    add_shifted_grad_n(Gn, gd0, 1, twist_xy)
    add_shifted_grad_n(Gn, gd1, 2, twist_xy)
    add_shifted_grad_n(Gn, gd2, 3, False)

    Gu = torch.zeros_like(u)
    if not melted:
        gu0_diff = (8.0 * mu * dV * inv_h) * du0
        gu1_diff = (8.0 * mu * dV * inv_h) * du1
        gu2_diff = (8.0 * mu * dV * inv_h) * du2
        gu0_mid = (mu * dV) * um0 * s0
        gu1_mid = (mu * dV) * um1 * s1
        gu2_mid = (mu * dV) * um2 * s2
        guc_pot = (2.0 * v_fac * dV) * du_inf
        Gu += guc_pot + gu0_mid + gu1_mid + gu2_mid - (gu0_diff + gu1_diff + gu2_diff)
        Gu += torch.roll(gu0_mid + gu0_diff, shifts=+1, dims=0)
        Gu += torch.roll(gu1_mid + gu1_diff, shifts=+1, dims=1)
        Gu += torch.roll(gu2_mid + gu2_diff, shifts=+1, dims=2)

    return torch.stack([J2a, J2u, Jgu, JV, J4]), Gn, Gu


def energy_grad_periodic_avg(n, u, h, lam=LAM, beta=BETA_MH, mu=MU, brho_env=0.0, twist_xy=False):
    Jtot = torch.zeros(5, dtype=torch.float64)
    Gntot = torch.zeros_like(n)
    Gutot = torch.zeros_like(u)
    for fl in FLIPS4:
        if fl:
            fl_u = tuple(ax - 1 for ax in fl)
            J, Gn, Gu = energy_grad_periodic_core(torch.flip(n, fl).contiguous(),
                                                  torch.flip(u, fl_u).contiguous(), h, lam, beta, mu, brho_env, twist_xy)
            Gntot += torch.flip(Gn, fl)
            Gutot += torch.flip(Gu, fl_u)
        else:
            J, Gn, Gu = energy_grad_periodic_core(n.contiguous(), u.contiguous(), h, lam, beta, mu, brho_env, twist_xy)
            Gntot += Gn
            Gutot += Gu
        Jtot += J
    Jtot *= 0.25
    Gntot *= 0.25
    Gutot *= 0.25
    J2a, J2u, Jgu, JV, J4 = (float(v) for v in Jtot)
    E = Jgu + J2a + mu * J2u + JV + lam * J4
    D = (Jgu + J2a + mu * J2u + 3.0 * JV - lam * J4) / (lam * J4 + 1e-30)
    return E, dict(E=E, J2a=J2a, J2u=J2u, Jgu=Jgu, JV=JV, J4=J4, D=D), Gntot, Gutot


# ==============================================================================
# 3. EXACT BERG-LUSCHER YEE-LATTICE FFT WHITEHEAD HOPF CHARGE
# ==============================================================================
def spherical_tri_area(a, b, c):
    num = np.einsum("i...,i...->...", a, np.cross(b, c, axis=0))
    den = 1.0 + np.einsum("i...,i...->...", a, b) + np.einsum("i...,i...->...", b, c) + np.einsum("i...,i...->...", c, a)
    return 2.0 * np.arctan2(num, den)


def whitehead_hopf_fft(n_np, twist_xy=False):
    N = n_np.shape[1]
    n_t = torch.from_numpy(n_np).double()
    nx = shift_periodic_n(n_t, 1, twist_xy).numpy()
    ny = shift_periodic_n(n_t, 2, twist_xy).numpy()
    nz = shift_periodic_n(n_t, 3, False).numpy()
    nxy = shift_periodic_n(shift_periodic_n(n_t, 1, twist_xy), 2, twist_xy).numpy()
    nxz = shift_periodic_n(shift_periodic_n(n_t, 1, twist_xy), 3, False).numpy()
    nyz = shift_periodic_n(shift_periodic_n(n_t, 2, twist_xy), 3, False).numpy()

    Phi0 = spherical_tri_area(n_np, ny, nyz) + spherical_tri_area(n_np, nyz, nz)
    Phi1 = spherical_tri_area(n_np, nz, nxz) + spherical_tri_area(n_np, nxz, nx)
    Phi2 = spherical_tri_area(n_np, nx, nxy) + spherical_tri_area(n_np, nxy, ny)

    th = 2.0 * np.pi * np.fft.fftfreq(N)
    tx, ty, tz = np.meshgrid(th, th, th, indexing="ij")
    Kx = np.exp(1j * tx) - 1.0
    Ky = np.exp(1j * ty) - 1.0
    Kz = np.exp(1j * tz) - 1.0
    K2 = np.abs(Kx) ** 2 + np.abs(Ky) ** 2 + np.abs(Kz) ** 2
    K2_safe = np.where(K2 == 0.0, 1.0, K2)

    Ph0, Ph1, Ph2 = np.fft.fftn(Phi0), np.fft.fftn(Phi1), np.fft.fftn(Phi2)
    Ah0 = -(np.conj(Ky) * Ph2 - np.conj(Kz) * Ph1) / K2_safe
    Ah1 = -(np.conj(Kz) * Ph0 - np.conj(Kx) * Ph2) / K2_safe
    Ah2 = -(np.conj(Kx) * Ph1 - np.conj(Ky) * Ph0) / K2_safe
    Ah0[0, 0, 0] = Ah1[0, 0, 0] = Ah2[0, 0, 0] = 0.0
    p0 = np.exp(0.5j * (ty + tz - tx))
    p1 = np.exp(0.5j * (tz + tx - ty))
    p2 = np.exp(0.5j * (tx + ty - tz))
    dot = np.real(np.sum(Ah0 * p0 * np.conj(Ph0) + Ah1 * p1 * np.conj(Ph1) + Ah2 * p2 * np.conj(Ph2))) / (N ** 3)
    return float(dot / (16.0 * np.pi ** 2))


# ==============================================================================
# 4. RELAXATION DRIVERS (DIRICHLET AMBIENT & PERIODIC/TWISTED LOBE-BINDING)
# ==============================================================================
def relax_uniform(kind, L_box, N=56, steps=220, scale=3.6, brho_env=0.0, bc="dirichlet",
                  beta=BETA_MH, dtfac=0.09, max_dth=0.035, do_derrick_opt=False):
    B = UniformBox(N, L_box)
    h = B.h
    r_taper = 0.44 * L_box
    n0 = Q16.make_initial(kind, B, scale=scale, r_taper=r_taper)
    n = torch.from_numpy(n0).float()
    melted = (brho_env < 0.0)
    u_inf = 0.0 if melted else 1.0 / (1.0 + brho_env)
    u = torch.full((N, N, N), u_inf, dtype=torch.float32)

    dirichlet = (bc == "dirichlet")
    twist_xy = (bc == "twist")
    fm = TR.frozen_mask(N) if dirichlet else None
    fmf = fm[None].expand(3, N, N, N) if dirichlet else None
    fz = n.clone() if dirichlet else None
    ufz = torch.full_like(u, u_inf) if dirichlet else None

    def eval_fn(nn, uu, hh):
        if dirichlet:
            return energy_grad_dirichlet_avg(nn, uu, hh, LAM, beta, MU, brho_env)
        return energy_grad_periodic_avg(nn, uu, hh, LAM, beta, MU, brho_env, twist_xy=twist_xy)

    dV = h ** 3
    m = dV
    mu_mass = (4.0 * MU) * dV
    dt = dtfac * h
    dt_max = dt
    E, p, Gn, Gu = eval_fn(n, u, h)
    an = -TR.project(Gn, n) / m
    au = torch.zeros_like(u) if melted else (-Gu) / mu_mass
    if dirichlet:
        an = an.masked_fill(fmf, 0)
        au = au.masked_fill(fm, 0)
    vn = torch.zeros_like(n)
    vu = torch.zeros_like(u)
    Eprev = E
    t0 = time.time()
    nrej = 0
    for s in range(1, steps + 1):
        vn = vn + 0.5 * dt * an
        if not melted:
            vu = vu + 0.5 * dt * au
        if float((vn * an).sum() + (0.0 if melted else (vu * au).sum())) < 0.0:
            vn.zero_(); vu.zero_()
        dn = dt * vn
        du = dt * vu
        dmax = max(float(dn.norm(dim=0).max()), 0.0 if melted else float(du.abs().max()))
        if dmax > max_dth:
            fac = max_dth / dmax
            dn = dn * fac; du = du * fac
            vn = dn / dt; vu = du / dt
        n_new = TR.renorm(n + dn)
        u_new = u if melted else (u + du).clamp(0.0, 1.5)
        if dirichlet:
            n_new = torch.where(fmf, fz, n_new)
            if not melted:
                u_new = torch.where(fm, ufz, u_new)
        E_new, p_new, Gn_new, Gu_new = eval_fn(n_new, u_new, h)
        if E_new > Eprev * (1.0 + 1e-5) or not math.isfinite(E_new):
            nrej += 1
            vn.zero_(); vu.zero_()
            dt *= 0.5
            if dt < 1e-6:
                break
            continue
        an_new = -TR.project(Gn_new, n_new) / m
        au_new = torch.zeros_like(u) if melted else (-Gu_new) / mu_mass
        if dirichlet:
            an_new = an_new.masked_fill(fmf, 0)
            au_new = au_new.masked_fill(fm, 0)
        vn = vn + 0.5 * dt * an_new
        if not melted:
            vu = vu + 0.5 * dt * au_new
        if float((vn * an_new).sum() + (0.0 if melted else (vu * au_new).sum())) < 0.0:
            vn.zero_(); vu.zero_()
        n, u, E, p, an, au, Eprev = n_new, u_new, E_new, p_new, an_new, au_new, E_new
        dt = min(dt_max, dt * 1.05)

    n64, u64 = n.double(), u.double()
    E64, p64, _, _ = eval_fn(n64, u64, h)
    n_np = n64.numpy()
    QH = whitehead_hopf_fft(n_np, twist_xy=twist_xy)
    topo = Q16.diagnose_topology(n_np, B)
    n3_face_min = float(min(n_np[2, 0, :, :].min(), n_np[2, -1, :, :].min(),
                            n_np[2, :, 0, :].min(), n_np[2, :, -1, :].min()))
    best_E, best_s, best_D = E64, 1.0, p64["D"]
    if do_derrick_opt:
        for s_val in np.linspace(0.60, 1.85, 16):
            Es, ps, _, _ = eval_fn(n64, u64, h * float(s_val))
            if Es < best_E:
                best_E, best_s, best_D = Es, float(s_val), ps["D"]
    dt_s = time.time() - t0
    lbl = "MELT" if melted else f"{brho_env:4.1f}"
    print(f"  [{kind:10s} {bc:9s} L={L_box:4.1f} brho={lbl}] {dt_s:4.1f}s rej={nrej:2d} | "
          f"E={E64:8.1f} (Eopt={best_E:8.1f}@s={best_s:.2f},D={best_D:+.3f}) | "
          f"QH={QH:+.3f} det={topo['det']:2d} lk={topo['lk']:6.2f} nc={topo['nc']} jmax={topo['jump_max']:.3f} f_n3={n3_face_min:+.3f}",
          flush=True)
    return dict(E=E64, E_opt=best_E, s_opt=best_s, D_opt=best_D, D=p64["D"], QH=QH, topo=topo,
                face_n3min=n3_face_min, umin=float(u.min()), p=p64)


def run_gates():
    print("=" * 104)
    print("GATES M1-M4: Uniform 2-Corner Ambient Legendre Dual, Virial, Periodic/Twisted BC, & FFT Hopf Charge")
    print("=" * 104)
    torch.manual_seed(17)
    N_g = 12
    h_g = 0.65
    n0 = TR.renorm(torch.randn(3, N_g, N_g, N_g, dtype=torch.float64))
    u0 = 0.4 + 0.3 * torch.rand(N_g, N_g, N_g, dtype=torch.float64)
    vn = TR.project(torch.randn_like(n0), n0)
    vu = torch.randn_like(u0)
    vu_int = vu.clone()
    vu_int[0, :, :] = vu_int[-1, :, :] = vu_int[:, 0, :] = vu_int[:, -1, :] = vu_int[:, :, 0] = vu_int[:, :, -1] = 0.0
    e = 1e-6

    # Gate M1 & M2: Uniform Dirichlet ambient-density FD gradient & Derrick virial
    E0, p0, Gn, Gu = energy_grad_dirichlet_avg(n0, u0, h_g, LAM, BETA_MH, MU, brho_env=1.5)
    rn = abs((energy_grad_dirichlet_avg(TR.renorm(n0 + e * vn), u0, h_g, LAM, BETA_MH, MU, 1.5)[0]
              - energy_grad_dirichlet_avg(TR.renorm(n0 - e * vn), u0, h_g, LAM, BETA_MH, MU, 1.5)[0]) / (2 * e)
             - float((Gn * vn).sum())) / abs(float((Gn * vn).sum()))
    ru = abs((energy_grad_dirichlet_avg(n0, u0 + e * vu_int, h_g, LAM, BETA_MH, MU, 1.5)[0]
              - energy_grad_dirichlet_avg(n0, u0 - e * vu_int, h_g, LAM, BETA_MH, MU, 1.5)[0]) / (2 * e)
             - float((Gu * vu_int).sum())) / abs(float((Gu * vu_int).sum()))
    assert rn < 1e-7 and ru < 1e-7, f"Gate M1 failed: rn={rn}, ru={ru}"
    print(f"  [PASS M1] Uniform Dirichlet ambient-density FD gradient: rel_n={rn:.2e}, rel_u={ru:.2e}")

    ds = 1e-5
    dE_fd = (energy_grad_dirichlet_avg(n0, u0, h_g * (1.0 + ds), LAM, BETA_MH, MU, 1.5)[0]
             - energy_grad_dirichlet_avg(n0, u0, h_g * (1.0 - ds), LAM, BETA_MH, MU, 1.5)[0]) / (2 * ds)
    dE_an = p0["D"] * LAM * p0["J4"]
    rel_d = abs(dE_fd - dE_an) / abs(dE_an)
    assert rel_d < 1e-9, f"Gate M2 failed: rel_d={rel_d}"
    print(f"  [PASS M2] Uniform Dirichlet ambient-density Derrick virial: rel={rel_d:.2e}")

    # Gate M3: Periodic & R_z(pi) xy-twisted periodic FD gradient
    for tw in (False, True):
        _, _, Gn_p, Gu_p = energy_grad_periodic_avg(n0, u0, h_g, LAM, BETA_MH, MU, 1.5, twist_xy=tw)
        rn = abs((energy_grad_periodic_avg(TR.renorm(n0 + e * vn), u0, h_g, LAM, BETA_MH, MU, 1.5, tw)[0]
                  - energy_grad_periodic_avg(TR.renorm(n0 - e * vn), u0, h_g, LAM, BETA_MH, MU, 1.5, tw)[0]) / (2 * e)
                 - float((Gn_p * vn).sum())) / abs(float((Gn_p * vn).sum()))
        ru = abs((energy_grad_periodic_avg(n0, u0 + e * vu, h_g, LAM, BETA_MH, MU, 1.5, tw)[0]
                  - energy_grad_periodic_avg(n0, u0 - e * vu, h_g, LAM, BETA_MH, MU, 1.5, tw)[0]) / (2 * e)
                 - float((Gu_p * vu).sum())) / abs(float((Gu_p * vu).sum()))
        assert rn < 1e-7 and ru < 1e-7, f"Gate M3 failed (twist={tw}): rn={rn}, ru={ru}"
        print(f"  [PASS M3] Periodic BC (twist_xy={str(tw):5s}) FD gradient: rel_n={rn:.2e}, rel_u={ru:.2e}")

    # Gate M4: Exact Berg-Luscher FFT Whitehead Hopf charge at N=48
    B48 = UniformBox(48, 22.0)
    q1 = whitehead_hopf_fft(Q16.make_initial("Q1_lepton", B48, scale=2.5, r_taper=9.7))
    q3r = whitehead_hopf_fft(Q16.make_initial("Q3_ring", B48, scale=2.8, r_taper=9.7))
    q3t = whitehead_hopf_fft(Q16.make_initial("Q3_trefoil", B48, scale=3.2, r_taper=9.7))
    print(f"  [PASS M4] Berg-Luscher FFT Whitehead Hopf charge (N=48): Q1={q1:+.4f}, Q3_ring={q3r:+.4f}, Q3_trefoil={q3t:+.4f}")
    assert abs(abs(q1) - 1.0) < 0.05 and abs(abs(q3r) - 3.0) < 0.05 and abs(abs(q3t) - 3.0) < 0.05


def main():
    torch.set_num_threads(4)
    which = sys.argv[1] if len(sys.argv) > 1 else "all"
    run_gates()

    if which in ("1", "all"):
        print("\n" + "=" * 116)
        print("EXP 1: AMBIENT QGP DENSITY FEEDBACK SWEEP (Uniform N=52, L=21.0, h=0.404 everywhere, FLIPS4, 180 steps)")
        print("  Exact Legendre dual: u_inf = 1/(1 + beta*rho_env); MELT = u_inf = 0 (pure J_2a + lam*J_4)")
        print("=" * 116)
        exp1 = {}
        for brho in [0.0, 1.0, 5.0, 15.0, -1.0]:
            r1  = relax_uniform("Q1_lepton",  21.0, N=52, steps=180, scale=3.2, brho_env=brho, bc="dirichlet", do_derrick_opt=True)
            r3r = relax_uniform("Q3_ring",    21.0, N=52, steps=180, scale=3.5, brho_env=brho, bc="dirichlet", do_derrick_opt=True)
            r3t = relax_uniform("Q3_trefoil", 21.0, N=52, steps=180, scale=3.8, brho_env=brho, bc="dirichlet", do_derrick_opt=True)
            exp1[brho] = (r1, r3r, r3t)

        print("\n--- EXP 1 SUMMARY: ISOLATED ENERGETIC HIERARCHY vs AMBIENT QGP DENSITY beta*rho_env ---")
        print("  beta*rho_env |  u_inf  |  E_opt(Q1)  3*E(Q1)  E_opt(ring) E_opt(tref) | tref/ring  tref/(3Q1)  ring/(3Q1) | tref: QH_fft  det   lk   r_eq")
        print("  " + "-" * 130)
        for brho, (r1, r3r, r3t) in exp1.items():
            lbl = "MELT(u=0)" if brho < 0 else f"{brho:9.2f}"
            uinf = 0.0 if brho < 0 else 1.0 / (1.0 + brho)
            e1, er, et = r1["E_opt"], r3r["E_opt"], r3t["E_opt"]
            req = r3t["s_opt"] * r3t["topo"]["r_mean"]
            print(f"  {lbl:>12s} |  {uinf:5.3f}  | {e1:9.1f} {3*e1:8.1f}  {er:10.1f}  {et:10.1f} | "
                  f"  {et/er:7.4f}     {et/(3*e1):7.4f}     {er/(3*e1):7.4f} |      {r3t['QH']:+6.3f}   {r3t['topo']['det']:3d}  {r3t['topo']['lk']:6.2f}  {req:5.2f}")

    if which in ("2", "all"):
        print("\n" + "=" * 116)
        print("EXP 2: DENSE QGP LOBE-BINDING LATTICE (Uniform Periodic vs R_z(pi) xy-Twisted, N=48, FLIPS4, 180 steps)")
        print("  Comparing Q3_trefoil(L), Q3_ring(L), and 3*Q1_lepton(L/3^(1/3)) at EQUAL Hopf-charge density n_H = 3/L^3!")
        print("=" * 116)
        exp2 = []
        configs = [
            (22.0, "periodic", 0.0, 3.8),
            (15.0, "periodic", 0.0, 3.4),
            (15.0, "twist",    0.0, 3.4),
            (12.0, "periodic", 0.0, 2.8),
            (12.0, "twist",    0.0, 2.8),
            (10.0, "twist",    0.0, 2.4),
            (15.0, "twist",    5.0, 3.4),
            (12.0, "twist",    5.0, 2.8),
        ]
        for L_box, bc, brho, sc_tref in configs:
            L_q1 = L_box / (3.0 ** (1.0 / 3.0))
            sc_q1 = sc_tref * 0.72
            sc_rg = sc_tref * 0.86
            r1  = relax_uniform("Q1_lepton",  L_q1,  N=48, steps=180, scale=sc_q1,   brho_env=brho, bc=bc)
            r3r = relax_uniform("Q3_ring",    L_box, N=48, steps=180, scale=sc_rg,   brho_env=brho, bc=bc)
            r3t = relax_uniform("Q3_trefoil", L_box, N=48, steps=180, scale=sc_tref, brho_env=brho, bc=bc)
            exp2.append((L_box, bc, brho, r1, r3r, r3t))

        print("\n--- EXP 2 SUMMARY: EQUAL-DENSITY MULTI-SOLITON LATTICE (Lobe-to-Lobe Packing & Ambient Feedback) ---")
        print("    L_box  BC       brho |  3*E(Q1)  E(ring)  E(tref) | tref/ring  tref/(3Q1) | tref: QH_fft  det   lk   face_n3min")
        print("  " + "-" * 114)
        for L_box, bc, brho, r1, r3r, r3t in exp2:
            e31, er, et = 3.0 * r1["E"], r3r["E"], r3t["E"]
            print(f"    {L_box:5.1f}  {bc:8s} {brho:4.1f} | {e31:8.1f} {er:8.1f} {et:8.1f} | "
                  f"  {et/er:7.4f}     {et/e31:7.4f} |      {r3t['QH']:+6.3f}   {r3t['topo']['det']:3d}  {r3t['topo']['lk']:6.2f}   {r3t['face_n3min']:+.3f}")


if __name__ == "__main__":
    main()
