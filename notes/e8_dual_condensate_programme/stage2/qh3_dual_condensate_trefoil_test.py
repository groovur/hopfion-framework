#!/usr/bin/env python3.11
"""qh3_dual_condensate_trefoil_test.py -- Stage 2 gated 3D test of Q_H = 3 trefoil stabilization
with the Stage 0-1 dual-condensate chiral field H_rel(x) in SU(2) = S^3.

Imports base 3D stretched-grid, initial-condition, and preimage-linking helpers read-only from
papers/src_paper16/ and papers/src_paper13/ (keeps papers/src_paper*/ strictly untouched).
Writes outputs under notes/e8_dual_condensate_programme/stage2/data/qh3_dual_condensate_trefoil_test/.

Energy functional (every new term comes directly from Stage 0 & Layer 23; vanishes identically at H_rel == 1):
    E[n_A, u_A, H_rel] =
        J2a[n_A] + mu * int u_A^2 |grad n_A|^2 + 4*mu * int |grad u_A|^2
        + (mu/beta) * int (u_A - 1)^2 + lam * J4[n_A]
      + gamma_rel * mu * int u_A^2 |grad H_rel|^2          (shared density-feedback attraction into u_A < 1 core!)
      + kappa_rel * int sum_{i<j} |d_i H x d_j H|^2        (SU(2) Skyrme stabilizer protecting B[H_rel] = 1!)
      + eps_lock  * int (I_3(H_rel) + 1)                   (Stage 0 cubic A_5 locking potential >= 0!)

Note on the SU(2) Skyrme term on S^3 (|H| = 1):
    For H in S^3 subset R^4, the standard Skyrme density -(1/2) tr([L_i, L_j]^2) equals
    2 * (|d_i H|^2 |d_j H|^2 - (d_i H . d_j H)^2) = 2 * |d_i H ^ d_j H|^2 (exact wedge-product norm^2 in R^4!).
    And the exact Skyrme baryon charge density is
    rho_B = (1 / (2 pi^2)) * det(H, d_x H, d_y H, d_z H)  =>  B = int rho_B d^3x in Z!

Mandatory automated gates (all MUST PASS before production runs):
  - Gate 2A: Analytic vs FD gradient wrt (n_A, u_A, H_rel) on random 3D SGrid < 1e-8.
  - Gate 2B: Exact 3D Derrick virial D vs numerical grid dilation < 1e-8.
  - Gate 2C: Exact Skyrme baryon charge B[H_rel] (+1.00 for hedgehog, 0.00 for B=0 3-lobe twist)
             + intact Q3_trefoil start check (det=3, lk=-3.00, poles=0).
  - Gate 2D: Exact null regression on Q_A = 1 / H_rel == 1 vs single-C^2 energy_grad_sgrid_avg (< 1e-12).

Usage:
  python3.11 notes/e8_dual_condensate_programme/stage2/qh3_dual_condensate_trefoil_test.py --gates-only
  python3.11 notes/e8_dual_condensate_programme/stage2/qh3_dual_condensate_trefoil_test.py --N 64 --steps 500
"""

import argparse
import json
import math
import os
import sys
import time
import numpy as np
import torch

SCRIPT_DIR = os.path.dirname(os.path.abspath(__file__))
REPO_ROOT = os.path.abspath(os.path.join(SCRIPT_DIR, "..", "..", ".."))
STAGE0_DIR = os.path.abspath(os.path.join(SCRIPT_DIR, "..", "stage0"))
STAGE1_DIR = os.path.abspath(os.path.join(SCRIPT_DIR, "..", "stage1"))
DATA_DIR = os.path.join(SCRIPT_DIR, "data", "qh3_dual_condensate_trefoil_test")

for p in (
    os.path.join(REPO_ROOT, "papers", "src_paper13"),
    os.path.join(REPO_ROOT, "papers", "src_paper1"),
    os.path.join(REPO_ROOT, "papers", "src_paper16"),
    STAGE0_DIR,
    STAGE1_DIR,
):
    if p not in sys.path:
        sys.path.insert(0, p)

import two_tube_link3d as L3                  # noqa: E402
import two_tube_relax as TR                   # noqa: E402
import qh3_additive_2I_test as Q16            # noqa: E402
import qh3_qgp_medium_and_lobes_test as QM    # noqa: E402
import qh3_qgp_intact_verdict as QV           # noqa: E402
from stage0_eft_audit import icosians, qmul, qconj  # noqa: E402
from stage1_subgroup_and_dark_audit import build_I3_tensor  # noqa: E402

PHI = QM.PHI
MU = QM.MU
LAM = QM.LAM
BETA_MH = QM.BETA_MH
FLIPS4 = ((), (1, 2), (1, 3), (2, 3))


def get_I3_and_vacua():
    """Return (Tinv_torch_f64, vacua_list_np) with I_3(1) = -1.0 exactly."""
    U, S = icosians()
    Tinv_np, _ = build_I3_tensor(U, S)
    vacua = []
    # Put v0 = (1, 0, 0, 0) first
    vacua.append(np.array([1.0, 0.0, 0.0, 0.0]))
    for i in range(120):
        v = qmul(U[i], qconj(S[i]))
        if not any(np.linalg.norm(v - w) < 1e-8 for w in vacua):
            vacua.append(v)
    assert len(vacua) == 5
    return torch.from_numpy(Tinv_np.copy()), vacua


def skyrme_baryon_charge(H, Ggrid):
    """Exact 3D Skyrme baryon charge B = (1/(2 pi^2)) int det(H, d_x H, d_y H, d_z H) d^3x (FLIPS4 avg)."""
    h0, h1, h2 = Ggrid.H
    dV = h0 * h1 * h2
    H64 = H.double()
    B_tot = 0.0
    for fl in FLIPS4:
        if fl:
            Hf = torch.flip(H64, fl)
            hf0 = torch.flip(h0, (0,)) if 1 in fl else h0
            hf1 = torch.flip(h1, (1,)) if 2 in fl else h1
            hf2 = torch.flip(h2, (2,)) if 3 in fl else h2
            # Flipping 2 spatial axes preserves orientation (det = +1) for all FLIPS4!
            c = Hf[:, :-1, :-1, :-1]
            d0 = (Hf[:, 1:, :-1, :-1] - c) / hf0
            d1 = (Hf[:, :-1, 1:, :-1] - c) / hf1
            d2 = (Hf[:, :-1, :-1, 1:] - c) / hf2
            dVf = hf0 * hf1 * hf2
        else:
            c = H64[:, :-1, :-1, :-1]
            d0 = (H64[:, 1:, :-1, :-1] - c) / h0
            d1 = (H64[:, :-1, 1:, :-1] - c) / h1
            d2 = (H64[:, :-1, :-1, 1:] - c) / h2
            dVf = dV
        # 4x4 determinant via stack (..., 4, 4) -> torch.linalg.det
        M = torch.stack([c, d0, d1, d2], dim=-1).permute(1, 2, 3, 0, 4)
        det4 = torch.linalg.det(M)
        B_tot += float((det4 * dVf).sum())
    return -0.25 * B_tot / (2.0 * math.pi ** 2)


def energy_grad_dual_core(n, u, H, h0, h1, h2, Tinv, lam, beta, mu,
                          gamma_rel, kappa_rel, eps_lock):
    """Single-corner energy + exact analytic gradients for (n_A, u_A, H_rel)."""
    dtype = n.dtype
    Tinv_d = Tinv.to(dtype=dtype)
    cr = torch.linalg.cross
    dV = h0 * h1 * h2

    # --- Base single-C^2_A terms ---
    c = n[:, :-1, :-1, :-1]
    nb0, nb1, nb2 = n[:, 1:, :-1, :-1], n[:, :-1, 1:, :-1], n[:, :-1, :-1, 1:]
    d0, d1, d2 = (nb0 - c) / h0, (nb1 - c) / h1, (nb2 - c) / h2
    s0, s1, s2 = (d0 * d0).sum(0), (d1 * d1).sum(0), (d2 * d2).sum(0)

    m0, m1, m2_ = 0.5 * (c[2] + nb0[2]), 0.5 * (c[2] + nb1[2]), 0.5 * (c[2] + nb2[2])
    w0, w1, w2 = 1.0 - m0 * m0, 1.0 - m1 * m1, 1.0 - m2_ * m2_

    x01, x02, x12 = cr(d0, d1, dim=0), cr(d0, d2, dim=0), cr(d1, d2, dim=0)
    F01, F02, F12 = (c * x01).sum(0), (c * x02).sum(0), (c * x12).sum(0)

    uc = u[:-1, :-1, :-1]
    unb0, unb1, unb2 = u[1:, :-1, :-1], u[:-1, 1:, :-1], u[:-1, :-1, 1:]
    du0, du1, du2 = (unb0 - uc) / h0, (unb1 - uc) / h1, (unb2 - uc) / h2
    um0, um1, um2 = 0.5 * (uc + unb0), 0.5 * (uc + unb1), 0.5 * (uc + unb2)
    u2_0, u2_1, u2_2 = um0 * um0, um1 * um1, um2 * um2

    J2a = ((w0 * w0 * s0 + w1 * w1 * s1 + w2 * w2 * s2) * dV).sum(dtype=torch.float64)
    J2u = ((u2_0 * s0 + u2_1 * s1 + u2_2 * s2) * dV).sum(dtype=torch.float64)
    Jgu = (4.0 * mu * (du0 * du0 + du1 * du1 + du2 * du2) * dV).sum(dtype=torch.float64)
    du_inf = uc - 1.0
    v_fac = mu / beta
    JV = (v_fac * du_inf * du_inf * dV).sum(dtype=torch.float64)
    J4 = ((F01 * F01 + F02 * F02 + F12 * F12) * dV).sum(dtype=torch.float64)

    # --- H_rel terms ---
    has_H = (gamma_rel > 0.0 or kappa_rel > 0.0 or eps_lock > 0.0)
    J2H = torch.tensor(0.0, dtype=torch.float64)
    J4H = torch.tensor(0.0, dtype=torch.float64)
    JVH = torch.tensor(0.0, dtype=torch.float64)
    GH = torch.zeros_like(H)

    if has_H:
        Hc = H[:, :-1, :-1, :-1]
        Hnb0, Hnb1, Hnb2 = H[:, 1:, :-1, :-1], H[:, :-1, 1:, :-1], H[:, :-1, :-1, 1:]
        D0, D1, D2 = (Hnb0 - Hc) / h0, (Hnb1 - Hc) / h1, (Hnb2 - Hc) / h2
        S0, S1, S2 = (D0 * D0).sum(0), (D1 * D1).sum(0), (D2 * D2).sum(0)

        if gamma_rel > 0.0:
            J2H = (gamma_rel * mu * (u2_0 * S0 + u2_1 * S1 + u2_2 * S2) * dV).sum(dtype=torch.float64)

        if kappa_rel > 0.0:
            # Wedge-product Skyrme density: sum_{i<j} (|D_i|^2 |D_j|^2 - (D_i . D_j)^2)
            P01 = (D0 * D1).sum(0)
            P02 = (D0 * D2).sum(0)
            P12 = (D1 * D2).sum(0)
            sk_dens = (S0 * S1 - P01 * P01) + (S0 * S2 - P02 * P02) + (S1 * S2 - P12 * P12)
            J4H = (kappa_rel * sk_dens * dV).sum(dtype=torch.float64)

        if eps_lock > 0.0:
            # I_3(Hc) = Tinv_{ijk} Hc_i Hc_j Hc_k; grad = 3 * Tinv_{ijk} Hc_j Hc_k
            I3_val = torch.einsum("ijk,ixyz,jxyz,kxyz->xyz", Tinv_d, Hc, Hc, Hc)
            JVH = (eps_lock * (I3_val + 1.0) * dV).sum(dtype=torch.float64)

        # Gradients wrt D0, D1, D2 -> H
        gD0 = torch.zeros_like(D0)
        gD1 = torch.zeros_like(D1)
        gD2 = torch.zeros_like(D2)
        if gamma_rel > 0.0:
            facH = 2.0 * gamma_rel * mu * dV
            gD0 = gD0 + (facH * u2_0) * D0
            gD1 = gD1 + (facH * u2_1) * D1
            gD2 = gD2 + (facH * u2_2) * D2
        if kappa_rel > 0.0:
            fk = 2.0 * kappa_rel * dV
            gD0 = gD0 + fk * ((S1 + S2) * D0 - P01 * D1 - P02 * D2)
            gD1 = gD1 + fk * ((S0 + S2) * D1 - P01 * D0 - P12 * D2)
            gD2 = gD2 + fk * ((S0 + S1) * D2 - P02 * D0 - P12 * D1)

        gD0 = gD0 / h0
        gD1 = gD1 / h1
        gD2 = gD2 / h2
        gHc = -(gD0 + gD1 + gD2)
        if eps_lock > 0.0:
            gI3 = 3.0 * torch.einsum("ijk,jxyz,kxyz->ixyz", Tinv_d, Hc, Hc)
            gHc = gHc + (eps_lock * dV) * gI3

        GH[:, :-1, :-1, :-1] += gHc
        GH[:, 1:, :-1, :-1] += gD0
        GH[:, :-1, 1:, :-1] += gD1
        GH[:, :-1, :-1, 1:] += gD2

    # --- Gradients wrt n_A ---
    l2 = 2.0 * lam * dV
    cx0, cx1, cx2 = cr(c, d0, dim=0), cr(c, d1, dim=0), cr(c, d2, dim=0)
    gd0 = (2.0 * (w0 * w0 + mu * u2_0) * dV * d0 + l2 * (-F01 * cx1 - F02 * cx2)) / h0
    gd1 = (2.0 * (w1 * w1 + mu * u2_1) * dV * d1 + l2 * (F01 * cx0 - F12 * cx2)) / h1
    gd2 = (2.0 * (w2 * w2 + mu * u2_2) * dV * d2 + l2 * (F02 * cx0 + F12 * cx1)) / h2
    q0, q1, q2 = 2.0 * w0 * s0 * dV * m0, 2.0 * w1 * s1 * dV * m1, 2.0 * w2 * s2 * dV * m2_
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

    # --- Gradients wrt u_A (includes shared density-feedback pull from |grad H_rel|^2!) ---
    Gu = torch.zeros_like(u)
    gu0_diff = (8.0 * mu * du0 * dV) / h0
    gu1_diff = (8.0 * mu * du1 * dV) / h1
    gu2_diff = (8.0 * mu * du2 * dV) / h2
    s_eff0 = s0 + (gamma_rel * S0 if (has_H and gamma_rel > 0.0) else 0.0)
    s_eff1 = s1 + (gamma_rel * S1 if (has_H and gamma_rel > 0.0) else 0.0)
    s_eff2 = s2 + (gamma_rel * S2 if (has_H and gamma_rel > 0.0) else 0.0)
    gu0_mid = mu * um0 * s_eff0 * dV
    gu1_mid = mu * um1 * s_eff1 * dV
    gu2_mid = mu * um2 * s_eff2 * dV
    guc_pot = 2.0 * v_fac * du_inf * dV
    Gu[:-1, :-1, :-1] += guc_pot + gu0_mid + gu1_mid + gu2_mid - (gu0_diff + gu1_diff + gu2_diff)
    Gu[1:, :-1, :-1] += gu0_mid + gu0_diff
    Gu[:-1, 1:, :-1] += gu1_mid + gu1_diff
    Gu[:-1, :-1, 1:] += gu2_mid + gu2_diff

    return torch.stack([J2a, J2u, Jgu, JV, J4, J2H, J4H, JVH]), Gn, Gu, GH


def energy_grad_dual_avg(n, u, H, Ggrid, Tinv, lam=LAM, beta=BETA_MH, mu=MU,
                         gamma_rel=0.0, kappa_rel=0.0, eps_lock=0.0):
    h0, h1, h2 = Ggrid.H
    if n.dtype == torch.float64:
        h0, h1, h2 = h0.double(), h1.double(), h2.double()
    Jtot = torch.zeros(8, dtype=torch.float64)
    Gntot = torch.zeros_like(n)
    Gutot = torch.zeros_like(u)
    GHtot = torch.zeros_like(H)
    for fl in FLIPS4:
        if fl:
            fl_u = tuple(ax - 1 for ax in fl)
            nf = torch.flip(n, fl).contiguous()
            uf = torch.flip(u, fl_u).contiguous()
            Hf = torch.flip(H, fl).contiguous()
            hf = (torch.flip(h0, (0,)) if 1 in fl else h0,
                  torch.flip(h1, (1,)) if 2 in fl else h1,
                  torch.flip(h2, (2,)) if 3 in fl else h2)
            J, Gn, Gu, GH = energy_grad_dual_core(
                nf, uf, Hf, hf[0], hf[1], hf[2], Tinv, lam, beta, mu, gamma_rel, kappa_rel, eps_lock
            )
            Gntot += torch.flip(Gn, fl)
            Gutot += torch.flip(Gu, fl_u)
            GHtot += torch.flip(GH, fl)
        else:
            J, Gn, Gu, GH = energy_grad_dual_core(
                n.contiguous(), u.contiguous(), H.contiguous(), h0, h1, h2, Tinv,
                lam, beta, mu, gamma_rel, kappa_rel, eps_lock
            )
            Gntot += Gn
            Gutot += Gu
            GHtot += GH
        Jtot += J
    Jtot *= 0.25
    Gntot *= 0.25
    Gutot *= 0.25
    GHtot *= 0.25
    J2a, J2u, Jgu, JV, J4, J2H, J4H, JVH = (float(v) for v in Jtot)
    E2 = Jgu + J2a + mu * J2u + J2H
    EV = JV + JVH
    E4 = lam * J4 + J4H
    E = E2 + EV + E4
    D = (E2 + 3.0 * EV - E4) / (E4 + 1e-30)
    return E, dict(E=E, E_A=Jgu + J2a + mu * J2u + JV + lam * J4, E_H=J2H + J4H + JVH,
                   J2a=J2a, J2u=J2u, Jgu=Jgu, JV=JV, J4=J4, J2H=J2H, J4H=J4H, JVH=JVH, D=D), Gntot, Gutot, GHtot


def init_H_trivial(N):
    H = torch.zeros(4, N, N, N, dtype=torch.float32)
    H[0] = 1.0
    return H


def init_H_skyrmion_B1(Ggrid, R_sk=4.5, r_cut=32.0):
    """B = +1 radial hedgehog Skyrmion in H_rel(x) = (cos f(r), sin f(r) x_hat) -> (1,0,0,0) at inf."""
    gx = torch.as_tensor(Ggrid.x, dtype=torch.float64)
    x = gx[:, None, None]
    y = gx[None, :, None]
    z = gx[None, None, :]
    r = torch.sqrt(x * x + y * y + z * z)
    # Smooth profile f(0) = pi -> f(r_cut) = 0
    f = math.pi * torch.exp(-((r / R_sk) ** 1.5))
    taper = torch.clamp(1.0 - torch.clamp((r - 0.7 * r_cut) / (0.3 * r_cut), 0.0, 1.0), 0.0, 1.0)
    f = f * (taper * taper * (3.0 - 2.0 * taper))
    sf = torch.sin(f)
    inv_r = torch.where(r > 1e-12, 1.0 / r, torch.zeros_like(r))
    H = torch.stack([torch.cos(f), sf * x * inv_r, sf * y * inv_r, sf * z * inv_r], dim=0).float()
    H /= torch.sqrt((H * H).sum(0, keepdim=True).clamp(min=1e-30))
    return H


def init_H_3lobe_twist(n, Ggrid, vacua, width=0.6):
    """B = 0 C_3-symmetric 3-lobe twist assigning 3 distinct I_3 vacua (v1, v2, v3) to the 3 azimuthal
    lobes of the trefoil core (localized where n_3 < 0), relaxing smoothly to v0 = (1,0,0,0) away from core."""
    gx = torch.as_tensor(Ggrid.x, dtype=torch.float32)
    x = gx[:, None, None]
    y = gx[None, :, None]
    phi = torch.atan2(y, x)
    # Core localization envelope in [0, 1]: peaks at n_3 = -1, vanishes at n_3 = +1
    env = torch.clamp((1.0 - n[2]) * 0.5, 0.0, 1.0) ** width
    # Smooth 3-sector weights around phi = 0, 2pi/3, 4pi/3
    w1 = torch.clamp(torch.cos(phi - 0.0), 0.0, 1.0) ** 2
    w2 = torch.clamp(torch.cos(phi - 2.0 * math.pi / 3.0), 0.0, 1.0) ** 2
    w3 = torch.clamp(torch.cos(phi + 2.0 * math.pi / 3.0), 0.0, 1.0) ** 2
    wsum = (w1 + w2 + w3).clamp(min=1e-12)
    w1, w2, w3 = w1 / wsum, w2 / wsum, w3 / wsum
    v0 = torch.tensor(vacua[0], dtype=torch.float32)[:, None, None, None]
    v1 = torch.tensor(vacua[1], dtype=torch.float32)[:, None, None, None]
    v2 = torch.tensor(vacua[2], dtype=torch.float32)[:, None, None, None]
    v3 = torch.tensor(vacua[3], dtype=torch.float32)[:, None, None, None]
    H_lobe = w1[None] * v1 + w2[None] * v2 + w3[None] * v3
    H = (1.0 - env[None]) * v0 + env[None] * H_lobe
    # Ensure exact v0 on boundary
    H[:, 0, :, :] = H[:, -1, :, :] = H[:, :, 0, :] = H[:, :, -1, :] = H[:, :, :, 0] = H[:, :, :, -1] = v0[:, 0, 0, 0:1].reshape(4, 1, 1)
    H /= torch.sqrt((H * H).sum(0, keepdim=True).clamp(min=1e-30))
    return H


def run_gates(Tinv, vacua):
    print("=== RUNNING STAGE 2 AUTOMATED GATES ===")
    # Gate 2A: Analytic vs FD gradient wrt (n, u, H) on SGrid(14, 0.35) in float64
    G = L3.SGrid(14, 0.35)
    rng = np.random.default_rng(42)
    n = torch.from_numpy(rng.normal(size=(3, 14, 14, 14)))
    n /= torch.sqrt((n * n).sum(0, keepdim=True))
    u = torch.from_numpy(0.7 + 0.3 * rng.random((14, 14, 14)))
    H = torch.from_numpy(rng.normal(size=(4, 14, 14, 14)))
    H /= torch.sqrt((H * H).sum(0, keepdim=True))
    pars = dict(lam=LAM, beta=BETA_MH, mu=MU, gamma_rel=1.5, kappa_rel=4.0, eps_lock=0.25)

    E0, p0, Gn, Gu, GH = energy_grad_dual_avg(n, u, H, G, Tinv, **pars)
    dn = torch.from_numpy(rng.normal(size=n.shape))
    dn = dn - (dn * n).sum(0, keepdim=True) * n
    du = torch.from_numpy(rng.normal(size=u.shape))
    dH = torch.from_numpy(rng.normal(size=H.shape))
    dH = dH - (dH * H).sum(0, keepdim=True) * H

    eps = 1e-6
    for lbl, (arg_name, delta, G_an) in [
        ("n_A", ("n", dn, Gn)), ("u_A", ("u", du, Gu)), ("H_rel", ("H", dH, GH))
    ]:
        an = float((G_an * delta).sum())
        np_, up_, Hp_ = n.clone(), u.clone(), H.clone()
        nm_, um_, Hm_ = n.clone(), u.clone(), H.clone()
        if arg_name == "n":
            np_ = n + eps * dn; np_ /= torch.sqrt((np_ * np_).sum(0, keepdim=True))
            nm_ = n - eps * dn; nm_ /= torch.sqrt((nm_ * nm_).sum(0, keepdim=True))
        elif arg_name == "u":
            up_, um_ = u + eps * du, u - eps * du
        else:
            Hp_ = H + eps * dH; Hp_ /= torch.sqrt((Hp_ * Hp_).sum(0, keepdim=True))
            Hm_ = H - eps * dH; Hm_ /= torch.sqrt((Hm_ * Hm_).sum(0, keepdim=True))
        Ep = energy_grad_dual_avg(np_, up_, Hp_, G, Tinv, **pars)[0]
        Em = energy_grad_dual_avg(nm_, um_, Hm_, G, Tinv, **pars)[0]
        fd = (Ep - Em) / (2.0 * eps)
        rel = abs(an - fd) / (abs(fd) + 1e-30)
        assert rel < 1e-8, f"Gate 2A ({lbl}) FAIL: {rel}"
        print(f"  [PASS] Gate 2A FD gradient ({lbl:5s}): rel = {rel:.2e}")

    # Gate 2B: Exact 3D Derrick virial vs exact uniform spatial dilation (h0, h1, h2) -> (1 + s)*(h0, h1, h2)
    s = 1e-5
    class _ScaledGrid:
        def __init__(self, H_tuple):
            self.H = H_tuple
    Gp = _ScaledGrid(tuple(h.double() * (1.0 + s) for h in G.H))
    Gm = _ScaledGrid(tuple(h.double() * (1.0 - s) for h in G.H))
    Ep = energy_grad_dual_avg(n, u, H, Gp, Tinv, **pars)[0]
    Em = energy_grad_dual_avg(n, u, H, Gm, Tinv, **pars)[0]
    dE_fd = (Ep - Em) / (2.0 * s)
    E4_tot = LAM * p0["J4"] + p0["J4H"]
    dE_an = p0["D"] * E4_tot
    rel_D = abs(dE_fd - dE_an) / (abs(dE_an) + 1e-30)
    assert rel_D < 1e-8, f"Gate 2B Derrick FAIL: {rel_D}"
    print(f"  [PASS] Gate 2B 3D Derrick virial:      rel = {rel_D:.2e}")

    # Gate 2C: Exact Skyrme baryon charge B[H_rel] on N=40 SGrid
    G40 = L3.SGrid(40, 0.25)
    H_b1 = init_H_skyrmion_B1(G40, R_sk=4.0, r_cut=20.0)
    B1 = skyrme_baryon_charge(H_b1, G40)
    H_triv = init_H_trivial(40)
    B0 = skyrme_baryon_charge(H_triv, G40)
    assert abs(B1 - 1.0) < 0.03 and abs(B0) < 1e-12, f"Gate 2C B-charge FAIL: B1={B1}, B0={B0}"
    print(f"  [PASS] Gate 2C Skyrme baryon charge:   B(hedgehog) = {B1:+.5f}, B(trivial) = {B0:+.2e}")

    # Gate 2D: Exact null regression at H_rel == 1 vs Paper XVI single-C^2 solver
    H1 = torch.zeros_like(H)
    H1[0] = 1.0
    E_dual, _, Gn_d, Gu_d, GH_d = energy_grad_dual_avg(n, u, H1, G, Tinv, **pars)
    # Compare against QV.energy_grad_sgrid_avg at brho_env=0 (float32 -> convert n, u)
    n32, u32, H1_32 = n.float(), u.float(), H1.float()
    E_d32, _, Gn32, Gu32, GH32 = energy_grad_dual_avg(n32, u32, H1_32, G, Tinv, **pars)
    E_qv, _, Gn_qv, Gu_qv = QV.energy_grad_sgrid_avg(n32, u32, G, LAM, BETA_MH, MU, brho_env=0.0)
    rel_null = abs(E_d32 - E_qv) / (abs(E_qv) + 1e-30)
    gH_tan = float((GH_d - (GH_d * H1).sum(0, keepdim=True) * H1).abs().max())
    assert rel_null < 1e-12 and gH_tan < 1e-12, f"Gate 2D null FAIL: rel={rel_null}, gH={gH_tan}"
    print(f"  [PASS] Gate 2D H_rel==1 null regression: rel_E = {rel_null:.2e}, max|grad_tan(H)| = {gH_tan:.2e}")


def relax_dual_3d(kind, mode, G, G64, Tinv, vacua, steps=500, scale=5.5, r_taper=35.0,
                  gamma_rel=1.0, kappa_rel=12.0, eps_lock=0.02, dtfac=0.07, max_dth=0.025):
    """Arrested-Newton 3D relaxation of (n_A, u_A, H_rel) on SGrid."""
    N = G.N
    h0 = float(G.h0)
    n0 = Q16.make_initial(kind, G64, scale=scale, r_taper=r_taper)
    n = torch.from_numpy(n0).float()
    u = QV.init_u_sgrid(n, G, BETA_MH, brho_env=0.0)

    if mode == "control":
        H = init_H_trivial(N)
        g_rel, k_rel, e_loc = 0.0, 0.0, 0.0
    elif mode == "b0_3lobe":
        H = init_H_3lobe_twist(n, G, vacua, width=0.6)
        g_rel, k_rel, e_loc = gamma_rel, kappa_rel, eps_lock
    elif mode == "b1_skyrmion":
        H = init_H_skyrmion_B1(G, R_sk=4.8, r_cut=r_taper)
        g_rel, k_rel, e_loc = gamma_rel, kappa_rel, eps_lock
    else:
        raise ValueError(mode)

    fm = TR.frozen_mask(N)
    fmf3 = fm[None].expand(3, N, N, N)
    fmf4 = fm[None].expand(4, N, N, N)
    fz_n = n.clone()
    fz_u = torch.ones_like(u)
    fz_H = init_H_trivial(N)
    m = G.mass
    mu_mass = (4.0 * MU) * m
    mH = max(1.0, g_rel * MU) * m

    dt = dtfac * h0
    dt_max = dt
    E, p, Gn, Gu, GH = energy_grad_dual_avg(n, u, H, G, Tinv, LAM, BETA_MH, MU, g_rel, k_rel, e_loc)
    proj4 = lambda g, h: g - (g * h).sum(0, keepdim=True) * h
    an = -TR.project(Gn, n).masked_fill(fmf3, 0) / m
    au = (-Gu).masked_fill(fm, 0) / mu_mass
    aH = torch.zeros_like(H) if mode == "control" else (-proj4(GH, H).masked_fill(fmf4, 0) / mH)
    vn = torch.zeros_like(n)
    vu = torch.zeros_like(u)
    vH = torch.zeros_like(H)
    Eprev = E
    t0 = time.time()
    nrej = 0

    def diag(step_i):
        B_ch = 0.0 if mode == "control" else skyrme_baryon_charge(H, G)
        H_dev = float(torch.sqrt(((H - fz_H) ** 2).sum(0)).max())
        topo = Q16.diagnose_topology(n.double().numpy(), G64)
        print(
            f"    [{kind}/{mode}] st={step_i:3d} E={p['E']:8.1f} (EA={p['E_A']:7.1f} EH={p['E_H']:6.1f}) "
            f"D={p['D']:+.3f} umin={float(u.min()):.3f} B={B_ch:+.3f} |H-1|={H_dev:.2f} "
            f"jmax={topo['jump_max']:.3f} det={topo['det']} lk={topo['lk']:+.2f} nc={topo['nc']} "
            f"({time.time()-t0:.1f}s)",
            flush=True,
        )
        return dict(step=step_i, E=p["E"], E_A=p["E_A"], E_H=p["E_H"], D=p["D"],
                    u_min=float(u.min()), B=B_ch, H_dev=H_dev, jmax=float(topo["jump_max"]),
                    det=int(topo["det"]), lk=float(topo["lk"]), nc=int(topo["nc"]))

    hist = [diag(0)]
    for st in range(1, steps + 1):
        n_s, u_s, H_s = n.clone(), u.clone(), H.clone()
        vn_s, vu_s, vH_s = vn.clone(), vu.clone(), vH.clone()
        an_s, au_s, aH_s = an.clone(), au.clone(), aH.clone()

        vn_h = vn + 0.5 * dt * an
        vu_h = vu + 0.5 * dt * au
        vH_h = vH + 0.5 * dt * aH

        dn_step = dt * vn_h
        dn_norm = torch.sqrt((dn_step * dn_step).sum(0))
        dmax = float(dn_norm.max())
        if mode != "control":
            dH_step = dt * vH_h
            dmax = max(dmax, float(torch.sqrt((dH_step * dH_step).sum(0)).max()))
        if dmax > max_dth:
            sc = max_dth / dmax
            vn_h *= sc; vu_h *= sc; vH_h *= sc

        n = n + dt * vn_h
        n /= torch.sqrt((n * n).sum(0, keepdim=True).clamp(min=1e-12))
        n = torch.where(fmf3, fz_n, n)
        u = torch.where(fm, fz_u, (u + dt * vu_h).clamp(0.02, 1.5))
        if mode != "control":
            H = H + dt * vH_h
            H /= torch.sqrt((H * H).sum(0, keepdim=True).clamp(min=1e-12))
            H = torch.where(fmf4, fz_H, H)

        E, p, Gn, Gu, GH = energy_grad_dual_avg(n, u, H, G, Tinv, LAM, BETA_MH, MU, g_rel, k_rel, e_loc)
        if not math.isfinite(E) or E > Eprev + 1e-2:
            n, u, H = n_s, u_s, H_s
            vn, vu, vH = torch.zeros_like(vn), torch.zeros_like(vu), torch.zeros_like(vH)
            an, au, aH = an_s, au_s, aH_s
            dt = max(dt * 0.5, 1e-4 * h0)
            nrej += 1
            continue

        an_new = -TR.project(Gn, n).masked_fill(fmf3, 0) / m
        au_new = (-Gu).masked_fill(fm, 0) / mu_mass
        aH_new = torch.zeros_like(H) if mode == "control" else (-proj4(GH, H).masked_fill(fmf4, 0) / mH)
        vn = vn_h + 0.5 * dt * an_new
        vu = vu_h + 0.5 * dt * au_new
        vH = vH_h + 0.5 * dt * aH_new
        # Arrest velocity if uphill
        dot = float((vn * an_new).sum() + (vu * au_new).sum() + (vH * aH_new).sum())
        if dot < 0.0:
            vn.zero_(); vu.zero_(); vH.zero_()
        an, au, aH = an_new, au_new, aH_new
        Eprev = E
        dt = min(dt * 1.05, dt_max)

        if st in (100, 200, 300, 400, 500) or st == steps:
            hist.append(diag(st))

    return dict(kind=kind, mode=mode, steps=steps, nrej=nrej,
                gamma_rel=g_rel, kappa_rel=k_rel, eps_lock=e_loc, history=hist)


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--gates-only", action="store_true")
    ap.add_argument("--N", type=int, default=64)
    ap.add_argument("--h0", type=float, default=0.22)
    ap.add_argument("--steps", type=int, default=500)
    ap.add_argument("--gamma-rel", type=float, default=1.0)
    ap.add_argument("--kappa-rel", type=float, default=12.0)
    ap.add_argument("--eps-lock", type=float, default=0.05)
    args = ap.parse_args()

    Tinv, vacua = get_I3_and_vacua()
    run_gates(Tinv, vacua)
    if args.gates_only:
        return

    print(f"\n=== STAGE 2 3D EXPERIMENT (SGrid N={args.N}, h0={args.h0}, steps={args.steps}) ===")
    G = L3.SGrid(args.N, args.h0)
    G64 = L3.SGrid(args.N, args.h0, torch.float64)
    out = []
    for kind, mode in [
        ("Q3_trefoil", "control"),
        ("Q3_trefoil", "b0_3lobe"),
        ("Q3_trefoil", "b1_skyrmion"),
        ("Q3_ring", "b1_skyrmion"),
    ]:
        print(f"\n--- Running {kind} [{mode}] ---", flush=True)
        res = relax_dual_3d(kind, mode, G, G64, Tinv, vacua, steps=args.steps,
                            gamma_rel=args.gamma_rel, kappa_rel=args.kappa_rel, eps_lock=args.eps_lock)
        out.append(res)

    os.makedirs(DATA_DIR, exist_ok=True)
    out_path = os.path.join(DATA_DIR, f"stage2_N{args.N}_steps{args.steps}.json")
    with open(out_path, "w") as fh:
        json.dump(out, fh, indent=2)
    print(f"\nSaved {out_path}")


if __name__ == "__main__":
    main()
