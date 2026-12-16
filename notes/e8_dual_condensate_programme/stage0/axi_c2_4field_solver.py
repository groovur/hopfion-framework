#!/usr/bin/env python3.11
"""axi_c2_4field_solver.py -- Full 4-field axisymmetric two-condensate (m, u_A, u_B, C) Hopfion solver.

Stage 0 solver for the E_8 dual-condensate programme (imports base Paper I grid/radial/gauged helpers
read-only from papers/src_paper1/; keeps papers/src_paper1/ untouched; writes outputs under
notes/e8_dual_condensate_programme/stage0/data/axi_c2_4field_solver/).

Implements the exact two-condensate (psi_A, psi_B) relative-connection-locked energy functional
formalized in Layer 23 Node 7 (two_condensate_su2R_goldstones_and_smooth_hopf_connection):

    E_4F[m, u_A, u_B, C] = int [
        4*mu*|grad u_A|^2 + 4*mu*alpha_B*|grad u_B|^2
        + c_2a*w^2*g^2 + mu*u_A^2*g^2
        + 4*mu*(u_A^2 + alpha_B*u_B^2)*|C|^2
        + V(u_A) + alpha_B * gamma_B * V(u_B)
        + lam*|H + 2*curl(C)|^2
    ] d^3x

where:
  - u_A = |psi_A|/v_A, u_B = |psi_B|/v_B (both dimensionless, u_A, u_B -> 1 at infinity);
  - C = B - A_Hopf is the gauge-invariant supercurrent 1-form (zero Dirac strings);
  - V(u) = (mu / (4*beta)) * (u^2 - 1)^2 (Mexican hat, M_{H,A}^2 = 1/(4*beta));
  - alpha_B = (mu_B q_B^2 v_B^2) / (mu_A q_A^2 v_A^2) is the relative-connection stiffness;
  - gamma_B sets the potential scaling of u_B:
      * gamma_B = 1.0      -> M_{H,B} = M_{H,A} (equal radial mass, V_B = alpha_B V(u_B));
      * gamma_B = alpha_B  -> lam_B = lam_A (equal quartic at mu_B=mu_A, q_B=q_A, V_B = alpha_B^2 V(u_B),
                              so M_{H,B} = sqrt(alpha_B) M_{H,A}).
  - Setting u_B == 1 identically gives the matched single-condensate Proca functional (4*mu*(u_A^2 + alpha_B)*|C|^2).
  - Setting C == 0 and u_B == 1 recovers two_tube_axi_c2_radial.py identically.

Automated verification gates:
  - Gate 4F-1: Analytic vs. finite-difference gradient wrt all 4 fields (m, u_A, u_B, C) < 1e-8.
  - Gate 4F-2: Exact 3D Derrick virial (dilating a -> a*s, C -> C/s) < 1e-8.
  - Gate 4F-3: Fixed u_B = 1 limit matches constant-mass Proca energy identically.

Usage:
  python3.11 notes/e8_dual_condensate_programme/stage0/axi_c2_4field_solver.py --gates-only
  python3.11 notes/e8_dual_condensate_programme/stage0/axi_c2_4field_solver.py --N 64 --alphaB 64 --equal-quartic --compare-proca
  python3.11 notes/e8_dual_condensate_programme/stage0/axi_c2_4field_solver.py --N 64 --sweep --equal-quartic --retune-vphi
"""

import argparse
import json
import math
import os
import sys
import time
import numpy as np
from scipy.optimize import minimize
import torch

SCRIPT_DIR = os.path.dirname(os.path.abspath(__file__))
REPO_ROOT = os.path.abspath(os.path.join(SCRIPT_DIR, "..", "..", ".."))
SRC_PAPER1 = os.path.join(REPO_ROOT, "papers", "src_paper1")
DEFAULT_DATA_DIR = os.path.join(SCRIPT_DIR, "data", "axi_c2_4field_solver")
if SRC_PAPER1 not in sys.path:
    sys.path.insert(0, SRC_PAPER1)
from two_tube_axi_s2 import AxiGrid, PHI, MU_DEF, LAM_DEF, enforce_bc, hopf_map_init
from two_tube_axi_c2_radial import enforce_u_bc, init_u_from_m, load_or_init, relax_c2, LSC_TARGET
from two_tube_axi_c2_gauged import enforce_C_bc, make_C_free_mask

S_OPT_TARGET = 2.0 ** (1.0 / 6.0)

torch.set_default_dtype(torch.float64)


def evaluate_4field(grid, m, uA, uB, C, beta, potential="mh", alpha_B=64.0, gamma_B=1.0,
                    c_grad=1.0, c_2a=1.0, mu=MU_DEF, lam=LAM_DEF, m_a=1,
                    proca_only=False):
    """Evaluate the 4-field (m, u_A, u_B, C) two-condensate energy functional.

    If proca_only=True, u_B is treated as identically 1 (frozen background), giving the exact
    matched 3-field Proca baseline 4*mu*(u_A^2 + alpha_B)*|C|^2 for apples-to-apples comparison.
    """
    cor_m = (m[:, :-1, :-1], m[:, 1:, :-1], m[:, :-1, 1:], m[:, 1:, 1:])
    cor_uA = (uA[:-1, :-1], uA[1:, :-1], uA[:-1, 1:], uA[1:, 1:])
    cor_uB = (uB[:-1, :-1], uB[1:, :-1], uB[:-1, 1:], uB[1:, 1:])
    cor_C = (C[:, :-1, :-1], C[:, 1:, :-1], C[:, :-1, 1:], C[:, 1:, 1:])

    J2a = torch.zeros((), dtype=torch.float64)
    J2uA = torch.zeros((), dtype=torch.float64)
    Jgrad_uA = torch.zeros((), dtype=torch.float64)
    Jgrad_uB = torch.zeros((), dtype=torch.float64)
    JC_A = torch.zeros((), dtype=torch.float64)
    JC_B = torch.zeros((), dtype=torch.float64)
    JV_A = torch.zeros((), dtype=torch.float64)
    JV_B = torch.zeros((), dtype=torch.float64)
    J4_B = torch.zeros((), dtype=torch.float64)
    J4_H = torch.zeros((), dtype=torch.float64)
    Q_int = torch.zeros((), dtype=torch.float64)

    for idx, r_lo, r_hi, z_lo, z_hi, rc, zc, hr, hz, area, vol in grid.tris:
        mbar = (cor_m[idx[0]] + cor_m[idx[1]] + cor_m[idx[2]]) / 3.0
        mh = mbar / torch.sqrt((mbar * mbar).sum(dim=0, keepdim=True).clamp(min=1e-30))

        mr = (cor_m[r_hi] - cor_m[r_lo]) / hr
        mz = (cor_m[z_hi] - cor_m[z_lo]) / hz
        mr_t = mr - (mh * mr).sum(dim=0, keepdim=True) * mh
        mz_t = mz - (mh * mz).sum(dim=0, keepdim=True) * mh

        w = (mh[0] * mh[0] + mh[1] * mh[1]).clamp(min=0.0, max=1.0)
        inv_r = 1.0 / rc
        g2 = (mr_t * mr_t).sum(dim=0) + (mz_t * mz_t).sum(dim=0) + (m_a * inv_r) ** 2 * w

        H_phi = (mh * torch.linalg.cross(mr_t, mz_t, dim=0)).sum(dim=0)
        H_r = -(m_a * inv_r) * mz_t[2]
        H_z = +(m_a * inv_r) * mr_t[2]

        Cbar = (cor_C[idx[0]] + cor_C[idx[1]] + cor_C[idx[2]]) / 3.0
        Cr_r = (cor_C[r_hi][0] - cor_C[r_lo][0]) / hr
        Cr_z = (cor_C[z_hi][0] - cor_C[z_lo][0]) / hz
        Cphi_r = (cor_C[r_hi][1] - cor_C[r_lo][1]) / hr
        Cphi_z = (cor_C[z_hi][1] - cor_C[z_lo][1]) / hz
        Cz_r = (cor_C[r_hi][2] - cor_C[r_lo][2]) / hr

        curl_r = -Cphi_z
        curl_phi = Cr_z - Cz_r
        curl_z = Cphi_r + Cbar[1] * inv_r

        Br = H_r + 2.0 * curl_r
        Bphi = H_phi + 2.0 * curl_phi
        Bz = H_z + 2.0 * curl_z
        B2 = Br * Br + Bphi * Bphi + Bz * Bz
        H2 = H_r * H_r + H_phi * H_phi + H_z * H_z
        C2 = (Cbar * Cbar).sum(dim=0)

        uAbar = (cor_uA[idx[0]] + cor_uA[idx[1]] + cor_uA[idx[2]]) / 3.0
        uAr = (cor_uA[r_hi] - cor_uA[r_lo]) / hr
        uAz = (cor_uA[z_hi] - cor_uA[z_lo]) / hz
        guA2 = uAr * uAr + uAz * uAz

        if potential == "mh":
            vA_dens = (mu / (4.0 * beta)) * (uAbar * uAbar - 1.0) ** 2
        elif potential == "spring":
            vA_dens = (mu / beta) * (uAbar - 1.0) ** 2
        else:
            raise ValueError(potential)

        if proca_only:
            uBbar_sq = 1.0
            guB2_term = 0.0
            vB_dens = 0.0
        else:
            uBbar = (cor_uB[idx[0]] + cor_uB[idx[1]] + cor_uB[idx[2]]) / 3.0
            uBr = (cor_uB[r_hi] - cor_uB[r_lo]) / hr
            uBz = (cor_uB[z_hi] - cor_uB[z_lo]) / hz
            guB2_term = 4.0 * mu * alpha_B * c_grad * (uBr * uBr + uBz * uBz)
            uBbar_sq = uBbar * uBbar
            if potential == "mh":
                vB_dens = alpha_B * gamma_B * (mu / (4.0 * beta)) * (uBbar_sq - 1.0) ** 2
            else:
                vB_dens = alpha_B * gamma_B * (mu / beta) * (uBbar - 1.0) ** 2

        J2a = J2a + (w * w * g2 * vol).sum()
        J2uA = J2uA + (uAbar * uAbar * g2 * vol).sum()
        Jgrad_uA = Jgrad_uA + (4.0 * mu * c_grad * guA2 * vol).sum()
        if not proca_only:
            Jgrad_uB = Jgrad_uB + (guB2_term * vol).sum()
            JV_B = JV_B + (vB_dens * vol).sum()
        JC_A = JC_A + (4.0 * mu * uAbar * uAbar * C2 * vol).sum()
        JC_B = JC_B + (4.0 * mu * alpha_B * uBbar_sq * C2 * vol).sum()
        JV_A = JV_A + (vA_dens * vol).sum()
        J4_B = J4_B + (B2 * vol).sum()
        J4_H = J4_H + (H2 * vol).sum()
        Q_int = Q_int + (H_phi * area * 0.5).sum()

    JC = JC_A + JC_B
    JV = JV_A + JV_B
    E2_tot = Jgrad_uA + Jgrad_uB + c_2a * J2a + mu * J2uA + JC
    E = E2_tot + JV + lam * J4_B
    Q_FN = -m_a * Q_int / (2.0 * math.pi)
    D = (E2_tot + 3.0 * JV - lam * J4_B) / (lam * J4_B + 1e-30)
    V_tot = (Jgrad_uA + Jgrad_uB + mu * J2uA + JC + JV) / (mu * J2a + 1e-30)
    return dict(
        E=E, J2a=J2a, J2uA=J2uA, Jgrad_uA=Jgrad_uA, Jgrad_uB=Jgrad_uB,
        JC=JC, JC_A=JC_A, JC_B=JC_B, JV=JV, JV_A=JV_A, JV_B=JV_B,
        J4_B=J4_B, J4_H=J4_H, Q=Q_FN, D=D, V_tot=V_tot,
    )


def run_gates():
    grid = AxiGrid(N=18, a=4.0)
    m = hopf_map_init(grid, R0=3.5)
    uA = enforce_u_bc(1.0 - 0.3 * torch.exp(-((grid.r[:, None] - 3.5) ** 2 + grid.z[None, :] ** 2) / 4.0))
    uB = enforce_u_bc(1.0 - 0.1 * torch.exp(-((grid.r[:, None] - 3.5) ** 2 + grid.z[None, :] ** 2) / 6.0))
    rng = np.random.default_rng(23)
    C_mask = make_C_free_mask(grid.N)
    C = enforce_C_bc(0.15 * torch.tensor(rng.normal(size=(3, grid.N, grid.N))) * C_mask.double())
    beta = 0.72235
    alpha_B = 16.0
    gamma_B = 2.5

    # Gate 4F-1: FD gradient wrt all 4 fields (m, uA, uB, C)
    dm = torch.tensor(rng.normal(size=m.shape)) * grid.free.double()
    dm = dm - (dm * m).sum(dim=0, keepdim=True) * m
    u_mask = torch.ones_like(uA, dtype=torch.bool)
    u_mask[-1, :] = False
    u_mask[:, -1] = False
    duA = torch.tensor(rng.normal(size=uA.shape)) * u_mask.double()
    duB = torch.tensor(rng.normal(size=uB.shape)) * u_mask.double()
    dC = torch.tensor(rng.normal(size=C.shape)) * C_mask.double()

    mv = m.clone().requires_grad_(True)
    uAv = uA.clone().requires_grad_(True)
    uBv = uB.clone().requires_grad_(True)
    Cv = C.clone().requires_grad_(True)
    res = evaluate_4field(grid, mv, uAv, uBv, Cv, beta, alpha_B=alpha_B, gamma_B=gamma_B)
    gm, guA, guB, gC = torch.autograd.grad(res["E"], [mv, uAv, uBv, Cv])
    an = float((gm * dm).sum() + (guA * duA).sum() + (guB * duB).sum() + (gC * dC).sum())

    eps = 1e-6
    mp = m + eps * dm
    mp = mp / torch.sqrt((mp * mp).sum(dim=0, keepdim=True))
    mm = m - eps * dm
    mm = mm / torch.sqrt((mm * mm).sum(dim=0, keepdim=True))
    Ep = float(evaluate_4field(grid, mp, uA + eps * duA, uB + eps * duB, C + eps * dC,
                               beta, alpha_B=alpha_B, gamma_B=gamma_B)["E"])
    Em = float(evaluate_4field(grid, mm, uA - eps * duA, uB - eps * duB, C - eps * dC,
                               beta, alpha_B=alpha_B, gamma_B=gamma_B)["E"])
    fd = (Ep - Em) / (2.0 * eps)
    rel1 = abs(an - fd) / (abs(fd) + 1e-30)
    assert rel1 < 1e-8, f"Gate 4F-1 fail: {rel1}"
    print(f"[PASS] Gate 4F-1 FD gradient (m, u_A, u_B, C): rel = {rel1:.2e}")

    # Gate 4F-2: Exact 3D Derrick virial (dilate a -> a*s, 1-form C -> C/s)
    s = 1e-5
    r0 = evaluate_4field(grid, m, uA, uB, C, beta, alpha_B=alpha_B, gamma_B=gamma_B)
    gp = AxiGrid(N=18, a=4.0 * (1.0 + s))
    gm_ = AxiGrid(N=18, a=4.0 * (1.0 - s))
    Ep = float(evaluate_4field(gp, m, uA, uB, C / (1.0 + s), beta, alpha_B=alpha_B, gamma_B=gamma_B)["E"])
    Em = float(evaluate_4field(gm_, m, uA, uB, C / (1.0 - s), beta, alpha_B=alpha_B, gamma_B=gamma_B)["E"])
    dE_fd = (Ep - Em) / (2.0 * s)
    dE_an = float(r0["D"] * LAM_DEF * r0["J4_B"])
    rel2 = abs(dE_fd - dE_an) / (abs(dE_an) + 1e-30)
    assert rel2 < 1e-8, f"Gate 4F-2 fail: {rel2}"
    print(f"[PASS] Gate 4F-2 3D Derrick virial (with C -> C/s): rel = {rel2:.2e}")

    # Gate 4F-3: Fixed u_B = 1 limit matches proca_only identically
    uB_one = torch.ones_like(uA)
    r_full = evaluate_4field(grid, m, uA, uB_one, C, beta, alpha_B=alpha_B, gamma_B=gamma_B, proca_only=False)
    r_proca = evaluate_4field(grid, m, uA, uB_one, C, beta, alpha_B=alpha_B, gamma_B=gamma_B, proca_only=True)
    rel3 = abs(float(r_full["E"]) - float(r_proca["E"])) / (abs(float(r_proca["E"])) + 1e-30)
    assert rel3 < 1e-13, f"Gate 4F-3 fail: {rel3}"
    print(f"[PASS] Gate 4F-3 u_B = 1 Proca reduction identity: rel = {rel3:.2e}")


def relax_C_only_4field(grid, m, uA, uB, beta, alpha_B=64.0, gamma_B=1.0,
                        proca_only=False, max_iter=400):
    """Exact convex minimization over C(r,z) at fixed (m, u_A, u_B)."""
    C_mask = make_C_free_mask(grid.N)
    base_C = torch.zeros(3, grid.N, grid.N, dtype=torch.float64)
    vol_node = torch.zeros(grid.N, grid.N, dtype=torch.float64)
    sl = [(slice(0, -1), slice(0, -1)), (slice(1, None), slice(0, -1)),
          (slice(0, -1), slice(1, None)), (slice(1, None), slice(1, None))]
    for idx, *_rest, vol in grid.tris:
        for k in idx:
            vol_node[sl[k]] += vol / 3.0
    stiff_C = (4.0 * LAM_DEF * grid.node_stiff + 4.0 * MU_DEF * (1.0 + alpha_B) * vol_node).clamp(min=1e-12)
    scale_C = torch.sqrt(stiff_C.unsqueeze(0).expand(3, -1, -1)[C_mask])
    x0 = np.zeros(int(C_mask.sum()), dtype=np.float64)

    def fun_grad(x_np):
        y = torch.tensor(x_np, dtype=torch.float64, requires_grad=True)
        C_cur = base_C.clone()
        C_cur[C_mask] = y / scale_C
        res = evaluate_4field(grid, m, uA, uB, C_cur, beta, alpha_B=alpha_B,
                              gamma_B=gamma_B, proca_only=proca_only)
        (g,) = torch.autograd.grad(res["E"], [y])
        return float(res["E"].detach()), g.detach().numpy().copy()

    opt = minimize(fun_grad, x0, method="L-BFGS-B", jac=True,
                   options={"maxiter": max_iter, "ftol": 1e-15, "gtol": 1e-8, "maxcor": 30})
    C_out = base_C.clone()
    C_out[C_mask] = torch.tensor(opt.x, dtype=torch.float64) / scale_C
    with torch.no_grad():
        res = evaluate_4field(grid, m, uA, uB, C_out, beta, alpha_B=alpha_B,
                              gamma_B=gamma_B, proca_only=proca_only)
    return C_out.detach(), res


def relax_4field(grid, m_init, uA_init, uB_init, C_init, beta, alpha_B=64.0, gamma_B=1.0,
                 proca_only=False, max_iter=800, gtol=1e-7):
    """Joint L-BFGS-B relaxation of (m, u_A, u_B, C) [or (m, u_A, C) when proca_only=True]."""
    base_m = enforce_bc(grid, m_init.detach())
    base_uA = enforce_u_bc(uA_init.detach())
    base_uB = enforce_u_bc(uB_init.detach())
    base_C = enforce_C_bc(C_init.detach())

    u_mask = torch.ones_like(base_uA, dtype=torch.bool)
    u_mask[-1, :] = False
    u_mask[:, -1] = False
    C_mask = make_C_free_mask(grid.N)

    vol_node = torch.zeros_like(base_uA)
    sl = [(slice(0, -1), slice(0, -1)), (slice(1, None), slice(0, -1)),
          (slice(0, -1), slice(1, None)), (slice(1, None), slice(1, None))]
    for idx, *_rest, vol in grid.tris:
        for k in idx:
            vol_node[sl[k]] += vol / 3.0

    scale_m = torch.sqrt(grid.node_stiff.unsqueeze(0).expand(3, -1, -1)[grid.free])
    scale_uA = torch.sqrt((4.0 * MU_DEF * grid.node_stiff + (2.0 * MU_DEF / beta) * vol_node).clamp(min=1e-12)[u_mask])
    scale_uB = torch.sqrt((4.0 * MU_DEF * alpha_B * grid.node_stiff
                           + alpha_B * gamma_B * (2.0 * MU_DEF / beta) * vol_node).clamp(min=1e-12)[u_mask])
    scale_C = torch.sqrt((4.0 * LAM_DEF * grid.node_stiff
                          + 4.0 * MU_DEF * (1.0 + alpha_B) * vol_node).clamp(min=1e-12)
                         .unsqueeze(0).expand(3, -1, -1)[C_mask])

    ym = (base_m[grid.free] * scale_m).numpy()
    yuA = (base_uA[u_mask] * scale_uA).numpy()
    yC = (base_C[C_mask] * scale_C).numpy()
    n_m, n_u = ym.size, yuA.size

    if proca_only:
        x0 = np.concatenate([ym, yuA, yC])
    else:
        yuB = (base_uB[u_mask] * scale_uB).numpy()
        x0 = np.concatenate([ym, yuA, yuB, yC])

    def unpack(x_np):
        y = torch.tensor(x_np, dtype=torch.float64, requires_grad=True)
        um = base_m.clone()
        um[grid.free] = y[:n_m] / scale_m
        r2 = (um * um).sum(dim=0)
        mc = um / torch.sqrt(r2.clamp(min=1e-30)).unsqueeze(0)
        uAc = base_uA.clone()
        uAc[u_mask] = y[n_m:n_m + n_u] / scale_uA
        if proca_only:
            uBc = torch.ones_like(base_uB)
            Cc = base_C.clone()
            Cc[C_mask] = y[n_m + n_u:] / scale_C
        else:
            uBc = base_uB.clone()
            uBc[u_mask] = y[n_m + n_u:n_m + 2 * n_u] / scale_uB
            Cc = base_C.clone()
            Cc[C_mask] = y[n_m + 2 * n_u:] / scale_C
        return y, mc, uAc, uBc, Cc, r2

    def fun_grad(x_np):
        y, mc, uAc, uBc, Cc, r2 = unpack(x_np)
        res = evaluate_4field(grid, mc, uAc, uBc, Cc, beta, alpha_B=alpha_B,
                              gamma_B=gamma_B, proca_only=proca_only)
        loss = res["E"] + 1.0 * ((r2 - 1.0) ** 2 * grid.node_stiff).sum()
        (g,) = torch.autograd.grad(loss, [y])
        return float(loss.detach()), g.detach().numpy().copy()

    opt = minimize(fun_grad, x0, method="L-BFGS-B", jac=True,
                   options={"maxiter": max_iter, "ftol": 1e-15, "gtol": gtol, "maxcor": 35})
    _, mc, uAc, uBc, Cc, _ = unpack(opt.x)
    mc, uAc, uBc, Cc = mc.detach(), uAc.detach(), uBc.detach(), Cc.detach()
    with torch.no_grad():
        res = evaluate_4field(grid, mc, uAc, uBc, Cc, beta, alpha_B=alpha_B,
                              gamma_B=gamma_B, proca_only=proca_only)
    r_np = grid.r.numpy()
    m3_z0 = mc[2, :, 0].numpy()
    idx_min = int(np.argmin(m3_z0))
    if 0 < idx_min < len(r_np) - 1:
        x0, x1, x2 = float(r_np[idx_min - 1]), float(r_np[idx_min]), float(r_np[idx_min + 1])
        y0, y1, y2 = float(m3_z0[idx_min - 1]), float(m3_z0[idx_min]), float(m3_z0[idx_min + 1])
        d0 = (x0 - x1) * (x0 - x2)
        d1 = (x1 - x0) * (x1 - x2)
        d2 = (x2 - x0) * (x2 - x1)
        a_p = y0 / d0 + y1 / d1 + y2 / d2
        b_p = -(y0 * (x1 + x2) / d0 + y1 * (x0 + x2) / d1 + y2 * (x0 + x1) / d2)
        R_core = float(-b_p / (2.0 * a_p)) if a_p > 0 else float(r_np[idx_min])
    else:
        R_core = float(r_np[idx_min])
    return mc, uAc, uBc, Cc, res, R_core, opt.nit


def retune_beta_for_vphi(grid, m_init, uA_init, uB_init, C_init, beta0, alpha_B, gamma_B,
                         proca_only=False, max_iter=500):
    """Warm-started secant solve for beta*(alpha_B) such that V_tot(beta*) = phi."""
    state = [m_init, uA_init, uB_init, C_init]

    def eval_beta(b):
        mc, uAc, uBc, Cc, res, Rc, nit = relax_4field(
            grid, state[0], state[1], state[2], state[3], b, alpha_B=alpha_B, gamma_B=gamma_B,
            proca_only=proca_only, max_iter=max_iter
        )
        state[:] = [mc, uAc, uBc, Cc]
        return mc, uAc, uBc, Cc, res, Rc, nit

    b0 = beta0
    # Start directly from the already-relaxed state at b0
    with torch.no_grad():
        r0 = evaluate_4field(grid, m_init, uA_init, uB_init, C_init, b0,
                             alpha_B=alpha_B, gamma_B=gamma_B, proca_only=proca_only)
    r_np = grid.r.numpy()
    R0 = float(r_np[int(np.argmin(m_init[2, :, 0].numpy()))])
    s0 = (m_init, uA_init, uB_init, C_init, r0, R0, 0)
    V0 = float(r0["V_tot"])
    if abs(V0 - PHI) < 5e-4:
        return b0, s0
    # V_tot decreases with beta; step proportionally to (V0 - PHI)
    b1 = b0 * (1.0 + max(0.05, min(0.8, 1.5 * (V0 - PHI)))) if V0 > PHI else b0 * 0.90
    s1 = eval_beta(b1)
    V1 = float(s1[4]["V_tot"])
    for _ in range(5):
        if abs(V1 - PHI) < 5e-4:
            break
        slope = (V1 - V0) / (b1 - b0)
        if abs(slope) < 1e-8:
            break
        b2 = max(0.2, min(4.0, b1 + (PHI - V1) / slope))
        b0, V0, s0 = b1, V1, s1
        b1 = b2
        s1 = eval_beta(b1)
        V1 = float(s1[4]["V_tot"])
    return b1, s1


def derived_observables(res, beta, alpha_B):
    """Compute dimensionless framework observables from a relaxed 4-field state."""
    J2a = float(res["J2a"])
    J4B = float(res["J4_B"])
    J4H = float(res["J4_H"])
    E2_tot = float(res["Jgrad_uA"] + res["Jgrad_uB"] + res["J2a"] + MU_DEF * res["J2uA"] + res["JC"])
    JV = float(res["JV"])
    lsc_B = J4B / (J2a + 1e-30)
    lsc_H = J4H / (J2a + 1e-30)
    lsc_gap_B = (lsc_B - LSC_TARGET) / LSC_TARGET
    lsc_gap_H = (lsc_H - LSC_TARGET) / LSC_TARGET
    # Derrick scale ratio s_opt = sqrt(lam*J4B / (E2_tot + 3*JV)) -> 1 at D=0; Paper I's s_opt_K = sqrt(lam*J4B / K_eff)
    K_eff = float(res["J2a"] + res["Jgrad_uA"] + res["Jgrad_uB"] + MU_DEF * res["J2uA"] + res["JC"] + res["JV"])
    s_opt_K = math.sqrt(LAM_DEF * J4B / (K_eff + 1e-30))
    kappa_GL_bare = math.sqrt(LAM_DEF / (4.0 * MU_DEF * beta))   # M_H / M_V(alpha=1)
    M_H = 1.0 / (2.0 * math.sqrt(beta))
    M_V = math.sqrt(alpha_B * MU_DEF / LAM_DEF)
    lfb_over_l4 = math.sqrt(beta / LAM_DEF)
    return dict(
        lsc_B=lsc_B, lsc_gap_B=lsc_gap_B, lsc_H=lsc_H, lsc_gap_H=lsc_gap_H,
        s_opt_K=s_opt_K, s_opt_gap=(s_opt_K - S_OPT_TARGET) / S_OPT_TARGET,
        kappa_GL_bare=kappa_GL_bare, M_H=M_H, M_V=M_V, M_H_over_M_V=M_H / M_V,
        lfb_over_l4=lfb_over_l4, beta_over_lam=beta / LAM_DEF,
    )


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--gates-only", action="store_true")
    ap.add_argument("--N", type=int, default=64)
    ap.add_argument("--a", type=float, default=5.0)
    ap.add_argument("--beta", type=float, default=0.72235)
    ap.add_argument("--alphaB", type=float, default=64.0)
    ap.add_argument("--gammaB", type=float, default=1.0,
                    help="Potential scaling V_B = alpha_B * gamma_B * V(u_B): 1.0 = equal mass, alphaB = equal quartic")
    ap.add_argument("--equal-quartic", action="store_true",
                    help="Set gamma_B = alpha_B (equal quartic lam_B = lam_A -> m_{H,B} = sqrt(alpha_B) m_{H,A})")
    ap.add_argument("--compare-proca", action="store_true")
    ap.add_argument("--retune-vphi", action="store_true",
                    help="Retune beta to V_tot = phi for apples-to-apples comparison against Paper I lepton")
    ap.add_argument("--sweep", action="store_true",
                    help="Run alpha_B sweep over (64, phi^10=122.99, 256, phi^12=322.0)")
    ap.add_argument("--max-iter", type=int, default=800)
    ap.add_argument("--save-json", type=str, default="")
    args = ap.parse_args()

    run_gates()
    if args.gates_only:
        return

    t0 = time.time()
    grid, m_base = load_or_init(args.N, a=args.a)
    uA_init = init_u_from_m(grid, m_base, args.beta)
    m_mh, u_mh, r_mh, _ = relax_c2(grid, m_base, uA_init, args.beta, potential="mh", c_grad=1.0, max_iter=600)
    r_np = grid.r.numpy()
    R_mh = float(r_np[int(np.argmin(m_mh[2, :, 0].numpy()))])
    print(f"\nBaseline ungauged MH (C=0, N={args.N}, beta={args.beta:.5f}):")
    print(f"  E={float(r_mh['E']):.2f}, V_tot={float(r_mh['V_tot']):.5f}, R_core={R_mh:.3f}, "
          f"uA_min={float(u_mh.min()):.4f}, D={float(r_mh['D']):+.2e}, Q={float(r_mh['Q']):.5f}", flush=True)

    alphas = [64.0, PHI**10, 256.0, PHI**12] if args.sweep else [args.alphaB]
    records = []
    for aB in alphas:
        gB = aB if args.equal_quartic else args.gammaB
        MV = math.sqrt(aB * MU_DEF / LAM_DEF)
        uB0 = torch.ones_like(u_mh)
        C0, _ = relax_C_only_4field(grid, m_mh, u_mh, uB0, args.beta, alpha_B=aB, gamma_B=gB, max_iter=300)

        mc, uAc, uBc, Cc, r4, R4, nit4 = relax_4field(
            grid, m_mh, u_mh, uB0, C0, args.beta, alpha_B=aB, gamma_B=gB,
            proca_only=False, max_iter=args.max_iter
        )
        rec = dict(
            N=args.N, beta=args.beta, alpha_B=aB, gamma_B=gB, M_V=MV,
            E_4f=float(r4["E"]), R_4f=R4, V_4f=float(r4["V_tot"]),
            uA_min=float(uAc.min()), uB_min=float(uBc.min()),
            lam_J4B=float(LAM_DEF * r4["J4_B"]), JC=float(r4["JC"]),
            D_4f=float(r4["D"]), Q_4f=float(r4["Q"]), nit_4f=nit4,
        )
        print(
            f"\n[4-FIELD] alpha_B={aB:6.2f} (gamma_B={gB:6.2f}, M_V={MV:.3f}, nit={nit4}):\n"
            f"  E={rec['E_4f']:.2f}, R_core={R4:.3f}, V_tot={rec['V_4f']:.5f}, "
            f"uA_min={rec['uA_min']:.4f}, uB_min={rec['uB_min']:.6f}, "
            f"lam*J4B={rec['lam_J4B']:.2f}, JC={rec['JC']:.2f}, D={rec['D_4f']:+.2e}, Q={rec['Q_4f']:.5f}",
            flush=True,
        )

        if args.compare_proca:
            mp, uAp, _, Cp, rp, Rp, nitp = relax_4field(
                grid, m_mh, u_mh, uB0, C0, args.beta, alpha_B=aB, gamma_B=gB,
                proca_only=True, max_iter=args.max_iter
            )
            dE_uB = (rec["E_4f"] - float(rp["E"])) / float(rp["E"])
            dV_uB = (rec["V_4f"] - float(rp["V_tot"])) / float(rp["V_tot"])
            rec.update(E_proca=float(rp["E"]), R_proca=Rp, V_proca=float(rp["V_tot"]),
                       D_proca=float(rp["D"]), dE_uB_rel=dE_uB, dV_uB_rel=dV_uB)
            print(
                f"[PROCA  ] alpha_B={aB:6.2f} (u_B==1 fixed, nit={nitp}):\n"
                f"  E={rec['E_proca']:.2f}, R_core={Rp:.3f}, V_tot={rec['V_proca']:.5f}, "
                f"D={rec['D_proca']:+.2e}  |  u_B backreaction: dE/E={dE_uB:+.4%}, dV/V={dV_uB:+.4%}",
                flush=True,
            )

        if args.retune_vphi:
            b_star, (mr, uAr, uBr, Cr, rr, Rr, nitr) = retune_beta_for_vphi(
                grid, mc, uAc, uBc, Cc, args.beta, aB, gB, proca_only=False, max_iter=args.max_iter
            )
            dE_ret = (float(rr["E"]) - float(r_mh["E"])) / float(r_mh["E"])
            dR_ret = (Rr - R_mh) / R_mh
            obs = derived_observables(rr, b_star, aB)
            rec.update(beta_vphi=b_star, E_vphi=float(rr["E"]), R_vphi=Rr, V_vphi=float(rr["V_tot"]),
                       uA_min_vphi=float(uAr.min()), uB_min_vphi=float(uBr.min()),
                       D_vphi=float(rr["D"]), dE_vs_MH_vphi=dE_ret, dR_vs_MH_vphi=dR_ret,
                       JC_vphi=float(rr["JC"]), **obs)
            print(
                f"[RETUNED V=phi] beta*={b_star:.5f} (b*/lam={obs['beta_over_lam']:.5f}, l_fb/l_4={obs['lfb_over_l4']:.4f}):\n"
                f"  E={rec['E_vphi']:.2f} ({dE_ret:+.2%}), R_core={Rr:.3f} ({dR_ret:+.2%}), V={rec['V_vphi']:.5f}, "
                f"uA_min={rec['uA_min_vphi']:.4f}, uB_min={rec['uB_min_vphi']:.6f}, JC={rec['JC_vphi']:.2f}, D={rec['D_vphi']:+.2e}\n"
                f"  J4_B/J2a={obs['lsc_B']:.5f} ({obs['lsc_gap_B']:+.2%} vs LSC {LSC_TARGET:.5f}), "
                f"J4_H/J2a={obs['lsc_H']:.5f} ({obs['lsc_gap_H']:+.2%}), "
                f"s_opt={obs['s_opt_K']:.5f} ({obs['s_opt_gap']:+.2%} vs 2^(1/6)={S_OPT_TARGET:.5f}), "
                f"kGL_bare={obs['kappa_GL_bare']:.3f}, M_H/M_V={obs['M_H_over_M_V']:.3f}",
                flush=True,
            )
        records.append(rec)

    print(f"\nElapsed: {time.time() - t0:.1f} s")
    if args.save_json:
        out_path = args.save_json
        if not os.path.isabs(out_path) and os.sep not in out_path:
            out_path = os.path.join(DEFAULT_DATA_DIR, out_path)
        os.makedirs(os.path.dirname(os.path.abspath(out_path)), exist_ok=True)
        with open(out_path, "w") as fh:
            json.dump(records, fh, indent=2)
        print(f"Saved {out_path}")


if __name__ == "__main__":
    main()
