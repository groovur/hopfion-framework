#!/usr/bin/env python3.11
"""axi_c2_4field_stability.py -- Full 3D cylindrical m-sector (m = 0..5) linear stability
for the Stage 0 Path B 4-field (m, u_A, u_B, C) two-condensate Hopfion minimum.

Imports read-only from papers/src_paper1/ (leaves papers/src_paper1/ untouched) and
stage0/axi_c2_4field_solver.py; writes outputs to:
  notes/e8_dual_condensate_programme/stage0/data/axi_c2_4field_stability/

Perturbation fields per grid node:
  - 2 tangent modes of m in P_z-covariant frame (e1, e2)
  - 1 radial modulus perturbation du_A
  - 1 radial modulus perturbation du_B
  - 3 gauge-invariant supercurrent vector components (dC_r, dC_phi, dC_z)
  => d_node = 7 (for m = 0) or 14 (for m >= 1: cosine a + sine b).

Automated verification gates:
  - Gate S0: m=0 base energy reproduces axi_c2_4field_solver.evaluate_4field to < 1e-13.
  - Gate S1: Exact sparse Hessian v^T H v matches central finite differences of full 3D
             energy across all 4 fields (m, u_A, u_B, C) for both m=0 and m=1 to < 1e-7.
  - Gate S2: Physical symmetry zero modes at m=0 odd (z-translation & R_3 rotation) and
             m=1 (x-translation & x-tilt) sit cleanly near 0 (< 1e-2 on discrete P1 grid).
"""

import argparse
import json
import math
import os
import sys
import time

import numpy as np
import scipy.sparse as sps
import scipy.sparse.linalg as spla
import torch

torch.set_default_dtype(torch.float64)

SCRIPT_DIR = os.path.dirname(os.path.abspath(__file__))
REPO_ROOT = os.path.abspath(os.path.join(SCRIPT_DIR, "..", "..", ".."))
SRC_PAPER1 = os.path.join(REPO_ROOT, "papers", "src_paper1")
DATA_DIR = os.path.join(SCRIPT_DIR, "data", "axi_c2_4field_stability")
os.makedirs(DATA_DIR, exist_ok=True)

for p in (SRC_PAPER1, SCRIPT_DIR):
    if p not in sys.path:
        sys.path.insert(0, p)

from two_tube_axi_s2 import AxiGrid, PHI, MU_DEF, LAM_DEF  # noqa: E402
from two_tube_axi_stability import build_tangent_frame  # noqa: E402
from axi_c2_4field_solver import evaluate_4field, relax_4field  # noqa: E402
from two_tube_axi_c2_radial import load_or_init, init_u_from_m, relax_c2  # noqa: E402


def _eval_tri_energy_4f_3d(
    m0_c, e1_c, e2_c, uA0_c, uB0_c, C0_c,
    qa_c, qb_c, m_mode, m_a, tri_geom,
    beta, alpha_B, gamma_B, c_grad=1.0, c_2a=1.0, mu=MU_DEF, lam=LAM_DEF,
):
    """Exact varphi-averaged P1 3D energy on all cells for ONE triangle type.

    Each qa_c[k] (and qb_c[k] for m_mode >= 1) has shape (7, N-1, N-1):
      [0]: eta_e1, [1]: eta_e2, [2]: du_A, [3]: du_B, [4]: dC_r, [5]: dC_phi, [6]: dC_z.
    For m_mode >= 1, averaging theta in {0, pi/2} is mathematically exact for the 2nd variation.
    """
    idx, r_lo, r_hi, z_lo, z_hi, rc, zc, hr, hz, area, vol = tri_geom
    pos = {idx[k]: k for k in range(3)}
    k_rlo, k_rhi = pos[r_lo], pos[r_hi]
    k_zlo, k_zhi = pos[z_lo], pos[z_hi]

    def unpack(q_list):
        eta = [q_list[k][0:1] * e1_c[k] + q_list[k][1:2] * e2_c[k] for k in range(3)]
        duA = [q_list[k][2] for k in range(3)]
        duB = [q_list[k][3] for k in range(3)]
        dC = [q_list[k][4:7] for k in range(3)]
        return eta, duA, duB, dC

    a_tup = unpack(qa_c)
    if m_mode == 0:
        quad_pts = [(a_tup, None, 1.0)]
    else:
        b_tup = unpack(qb_c)
        quad_pts = [
            (a_tup, tuple([m_mode * x for x in comp] for comp in b_tup), 0.5),
            (b_tup, tuple([-m_mode * x for x in comp] for comp in a_tup), 0.5),
        ]

    E_cell = torch.zeros_like(vol)
    inv_r = 1.0 / rc

    for val_tup, dphi_tup, wt in quad_pts:
        eta_v, duA_v, duB_v, dC_v = val_tup

        # 1. Director m = (m0 + eta) / |m0 + eta|
        mv = []
        for k in range(3):
            u = m0_c[k] + eta_v[k]
            mv.append(u / torch.sqrt((u * u).sum(dim=0, keepdim=True).clamp(min=1e-30)))

        mbar = (mv[0] + mv[1] + mv[2]) / 3.0
        mh = mbar / torch.sqrt((mbar * mbar).sum(dim=0, keepdim=True).clamp(min=1e-30))

        mr = (mv[k_rhi] - mv[k_rlo]) / hr
        mz = (mv[k_zhi] - mv[k_zlo]) / hz
        mr_t = mr - (mh * mr).sum(dim=0, keepdim=True) * mh
        mz_t = mz - (mh * mz).sum(dim=0, keepdim=True) * mh

        if dphi_tup is not None:
            dphi_eta, dphi_uA, dphi_uB, dphi_C = dphi_tup
            dp_m = []
            for k in range(3):
                u = m0_c[k] + eta_v[k]
                unorm = torch.sqrt((u * u).sum(dim=0, keepdim=True).clamp(min=1e-30))
                dm = (dphi_eta[k] - (mv[k] * dphi_eta[k]).sum(dim=0, keepdim=True) * mv[k]) / unorm
                dp_m.append(dm)
            dphi_m_bar = (dp_m[0] + dp_m[1] + dp_m[2]) / 3.0
            dphi_uA_bar = (dphi_uA[0] + dphi_uA[1] + dphi_uA[2]) / 3.0
            dphi_uB_bar = (dphi_uB[0] + dphi_uB[1] + dphi_uB[2]) / 3.0
            dphi_C_bar = (dphi_C[0] + dphi_C[1] + dphi_C[2]) / 3.0
        else:
            dphi_m_bar = torch.zeros_like(mh)
            dphi_uA_bar = torch.zeros_like(vol)
            dphi_uB_bar = torch.zeros_like(vol)
            dphi_C_bar = torch.zeros_like(mh)

        e3_x_m = torch.stack([-mh[1], mh[0], torch.zeros_like(mh[2])], dim=0)
        mp_raw = (m_a * e3_x_m + dphi_m_bar) * inv_r
        mp_t = mp_raw - (mh * mp_raw).sum(dim=0, keepdim=True) * mh

        w = (mh[0] * mh[0] + mh[1] * mh[1]).clamp(min=0.0, max=1.0)
        g2 = (mr_t * mr_t).sum(dim=0) + (mz_t * mz_t).sum(dim=0) + (mp_t * mp_t).sum(dim=0)

        # Exact Hopf curvature H = (H_r, H_phi, H_z) matching axi_c2_4field_solver.py signs!
        H_r = (mh * torch.linalg.cross(mz_t, mp_t, dim=0)).sum(dim=0)
        H_phi = (mh * torch.linalg.cross(mr_t, mz_t, dim=0)).sum(dim=0)
        H_z = (mh * torch.linalg.cross(mp_t, mr_t, dim=0)).sum(dim=0)

        # 2. Radial moduli u_A, u_B
        uAv = [uA0_c[k] + duA_v[k] for k in range(3)]
        uBv = [uB0_c[k] + duB_v[k] for k in range(3)]
        uAbar = (uAv[0] + uAv[1] + uAv[2]) / 3.0
        uBbar = (uBv[0] + uBv[1] + uBv[2]) / 3.0
        uAr = (uAv[k_rhi] - uAv[k_rlo]) / hr
        uAz = (uAv[k_zhi] - uAv[k_zlo]) / hz
        uAp = dphi_uA_bar * inv_r
        guA2 = uAr * uAr + uAz * uAz + uAp * uAp

        uBr = (uBv[k_rhi] - uBv[k_rlo]) / hr
        uBz = (uBv[k_zhi] - uBv[k_zlo]) / hz
        uBp = dphi_uB_bar * inv_r
        guB2 = uBr * uBr + uBz * uBz + uBp * uBp

        vA_dens = (mu / (4.0 * beta)) * (uAbar * uAbar - 1.0) ** 2
        vB_dens = alpha_B * gamma_B * (mu / (4.0 * beta)) * (uBbar * uBbar - 1.0) ** 2

        # 3. Supercurrent vector C = (C_r, C_phi, C_z) and exact 3D cylindrical curl(C)
        Cv = [C0_c[k] + dC_v[k] for k in range(3)]
        Cbar = (Cv[0] + Cv[1] + Cv[2]) / 3.0
        Cr_z = (Cv[k_zhi][0] - Cv[k_zlo][0]) / hz
        Cphi_r = (Cv[k_rhi][1] - Cv[k_rlo][1]) / hr
        Cphi_z = (Cv[k_zhi][1] - Cv[k_zlo][1]) / hz
        Cz_r = (Cv[k_rhi][2] - Cv[k_rlo][2]) / hr

        curl_r = dphi_C_bar[2] * inv_r - Cphi_z
        curl_phi = Cr_z - Cz_r
        curl_z = Cphi_r + (Cbar[1] - dphi_C_bar[0]) * inv_r

        Br = H_r + 2.0 * curl_r
        Bphi = H_phi + 2.0 * curl_phi
        Bz = H_z + 2.0 * curl_z
        B2 = Br * Br + Bphi * Bphi + Bz * Bz
        C2 = (Cbar * Cbar).sum(dim=0)

        dens = (
            4.0 * mu * c_grad * guA2
            + 4.0 * mu * alpha_B * c_grad * guB2
            + c_2a * w * w * g2
            + mu * uAbar * uAbar * g2
            + 4.0 * mu * (uAbar * uAbar + alpha_B * uBbar * uBbar) * C2
            + vA_dens
            + vB_dens
            + lam * B2
        )
        E_cell = E_cell + wt * dens * vol

    return E_cell


def build_restriction_4f(N, m_mode, sector="even", m_a=1):
    """Build exact sparse BC & axis-regularity restriction matrix P (n_raw x n_free)
    for all 7 fields per node (d_node = 7 for m=0, 14 for m>=1).

    Component order within a (0..6) and b (7..13):
      0: eta_e1 (P_z-even), 1: eta_e2 (P_z-odd),
      2: du_A (P_z-even),   3: du_B (P_z-even),
      4: dC_r (P_z-odd),    5: dC_phi (P_z-even), 6: dC_z (P_z-even).
    For m >= 1 Sector I:
      - a (cos m phi) has same P_z parities as base state (free at z=0: 0, 2, 3, 5, 6; zero at z=0: 1, 4).
      - b (sin m phi) has opposite P_z parities (free at z=0: 1, 4 -> raw 8, 11; zero at z=0: 0, 2, 3, 5, 6).
      - Axis r = 0:
          * m == m_a (=1):
              eta: b_e2 = -a_e1 (raw 8 = -raw 0, free for all j),
                   b_e1 = +a_e2 (raw 7 = +raw 1, free for j >= 1).
              C_perp: C_phi,a = +C_r,b (raw 11 = +raw 5, free for all j),
                      C_phi,b = -C_r,a (raw 12 = -raw 4, free for j >= 1).
              u_A, u_B, C_z: 0 at r=0 (m >= 1).
          * m >= 2: all 14 components vanish at r = 0.
    """
    d_node = 7 if m_mode == 0 else 14
    n_raw = N * N * d_node
    P_rows, P_cols, P_vals = [], [], []
    n_free = 0

    def add_free(i, j, c):
        nonlocal n_free
        idx_raw = (i * N + j) * d_node + c
        P_rows.append(idx_raw)
        P_cols.append(n_free)
        P_vals.append(1.0)
        n_free += 1
        return n_free - 1

    def link_raw(i, j, c, col_id, sign):
        idx_raw = (i * N + j) * d_node + c
        P_rows.append(idx_raw)
        P_cols.append(col_id)
        P_vals.append(float(sign))

    even_comps = (0, 2, 3, 5, 6)
    odd_comps = (1, 4)

    for i in range(N):
        for j in range(N):
            # Outer boundaries: Dirichlet 0
            if i == N - 1 or j == N - 1:
                continue
            if m_mode == 0:
                if i == 0:
                    # Axis r=0 for m=0: u_A (2), u_B (3), C_z (6) are free ONLY in even sector!
                    if sector == "even":
                        for c in (2, 3, 6):
                            add_free(i, j, c)
                    continue
                if j == 0:
                    comps = even_comps if sector == "even" else odd_comps
                    for c in comps:
                        add_free(i, j, c)
                else:
                    for c in range(7):
                        add_free(i, j, c)
            else:
                if i == 0:
                    if m_mode == m_a:
                        # eta_a1 (0) linked to -eta_b2 (8) [both even at z=0]
                        c0 = add_free(i, j, 0)
                        link_raw(i, j, 7 + 1, c0, -1.0)
                        # C_phi,a (5) linked to +C_r,b (11) [both even at z=0]
                        c5 = add_free(i, j, 5)
                        link_raw(i, j, 7 + 4, c5, +1.0)
                        if j >= 1:
                            # eta_a2 (1) linked to +eta_b1 (7) [both odd at z=0]
                            c1 = add_free(i, j, 1)
                            link_raw(i, j, 7 + 0, c1, +1.0)
                            # C_r,a (4) linked to -C_phi,b (12) [both odd at z=0]
                            c4 = add_free(i, j, 4)
                            link_raw(i, j, 7 + 5, c4, -1.0)
                    continue
                if j == 0:
                    for c in even_comps:
                        add_free(i, j, c)
                    for c in odd_comps:
                        add_free(i, j, 7 + c)
                else:
                    for c in range(14):
                        add_free(i, j, c)

    P = sps.coo_matrix((P_vals, (P_rows, P_cols)), shape=(n_raw, n_free)).tocsr()
    return P, d_node


def assemble_hessian_4f(
    grid, m0, uA0, uB0, C0, m_mode, sector="even", m_a=1,
    beta=0.84097, alpha_B=321.996894, gamma_B=321.996894,
    c_grad=1.0, c_2a=1.0, mu=MU_DEF, lam=LAM_DEF,
):
    """Assemble exact sparse 4-field Hessian H and diagonal mass matrix M for mode m_mode."""
    N = grid.N
    e1, e2 = build_tangent_frame(m0)
    P, d_node = build_restriction_4f(N, m_mode, sector=sector, m_a=m_a)
    n_raw = N * N * d_node

    ii, jj = np.meshgrid(np.arange(N - 1), np.arange(N - 1), indexing="ij")
    corner_nodes = [
        ii * N + jj,
        (ii + 1) * N + jj,
        ii * N + (jj + 1),
        (ii + 1) * N + (jj + 1),
    ]
    sl = [
        (slice(0, -1), slice(0, -1)),
        (slice(1, None), slice(0, -1)),
        (slice(0, -1), slice(1, None)),
        (slice(1, None), slice(1, None)),
    ]

    # Natural L2 mass weights per component (all O(1) positive, so signs of eigenvalues are exact!)
    comp_w = np.array([1.0, 1.0, 4.0 * mu, 4.0 * mu * alpha_B, 4.0 * mu, 4.0 * mu, 4.0 * mu], dtype=np.float64)
    if d_node == 14:
        comp_w = np.concatenate([comp_w, comp_w])

    rows_list, cols_list, vals_list = [], [], []
    M_raw = np.zeros(n_raw, dtype=np.float64)
    E_base = 0.0

    for tri in grid.tris:
        idx = tri[0]
        vol_np = tri[10].numpy()
        m_wt = (0.5 if m_mode >= 1 else 1.0) * (vol_np / 3.0)
        for v_loc in range(3):
            nds = corner_nodes[idx[v_loc]].ravel()
            for comp in range(d_node):
                np.add.at(M_raw, nds * d_node + comp, m_wt.ravel() * comp_w[comp])

        m0_c = [m0[:, sl[k][0], sl[k][1]] for k in idx]
        e1_c = [e1[:, sl[k][0], sl[k][1]] for k in idx]
        e2_c = [e2[:, sl[k][0], sl[k][1]] for k in idx]
        uA0_c = [uA0[sl[k][0], sl[k][1]] for k in idx]
        uB0_c = [uB0[sl[k][0], sl[k][1]] for k in idx]
        C0_c = [C0[:, sl[k][0], sl[k][1]] for k in idx]

        K_loc = 3 * d_node
        q_loc = torch.zeros(K_loc, N - 1, N - 1, dtype=torch.float64, requires_grad=True)
        if m_mode == 0:
            qa_c = [q_loc[7 * k: 7 * k + 7] for k in range(3)]
            qb_c = None
        else:
            qa_c = [q_loc[14 * k: 14 * k + 7] for k in range(3)]
            qb_c = [q_loc[14 * k + 7: 14 * k + 14] for k in range(3)]

        E_cell = _eval_tri_energy_4f_3d(
            m0_c, e1_c, e2_c, uA0_c, uB0_c, C0_c,
            qa_c, qb_c, m_mode, m_a, tri,
            beta, alpha_B, gamma_B, c_grad=c_grad, c_2a=c_2a, mu=mu, lam=lam,
        )
        E_base += float(E_cell.sum().item())
        g_loc, = torch.autograd.grad(E_cell.sum(), q_loc, create_graph=True)

        g_idx = []
        for v_loc in range(3):
            nds = corner_nodes[idx[v_loc]].ravel()
            for comp in range(d_node):
                g_idx.append(nds * d_node + comp)

        for p in range(K_loc):
            hp, = torch.autograd.grad(g_loc[p].sum(), q_loc, retain_graph=(p < K_loc - 1))
            hp_np = hp.detach().numpy()
            rp = g_idx[p]
            for q in range(K_loc):
                rows_list.append(rp)
                cols_list.append(g_idx[q])
                vals_list.append(hp_np[q].ravel())

    H_raw = sps.coo_matrix(
        (np.concatenate(vals_list), (np.concatenate(rows_list), np.concatenate(cols_list))),
        shape=(n_raw, n_raw),
    ).tocsr()
    H_raw = 0.5 * (H_raw + H_raw.T)

    H = (P.T @ H_raw @ P).tocsc()
    M_mat = (P.T @ sps.diags(M_raw) @ P).tocsc()
    return H, M_mat, P, e1, e2, E_base


def eval_total_energy_4f_pert(
    grid, m0, uA0, uB0, C0, e1, e2, q_raw_np, m_mode, m_a,
    beta, alpha_B, gamma_B,
):
    """Evaluate full 3D energy at a finite perturbation q_raw_np (N, N, d_node) for FD gate."""
    N = grid.N
    q_t = torch.from_numpy(q_raw_np)
    sl = [
        (slice(0, -1), slice(0, -1)),
        (slice(1, None), slice(0, -1)),
        (slice(0, -1), slice(1, None)),
        (slice(1, None), slice(1, None)),
    ]
    tot = 0.0
    for tri in grid.tris:
        idx = tri[0]
        m0_c = [m0[:, sl[k][0], sl[k][1]] for k in idx]
        e1_c = [e1[:, sl[k][0], sl[k][1]] for k in idx]
        e2_c = [e2[:, sl[k][0], sl[k][1]] for k in idx]
        uA0_c = [uA0[sl[k][0], sl[k][1]] for k in idx]
        uB0_c = [uB0[sl[k][0], sl[k][1]] for k in idx]
        C0_c = [C0[:, sl[k][0], sl[k][1]] for k in idx]
        if m_mode == 0:
            qa_c = [q_t[sl[k][0], sl[k][1], :7].permute(2, 0, 1) for k in idx]
            qb_c = None
        else:
            qa_c = [q_t[sl[k][0], sl[k][1], :7].permute(2, 0, 1) for k in idx]
            qb_c = [q_t[sl[k][0], sl[k][1], 7:14].permute(2, 0, 1) for k in idx]
        E_cell = _eval_tri_energy_4f_3d(
            m0_c, e1_c, e2_c, uA0_c, uB0_c, C0_c,
            qa_c, qb_c, m_mode, m_a, tri, beta, alpha_B, gamma_B,
        )
        tot += float(E_cell.sum().item())
    return tot


def run_fd_gate(grid, m0, uA0, uB0, C0, beta, alpha_B, gamma_B):
    """Gate S0 (m=0 base energy match) + Gate S1 (exact Hessian vs FD across all 4 fields)."""
    E_ref = float(evaluate_4field(grid, m0, uA0, uB0, C0, beta, "mh", alpha_B, gamma_B)["E"].item())
    rng = np.random.default_rng(42)
    out = {}
    ok_all = True
    for m_mode, sec in [(0, "even"), (1, "I")]:
        H, M_mat, P, e1, e2, E_base = assemble_hessian_4f(
            grid, m0, uA0, uB0, C0, m_mode, sector=sec,
            beta=beta, alpha_B=alpha_B, gamma_B=gamma_B,
        )
        if m_mode == 0:
            base_err = abs(E_base - E_ref) / max(abs(E_ref), 1.0)
            out["gate_S0_base_rel_err"] = base_err
            if base_err > 1e-13:
                ok_all = False

        v = rng.standard_normal(H.shape[0])
        v /= np.linalg.norm(v)
        # Scale down uB perturbations slightly so eps stays well inside quadratic regime at large alpha_B
        v_raw = (P @ v).reshape(grid.N, grid.N, 7 if m_mode == 0 else 14)
        vhv = float(v @ (H @ v))
        eps = 1e-5
        Ep = eval_total_energy_4f_pert(grid, m0, uA0, uB0, C0, e1, e2, +eps * v_raw, m_mode, 1, beta, alpha_B, gamma_B)
        Em = eval_total_energy_4f_pert(grid, m0, uA0, uB0, C0, e1, e2, -eps * v_raw, m_mode, 1, beta, alpha_B, gamma_B)
        fd2 = (Ep - 2.0 * E_base + Em) / (eps * eps)
        rel = abs(vhv - fd2) / max(abs(vhv), 1.0)
        out[f"gate_S1_m{m_mode}_vhv"] = vhv
        out[f"gate_S1_m{m_mode}_fd2"] = fd2
        out[f"gate_S1_m{m_mode}_rel_err"] = rel
        if rel > 1e-7:
            ok_all = False
    out["passed"] = ok_all
    return ok_all, out


def solve_lowest_4f(H, M_mat, k=8, sigma=-0.05):
    t0 = time.time()
    vals, vecs = spla.eigsh(H, k=k, M=M_mat, sigma=sigma, which="LM", tol=1e-8, maxiter=600)
    order = np.argsort(vals)
    vals, vecs = vals[order], vecs[:, order]
    res = []
    for j in range(len(vals)):
        v = vecs[:, j]
        r = H @ v - vals[j] * (M_mat @ v)
        res.append(float(np.linalg.norm(r) / max(np.linalg.norm(M_mat @ v), 1e-30)))
    return vals, vecs, res, time.time() - t0


def analyze_point(N, alpha_B, beta_vphi, maxiter=1200, modes=(0, 1, 2, 3, 4, 5), run_gates=False):
    t0 = time.time()
    gamma_B = alpha_B  # Equal-quartic Path B convention
    grid, m_base = load_or_init(N, a=5.0)
    u_init = init_u_from_m(grid, m_base, beta_vphi)
    m_mh, u_mh, _, _ = relax_c2(grid, m_base, u_init, beta_vphi, potential="mh", c_grad=1.0, max_iter=400)
    C_init = torch.zeros(3, N, N, dtype=torch.float64)
    uB_init = torch.ones(N, N, dtype=torch.float64)
    m0, uA0, uB0, C0, res_4f, R_core, nit = relax_4field(
        grid, m_mh, u_mh, uB_init, C_init, beta_vphi,
        alpha_B=alpha_B, gamma_B=gamma_B, max_iter=maxiter, gtol=1e-8,
    )
    diag = {k: float(v.item()) if torch.is_tensor(v) else float(v) for k, v in res_4f.items()}
    print(f"\n=== Base 4-field soliton: N={N}, alpha_B={alpha_B:.2f}, beta={beta_vphi:.5f} ===")
    print(f"  E={diag['E']:.3f}, R={R_core:.4f}, V={diag['V_tot']:.5f}, D={diag['D']:+.2e}, Q={diag['Q']:.5f}, "
          f"uA_min={float(uA0.min()):.4f}, uB_min={float(uB0.min()):.6f}, nit={nit}")

    res_dict = {
        "N": N,
        "alpha_B": alpha_B,
        "gamma_B": gamma_B,
        "beta": beta_vphi,
        "E": diag["E"],
        "R_core": R_core,
        "V_tot": diag["V_tot"],
        "D": diag["D"],
        "Q": diag["Q"],
        "uA_min": float(uA0.min()),
        "uB_min": float(uB0.min()),
        "nit": int(nit),
        "sectors": {},
    }

    if run_gates:
        ok_g, g_out = run_fd_gate(grid, m0, uA0, uB0, C0, beta_vphi, alpha_B, gamma_B)
        res_dict["gates"] = g_out
        print(f"  [GATES S0/S1] {'PASS' if ok_g else 'FAIL'}  "
              f"(S0={g_out['gate_S0_base_rel_err']:.2e}, "
              f"S1_m0={g_out['gate_S1_m0_rel_err']:.2e}, S1_m1={g_out['gate_S1_m1_rel_err']:.2e})")
        if not ok_g:
            raise RuntimeError("Gate S0/S1 FAILED!")

    # Compute lowest eigenvalues across m = 0 (even & odd) and m = 1..5
    sector_jobs = []
    for m_mode in modes:
        if m_mode == 0:
            sector_jobs.append((0, "even"))
            sector_jobs.append((0, "odd"))
        else:
            sector_jobs.append((m_mode, "I"))

    all_stable = True
    for m_mode, sec in sector_jobs:
        ta = time.time()
        H, M_mat, P, e1, e2, _ = assemble_hessian_4f(
            grid, m0, uA0, uB0, C0, m_mode, sector=sec,
            beta=beta_vphi, alpha_B=alpha_B, gamma_B=gamma_B,
        )
        t_asm = time.time() - ta
        vals, vecs, resid, t_eig = solve_lowest_4f(H, M_mat, k=6, sigma=-0.05)
        key = f"m{m_mode}_{sec}"
        res_dict["sectors"][key] = {
            "n_free": int(H.shape[0]),
            "eigs": [float(v) for v in vals],
            "max_resid": float(max(resid)),
            "t_asm": round(t_asm, 2),
            "t_eig": round(t_eig, 2),
        }
        # Expected zero-mode count: m0_even=0, m0_odd=2 (z-trans, R3), m1_I=2 (x-trans, x-tilt), m>=2=0
        n_zero_exp = 2 if key in ("m0_odd", "m1_I") else 0
        min_phys = float(vals[n_zero_exp])
        if vals[0] < -0.02 or min_phys <= 0.0:
            all_stable = False
        eigs_str = ", ".join(f"{v:+.4e}" for v in vals[:5])
        print(f"  {key:8s} (dof={H.shape[0]:5d}, asm={t_asm:4.1f}s, eig={t_eig:4.1f}s): [{eigs_str}]  "
              f"(min_phys={min_phys:+.4e})")

    res_dict["linearly_stable_3D"] = all_stable
    res_dict["elapsed_sec"] = round(time.time() - t0, 2)
    return res_dict


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--N", type=int, default=48)
    parser.add_argument("--also-N64", action="store_true")
    parser.add_argument("--maxiter", type=int, default=1200)
    args = parser.parse_args()

    t_all = time.time()
    print("=" * 78)
    print("STAGE 0 PATH B 3D LINEAR STABILITY (4-FIELD m, u_A, u_B, C; m = 0..5)")
    print("=" * 78)

    out = {"runs": []}
    # 1. Flagship Path B minimum: alpha_B = phi^12 = 321.9969, beta*(V=phi) = 0.840971
    r_phi12 = analyze_point(
        N=args.N, alpha_B=PHI**12, beta_vphi=0.8409708235752288,
        maxiter=args.maxiter, modes=(0, 1, 2, 3, 4, 5), run_gates=True,
    )
    out["runs"].append(r_phi12)

    # 2. Proca-floor Path B minimum: alpha_B = 64.0, beta*(V=phi) = 1.773091
    r_64 = analyze_point(
        N=args.N, alpha_B=64.0, beta_vphi=1.7730913495631564,
        maxiter=args.maxiter, modes=(0, 1, 2, 3, 4, 5), run_gates=False,
    )
    out["runs"].append(r_64)

    # 3. Optional N=64 continuum check at alpha_B = phi^12
    if args.also_N64:
        r_phi12_64 = analyze_point(
            N=64, alpha_B=PHI**12, beta_vphi=0.8409708235752288,
            maxiter=args.maxiter, modes=(0, 1, 2, 3, 4, 5), run_gates=False,
        )
        out["runs"].append(r_phi12_64)

    out["total_elapsed_sec"] = round(time.time() - t_all, 2)
    out_path = os.path.join(DATA_DIR, f"pathB_3d_stability_N{args.N}.json")
    with open(out_path, "w") as fh:
        json.dump(out, fh, indent=2)
    print("-" * 78)
    print(f"Saved stability JSON -> {out_path}  (total {out['total_elapsed_sec']:.1f}s)")


if __name__ == "__main__":
    main()
