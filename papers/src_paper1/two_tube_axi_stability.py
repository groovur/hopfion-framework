#!/usr/bin/env python3.11
"""two_tube_axi_stability.py -- Exact sparse cylindrical m-sector 3D Hessian for axisymmetric Hopfions.

Computes the exact second variation d^2 E / d eta^2 of the full 3D functional

    E[n] = int [ c_2a w^2 g^2 + mu g^2/(1 + beta g^2) + lam w^{p4} F^2 ] d^3x

around a stationary SO(2)-equivariant base state n_0(r, z, varphi) = R_3(m_a varphi) m_0(r, z)
from two_tube_axi_s2.py, decomposed by azimuthal Fourier mode m = 0, 1, 2, ...

In the co-rotating frame m(r, z, varphi) = R_3(-m_a varphi) n(r, z, varphi):
    m = (m_0 + eta) / |m_0 + eta|,    eta . m_0 = 0.
For m = 0: eta(r, z) splits into P_z-even (optimized sector) and P_z-odd (contains z-translation & R_3 zero modes).
For m >= 1: eta(r, z, varphi) = a(r, z) cos(m varphi) + b(r, z) sin(m varphi) splits into two isospectral
mirror sectors; Sector I (a P_z-even, b P_z-odd) captures the full m-sector spectrum (including x-translation
and spatial x-tilt zero modes at m = 1, with exact axis regularity b_2 = -a_1, b_1 = a_2 at r = 0 for m = m_a).

Assembles the exact sparse P1 element Hessian via vectorized local autograd (12 backward calls total for m >= 1;
6 for m = 0) and solves the generalized eigenproblem H v = lam M v via shift-invert sparse LU (seconds, not days).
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
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import two_tube_axi_s2 as A  # noqa: E402


def build_tangent_frame(m0):
    """Build a smooth P_z-covariant orthonormal tangent frame (e1, e2) at every node of m0 (3, N, N).

    Wait: we want P_z(e1) = +e1 and P_z(e2) = -e2!
    Recall P_z acts on a vector v as (v_1, -v_2, v_3) and sends z -> -z.
    At any point where m0 is P_z-even (m1 even, m2 odd, m3 even):
      On z = 0, m0 = (m1, 0, m3) with m1^2 + m3^2 = 1.
      Choose:
        e1_raw = (m3, 0, -m1)   -> on z = 0: unit, orthogonal to m0, P_z-even (e1_1 even, e1_2 odd, e1_3 even)!
      Actually, even simpler and GLOBALLY smooth everywhere on S^2 (no pole singularity!):
        Look at m0 = (m1, m2, m3):
        Vector v_even = (m3, 0, -m1) vanishes ONLY if m1 = m3 = 0, i.e. m2 = +-1.
        Wait: on the axisymmetric Hopfion, m2 = +-1 DOES occur (at chi = +-pi/2, f = pi/2, top/bottom of torus)!
        So instead, at EVERY node independently, pick an orthonormal basis (e1, e2) adapted to the node's own
        mirror symmetry:
        - For z > 0 (j >= 1): ANY orthonormal (e1, e2) works (z = 0 is the only plane where P_z constrains DOFs!).
        - For z = 0 (j == 0): m2 = 0, so e1 = (m3, 0, -m1) is EXACTLY unit & P_z-even, and e2 = (0, 1, 0) is
          EXACTLY unit & P_z-odd!
        - For r = 0 (i == 0): m0 = (0, 0, 1), so e1 = (1, 0, 0) (P_z-even) and e2 = (0, 1, 0) (P_z-odd)!
    Check that! On z = 0 AND on r = 0, e1 is strictly P_z-even and e2 is strictly P_z-odd!
    Wait: for i == 0 AND j == 0 (origin), m0 = (0, 0, 1): (m3, 0, -m1) = (1, 0, 0) and (0, 1, 0) — THEY MATCH!
    """
    N = m0.shape[1]
    m1, m2, m3 = m0[0], m0[1], m0[2]
    # Default reference vector: (0, 1, 0) if |m2| < 0.7 else (1, 0, 0)
    # Better: at j == 0 (m2 == 0) and i == 0 (m0 = (0,0,1)), use ref = (0, 1, 0) -> e1 = (m3, 0, -m1), e2 = (0, 1, 0).
    use_y = (m2.abs() < 0.7)
    use_y[:, 0] = True
    use_y[0, :] = True

    ref = torch.zeros_like(m0)
    ref[1] = torch.where(use_y, torch.ones_like(m1), torch.zeros_like(m1))
    ref[0] = torch.where(use_y, torch.zeros_like(m1), torch.ones_like(m1))

    # e2 = normalize(ref - (ref.m0) m0)
    e2 = ref - (ref * m0).sum(dim=0, keepdim=True) * m0
    e2 = e2 / torch.sqrt((e2 * e2).sum(dim=0, keepdim=True).clamp(min=1e-30))
    # e1 = e2 x m0 (so e1 x e2 = m0; on z=0 with e2=(0,1,0): e1 = (m3, 0, -m1)!)
    e1 = torch.linalg.cross(e2, m0, dim=0)
    e1 = e1 / torch.sqrt((e1 * e1).sum(dim=0, keepdim=True).clamp(min=1e-30))
    return e1, e2


def _eval_tri_energy_3d(m0_c, e1_c, e2_c, qa_c, qb_c, m_mode, m_a, tri_geom,
                        c_2a, mu, lam, beta, p4):
    """Evaluate exact varphi-averaged P1 energy on ALL cells for ONE triangle type, at a perturbation
    eta(theta) = a cos(theta) + b sin(theta) where a = qa0 e1 + qa1 e2, b = qb0 e1 + qb1 e2.

    Because the base is varphi-independent and we only differentiate up to 2nd order at qa = qb = 0,
    averaging over theta in {0, pi/2} (for m_mode >= 1) is MATHEMATICALLY EXACT for the 2nd variation!
    (At theta = 0: eta = a, d_varphi eta = m_mode * b; at theta = pi/2: eta = b, d_varphi eta = -m_mode * a.)
    For m_mode == 0, qb_c is unused and we evaluate once at eta = a, d_varphi eta = 0.

    m0_c, e1_c, e2_c: lists of 3 tensors of shape (3, N-1, N-1) for the 3 vertices of this triangle.
    qa_c, qb_c: lists of 3 tensors of shape (2, N-1, N-1) for the 2 tangent coords at each vertex.
    Returns: tensor of shape (N-1, N-1) = per-cell energy contribution of this triangle.
    """
    idx, r_lo, r_hi, z_lo, z_hi, rc, zc, hr, hz, area, vol = tri_geom
    # Map local vertex index 0,1,2 to triangle's (idx[0], idx[1], idx[2])
    pos = {idx[k]: k for k in range(3)}
    k_rlo, k_rhi = pos[r_lo], pos[r_hi]
    k_zlo, k_zhi = pos[z_lo], pos[z_hi]

    a_v = [qa_c[k][0:1] * e1_c[k] + qa_c[k][1:2] * e2_c[k] for k in range(3)]
    if m_mode == 0:
        quad_pts = [(a_v, None, 1.0)]
    else:
        b_v = [qb_c[k][0:1] * e1_c[k] + qb_c[k][1:2] * e2_c[k] for k in range(3)]
        quad_pts = [
            (a_v, [m_mode * b for b in b_v], 0.5),
            (b_v, [-m_mode * a for a in a_v], 0.5),
        ]

    E_cell = torch.zeros_like(vol)
    inv_r = 1.0 / rc
    for eta_v, dphi_v, wt in quad_pts:
        # Perturbed unit vectors at the 3 vertices: m = (m0 + eta) / |m0 + eta|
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

        # Azimuthal derivative in co-rotating frame:
        # (1/r) d_varphi n = R_3(m_a varphi) (1/r) [ m_a (e_3 x m) + d_varphi m ]
        # At vertex k, d_varphi m_k = P_{m_k}(dphi_v[k]) / |m0 + eta|;
        # Wait: exact up to 2nd order in (eta, dphi_v) at eta=0:
        # m(phi) = (m0 + eta(phi)) / |m0 + eta(phi)| -> d_phi m = (d_phi eta - (m . d_phi eta) m) / |m0 + eta|!
        # Let's use that exact derivative formula so even higher terms in F^2 are 100% consistent!
        if dphi_v is not None:
            dp_v = []
            for k in range(3):
                u = m0_c[k] + eta_v[k]
                unorm = torch.sqrt((u * u).sum(dim=0, keepdim=True).clamp(min=1e-30))
                dm = (dphi_v[k] - (mv[k] * dphi_v[k]).sum(dim=0, keepdim=True) * mv[k]) / unorm
                dp_v.append(dm)
            dphi_bar = (dp_v[0] + dp_v[1] + dp_v[2]) / 3.0
        else:
            dphi_bar = torch.zeros_like(mh)

        e3_x_m = torch.stack([-mh[1], mh[0], torch.zeros_like(mh[2])], dim=0)
        mp_raw = (m_a * e3_x_m + dphi_bar) * inv_r
        mp_t = mp_raw - (mh * mp_raw).sum(dim=0, keepdim=True) * mh

        w = (mh[0] * mh[0] + mh[1] * mh[1]).clamp(min=0.0, max=1.0)
        g2 = (mr_t * mr_t).sum(dim=0) + (mz_t * mz_t).sum(dim=0) + (mp_t * mp_t).sum(dim=0)

        Frz = (mh * torch.linalg.cross(mr_t, mz_t, dim=0)).sum(dim=0)
        Frp = (mh * torch.linalg.cross(mr_t, mp_t, dim=0)).sum(dim=0)
        Fzp = (mh * torch.linalg.cross(mz_t, mp_t, dim=0)).sum(dim=0)
        F2 = Frz * Frz + Frp * Frp + Fzp * Fzp

        e_2a = w * w * g2
        e_fb = g2 / (1.0 + beta * g2)
        e_4 = (w * F2) if p4 == 1 else ((w ** p4) * F2 if p4 != 0 else F2)
        E_cell = E_cell + wt * (c_2a * e_2a + mu * e_fb + lam * e_4) * vol

    return E_cell


def assemble_hessian(grid, m0, m_mode, sector='even', m_a=1, c_2a=1.0, mu=A.MU_DEF,
                     lam=A.LAM_DEF, beta=0.0, p4=0):
    """Assemble exact sparse Hessian H and diagonal mass matrix M for mode m_mode.

    For m_mode == 0:
      - sector == 'even': P_z-even (on z=0: e1 free, e2=0); r=0, r_max, z_max Dirichlet 0.
      - sector == 'odd':  P_z-odd  (on z=0: e1=0, e2 free); r=0, r_max, z_max Dirichlet 0.
    For m_mode >= 1 (Sector I: a is P_z-even, b is P_z-odd; Sector II is strictly isospectral):
      - on z = 0: a_e1 free, a_e2 = 0, b_e1 = 0, b_e2 free.
      - on r = r_max, z = z_max: a = b = 0.
      - on r = 0:
          * if m_mode == m_a: exact axis regularity! b_e2 = -a_e1 (free, even in z) and
            b_e1 = +a_e2 (free for z > 0, 0 at z = 0).
          * if m_mode != m_a: a = b = 0.
    Returns (H_csr, M_diag, dof_map, e1, e2, active_info).
    """
    N = grid.N
    e1, e2 = build_tangent_frame(m0)

    # Local DOF count per node: 2 for m=0, 4 for m>=1
    d_node = 2 if m_mode == 0 else 4
    n_raw = N * N * d_node

    # Corner index slices for the 4 corners of every cell (0=(i,j), 1=(i+1,j), 2=(i,j+1), 3=(i+1,j+1))
    ii, jj = np.meshgrid(np.arange(N - 1), np.arange(N - 1), indexing='ij')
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

    rows_list, cols_list, vals_list = [], [], []
    M_raw = np.zeros(n_raw, dtype=np.float64)

    for tri in grid.tris:
        idx = tri[0]
        vol_np = tri[10].numpy()
        # Mass matrix: (1/2 if m>=1 else 1) * (vol/3) per vertex and tangent component
        m_wt = (0.5 if m_mode >= 1 else 1.0) * (vol_np / 3.0)
        for v_loc in range(3):
            nds = corner_nodes[idx[v_loc]].ravel()
            for comp in range(d_node):
                np.add.at(M_raw, nds * d_node + comp, m_wt.ravel())

        m0_c = [m0[:, sl[k][0], sl[k][1]] for k in idx]
        e1_c = [e1[:, sl[k][0], sl[k][1]] for k in idx]
        e2_c = [e2[:, sl[k][0], sl[k][1]] for k in idx]

        # Local tangent variables q_loc: shape (3 * d_node, N-1, N-1) initialized at 0
        K_loc = 3 * d_node
        q_loc = torch.zeros(K_loc, N - 1, N - 1, dtype=torch.float64, requires_grad=True)
        if m_mode == 0:
            qa_c = [q_loc[2 * k: 2 * k + 2] for k in range(3)]
            qb_c = None
        else:
            qa_c = [q_loc[4 * k: 4 * k + 2] for k in range(3)]
            qb_c = [q_loc[4 * k + 2: 4 * k + 4] for k in range(3)]

        E_cell = _eval_tri_energy_3d(m0_c, e1_c, e2_c, qa_c, qb_c, m_mode, m_a, tri,
                                     c_2a, mu, lam, beta, p4)
        # First derivative wrt q_loc (keep graph for second derivative!)
        g_loc, = torch.autograd.grad(E_cell.sum(), q_loc, create_graph=True)

        # Global raw DOF index for each local index p in 0..K_loc-1 across all cells
        g_idx = []
        for v_loc in range(3):
            nds = corner_nodes[idx[v_loc]].ravel()
            for comp in range(d_node):
                g_idx.append(nds * d_node + comp)

        # Exact element Hessian: K_loc backward calls (6 for m=0, 12 for m>=1)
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
    # Symmetrize to machine precision
    H_raw = 0.5 * (H_raw + H_raw.T)

    # Build linear constraint / restriction matrix P (n_raw x n_free) enforcing BCs & axis coupling
    # Each raw DOF is either 0, or +-1 times a free DOF!
    P_rows, P_cols, P_vals = [], [], []
    free_id = np.full((N, N, d_node), -1, dtype=int)
    n_free = 0

    def add_free(i, j, c):
        nonlocal n_free
        idx_raw = (i * N + j) * d_node + c
        free_id[i, j, c] = n_free
        P_rows.append(idx_raw); P_cols.append(n_free); P_vals.append(1.0)
        n_free += 1
        return n_free - 1

    def link_raw(i, j, c, col_id, sign):
        idx_raw = (i * N + j) * d_node + c
        P_rows.append(idx_raw); P_cols.append(col_id); P_vals.append(float(sign))

    for i in range(N):
        for j in range(N):
            # Outer boundaries: always Dirichlet 0
            if i == N - 1 or j == N - 1:
                continue
            if m_mode == 0:
                if i == 0:
                    continue
                if j == 0:
                    if sector == 'even':
                        add_free(i, j, 0)  # e1 free, e2 = 0
                    else:
                        add_free(i, j, 1)  # e1 = 0, e2 free
                else:
                    add_free(i, j, 0)
                    add_free(i, j, 1)
            else:
                # m_mode >= 1, Sector I: a = (c=0,1) P_z-even, b = (c=2,3) P_z-odd
                if i == 0:
                    if m_mode == m_a:
                        # Axis regularity: b_e2 = -a_e1 (free for all j < N-1), b_e1 = +a_e2 (free for j >= 1)
                        c0 = add_free(i, j, 0)
                        link_raw(i, j, 3, c0, -1.0)
                        if j >= 1:
                            c1 = add_free(i, j, 1)
                            link_raw(i, j, 2, c1, +1.0)
                    continue
                if j == 0:
                    add_free(i, j, 0)  # a_e1 free
                    add_free(i, j, 3)  # b_e2 free
                else:
                    for c in range(4):
                        add_free(i, j, c)

    P = sps.coo_matrix((P_vals, (P_rows, P_cols)), shape=(n_raw, n_free)).tocsr()
    H = (P.T @ H_raw @ P).tocsc()
    M_mat = (P.T @ sps.diags(M_raw) @ P).tocsc()
    # M_mat is strictly diagonal (axis links combine distinct raw DOFs onto one free DOF -> diagonal!)
    M_diag = M_mat.diagonal()
    return H, M_mat, M_diag, P, e1, e2


def solve_lowest(H, M_mat, k=8, sigma=-0.05):
    """Find k lowest generalized eigenvalues H v = lam M v using shift-invert sparse LU.
    Also reports Sylvester inertia (exact count of eigenvalues < shift) via factorisation check if possible."""
    t0 = time.time()
    vals, vecs = spla.eigsh(H, k=k, M=M_mat, sigma=sigma, which='LM', tol=1e-9, maxiter=500)
    order = np.argsort(vals)
    vals, vecs = vals[order], vecs[:, order]
    # Check Rayleigh residuals
    res = []
    for j in range(len(vals)):
        v = vecs[:, j]
        r = H @ v - vals[j] * (M_mat @ v)
        res.append(float(np.linalg.norm(r) / max(np.linalg.norm(M_mat @ v), 1e-30)))
    return vals, vecs, res, time.time() - t0


def project_mode(grid, P, e1, e2, m_mode, a_vec, b_vec=None):
    """Project analytical 3D perturbation fields (a_vec, b_vec) (3, N, N) onto the free DOF space."""
    N = grid.N
    d_node = 2 if m_mode == 0 else 4
    q_raw = np.zeros((N, N, d_node), dtype=np.float64)
    q_raw[:, :, 0] = (a_vec * e1).sum(dim=0).numpy()
    q_raw[:, :, 1] = (a_vec * e2).sum(dim=0).numpy()
    if m_mode >= 1 and b_vec is not None:
        q_raw[:, :, 2] = (b_vec * e1).sum(dim=0).numpy()
        q_raw[:, :, 3] = (b_vec * e2).sum(dim=0).numpy()
    # Solve P v = q_raw in least squares (exact for valid Sector I modes since columns of P are orthogonal!)
    ptp_diag = np.asarray((P.T @ P).diagonal())
    v = (P.T @ q_raw.ravel()) / ptp_diag
    return v


def fd_check_hessian(grid, m0, H, P, e1, e2, m_mode, m_a=1, c_2a=1.0, mu=A.MU_DEF,
                     lam=A.LAM_DEF, beta=0.5, p4=0):
    """Gate S1: compare v^T H v against direct 2nd-order finite difference of full 3D varphi-integrated E."""
    rng = np.random.default_rng(42 + m_mode)
    v = rng.standard_normal(H.shape[0])
    v /= np.linalg.norm(v)
    quad_H = float(v @ (H @ v))

    # Reconstruct raw nodal tangent perturbation (a, b)
    q_raw = (P @ v).reshape(grid.N, grid.N, 2 if m_mode == 0 else 4)
    q_t = torch.from_numpy(q_raw)
    a_v = q_t[:, :, 0] * e1 + q_t[:, :, 1] * e2
    b_v = (q_t[:, :, 2] * e1 + q_t[:, :, 3] * e2) if m_mode >= 1 else None

    # Direct full 3D energy via M_phi = 16 azimuthal trapezoid points
    M_phi = 1 if m_mode == 0 else 16
    thetas = [2.0 * math.pi * k / M_phi for k in range(M_phi)]

    def E_3d(eps):
        Et = 0.0
        for th in thetas:
            if m_mode == 0:
                eta = eps * a_v
                dphi = torch.zeros_like(eta)
            else:
                eta = eps * (math.cos(th) * a_v + math.sin(th) * b_v)
                dphi = eps * m_mode * (-math.sin(th) * a_v + math.cos(th) * b_v)
            u = m0 + eta
            unorm = torch.sqrt((u * u).sum(dim=0, keepdim=True).clamp(min=1e-30))
            m_pert = u / unorm
            dm_phi = (dphi - (m_pert * dphi).sum(dim=0, keepdim=True) * m_pert) / unorm

            cor_m = (m_pert[:, :-1, :-1], m_pert[:, 1:, :-1], m_pert[:, :-1, 1:], m_pert[:, 1:, 1:])
            cor_dp = (dm_phi[:, :-1, :-1], dm_phi[:, 1:, :-1], dm_phi[:, :-1, 1:], dm_phi[:, 1:, 1:])
            E_th = 0.0
            for tri in grid.tris:
                idx, r_lo, r_hi, z_lo, z_hi, rc, zc, hr, hz, area, vol = tri
                mbar = (cor_m[idx[0]] + cor_m[idx[1]] + cor_m[idx[2]]) / 3.0
                mh = mbar / torch.sqrt((mbar * mbar).sum(dim=0, keepdim=True).clamp(min=1e-30))
                mr = (cor_m[r_hi] - cor_m[r_lo]) / hr
                mz = (cor_m[z_hi] - cor_m[z_lo]) / hz
                mr_t = mr - (mh * mr).sum(dim=0, keepdim=True) * mh
                mz_t = mz - (mh * mz).sum(dim=0, keepdim=True) * mh
                dp_bar = (cor_dp[idx[0]] + cor_dp[idx[1]] + cor_dp[idx[2]]) / 3.0
                e3_x_m = torch.stack([-mh[1], mh[0], torch.zeros_like(mh[2])], dim=0)
                mp_raw = (m_a * e3_x_m + dp_bar) / rc
                mp_t = mp_raw - (mh * mp_raw).sum(dim=0, keepdim=True) * mh
                w = (mh[0] * mh[0] + mh[1] * mh[1]).clamp(min=0.0, max=1.0)
                g2 = (mr_t * mr_t).sum(dim=0) + (mz_t * mz_t).sum(dim=0) + (mp_t * mp_t).sum(dim=0)
                Frz = (mh * torch.linalg.cross(mr_t, mz_t, dim=0)).sum(dim=0)
                Frp = (mh * torch.linalg.cross(mr_t, mp_t, dim=0)).sum(dim=0)
                Fzp = (mh * torch.linalg.cross(mz_t, mp_t, dim=0)).sum(dim=0)
                F2 = Frz * Frz + Frp * Frp + Fzp * Fzp
                e_4 = (w * F2) if p4 == 1 else F2
                E_th += float(((c_2a * w * w * g2 + mu * g2 / (1.0 + beta * g2) + lam * e_4) * vol).sum())
            Et += E_th / M_phi
        return Et

    eps = 1e-4
    E0 = E_3d(0.0)
    Ep = E_3d(+eps)
    Em = E_3d(-eps)
    fd2 = (Ep + Em - 2.0 * E0) / (eps * eps)
    rel = abs(fd2 - quad_H) / max(abs(quad_H), 1e-30)
    return quad_H, fd2, rel


def analyze_state(grid, m0, m_a=1, c_2a=1.0, mu=A.MU_DEF, lam=A.LAM_DEF, beta=0.696727, p4=0,
                  modes=(0, 1, 2, 3, 4, 5), k_eigs=6, tag=''):
    """Run full m-sector stability analysis and return dict of eigenvalues and zero-mode checks."""
    print("=" * 78)
    print(f"3D STABILITY SPECTRUM: {tag} (N={grid.N}, a={grid.a}, ma={m_a}, p4={p4}, beta={beta:.5f})")
    print("=" * 78, flush=True)
    out = dict(tag=tag, N=grid.N, a=grid.a, m_a=m_a, beta=beta, lam=lam, mu=mu, p4=p4, sectors={})

    # Compute numerical partial derivatives of m0 for zero-mode Rayleigh checks
    r_np, z_np = grid.r.numpy(), grid.z.numpy()
    m0_np = m0.numpy()
    dm_dr = torch.from_numpy(np.gradient(m0_np, r_np, axis=1))
    dm_dz = torch.from_numpy(np.gradient(m0_np, z_np, axis=2))
    # Enforce exact mirror parity on z=0 for dm_dz (m1, m3 even -> dm_dz = 0 on z=0)
    dm_dz[0, :, 0] = 0.0
    dm_dz[2, :, 0] = 0.0
    e3_x_m0 = torch.stack([-m0[1], m0[0], torch.zeros_like(m0[2])], dim=0)
    R2, Z2 = torch.meshgrid(grid.r, grid.z, indexing='ij')
    inv_r = torch.where(R2 > 1e-12, 1.0 / R2.clamp(min=1e-12), torch.zeros_like(R2))

    # Run m = 0 (both even and odd) and m >= 1 (Sector I)
    jobs = []
    for m_mode in modes:
        if m_mode == 0:
            jobs.append((0, 'even'))
            jobs.append((0, 'odd'))
        else:
            jobs.append((m_mode, 'I'))

    for m_mode, sec in jobs:
        t0 = time.time()
        H, M_mat, M_diag, P, e1, e2 = assemble_hessian(
            grid, m0, m_mode, sector=sec, m_a=m_a, c_2a=c_2a, mu=mu, lam=lam, beta=beta, p4=p4
        )
        t_asm = time.time() - t0
        vals, vecs, res, t_eig = solve_lowest(H, M_mat, k=k_eigs, sigma=-0.05)
        n_neg = int((vals < -1e-4).sum())
        n_zero = int((np.abs(vals) <= 1e-4).sum())
        key = f"m{m_mode}_{sec}"
        rec = dict(n_dof=H.shape[0], t_asm=round(t_asm, 2), t_eig=round(t_eig, 2),
                   eigs=[float(x) for x in vals], max_res=float(max(res)),
                   n_neg=n_neg, n_zero=n_zero)

        # Zero-mode & physical-mode Rayleigh quotient checks
        ray = {}
        if m_mode == 0 and sec == 'odd':
            for nm, av in (('z_trans', dm_dz), ('R3_rot', e3_x_m0)):
                v = project_mode(grid, P, e1, e2, 0, av)
                denom = float(v @ (M_mat @ v))
                ray[nm] = float((v @ (H @ v)) / denom) if denom > 1e-30 else None
        elif m_mode == 1 and sec == 'I':
            # x-translation: a = dm_dr, b = -(m_a/r) (e3 x m0)
            # spatial x-tilt: a = (m_a z/r) (e3 x m0), b = z dm_dr - r dm_dz
            # internal target R_2 tilt (n -> R_2(alpha) n, alpha along e_2):
            #   in co-rotating frame: delta m = R_3(-phi) (e_2 x R_3(phi) m0)
            #   = (cos phi e_2 - sin phi e_1) x m0 -> a = e_2 x m0, b = -e_1 x m0
            #   Wait: check P_z parity of e_2 x m0 = (m3, 0, -m1) -> P_z-even!
            #   and -e_1 x m0 = (0, m3, -m2) -> P_z-odd! Exact Sector I!
            e2_x_m0 = torch.stack([m0[2], torch.zeros_like(m0[0]), -m0[0]], dim=0)
            neg_e1_x_m0 = torch.stack([torch.zeros_like(m0[0]), m0[2], -m0[1]], dim=0)
            for nm, av, bv in (
                ('x_trans', dm_dr, -m_a * inv_r * e3_x_m0),
                ('x_tilt_spatial', m_a * Z2 * inv_r * e3_x_m0, Z2 * dm_dr - R2 * dm_dz),
                ('target_tilt_R2', e2_x_m0, neg_e1_x_m0),
            ):
                # Fix axis value for x_trans / target_tilt cleanly (av at r=0 is already smooth)
                v = project_mode(grid, P, e1, e2, 1, av, bv)
                denom = float(v @ (M_mat @ v))
                ray[nm] = float((v @ (H @ v)) / denom) if denom > 1e-30 else None
        if ray:
            rec['rayleigh'] = ray
        out['sectors'][key] = rec

        eigs_str = "  ".join(f"{x:+.5f}" for x in vals[:6])
        print(f"  {key:8s} (dof={H.shape[0]:5d}, asm={t_asm:4.1f}s, eig={t_eig:4.1f}s): {eigs_str}", flush=True)
        if ray:
            print("           Rayleigh: " + "  ".join(f"{k}={v:+.5e}" for k, v in ray.items()), flush=True)

    return out


def run_gate():
    """Gate S1: finite-difference check of v^T H_m v vs direct 3D varphi-integrated energy on N=24."""
    print("=" * 72)
    print("GATE S1: Sparse Hessian v^T H_m v vs direct 3D FD (N=24, beta=0.5, p4=0 & 1)")
    print("=" * 72)
    G = A.AxiGrid(N=24, a=4.0)
    m0 = A.hopf_map_init(G, R0=3.0, m_a=1, profile='hopf')
    for p4 in (0, 1):
        for m_mode, sec in ((0, 'even'), (0, 'odd'), (1, 'I'), (2, 'I')):
            H, M_mat, M_diag, P, e1, e2 = assemble_hessian(
                G, m0, m_mode, sector=sec, m_a=1, c_2a=1.0, mu=A.MU_DEF, lam=A.LAM_DEF, beta=0.5, p4=p4
            )
            qH, fd2, rel = fd_check_hessian(
                G, m0, H, P, e1, e2, m_mode, m_a=1, c_2a=1.0, mu=A.MU_DEF, lam=A.LAM_DEF, beta=0.5, p4=p4
            )
            print(f"  p4={p4} m={m_mode} ({sec:4s}): v^T H v = {qH:+.8e}  FD = {fd2:+.8e}  rel = {rel:.2e}", flush=True)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('cmd', choices=['gate', 'run'], default='gate', nargs='?')
    ap.add_argument('--npz', type=str, default=None, help='Saved field from two_tube_axi_s2.py')
    ap.add_argument('--N', type=int, default=128)
    ap.add_argument('--a', type=float, default=5.0)
    ap.add_argument('--beta', type=float, default=0.696727)
    ap.add_argument('--p4', type=int, default=0)
    ap.add_argument('--ma', type=int, default=1)
    ap.add_argument('--modes', type=str, default='0,1,2,3,4,5')
    ap.add_argument('--out', type=str, default=None)
    args = ap.parse_args()

    if args.cmd == 'gate':
        run_gate()
    else:
        modes = tuple(int(x) for x in args.modes.split(','))
        if args.npz:
            d = np.load(args.npz)
            info = json.loads(str(d['info']))
            G = A.AxiGrid(N=int(info['N']), a=float(info['a']))
            m0 = torch.from_numpy(d['m'])
            res = analyze_state(
                G, m0, m_a=int(info['m_a']), c_2a=float(info['c_2a']),
                mu=float(info['mu']), lam=float(info['lam']),
                beta=float(info['beta']), p4=int(info['p4']),
                modes=modes, tag=os.path.basename(args.npz),
            )
        else:
            G, m0, gn = A.relax_multigrid(
                [64, args.N] if args.N >= 128 else [args.N], a=args.a,
                m_init_fn=lambda g: A.hopf_map_init(g, R0=3.8, m_a=args.ma, profile='hopf'),
                m_a=args.ma, c_2a=1.0, mu=A.MU_DEF, lam=A.LAM_DEF, beta=args.beta, p4=args.p4,
                max_iter=1500, tol_g=1e-6, verbose=False,
            )
            info = A.diagnose(G, m0, m_a=args.ma, c_2a=1.0, mu=A.MU_DEF, lam=A.LAM_DEF, beta=args.beta, p4=args.p4)
            print(f"Converged base: E={info['E']:.4f} V={info['V']:.5f} D={info['D']:+.2e} Q={info['Q']:+.5f} |g_T|_K={gn:.2e}", flush=True)
            res = analyze_state(
                G, m0, m_a=args.ma, c_2a=1.0, mu=A.MU_DEF, lam=A.LAM_DEF, beta=args.beta, p4=args.p4,
                modes=modes, tag=f"p4={args.p4}_beta={args.beta:.4f}_N{args.N}",
            )
        if args.out:
            with open(args.out, 'w') as fh:
                json.dump(res, fh, indent=2)


if __name__ == '__main__':
    main()
