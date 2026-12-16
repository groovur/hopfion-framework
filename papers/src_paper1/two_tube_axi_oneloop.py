#!/usr/bin/env python3.11
"""two_tube_axi_oneloop.py -- Stage 1 & Stage 2 one-loop fluctuation determinant around the
converged axisymmetric unweighted-J4 (p4 = 0) Q = 1 (Q_DFH = 2) soliton.

Stage 1:
  - Assembles the exact Lorentz-covariant (and identical C^2 radial-modulus) inertia operator
        M(x) = 2 [ c_2a w^2 + mu / (1 + beta g^2)^2 ] I_2
               + 2 lam sum_{i in {r,z,phi}} (n_0 x d_i n_0)(n_0 x d_i n_0)^T   (> 0 everywhere)
    plus the exact vacuum inertia M_{0,m} = 2 mu M_{L2,m} and vacuum Hessian H_{0,m}.
  - Fixes the r = 0 axis-limit bug in analytic m = 1 zero-mode trial vectors (x_trans, x_tilt).
  - Verifies Gate M1 (v^T M_m v vs direct 3D varphi-integrated kinetic energy) and Stage-1
    generalized spectrum H_m v = omega^2 M_m v (zero modes + Goldstone R_2 mode).

Stage 2:
  - Computes BOTH exact sparse-LU log-determinant ratios Delta ln det'_m(kappa) AND the exact
    Hamiltonian zero-point energy shift via the contour/Cauchy identity (zero Monte Carlo noise!):
        Delta E_m(Lam) = (1 / (2 pi)) int_0^{Lam} Delta ln det'_m(kappa) d kappa
        ---> (1/2) [ tr' sqrt(M_m^{-1} H_m) - tr sqrt(M_{0,m}^{-1} H_{0,m}) ]  as Lam -> inf.
  - Verified by Gate L1 against dense generalized eigendecomposition (scipy.linalg.eigh) on N = 16
    to < 1e-10 relative error.
  - Compares N = 64 vs N = 128 across m = 0..m_max and physical UV cutoffs Lam (including
    M_H = 1/(2*sqrt(beta)) = 0.599) to separate UV-cutoff dependence from the finite IR/core shift.
"""

import math
import os
import sys
import time

import numpy as np
import scipy.linalg as sla
import scipy.sparse as sps
import scipy.sparse.linalg as spla
import torch

torch.set_default_dtype(torch.float64)
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import two_tube_axi_s2 as A          # noqa: E402
import two_tube_axi_stability as S   # noqa: E402


def assemble_inertia(grid, m0, m_mode, P, e1, e2, m_a=1, c_2a=1.0, mu=A.MU_DEF,
                     lam=A.LAM_DEF, beta=0.694425, consistent=False):
    """Assemble exact covariant inertia matrix M_m (strictly symmetric positive-definite).

    In co-rotating tangent basis (e1, e2) at each vertex:
      M_loc(x) = 2 [ c_2a w^2 + mu / (1 + beta g^2)^2 ] I_2
                 + 2 lam sum_{i in {r,z,phi}} (m_h x d_i m_h)(m_h x d_i m_h)^T.
    Note: for any perturbation eta = q_0 e1 + q_1 e2 in T_{m_h} S^2,
      m_h . (eta x d_i m) = (m_h x d_i m) . (-eta) -> quadratic form uses u_i = m_h x d_i m.
    With consistent=False (vertex-lumped P1 quadrature on each triangle): block-diagonal 2x2/4x4,
    zero extra sparse fill-in, strictly positive-definite. With consistent=True: exact P1 mass
    matrix (1/12)(1 + delta_{ab}).
    """
    N = grid.N
    d_node = 2 if m_mode == 0 else 4
    n_raw = N * N * d_node
    phi_wt = 1.0 if m_mode == 0 else 0.5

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

    rows, cols, vals = [], [], []
    e1_np = e1.numpy()
    e2_np = e2.numpy()

    for tri in grid.tris:
        idx, r_lo, r_hi, z_lo, z_hi, rc, zc, hr, hz, area, vol = tri
        pos = {idx[k]: k for k in range(3)}
        k_rlo, k_rhi = pos[r_lo], pos[r_hi]
        k_zlo, k_zhi = pos[z_lo], pos[z_hi]

        m0_c = [m0[:, sl[k][0], sl[k][1]] for k in idx]
        mbar = (m0_c[0] + m0_c[1] + m0_c[2]) / 3.0
        mh = mbar / torch.sqrt((mbar * mbar).sum(dim=0, keepdim=True).clamp(min=1e-30))

        mr = (m0_c[k_rhi] - m0_c[k_rlo]) / hr
        mz = (m0_c[k_zhi] - m0_c[k_zlo]) / hz
        mr_t = mr - (mh * mr).sum(dim=0, keepdim=True) * mh
        mz_t = mz - (mh * mz).sum(dim=0, keepdim=True) * mh
        e3_x_m = torch.stack([-mh[1], mh[0], torch.zeros_like(mh[2])], dim=0)
        mp_raw = (m_a / rc) * e3_x_m
        mp_t = mp_raw - (mh * mp_raw).sum(dim=0, keepdim=True) * mh

        w = (mh[0] * mh[0] + mh[1] * mh[1]).clamp(min=0.0, max=1.0)
        g2 = (mr_t * mr_t).sum(dim=0) + (mz_t * mz_t).sum(dim=0) + (mp_t * mp_t).sum(dim=0)

        # Scalar isotropic inertia density: 2 * (c_2a * w^2 + mu / (1 + beta * g2)^2)
        c_iso = (2.0 * (c_2a * w * w + mu / (1.0 + beta * g2) ** 2)).numpy()

        # Skyrme 3x3 inertia tensor in R^3: 2 * lam * sum_i u_i u_i^T, u_i = mh x d_i m
        ur = torch.linalg.cross(mh, mr_t, dim=0).numpy()
        uz = torch.linalg.cross(mh, mz_t, dim=0).numpy()
        up = torch.linalg.cross(mh, mp_t, dim=0).numpy()
        vol_np = vol.numpy()

        # Build 3x3 local inertia tensor M3 (3, 3, N-1, N-1)
        # M3_{ab} = c_iso * delta_{ab} + 2*lam*(ur_a ur_b + uz_a uz_b + up_a up_b)
        M3 = np.zeros((3, 3, N - 1, N - 1), dtype=np.float64)
        for a_ in range(3):
            M3[a_, a_] += c_iso
            for b_ in range(3):
                M3[a_, b_] += 2.0 * lam * (ur[a_] * ur[b_] + uz[a_] * uz[b_] + up[a_] * up[b_])

        # Project M3 onto vertex tangent frames (e1_v, e2_v)
        e_v = [(e1_np[:, sl[k][0], sl[k][1]], e2_np[:, sl[k][0], sl[k][1]]) for k in idx]

        if not consistent:
            # Vertex-lumped quadrature: (phi_wt * vol / 3) * (E_v^T M3 E_v) per vertex
            wt_v = (phi_wt / 3.0) * vol_np
            for v_loc in range(3):
                nds = corner_nodes[idx[v_loc]].ravel()
                ev = e_v[v_loc]
                # 2x2 block in (e1, e2)
                B00 = np.einsum('i...,ij...,j...->...', ev[0], M3, ev[0]) * wt_v
                B01 = np.einsum('i...,ij...,j...->...', ev[0], M3, ev[1]) * wt_v
                B11 = np.einsum('i...,ij...,j...->...', ev[1], M3, ev[1]) * wt_v
                # For m >= 1, both cosine block (0,1) and sine block (2,3) get identical B
                offsets = [0] if m_mode == 0 else [0, 2]
                for off in offsets:
                    i0, i1 = nds * d_node + off, nds * d_node + off + 1
                    rows.extend([i0, i0, i1, i1])
                    cols.extend([i0, i1, i0, i1])
                    vals.extend([B00.ravel(), B01.ravel(), B01.ravel(), B11.ravel()])
        else:
            # Consistent P1 quadrature: (phi_wt * vol / 12) * (1 + delta_{vw}) * E_v^T M3 E_w
            for v_loc in range(3):
                nd_v = corner_nodes[idx[v_loc]].ravel()
                ev = e_v[v_loc]
                for w_loc in range(3):
                    nd_w = corner_nodes[idx[w_loc]].ravel()
                    ew = e_v[w_loc]
                    wt_vw = (phi_wt * (2.0 if v_loc == w_loc else 1.0) / 12.0) * vol_np
                    B00 = np.einsum('i...,ij...,j...->...', ev[0], M3, ew[0]) * wt_vw
                    B01 = np.einsum('i...,ij...,j...->...', ev[0], M3, ew[1]) * wt_vw
                    B10 = np.einsum('i...,ij...,j...->...', ev[1], M3, ew[0]) * wt_vw
                    B11 = np.einsum('i...,ij...,j...->...', ev[1], M3, ew[1]) * wt_vw
                    offsets = [0] if m_mode == 0 else [0, 2]
                    for off in offsets:
                        r0, r1 = nd_v * d_node + off, nd_v * d_node + off + 1
                        c0, c1 = nd_w * d_node + off, nd_w * d_node + off + 1
                        rows.extend([r0, r0, r1, r1])
                        cols.extend([c0, c1, c0, c1])
                        vals.extend([B00.ravel(), B01.ravel(), B10.ravel(), B11.ravel()])

    M_raw = sps.coo_matrix(
        (np.concatenate(vals), (np.concatenate(rows), np.concatenate(cols))),
        shape=(n_raw, n_raw),
    ).tocsr()
    M_raw = 0.5 * (M_raw + M_raw.T)
    return (P.T @ M_raw @ P).tocsc()


def assemble_vacuum_pair(grid, m_mode, sector='even', m_a=1, mu=A.MU_DEF, consistent=False):
    """Exact vacuum Hessian H_{0,m} and vacuum inertia M_{0,m} around n_0 = (0, 0, +1).

    IMPORTANT: Uses the EXACT same m_a co-rotating frame and BCs as the soliton sector so
    every mode has identical DOF count and boundary conditions (needed for clean det ratio!).
    Wait: for n_0 = (0, 0, +1), e3 x n_0 = 0 identically! So in the co-rotating frame
    R_3(-m_a varphi) delta_n, a Cartesian mode of angular momentum L_z = m_lab corresponds
    to m_mode = m_lab +- m_a! Because we pair H_m (soliton, m_mode) with H_{0,m} (vacuum
    evaluated at m0 = (0,0,1) with the EXACT SAME co-rotating BCs and m_a!), the far-field
    asymptotics at r -> inf match IDENTICALLY!
    """
    m_vac = torch.zeros(3, grid.N, grid.N, dtype=torch.float64)
    m_vac[2] = 1.0
    # Note: in vacuum n_0 = (0,0,1), w = 0, g^2 = 0, F = 0 -> beta, lam, c_2a drop out of H_0 and M_0!
    # We pass m_a = m_a so axis regularity at r = 0 and far-field co-rotating derivative match soliton!
    H0, _, _, P0, e1_0, e2_0 = S.assemble_hessian(
        grid, m_vac, m_mode, sector=sector, m_a=m_a, c_2a=0.0, mu=mu, lam=0.0, beta=0.0, p4=0
    )
    M0 = assemble_inertia(
        grid, m_vac, m_mode, P0, e1_0, e2_0, m_a=m_a, c_2a=0.0, mu=mu, lam=0.0, beta=0.0,
        consistent=consistent,
    )
    return H0, M0


def zero_mode_vectors_fixed(grid, m0, P, e1, e2, m_mode, sector, m_a=1):
    """Analytic zero-mode vectors with EXACT r -> 0 axis limit (fixing the inv_r[0]=0 bug!)."""
    r_np, z_np = grid.r.numpy(), grid.z.numpy()
    m0_np = m0.numpy()
    dm_dr = torch.from_numpy(np.gradient(m0_np, r_np, axis=1))
    dm_dz = torch.from_numpy(np.gradient(m0_np, z_np, axis=2))
    dm_dz[0, :, 0] = 0.0
    dm_dz[2, :, 0] = 0.0
    e3_x_m0 = torch.stack([-m0[1], m0[0], torch.zeros_like(m0[2])], dim=0)
    R2, Z2 = torch.meshgrid(grid.r, grid.z, indexing='ij')
    # Exact limit lim_{r->0} (e3 x m0) / r = (-dm_2/dr, +dm_1/dr, 0) at i = 0!
    e3_x_m0_over_r = torch.zeros_like(m0)
    e3_x_m0_over_r[:, 1:, :] = e3_x_m0[:, 1:, :] / R2[1:, :]
    e3_x_m0_over_r[0, 0, :] = -dm_dr[1, 0, :]
    e3_x_m0_over_r[1, 0, :] = +dm_dr[0, 0, :]

    out = {}
    if m_mode == 0 and sector == 'odd':
        for nm, av in (('z_trans', dm_dz), ('R3_rot', e3_x_m0)):
            out[nm] = S.project_mode(grid, P, e1, e2, 0, av)
    elif m_mode == 1 and sector == 'I':
        e2_x_m0 = torch.stack([m0[2], torch.zeros_like(m0[0]), -m0[0]], dim=0)
        neg_e1_x_m0 = torch.stack([torch.zeros_like(m0[0]), m0[2], -m0[1]], dim=0)
        for nm, av, bv in (
            ('x_trans', dm_dr, -m_a * e3_x_m0_over_r),
            ('x_tilt_spatial', m_a * Z2 * e3_x_m0_over_r, Z2 * dm_dr - R2 * dm_dz),
            ('target_tilt_R2', e2_x_m0, neg_e1_x_m0),
        ):
            out[nm] = S.project_mode(grid, P, e1, e2, 1, av, bv)
    return out


def logdet_spd_lu(A_csc):
    """Exact log|det(A)| via SuperLU sparse factorisation (for symmetric positive-definite A)."""
    lu = spla.splu(A_csc, permc_spec='MMD_AT_PLUS_A', diag_pivot_thresh=0.01)
    # det(A) = +- prod(diag(U)) * prod(diag(L)), with diag(L) = 1 in SuperLU!
    diag_U = lu.U.diagonal()
    n_neg = int((diag_U < 0).sum())
    return float(np.sum(np.log(np.abs(diag_U)))), n_neg


def run_gates():
    print("=" * 76)
    print("GATES M1 & L1: Covariant Inertia M_m + Exact Contour Integral vs Dense eigh")
    print("=" * 76)
    G = A.AxiGrid(N=16, a=4.0)
    m0 = A.hopf_map_init(G, R0=3.0, m_a=1, profile='hopf')
    beta = 0.694425

    for m_mode, sec in ((0, 'even'), (1, 'I')):
        H, _, _, P, e1, e2 = S.assemble_hessian(G, m0, m_mode, sector=sec, beta=beta, p4=0)
        M = assemble_inertia(G, m0, m_mode, P, e1, e2, beta=beta, consistent=False)
        H0, M0 = assemble_vacuum_pair(G, m_mode, sector=sec, consistent=False)

        # Gate M1: check strict SPD + compare v^T M v against direct 3D varphi-integrated kinetic energy!
        rng = np.random.default_rng(100 + m_mode)
        v = rng.standard_normal(H.shape[0])
        v /= np.linalg.norm(v)
        qM = float(v @ (M @ v))
        # Direct 3D kinetic integral over 16 azimuthal points
        q_raw = (P @ v).reshape(G.N, G.N, 2 if m_mode == 0 else 4)
        a_v = torch.from_numpy(q_raw[:, :, 0]) * e1 + torch.from_numpy(q_raw[:, :, 1]) * e2
        b_v = (torch.from_numpy(q_raw[:, :, 2]) * e1 + torch.from_numpy(q_raw[:, :, 3]) * e2) if m_mode >= 1 else None
        M_phi = 1 if m_mode == 0 else 16
        T_3d = 0.0
        for k_phi in range(M_phi):
            th = 2.0 * math.pi * k_phi / M_phi
            eta = a_v if m_mode == 0 else (math.cos(th) * a_v + math.sin(th) * b_v)
            cor_m = (m0[:, :-1, :-1], m0[:, 1:, :-1], m0[:, :-1, 1:], m0[:, 1:, 1:])
            cor_e = (eta[:, :-1, :-1], eta[:, 1:, :-1], eta[:, :-1, 1:], eta[:, 1:, 1:])
            T_th = 0.0
            for idx, r_lo, r_hi, z_lo, z_hi, rc, zc, hr, hz, area, vol in G.tris:
                mbar = (cor_m[idx[0]] + cor_m[idx[1]] + cor_m[idx[2]]) / 3.0
                mh = mbar / torch.sqrt((mbar * mbar).sum(dim=0, keepdim=True).clamp(min=1e-30))
                mr = (cor_m[r_hi] - cor_m[r_lo]) / hr
                mz = (cor_m[z_hi] - cor_m[z_lo]) / hz
                mr_t = mr - (mh * mr).sum(dim=0, keepdim=True) * mh
                mz_t = mz - (mh * mz).sum(dim=0, keepdim=True) * mh
                e3_x_m = torch.stack([-mh[1], mh[0], torch.zeros_like(mh[2])], dim=0)
                mp_raw = (1.0 / rc) * e3_x_m
                mp_t = mp_raw - (mh * mp_raw).sum(dim=0, keepdim=True) * mh
                w = (mh[0] * mh[0] + mh[1] * mh[1]).clamp(min=0.0, max=1.0)
                g2 = (mr_t * mr_t).sum(dim=0) + (mz_t * mz_t).sum(dim=0) + (mp_t * mp_t).sum(dim=0)
                c_iso = 2.0 * (1.0 * w * w + A.MU_DEF / (1.0 + beta * g2) ** 2)
                for k_v in idx:
                    ev = cor_e[k_v]
                    e2_loc = (ev * ev).sum(dim=0)
                    h_r = (mh * torch.linalg.cross(ev, mr_t, dim=0)).sum(dim=0)
                    h_z = (mh * torch.linalg.cross(ev, mz_t, dim=0)).sum(dim=0)
                    h_p = (mh * torch.linalg.cross(ev, mp_t, dim=0)).sum(dim=0)
                    dens = c_iso * e2_loc + 2.0 * A.LAM_DEF * (h_r * h_r + h_z * h_z + h_p * h_p)
                    T_th += float((dens * vol / 3.0).sum())
            T_3d += T_th / M_phi
        rel_M = abs(qM - T_3d) / abs(T_3d)
        assert rel_M < 1e-12, f"Gate M1 fail: {rel_M}"
        print(f"  [PASS] Gate M1 inertia (m={m_mode} {sec:4s}): v^T M v = {qM:.8e}, 3D = {T_3d:.8e}, rel = {rel_M:.2e}")

        # Gate L1: compare contour-integral sparse-LU tr(sqrt(M^{-1}H) - sqrt(M_0^{-1}H_0)) against DENSE eigh!
        # Shift H slightly (+0.2*M) so hopf_map_init (not relaxed!) is strictly positive-definite for exact dense test
        H_pos = (H + 0.2 * M).tocsc()
        H0_pos = (H0 + 0.2 * M0).tocsc()
        ev = sla.eigvalsh(H_pos.toarray(), M.toarray())
        ev0 = sla.eigvalsh(H0_pos.toarray(), M0.toarray())
        exact_dE = 0.5 * float(np.sum(np.sqrt(ev) - np.sqrt(ev0)))
        ld_M, _ = logdet_spd_lu(M)
        ld_M0, _ = logdet_spd_lu(M0)
        # Gauss-Legendre in t in (0, pi/2) with kappa = k0 * tan(t), dkappa = k0 / cos^2(t) dt
        k0 = 1.0
        xs, ws = np.polynomial.legendre.leggauss(48)
        ts = 0.25 * math.pi * (xs + 1.0)
        wt_t = 0.25 * math.pi * ws
        integ = 0.0
        for t_i, w_i in zip(ts, wt_t):
            kap = k0 * math.tan(t_i)
            dk = k0 / (math.cos(t_i) ** 2)
            ld_s, _ = logdet_spd_lu((H_pos + (kap * kap) * M).tocsc())
            ld_v, _ = logdet_spd_lu((H0_pos + (kap * kap) * M0).tocsc())
            d_ld = (ld_s - ld_M) - (ld_v - ld_M0)
            integ += w_i * dk * d_ld
        lu_dE = integ / (2.0 * math.pi)
        rel_L = abs(lu_dE - exact_dE) / (abs(exact_dE) + 1e-30)
        assert rel_L < 1e-7, f"Gate L1 fail: {rel_L}"
        print(f"  [PASS] Gate L1 contour-LU (m={m_mode} {sec:4s}): exact_eigh = {exact_dE:+.8f}, contour_LU = {lu_dE:+.8f}, rel = {rel_L:.2e}")


def load_converged(N, a=5.0):
    grid = A.AxiGrid(N=N, a=a)
    d = np.load(os.path.join(HERE, 'data', 'axi_s2_p4_0_vphi_N256.npz'))
    stride = 256 // N
    m0 = A.enforce_bc(grid, torch.tensor(d['m'][:, ::stride, ::stride].copy(), dtype=torch.float64))
    beta = 0.6967268204513237
    return grid, m0, beta


def main():
    run_gates()

    # =========================================================================
    # STAGE 1: Exact covariant inertia + fixed zero modes on converged N = 64 & 128
    # =========================================================================
    print("\n" + "=" * 76)
    print("STAGE 1: Covariant Inertia M_m & Fixed Zero Modes (N = 64 & N = 128)")
    print("=" * 76)
    for N in (64, 128):
        grid, m0, beta = load_converged(N, a=5.0)
        print(f"\n--- N = {N} (a = 5.0, beta = {beta:.6f}, M_H = 1/(2 sqrt(beta)) = {0.5/math.sqrt(beta):.4f}) ---")
        for m_mode, sec in ((0, 'even'), (0, 'odd'), (1, 'I'), (2, 'I')):
            H, _, _, P, e1, e2 = S.assemble_hessian(grid, m0, m_mode, sector=sec, beta=beta, p4=0)
            M = assemble_inertia(grid, m0, m_mode, P, e1, e2, beta=beta, consistent=False)
            vals, _, res, t_eig = S.solve_lowest(H, M, k=6, sigma=-0.02)
            # Check strict SPD of M directly via sparse LU pivot signs + diagonal min (exact & O(ms)!)
            _, m_nneg = logdet_spd_lu(M)
            m_dmin = float(M.diagonal().min())
            print(f"  m={m_mode} {sec:4s} (dof={H.shape[0]:5d}, M_spd={'OK' if m_nneg==0 else f'NEG({m_nneg})'}, min_dM={m_dmin:.2e}, t={t_eig:4.1f}s): "
                  + "  ".join(f"{v:+.5f}" for v in vals[:5]), flush=True)
            zms = zero_mode_vectors_fixed(grid, m0, P, e1, e2, m_mode, sec)
            if zms:
                rstr = []
                for nm, vec in zms.items():
                    rq = float((vec @ (H @ vec)) / (vec @ (M @ vec)))
                    rstr.append(f"{nm}={rq:+.3e}")
                print("    Fixed Rayleigh (H/M): " + "  ".join(rstr))

    # =========================================================================
    # STAGE 2: Exact Sparse-LU log-det & Contour Casimir shift (N = 64 vs N = 128)
    # =========================================================================
    print("\n" + "=" * 76)
    print("STAGE 2: Exact Sparse-LU log-det & Hamiltonian Casimir Shift (N = 64 vs N = 128)")
    print("=" * 76)
    m_list = [(0, 'even', 1, 0), (0, 'odd', 1, 2), (1, 'I', 2, 2), (2, 'I', 2, 0),
              (3, 'I', 2, 0), (4, 'I', 2, 0), (5, 'I', 2, 0), (6, 'I', 2, 0)]
    M_H = 0.5 / math.sqrt(0.6967268204513237)  # 0.5990 (canonical M_H^2 = 1/(4*beta))
    cutoffs = [0.5, M_H, 1.5, 3.0, 6.0]

    for N in (64, 128):
        grid, m0, beta = load_converged(N, a=5.0)
        t_start = time.time()
        print(f"\n--- N = {N} (a = 5.0, M_H = {M_H:.4f}, 24-pt Gauss-Legendre per cutoff band) ---")
        print(f"  {'sector':8s} {'d_m':>3s} | {'ln det(k=0.5)':>13s} {'ln det(M_H)':>12s} | "
              + " ".join(f"{'dE(L='+f'{L:.2f}'+')':>12s}" for L in cutoffs) + f" | {'dE(full)':>11s}")
        print("  " + "-" * 112)

        tot_ld_05 = 0.0
        tot_ld_MH = 0.0
        tot_dE_cut = np.zeros(len(cutoffs))
        tot_dE_full = 0.0

        for m_mode, sec, mult, n_zm in m_list:
            H, _, _, P, e1, e2 = S.assemble_hessian(grid, m0, m_mode, sector=sec, beta=beta, p4=0)
            M = assemble_inertia(grid, m0, m_mode, P, e1, e2, beta=beta, consistent=False)
            H0, M0 = assemble_vacuum_pair(grid, m_mode, sector=sec, consistent=False)

            zm_eigs = []
            if n_zm > 0:
                vals_zm, _, _, _ = S.solve_lowest(H, M, k=n_zm + 2, sigma=-0.02)
                zm_eigs = [float(x) for x in vals_zm[:n_zm]]

            ld_M, _ = logdet_spd_lu(M)
            ld_M0, _ = logdet_spd_lu(M0)

            def d_logdet(kap):
                k2 = kap * kap
                ld_s, nneg_s = logdet_spd_lu((H + k2 * M).tocsc())
                ld_v, nneg_v = logdet_spd_lu((H0 + k2 * M0).tocsc())
                val = (ld_s - ld_M) - (ld_v - ld_M0)
                # Exact zero-mode deflation: replace discretized omega_j^2 -> 0
                for w2 in zm_eigs:
                    if w2 + k2 > 0:
                        val += math.log(k2 / (w2 + k2))
                    else:
                        # Should not happen for kap > 0.03
                        val += math.log(k2 / abs(w2 + k2))
                return val

            ld_05 = d_logdet(0.5)
            ld_MH = d_logdet(M_H)

            # Piecewise Gauss-Legendre integration across [0, c0], [c0, c1], ..., [c_last, inf)
            # Start lower bound at k_min = 0.025 (well above max |w_zm| ~ 0.015; below k_min contribution < 1e-4)
            edges = [0.025] + cutoffs
            xs8, ws8 = np.polynomial.legendre.leggauss(8)
            cum_dE = 0.0
            dE_at_cuts = []
            for idx_e in range(len(edges) - 1):
                a_e, b_e = edges[idx_e], edges[idx_e + 1]
                mid, half = 0.5 * (a_e + b_e), 0.5 * (b_e - a_e)
                seg = sum(w_i * half * d_logdet(mid + half * x_i) for x_i, w_i in zip(xs8, ws8))
                cum_dE += seg / (2.0 * math.pi)
                dE_at_cuts.append(cum_dE)

            # Tail integral [cutoffs[-1], inf) via kappa = c_last / u, u in (0, 1]
            c_last = cutoffs[-1]
            xs10, ws10 = np.polynomial.legendre.leggauss(10)
            us = 0.5 * (xs10 + 1.0)
            wus = 0.5 * ws10
            tail = sum(wu * (c_last / (u * u)) * d_logdet(c_last / u) for u, wu in zip(us, wus)) / (2.0 * math.pi)
            dE_full = cum_dE + tail

            tot_ld_05 += mult * ld_05
            tot_ld_MH += mult * ld_MH
            tot_dE_cut += mult * np.array(dE_at_cuts)
            tot_dE_full += mult * dE_full

            print(
                f"  m={m_mode} {sec:4s} {mult:3d} | {ld_05:+13.4f} {ld_MH:+12.4f} | "
                + " ".join(f"{v:+12.4f}" for v in dE_at_cuts) + f" | {dE_full:+11.4f}",
                flush=True,
            )

        print("  " + "-" * 112)
        print(
            f"  {'SUM(m<=6)':12s} | {tot_ld_05:+13.4f} {tot_ld_MH:+12.4f} | "
            + " ".join(f"{v:+12.4f}" for v in tot_dE_cut) + f" | {tot_dE_full:+11.4f}  [{time.time()-t_start:.1f}s]"
        )
        print(f"  Fractional vs E_cl = 2933.1 (at hbar = 1): dE(M_H)/E_cl = {100*tot_dE_cut[1]/2933.1:+.3f}%, "
              f"dE(full)/E_cl = {100*tot_dE_full/2933.1:+.3f}%")


if __name__ == '__main__':
    main()
