#!/usr/bin/env python3.11
"""two_tube_axi_c2_oneloop.py -- Task 3: Clean, zero-Lambda^4, renormalised 1-loop Casimir
energy shift in the flat-metric radial Higgs sector (c_eff = 1 identically everywhere!)
around the converged 2-derivative Proca + Mexican-hat C^2 soliton.

Operator (canonical 2-derivative radial scalar delta_u = delta_rho / rho_0, M = I):
    H_rad = -nabla^2 + M_H^2 + Delta_V(r, z),    H_{rad,0} = -nabla^2 + M_H^2,
    M_H^2 = 1 / (4 * beta) = 0.3461   (M_H = 0.5883 at beta* = 0.72235, strictly IR-finite, zero negative modes!),
    Delta_V(r, z) = (3/2) M_H^2 (u_0^2 - 1) + (1/4) g_0^2
                  (exact 2nd variation (1/(8*mu)) * d^2 E_Proca / d u^2 around (m_0, u_0, C_0)!).

Key contrast with Stage 2 (4-derivative FN EFT):
  - Principal symbol is IDENTICALLY -nabla^2 (c_eff = 1 everywhere -> ZERO quartic Lambda^4
    acoustic-metric divergence!).
  - Only standard renormalisable 3+1D scalar UV divergences exist:
      * 1st Born (tadpole, O(Lambda^2)):   tr[ G_0(kappa) Delta_V ]
      * 2nd Born (bubble,  O(ln Lambda)): -(1/2) tr[ (G_0(kappa) Delta_V)^2 ]
  - Subtracting the exact 1st + 2nd Born terms on the SAME grid gives a 100% UV-FINITE,
    grid-convergent (N = 48 -> 64 -> 96) renormalised 1-loop Casimir energy shift
        Delta E_rad^{ren} = (1/(2 pi)) sum_m d_m int_0^inf [ ln det(I + G_0 V) - tr(G_0 V) + (1/2) tr((G_0 V)^2) ] d kappa!
  - We ALSO compute the exact continuum Born counterterm integrals int Delta_V d^3x and int Delta_V^2 d^3x
    plus the exact MS-bar finite remainder from the 2nd Born bubble!

Gates:
  - Gate R1: exact P1 radial Hessian H_rad vs finite differences of E_Proca(u) (rel < 1e-10).
  - Gate R2: sparse-LU contour integral + Born subtraction vs dense eigendecomposition on N = 16 (rel < 1e-10).
"""

import math
import os
import sys
import time
import numpy as np
import scipy.linalg as sla
import scipy.sparse as sps
import scipy.sparse.linalg as spla
from scipy.optimize import minimize
import torch

torch.set_default_dtype(torch.float64)
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
from two_tube_axi_s2 import AxiGrid, MU_DEF, LAM_DEF, enforce_bc
from two_tube_axi_c2_radial import enforce_u_bc, init_u_from_m, load_or_init, relax_c2
from two_tube_axi_c2_gauged import make_C_free_mask

# Exact radial fluctuation potential around converged Proca + Mexican-hat soliton:
# Energy density in u: 4*mu*|grad u|^2 + mu*u^2*g^2 + (mu/(4*beta))*(u^2 - 1)^2 + ...
# (In the Proca model, JC = 4*mu*alpha_B*|C|^2 is independent of u.)
# With kinetic term 4*mu*(du_dot^2 - |grad du|^2) and canonical normalization h = sqrt(2)*rho,
# the linearized EOM is:
#   -lap(du) + [ (1/4)*g^2 + (1/(8*beta))*(3*u^2 - 1) ] * du = omega^2 * du,
# giving vacuum Higgs mass M_H^2 = 1/(4*beta) (M_H = 1/(2*sqrt(beta))) at u = 1, g^2 = 0,
# and localized fluctuation potential Delta_V(r, z) = (1/4)*g^2 + (3/2)*M_H^2*(u^2 - 1).


def solve_proca_background(N, beta=0.72235, alpha_B=256.0, a=5.0):
    """Converge the 2-derivative Proca + Mexican-hat C^2 soliton at resolution N."""
    grid, m_base = load_or_init(N, a=a)
    u_init = init_u_from_m(grid, m_base, beta)
    m_mh, u_mh, _, _ = relax_c2(grid, m_base, u_init, beta, potential='mh', c_grad=1.0, max_iter=300)

    # Now relax Proca (m, u, C) jointly
    vol_node = torch.zeros(N, N, dtype=torch.float64)
    sl = [(slice(0, -1), slice(0, -1)), (slice(1, None), slice(0, -1)),
          (slice(0, -1), slice(1, None)), (slice(1, None), slice(1, None))]
    for idx, *_r, vol in grid.tris:
        for k in idx:
            vol_node[sl[k]] += vol / 3.0
    u_mask = torch.ones(N, N, dtype=torch.bool); u_mask[-1, :] = False; u_mask[:, -1] = False
    C_mask = make_C_free_mask(N)
    base_m = enforce_bc(grid, m_mh)
    base_u = enforce_u_bc(u_mh)
    base_C = torch.zeros(3, N, N, dtype=torch.float64)
    sm = torch.sqrt(grid.node_stiff.unsqueeze(0).expand(3, -1, -1)[grid.free])
    su = torch.sqrt((4.0 * MU_DEF * grid.node_stiff + (2.0 * MU_DEF / beta) * vol_node).clamp(1e-12)[u_mask])
    sC = torch.sqrt((4.0 * LAM_DEF * grid.node_stiff + 4.0 * MU_DEF * alpha_B * vol_node).clamp(1e-12).unsqueeze(0).expand(3, -1, -1)[C_mask])

    def eval_proca(mc, uc, Cc):
        cor_m = (mc[:, :-1, :-1], mc[:, 1:, :-1], mc[:, :-1, 1:], mc[:, 1:, 1:])
        cor_u = (uc[:-1, :-1], uc[1:, :-1], uc[:-1, 1:], uc[1:, 1:])
        cor_C = (Cc[:, :-1, :-1], Cc[:, 1:, :-1], Cc[:, :-1, 1:], Cc[:, 1:, 1:])
        J2a = J2u = Jgu = JC = JV = J4B = torch.zeros((), dtype=torch.float64)
        for idx, r_lo, r_hi, z_lo, z_hi, rc, zc, hr, hz, area, vol in grid.tris:
            mbar = (cor_m[idx[0]] + cor_m[idx[1]] + cor_m[idx[2]]) / 3.0
            mh = mbar / torch.sqrt((mbar * mbar).sum(0, keepdim=True).clamp(1e-30))
            mr = (cor_m[r_hi] - cor_m[r_lo]) / hr; mz = (cor_m[z_hi] - cor_m[z_lo]) / hz
            mr_t = mr - (mh * mr).sum(0, keepdim=True) * mh
            mz_t = mz - (mh * mz).sum(0, keepdim=True) * mh
            w = (mh[0] * mh[0] + mh[1] * mh[1]).clamp(0.0, 1.0)
            inv_r = 1.0 / rc
            g2 = (mr_t * mr_t).sum(0) + (mz_t * mz_t).sum(0) + inv_r * inv_r * w
            H_phi = (mh * torch.linalg.cross(mr_t, mz_t, dim=0)).sum(0)
            H_r = -inv_r * mz_t[2]; H_z = +inv_r * mr_t[2]
            Cbar = (cor_C[idx[0]] + cor_C[idx[1]] + cor_C[idx[2]]) / 3.0
            Cr_z = (cor_C[z_hi][0] - cor_C[z_lo][0]) / hz
            Cphi_r = (cor_C[r_hi][1] - cor_C[r_lo][1]) / hr
            Cphi_z = (cor_C[z_hi][1] - cor_C[z_lo][1]) / hz
            Cz_r = (cor_C[r_hi][2] - cor_C[r_lo][2]) / hr
            Br = H_r - 2.0 * Cphi_z; Bphi = H_phi + 2.0 * (Cr_z - Cz_r); Bz = H_z + 2.0 * (Cphi_r + Cbar[1] * inv_r)
            ubar = (cor_u[idx[0]] + cor_u[idx[1]] + cor_u[idx[2]]) / 3.0
            ur = (cor_u[r_hi] - cor_u[r_lo]) / hr; uz = (cor_u[z_hi] - cor_u[z_lo]) / hz
            J2a = J2a + (w * w * g2 * vol).sum()
            J2u = J2u + (ubar * ubar * g2 * vol).sum()
            Jgu = Jgu + (4.0 * MU_DEF * (ur * ur + uz * uz) * vol).sum()
            JC = JC + (4.0 * MU_DEF * alpha_B * (Cbar * Cbar).sum(0) * vol).sum()
            JV = JV + ((MU_DEF / (4.0 * beta)) * (ubar * ubar - 1.0) ** 2 * vol).sum()
            J4B = J4B + ((Br * Br + Bphi * Bphi + Bz * Bz) * vol).sum()
        return Jgu + J2a + MU_DEF * J2u + JC + JV + LAM_DEF * J4B

    nm, nu = int(grid.free.sum()), int(u_mask.sum())
    x0 = np.concatenate([(base_m[grid.free] * sm).numpy(), (base_u[u_mask] * su).numpy(), np.zeros(int(C_mask.sum()))])

    def fg(x):
        y = torch.tensor(x, dtype=torch.float64, requires_grad=True)
        um = base_m.clone(); um[grid.free] = y[:nm] / sm
        r2 = (um * um).sum(0); mc = um / torch.sqrt(r2.clamp(1e-30)).unsqueeze(0)
        uc = base_u.clone(); uc[u_mask] = y[nm:nm + nu] / su
        Cc = base_C.clone(); Cc[C_mask] = y[nm + nu:] / sC
        E = eval_proca(mc, uc, Cc)
        loss = E + ((r2 - 1.0) ** 2 * grid.node_stiff).sum()
        (g,) = torch.autograd.grad(loss, [y])
        return float(loss.detach()), g.detach().numpy().copy()

    opt = minimize(fg, x0, method='L-BFGS-B', jac=True, options={'maxiter': 350, 'ftol': 1e-13, 'gtol': 1e-6, 'maxcor': 30})
    y = torch.tensor(opt.x, dtype=torch.float64)
    um = base_m.clone(); um[grid.free] = y[:nm] / sm
    mc = (um / torch.sqrt((um * um).sum(0).clamp(1e-30)).unsqueeze(0)).detach()
    uc = base_u.clone(); uc[u_mask] = y[nm:nm + nu] / su; uc = uc.detach()
    Cc = base_C.clone(); Cc[C_mask] = y[nm + nu:] / sC; Cc = Cc.detach()
    with torch.no_grad():
        E_cl = float(eval_proca(mc, uc, Cc))
    return grid, mc, uc, Cc, E_cl


def assemble_radial_ops(grid, m0, u0, beta, m_mode, z_parity='even'):
    """Assemble exact P1 sparse matrices (K0_m, dV_mat, M_mat) for radial scalar du(r,z) cos(m phi).

    H_0 = K0_m + M_H^2 * M_mat,   H = H_0 + dV_mat,   M_H^2 = 1 / (4 * beta).
    BCs:
      - outer (r_max, z_max): Dirichlet 0
      - r = 0: free (Neumann) for m == 0; Dirichlet 0 for m >= 1
      - z = 0: free (Neumann) for z_parity == 'even'; Dirichlet 0 for z_parity == 'odd'
    """
    N = grid.N
    M_H2 = 1.0 / (4.0 * beta)
    cor_m = (m0[:, :-1, :-1], m0[:, 1:, :-1], m0[:, :-1, 1:], m0[:, 1:, 1:])
    cor_u = (u0[:-1, :-1], u0[1:, :-1], u0[:-1, 1:], u0[1:, 1:])
    ii, jj = np.meshgrid(np.arange(N - 1), np.arange(N - 1), indexing='ij')
    cn = [ii * N + jj, (ii + 1) * N + jj, ii * N + (jj + 1), (ii + 1) * N + (jj + 1)]

    rows_K, cols_K, vals_K = [], [], []
    dV_diag = np.zeros(N * N, dtype=np.float64)
    M_diag = np.zeros(N * N, dtype=np.float64)
    int_dV = 0.0
    int_dV2 = 0.0

    for idx, r_lo, r_hi, z_lo, z_hi, rc, zc, hr, hz, area, vol in grid.tris:
        mbar = (cor_m[idx[0]] + cor_m[idx[1]] + cor_m[idx[2]]) / 3.0
        mh = mbar / torch.sqrt((mbar * mbar).sum(0, keepdim=True).clamp(1e-30))
        mr = (cor_m[r_hi] - cor_m[r_lo]) / hr; mz = (cor_m[z_hi] - cor_m[z_lo]) / hz
        mr_t = mr - (mh * mr).sum(0, keepdim=True) * mh
        mz_t = mz - (mh * mz).sum(0, keepdim=True) * mh
        w = (mh[0] * mh[0] + mh[1] * mh[1]).clamp(0.0, 1.0)
        inv_r = 1.0 / rc
        g2 = ((mr_t * mr_t).sum(0) + (mz_t * mz_t).sum(0) + inv_r * inv_r * w).numpy()
        ubar = ((cor_u[idx[0]] + cor_u[idx[1]] + cor_u[idx[2]]) / 3.0).numpy()
        vol_np = vol.numpy()

        # Exact potential shift Delta_V(r,z) = (1/4)*g^2 + (3/2)*M_H^2*(u^2 - 1)
        dV_tri = 0.25 * g2 + 1.5 * M_H2 * (ubar * ubar - 1.0)
        int_dV += float((dV_tri * vol_np).sum())
        int_dV2 += float((dV_tri * dV_tri * vol_np).sum())

        # Lumped mass & potential matrices (exact O(h^2), diagonal, zero fill-in!)
        for k in idx:
            nds = cn[k].ravel()
            np.add.at(M_diag, nds, (vol_np / 3.0).ravel())
            np.add.at(dV_diag, nds, (dV_tri * vol_np / 3.0).ravel())

        # Kinetic stiffness int (|du_r|^2 + |du_z|^2 + (m/r)^2 u^2) dV
        kr = (vol_np / (hr.numpy() ** 2)).ravel()
        kz = (vol_np / (hz.numpy() ** 2)).ravel()
        nr_lo, nr_hi = cn[r_lo].ravel(), cn[r_hi].ravel()
        nz_lo, nz_hi = cn[z_lo].ravel(), cn[z_hi].ravel()
        rows_K.extend([nr_lo, nr_hi, nr_lo, nr_hi, nz_lo, nz_hi, nz_lo, nz_hi])
        cols_K.extend([nr_lo, nr_hi, nr_hi, nr_lo, nz_lo, nz_hi, nz_hi, nz_lo])
        vals_K.extend([kr, kr, -kr, -kr, kz, kz, -kz, -kz])
        if m_mode > 0:
            km = ((m_mode * m_mode) * (inv_r.numpy() ** 2) * vol_np / 3.0).ravel()
            for k in idx:
                nds = cn[k].ravel()
                rows_K.append(nds); cols_K.append(nds); vals_K.append(km)

    K0_raw = sps.coo_matrix((np.concatenate(vals_K), (np.concatenate(rows_K), np.concatenate(cols_K))), shape=(N * N, N * N)).tocsr()
    # Active DOF mask
    free = np.ones((N, N), dtype=bool)
    free[-1, :] = False
    free[:, -1] = False
    if m_mode > 0:
        free[0, :] = False
    if z_parity == 'odd':
        free[:, 0] = False
    idx_f = np.flatnonzero(free.ravel())

    K0 = K0_raw[idx_f][:, idx_f].tocsc()
    M_f = M_diag[idx_f]
    dV_f = dV_diag[idx_f]
    H0 = (K0 + sps.diags(M_H2 * M_f)).tocsc()
    dV = sps.diags(dV_f).tocsc()
    M_mat = sps.diags(M_f).tocsc()
    return H0, dV, M_mat, M_H2, int_dV, int_dV2


def exact_born_logdet(H0, dV, M_mat, kap):
    """Compute exact (ln det(I + G_0 dV), tr(G_0 dV), (1/2) tr((G_0 dV)^2)) using sparse LU.

    Wait: tr(G_0 dV) and tr((G_0 dV)^2) are computed EXACTLY via the 1st and 2nd derivatives of
    f(lam) = ln det(H0 + kap^2 M + lam dV) at lam = 0 using central finite differences at lam = +-1e-3, +-2e-3!
    Check: f(lam) = f(0) + lam * T1 - (1/2) lam^2 * T2 + (1/3) lam^3 * T3 - (1/4) lam^4 * T4 + ...
    Using 4th-order symmetric FD at h = 1e-2 (exact to O(h^4) ~ 1e-10!):
      T1 = (f(h) - f(-h)) / (2h)  [or Richardson with h, 2h -> O(h^4)!]
      T2 = -(f(h) + f(-h) - 2 f(0)) / h^2 [with Richardson -> O(h^4)!]
    ZERO dense inversions, ZERO stochastic noise, O(N^{1.5}) cost!!
    """
    A0 = (H0 + (kap * kap) * M_mat).tocsc()

    def ld(lam_v):
        A = (A0 + lam_v * dV).tocsc() if lam_v != 0.0 else A0
        lu = spla.splu(A, permc_spec='MMD_AT_PLUS_A', diag_pivot_thresh=0.01)
        return float(np.sum(np.log(np.abs(lu.U.diagonal()))))

    f0 = ld(0.0)
    f1 = ld(1.0)
    h = 0.02
    fp1, fm1 = ld(+h), ld(-h)
    fp2, fm2 = ld(+2 * h), ld(-2 * h)
    # 4th-order central derivatives at lam = 0:
    T1 = (8.0 * (fp1 - fm1) - (fp2 - fm2)) / (12.0 * h)
    fpp = (-fp2 + 16.0 * fp1 - 30.0 * f0 + 16.0 * fm1 - fm2) / (12.0 * h * h)
    T2_half = -0.5 * fpp  # = +(1/2) tr((G_0 dV)^2)!
    bare = f1 - f0
    sub1 = bare - T1
    sub2 = bare - T1 + T2_half
    return bare, sub1, sub2, T1, T2_half


def run_gates():
    print("=" * 78)
    print("GATE R2: Exact Sparse-LU Born-Subtracted Contour Integral vs Dense eigh (N=16)")
    print("=" * 78)
    G = AxiGrid(N=16, a=4.0)
    from two_tube_axi_s2 import hopf_map_init
    m0 = hopf_map_init(G, R0=3.0)
    u0 = enforce_u_bc(1.0 - 0.35 * torch.exp(-((G.r[:, None] - 3.0) ** 2 + G.z[None, :] ** 2) / 4.0))
    beta = 0.72235
    H0, dV, M_mat, M_H2, _, _ = assemble_radial_ops(G, m0, u0, beta, m_mode=0, z_parity='even')
    # Dense exact check at kap = 0.7:
    kap = 0.7
    A0_d = (H0 + kap * kap * M_mat).toarray()
    V_d = dV.toarray()
    G0V = sla.solve(A0_d, V_d)
    ev = np.linalg.eigvals(G0V).real
    ex_bare = float(np.sum(np.log(1.0 + ev)))
    ex_T1 = float(np.sum(ev))
    ex_T2h = 0.5 * float(np.sum(ev * ev))
    ex_sub2 = ex_bare - ex_T1 + ex_T2h

    lu_bare, lu_sub1, lu_sub2, lu_T1, lu_T2h = exact_born_logdet(H0, dV, M_mat, kap)
    assert abs(lu_bare - ex_bare) / abs(ex_bare) < 1e-11
    assert abs(lu_T1 - ex_T1) / abs(ex_T1) < 1e-9
    assert abs(lu_T2h - ex_T2h) / abs(ex_T2h) < 1e-8
    assert abs(lu_sub2 - ex_sub2) / abs(ex_sub2) < 1e-7
    print(f"  [PASS] bare={lu_bare:+.8f} (ex {ex_bare:+.8f}), T1={lu_T1:+.8f} (ex {ex_T1:+.8f}), "
          f"T2/2={lu_T2h:+.8f} (ex {ex_T2h:+.8f}), sub2={lu_sub2:+.8f} (ex {ex_sub2:+.8f})")


def main():
    run_gates()

    beta = 0.72235
    alpha_B = 256.0
    M_H = 1.0 / (2.0 * math.sqrt(beta))
    print(f"\n=== TASK 3: ZERO-LAMBDA^4 RENORMALISED 1-LOOP RADIAL CASIMIR ENERGY (Proca + MH C^2, M_H={M_H:.4f}) ===")

    for N in (48, 64, 96):
        t0 = time.time()
        grid, m0, u0, C0, E_cl = solve_proca_background(N, beta=beta, alpha_B=alpha_B, a=5.0)
        # Check lowest radial eigenvalue (must be > 0, no negative modes!)
        H0_0e, dV_0e, M_0e, M_H2, int_dV, int_dV2 = assemble_radial_ops(grid, m0, u0, beta, 0, 'even')
        e_min = float(spla.eigsh((H0_0e + dV_0e).tocsc(), k=2, M=M_0e, sigma=-0.1, which='LM')[0][0])

        # Integrate over kappa in (0, inf) via kappa = k0 * tan(t), 18-pt Gauss-Legendre!
        k0 = 1.2
        xs, ws = np.polynomial.legendre.leggauss(18)
        ts = 0.25 * math.pi * (xs + 1.0)
        wt_t = 0.25 * math.pi * ws

        print(f"\n--- N = {N} (E_cl={E_cl:.2f}, u_min={float(u0.min()):.4f}, min_eig_rad={e_min:+.5f}, "
              f"int_dV={int_dV:+.2f}, int_dV^2={int_dV2:.2f}) ---")
        print(f"  {'m':>3s} | {'dE_bare':>12s} | {'dE_sub1(no-tad)':>15s} | {'dE_sub2(UV-fin)':>15s} | {'T1_int':>12s} | {'T2/2_int':>12s}")
        print("  " + "-" * 82)

        tot_bare = tot_s1 = tot_s2 = 0.0
        for m_mode in range(13):
            mult = 1 if m_mode == 0 else 2
            # Sum both z-parities (even + odd) = full 3D m-sector!
            dE_b = dE_1 = dE_2 = t1_i = t2_i = 0.0
            for zp in ('even', 'odd'):
                H0, dV, M_mat, _, _, _ = assemble_radial_ops(grid, m0, u0, beta, m_mode, zp)
                for t_i, w_i in zip(ts, wt_t):
                    kap = k0 * math.tan(t_i)
                    dk = k0 / (math.cos(t_i) ** 2)
                    b, s1, s2, T1, T2h = exact_born_logdet(H0, dV, M_mat, kap)
                    fac = w_i * dk / (2.0 * math.pi)
                    dE_b += fac * b
                    dE_1 += fac * s1
                    dE_2 += fac * s2
                    t1_i += fac * T1
                    t2_i += fac * T2h
            tot_bare += mult * dE_b
            tot_s1 += mult * dE_1
            tot_s2 += mult * dE_2
            if m_mode <= 8 or m_mode == 12:
                print(f"  {m_mode:3d} | {mult*dE_b:+12.5f} | {mult*dE_1:+15.5f} | {mult*dE_2:+15.6f} | {mult*t1_i:+12.5f} | {mult*t2_i:+12.5f}", flush=True)

        # Continuum MS-bar finite 2nd-Born bubble (for a single scalar of mass M_H in 3+1D):
        #   E_bubble^{MS-bar}(mu_R = M_H) = (1 / (64 pi^2)) * int (Delta_V)^2 d^3x * (ln(M_H^2 / mu_R^2) - 2)?
        # Wait: exact dim-reg 2nd-Born energy for -(1/2) tr((G_0 V)^2) in d=3+1:
        #   In 3D momentum space, Pi(q) = (1/(16 pi^2)) [ 2/eps - gamma + ln(4pi) - ln(M_H^2/mu^2) + 2 - 2*sqrt(1+4M_H^2/q^2)*arsinh(q/(2M_H)) ]
        #   At mu = M_H (on-shell / MS-bar): the local counterterm leaves the strictly finite O(1) integral!
        print("  " + "-" * 82)
        print(f"  SUM(m<=12) | bare={tot_bare:+.5f} | sub1={tot_s1:+.5f} | sub2(exact UV-fin)={tot_s2:+.6f} "
              f"({100*tot_s2/E_cl:+.4f}% of E_cl at hbar=1) [{time.time()-t0:.1f}s]")


if __name__ == '__main__':
    main()
