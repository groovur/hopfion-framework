#!/usr/bin/env python3.11
"""two_tube_axi_c2_gauged.py -- Full dynamical gauged C^2 Abelian-Higgs Hopfion test
(both radial modulus u(r,z) = rho/rho_0 AND gauge-invariant supercurrent C = B - A dynamical!).

Energy functional (exact gauge-invariant rewriting with C = B - A, zero Dirac strings!):
    E_AH[m, u, C] = int [ 4*mu*|grad u|^2 + c_2a*w^2*g^2 + mu*u^2*g^2
                          + 4*mu*u^2*|C|^2 + V(u) + lam*|H + 2*curl(C)|^2 ] d^3x

where:
  - H = (H_r, H_phi, H_z) = (-F_{z,phi}, F_{r,z}, F_{r,phi}) is the Hopf curvature 3-vector;
  - curl(C) = (-d_z C_phi, d_z C_r - d_r C_z, (1/r) d_r(r C_phi)) in cylindrical coords;
  - Symmetry & BCs on quadrant r, z >= 0:
      * C_r: P_z-odd  -> C_r(0, z) = 0, C_r(r, 0) = 0, outer = 0;
      * C_phi: P_z-even -> C_phi(0, z) = 0, z = 0 free, outer = 0;
      * C_z: P_z-even -> r = 0 free, z = 0 free, outer = 0.
  - Note: H + 2*curl(C) = 2*curl(B). Setting C = 0 recovers two_tube_axi_c2_radial.py identically!
  - We also introduce a dimensionless stiffness parameter alpha_B >= 0 on the gauge-field mass:
      4*mu*u^2*|C|^2 -> 4*mu*alpha_B*u^2*|C|^2  (alpha_B = 1 is canonical Abelian-Higgs with
      M_V = sqrt(mu/lam) = 0.2775; alpha_B -> inf freezes C -> 0, recovering bare FN!).

Tests:
  1. Gates G1 (FD gradient of (m, u, C) to < 1e-8) & G2 (Derrick virial with C -> s^{-1} C to < 1e-8).
  2. Fixed-soliton Meissner screening: freeze (m, u) at the converged Mexican-hat soliton and solve
     the exact convex quadratic problem for C(r,z) -> measures how much magnetic energy B screens!
  3. Full joint relaxation of (m, u, C) at alpha_B = 1 (canonical Abelian-Higgs) and sweep
     alpha_B in {1, 4, 16, 64, inf}: tests whether a metastable gauged Abelian-Higgs Hopfion exists
     or collapses to R -> 0 via Derrick scaling (and finds the critical screening threshold!).
"""

import math
import os
import sys
import time
import numpy as np
from scipy.optimize import minimize
import torch

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from two_tube_axi_s2 import AxiGrid, PHI, MU_DEF, LAM_DEF, enforce_bc, hopf_map_init
from two_tube_axi_c2_radial import enforce_u_bc, init_u_from_m, load_or_init, relax_c2, LSC_TARGET

torch.set_default_dtype(torch.float64)


def enforce_C_bc(C):
    """Apply exact axis, mirror-plane, and outer-boundary BCs to C = (C_r, C_phi, C_z)."""
    C = C.clone()
    # Outer boundary r_max, z_max -> 0
    C[:, -1, :] = 0.0
    C[:, :, -1] = 0.0
    # Axis r = 0: C_r = 0, C_phi = 0 (C_z free)
    C[0, 0, :] = 0.0
    C[1, 0, :] = 0.0
    # Mirror plane z = 0: C_r = 0 (C_phi, C_z free)
    C[0, :, 0] = 0.0
    return C


def make_C_free_mask(N):
    mask = torch.ones(3, N, N, dtype=torch.bool)
    mask[:, -1, :] = False
    mask[:, :, -1] = False
    mask[0, 0, :] = False
    mask[1, 0, :] = False
    mask[0, :, 0] = False
    return mask


def evaluate_gauged(grid, m, u, C, beta, potential="mh", alpha_B=1.0, c_grad=1.0,
                    c_2a=1.0, mu=MU_DEF, lam=LAM_DEF, m_a=1):
    cor_m = (m[:, :-1, :-1], m[:, 1:, :-1], m[:, :-1, 1:], m[:, 1:, 1:])
    cor_u = (u[:-1, :-1], u[1:, :-1], u[:-1, 1:], u[1:, 1:])
    cor_C = (C[:, :-1, :-1], C[:, 1:, :-1], C[:, :-1, 1:], C[:, 1:, 1:])

    J2a = torch.zeros((), dtype=torch.float64)
    J2u = torch.zeros((), dtype=torch.float64)
    Jgrad_u = torch.zeros((), dtype=torch.float64)
    JC = torch.zeros((), dtype=torch.float64)
    JV = torch.zeros((), dtype=torch.float64)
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

        # Hopf curvature 3-vector H = (H_r, H_phi, H_z) = (-F_{z,phi}, F_{r,z}, F_{r,phi})
        # Check orientation: in cylindrical (r, phi, z), e_r x e_phi = e_z:
        #   F_{r,z}   = m . (m_r x m_z)       -> H_phi = -F_{r,z} or +F_{r,z}?
        # Wait: check exact sign of curl(A) = +(1/2) H vs -(1/2) H!
        # Let us check BOTH: F_{ij} = d_i A_j - d_j A_i = -(1/2) m.(d_i m x d_j m)  (Paper 13 eq: A = -i z^dag dz -> check sign!)
        # In fact, flipping the overall sign of C flips curl(C) -> -curl(C), which is an exact symmetry
        # of E_AH[m, u, C] (C -> -C leaves |C|^2 invariant and flips H + 2 curl(C) -> H - 2 curl(C))!
        # What DOES matter is the RELATIVE signs among the 3 components of H = (H_r, H_phi, H_z) so that div(H) = 0!
        # Check div(H) = (1/r) d_r(r H_r) + d_z H_z = 0!
        # Here F_{r,phi} = (m_a/r) d_r m_3, F_{z,phi} = (m_a/r) d_z m_3.
        # Set H_r = -F_{z,phi} = -(m_a/r) d_z m_3, H_z = +F_{r,phi} = +(m_a/r) d_r m_3:
        #   (1/r) d_r(r H_r) + d_z H_z = (1/r) d_r(-m_a d_z m_3) + d_z((m_a/r) d_r m_3) = 0 IDENTICALLY!
        # And H_phi = F_{r,z} = m.(m_r x m_z) (independent of phi, so (1/r) d_phi H_phi = 0!).
        # Check curl(C) components in (r, phi, z):
        #   curl(C)_r   = -d_z C_phi
        #   curl(C)_phi = d_z C_r - d_r C_z
        #   curl(C)_z   = (1/r) d_r(r C_phi) = d_r C_phi + C_phi / r
        # Check div(curl(C)) = (1/r) d_r(-r d_z C_phi) + d_z((1/r) d_r(r C_phi)) = 0 IDENTICALLY!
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

        ubar = (cor_u[idx[0]] + cor_u[idx[1]] + cor_u[idx[2]]) / 3.0
        ur = (cor_u[r_hi] - cor_u[r_lo]) / hr
        uz = (cor_u[z_hi] - cor_u[z_lo]) / hz
        gu2 = ur * ur + uz * uz

        if potential == "mh":
            v_dens = (mu / (4.0 * beta)) * (ubar * ubar - 1.0) ** 2
        elif potential == "spring":
            v_dens = (mu / beta) * (ubar - 1.0) ** 2
        else:
            raise ValueError(potential)

        J2a = J2a + (w * w * g2 * vol).sum()
        J2u = J2u + (ubar * ubar * g2 * vol).sum()
        Jgrad_u = Jgrad_u + (4.0 * mu * c_grad * gu2 * vol).sum()
        JC = JC + (4.0 * mu * alpha_B * ubar * ubar * C2 * vol).sum()
        JV = JV + (v_dens * vol).sum()
        J4_B = J4_B + (B2 * vol).sum()
        J4_H = J4_H + (H2 * vol).sum()
        Q_int = Q_int + (H_phi * area * 0.5).sum()

    E = Jgrad_u + c_2a * J2a + mu * J2u + JC + JV + lam * J4_B
    Q_FN = -m_a * Q_int / (2.0 * math.pi)
    D = (Jgrad_u + c_2a * J2a + mu * J2u + JC + 3.0 * JV - lam * J4_B) / (lam * J4_B + 1e-30)
    V_tot = (Jgrad_u + mu * J2u + JC + JV) / (mu * J2a + 1e-30)
    return dict(
        E=E, J2a=J2a, J2u=J2u, Jgrad_u=Jgrad_u, JC=JC, JV=JV,
        J4_B=J4_B, J4_H=J4_H, Q=Q_FN, D=D, V_tot=V_tot,
    )


def run_gates():
    grid = AxiGrid(N=18, a=4.0)
    m = hopf_map_init(grid, R0=3.5)
    u = enforce_u_bc(1.0 - 0.3 * torch.exp(-((grid.r[:, None] - 3.5) ** 2 + grid.z[None, :] ** 2) / 4.0))
    rng = np.random.default_rng(19)
    C_mask = make_C_free_mask(grid.N)
    C = enforce_C_bc(0.2 * torch.tensor(rng.normal(size=(3, grid.N, grid.N))) * C_mask.double())
    beta = 0.72235

    # Gate G1: FD gradient wrt (m, u, C)
    dm = torch.tensor(rng.normal(size=m.shape)) * grid.free.double()
    dm = dm - (dm * m).sum(dim=0, keepdim=True) * m
    u_mask = torch.ones_like(u, dtype=torch.bool)
    u_mask[-1, :] = False; u_mask[:, -1] = False
    du = torch.tensor(rng.normal(size=u.shape)) * u_mask.double()
    dC = torch.tensor(rng.normal(size=C.shape)) * C_mask.double()

    mv, uv, Cv = m.clone().requires_grad_(True), u.clone().requires_grad_(True), C.clone().requires_grad_(True)
    res = evaluate_gauged(grid, mv, uv, Cv, beta, potential="mh", alpha_B=1.0)
    gm, gu, gC = torch.autograd.grad(res["E"], [mv, uv, Cv])
    an = float((gm * dm).sum() + (gu * du).sum() + (gC * dC).sum())
    eps = 1e-6
    mp = m + eps * dm; mp = mp / torch.sqrt((mp * mp).sum(dim=0, keepdim=True))
    mm = m - eps * dm; mm = mm / torch.sqrt((mm * mm).sum(dim=0, keepdim=True))
    Ep = float(evaluate_gauged(grid, mp, u + eps * du, C + eps * dC, beta, potential="mh", alpha_B=1.0)["E"])
    Em = float(evaluate_gauged(grid, mm, u - eps * du, C - eps * dC, beta, potential="mh", alpha_B=1.0)["E"])
    fd = (Ep - Em) / (2.0 * eps)
    rel1 = abs(an - fd) / (abs(fd) + 1e-30)
    assert rel1 < 1e-8, f"Gate G1 fail: {rel1}"
    print(f"[PASS] Gate G1 FD gradient (m, u, C): rel = {rel1:.2e}")

    # Gate G2: Derrick virial (rescale grid a -> a*s AND 1-form C -> C/s!)
    s = 1e-5
    r0 = evaluate_gauged(grid, m, u, C, beta, potential="mh", alpha_B=1.0)
    gp = AxiGrid(N=18, a=4.0 * (1.0 + s))
    gm_ = AxiGrid(N=18, a=4.0 * (1.0 - s))
    Ep = float(evaluate_gauged(gp, m, u, C / (1.0 + s), beta, potential="mh", alpha_B=1.0)["E"])
    Em = float(evaluate_gauged(gm_, m, u, C / (1.0 - s), beta, potential="mh", alpha_B=1.0)["E"])
    dE_fd = (Ep - Em) / (2.0 * s)
    dE_an = float(r0["D"] * LAM_DEF * r0["J4_B"])
    rel2 = abs(dE_fd - dE_an) / (abs(dE_an) + 1e-30)
    assert rel2 < 1e-8, f"Gate G2 fail: {rel2}"
    print(f"[PASS] Gate G2 Derrick virial (with C -> C/s): rel = {rel2:.2e}")


def relax_C_only(grid, m, u, beta, alpha_B=1.0, potential="mh", max_iter=500):
    """Exact convex minimization over C(r,z) at fixed (m, u)."""
    C_mask = make_C_free_mask(grid.N)
    base_C = torch.zeros(3, grid.N, grid.N, dtype=torch.float64)
    # Precondition C by curl stiffness + mass stiffness
    vol_node = torch.zeros(grid.N, grid.N, dtype=torch.float64)
    sl = [(slice(0, -1), slice(0, -1)), (slice(1, None), slice(0, -1)),
          (slice(0, -1), slice(1, None)), (slice(1, None), slice(1, None))]
    for idx, *_rest, vol in grid.tris:
        for k in idx:
            vol_node[sl[k]] += vol / 3.0
    stiff_C = (4.0 * LAM_DEF * grid.node_stiff + 4.0 * MU_DEF * alpha_B * vol_node).clamp(min=1e-12)
    scale_C = torch.sqrt(stiff_C.unsqueeze(0).expand(3, -1, -1)[C_mask])

    x0 = np.zeros(int(C_mask.sum()), dtype=np.float64)

    def fun_grad(x_np):
        y = torch.tensor(x_np, dtype=torch.float64, requires_grad=True)
        C_cur = base_C.clone()
        C_cur[C_mask] = y / scale_C
        res = evaluate_gauged(grid, m, u, C_cur, beta, potential=potential, alpha_B=alpha_B)
        (g,) = torch.autograd.grad(res["E"], [y])
        return float(res["E"].detach()), g.detach().numpy().copy()

    opt = minimize(fun_grad, x0, method="L-BFGS-B", jac=True, options={"maxiter": max_iter, "ftol": 1e-14, "gtol": 1e-7, "maxcor": 30})
    C_out = base_C.clone()
    C_out[C_mask] = torch.tensor(opt.x, dtype=torch.float64) / scale_C
    with torch.no_grad():
        res = evaluate_gauged(grid, m, u, C_out, beta, potential=potential, alpha_B=alpha_B)
    return C_out.detach(), res


def relax_joint(grid, m_init, u_init, C_init, beta, alpha_B=1.0, potential="mh", max_iter=600):
    """Joint L-BFGS-B relaxation of (m, u, C)."""
    base_m = enforce_bc(grid, m_init.detach())
    base_u = enforce_u_bc(u_init.detach())
    base_C = enforce_C_bc(C_init.detach())
    u_mask = torch.ones_like(base_u, dtype=torch.bool); u_mask[-1, :] = False; u_mask[:, -1] = False
    C_mask = make_C_free_mask(grid.N)

    vol_node = torch.zeros_like(base_u)
    sl = [(slice(0, -1), slice(0, -1)), (slice(1, None), slice(0, -1)),
          (slice(0, -1), slice(1, None)), (slice(1, None), slice(1, None))]
    for idx, *_rest, vol in grid.tris:
        for k in idx:
            vol_node[sl[k]] += vol / 3.0

    scale_m = torch.sqrt(grid.node_stiff.unsqueeze(0).expand(3, -1, -1)[grid.free])
    scale_u = torch.sqrt((4.0 * MU_DEF * grid.node_stiff + (2.0 * MU_DEF / beta) * vol_node).clamp(min=1e-12)[u_mask])
    scale_C = torch.sqrt((4.0 * LAM_DEF * grid.node_stiff + 4.0 * MU_DEF * alpha_B * vol_node).clamp(min=1e-12).unsqueeze(0).expand(3, -1, -1)[C_mask])

    ym = (base_m[grid.free] * scale_m).numpy()
    yu = (base_u[u_mask] * scale_u).numpy()
    yC = (base_C[C_mask] * scale_C).numpy()
    n_m, n_u = ym.size, yu.size
    x0 = np.concatenate([ym, yu, yC])

    def unpack(x_np):
        y = torch.tensor(x_np, dtype=torch.float64, requires_grad=True)
        um = base_m.clone(); um[grid.free] = y[:n_m] / scale_m
        r2 = (um * um).sum(dim=0)
        mc = um / torch.sqrt(r2.clamp(min=1e-30)).unsqueeze(0)
        uc = base_u.clone(); uc[u_mask] = y[n_m:n_m + n_u] / scale_u
        Cc = base_C.clone(); Cc[C_mask] = y[n_m + n_u:] / scale_C
        return y, mc, uc, Cc, r2

    def fun_grad(x_np):
        y, mc, uc, Cc, r2 = unpack(x_np)
        res = evaluate_gauged(grid, mc, uc, Cc, beta, potential=potential, alpha_B=alpha_B)
        loss = res["E"] + 1.0 * ((r2 - 1.0) ** 2 * grid.node_stiff).sum()
        (g,) = torch.autograd.grad(loss, [y])
        return float(loss.detach()), g.detach().numpy().copy()

    opt = minimize(fun_grad, x0, method="L-BFGS-B", jac=True, options={"maxiter": max_iter, "ftol": 1e-14, "gtol": 1e-6, "maxcor": 30})
    _, mc, uc, Cc, _ = unpack(opt.x)
    mc, uc, Cc = mc.detach(), uc.detach(), Cc.detach()
    with torch.no_grad():
        res = evaluate_gauged(grid, mc, uc, Cc, beta, potential=potential, alpha_B=alpha_B)
    # Core radius R_core
    r_np = grid.r.numpy()
    R_core = float(r_np[int(np.argmin(mc[2, :, 0].numpy()))])
    return mc, uc, Cc, res, R_core, opt.nit


def main():
    run_gates()
    N = 64
    beta = 0.72235  # Mexican-hat V_tot=phi root from two_tube_axi_c2_radial.py
    grid, m_base = load_or_init(N, a=5.0)
    u_init = init_u_from_m(grid, m_base, beta)
    m_mh, u_mh, r_mh, _ = relax_c2(grid, m_base, u_init, beta, potential="mh", c_grad=1.0, max_iter=500)
    r_np = grid.r.numpy()
    R_mh = float(r_np[int(np.argmin(m_mh[2, :, 0].numpy()))])
    print(f"\nBaseline dynamical Mexican hat (C=0, N={N}, beta={beta:.5f}, kGL=2.120):")
    print(f"  E={float(r_mh['E']):.2f}, lam*J4={LAM_DEF*float(r_mh['J4']):.2f}, V_tot={float(r_mh['V_tot']):.5f}, "
          f"R_core={R_mh:.3f}, u_min={float(u_mh.min()):.4f}, Q={float(r_mh['Q']):.5f}")

    print("\n=== TEST A: FIXED-(m, u) MEISSNER SCREENING BY DYNAMICAL B (SOLVING FOR C = B - A) ===")
    for alpha_B in (1.0, 4.0, 16.0, 64.0, 256.0):
        C_eq, rC = relax_C_only(grid, m_mh, u_mh, beta, alpha_B=alpha_B, potential="mh")
        MV = math.sqrt(alpha_B * MU_DEF / LAM_DEF)
        print(
            f"  alpha_B={alpha_B:5.1f} (M_V={MV:.3f}, lam_L={1/MV:.2f}): "
            f"E={float(rC['E']):8.2f} (dE={float(rC['E']-r_mh['E']):+8.2f}), "
            f"JC={float(rC['JC']):7.2f}, lam*J4_B={LAM_DEF*float(rC['J4_B']):8.2f} "
            f"(vs lam*J4_H={LAM_DEF*float(rC['J4_H']):7.2f}, screened={100*(1-float(rC['J4_B']/rC['J4_H'])):.1f}%), "
            f"D={float(rC['D']):+.3f}"
        )

    print("\n=== TEST B: FULL JOINT RELAXATION OF (m, u, C) -- STABILITY vs DERRICK COLLAPSE ===")
    for alpha_B in (256.0, 64.0, 16.0, 4.0, 1.0):
        C0, _ = relax_C_only(grid, m_mh, u_mh, beta, alpha_B=alpha_B, potential="mh", max_iter=300)
        mc, uc, Cc, rj, Rc, nit = relax_joint(grid, m_mh, u_mh, C0, beta, alpha_B=alpha_B, potential="mh", max_iter=600)
        MV = math.sqrt(alpha_B * MU_DEF / LAM_DEF)
        print(
            f"  alpha_B={alpha_B:5.1f} (M_V={MV:.3f}, nit={nit:3d}): "
            f"E={float(rj['E']):8.2f}, R_core={Rc:.3f}, u_min={float(uc.min()):.4f}, "
            f"V_tot={float(rj['V_tot']):.4f}, lam*J4_B={LAM_DEF*float(rj['J4_B']):7.2f}, "
            f"JC={float(rj['JC']):6.2f}, D={float(rj['D']):+.3e}, Q={float(rj['Q']):.5f}",
            flush=True,
        )


if __name__ == "__main__":
    main()
