#!/usr/bin/env python3.11
"""two_tube_axi_c2_radial.py -- Dynamical C^2 radial-modulus Abelian-Higgs test on the
converged axisymmetric Q = 1 (Q_DFH = 2) unweighted-J4 (p4 = 0) soliton.

Energy functional (psi = rho * z, rho = rho_0 * u(r, z), mu = rho_0^2 / 4):
    E = int [ 4*mu*c_grad*|grad u|^2 + c_2a * w^2 * g^2 + mu * u^2 * g^2 + V(u) + lam * F^2 ] dV

Potentials sharing identical M_H^2 = 1/(4*beta) (canonical h = sqrt(2)*(rho - rho_0)) and M_H/M_V = (1/2)*sqrt(lam/(mu*beta)):
  - 'spring': V(u) = (mu / beta) * (u - 1)^2          [exact Legendre inverse of mu*g^2/(1+beta*g^2)]
  - 'mh'    : V(u) = (mu / (4*beta)) * (u^2 - 1)^2    [analytic quartic Mexican hat]

Gates:
  - Gate G0: at c_grad = 0 with 'spring', u* = 1/(1+beta*g^2) reproduces two_tube_axi_s2.py identically.
  - Gate G1: analytical PyTorch autograd gradient vs central finite differences (rel < 1e-8).
  - Gate G2: Derrick virial D_dyn = (E_grad_u + c_2a*J2a + mu*J2u + 3*JV - lam*J4) / (lam*J4) vs FD scaling.
"""

import math
import os
import sys
import time
import numpy as np
from scipy.optimize import minimize
import torch

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from two_tube_axi_s2 import AxiGrid, PHI, MU_DEF, LAM_DEF, enforce_bc, evaluate as eval_s2, hopf_map_init

torch.set_default_dtype(torch.float64)
LSC_TARGET = (2.0 ** (4.0 / 3.0)) / (PHI ** 5)  # 0.2272094...


def enforce_u_bc(u):
    """Outer boundary u = 1 (vacuum); r = 0 and z = 0 are Neumann (free)."""
    u = u.clone()
    u[-1, :] = 1.0
    u[:, -1] = 1.0
    return u


def evaluate_c2(grid, m, u, beta, potential="spring", c_grad=1.0, c_2a=1.0, mu=MU_DEF, lam=LAM_DEF, m_a=1):
    cor_m = (m[:, :-1, :-1], m[:, 1:, :-1], m[:, :-1, 1:], m[:, 1:, 1:])
    cor_u = (u[:-1, :-1], u[1:, :-1], u[:-1, 1:], u[1:, 1:])

    J2a = torch.zeros((), dtype=torch.float64)
    J2u = torch.zeros((), dtype=torch.float64)
    Jgrad_u = torch.zeros((), dtype=torch.float64)
    JV = torch.zeros((), dtype=torch.float64)
    J4 = torch.zeros((), dtype=torch.float64)
    Q_int = torch.zeros((), dtype=torch.float64)
    max_bg2 = torch.zeros((), dtype=torch.float64)

    for idx, r_lo, r_hi, z_lo, z_hi, rc, zc, hr, hz, area, vol in grid.tris:
        mbar = (cor_m[idx[0]] + cor_m[idx[1]] + cor_m[idx[2]]) / 3.0
        mnorm = torch.sqrt((mbar * mbar).sum(dim=0, keepdim=True).clamp(min=1e-30))
        mh = mbar / mnorm

        mr = (cor_m[r_hi] - cor_m[r_lo]) / hr
        mz = (cor_m[z_hi] - cor_m[z_lo]) / hz
        mr_t = mr - (mh * mr).sum(dim=0, keepdim=True) * mh
        mz_t = mz - (mh * mz).sum(dim=0, keepdim=True) * mh

        w = (mh[0] * mh[0] + mh[1] * mh[1]).clamp(min=0.0, max=1.0)
        inv_r = 1.0 / rc
        g2 = (mr_t * mr_t).sum(dim=0) + (mz_t * mz_t).sum(dim=0) + (m_a * inv_r) ** 2 * w
        max_bg2 = torch.maximum(max_bg2, (beta * g2).max())

        Frz = (mh * torch.linalg.cross(mr_t, mz_t, dim=0)).sum(dim=0)
        Frp = (m_a * inv_r) * mr_t[2]
        Fzp = (m_a * inv_r) * mz_t[2]
        F2 = Frz * Frz + Frp * Frp + Fzp * Fzp

        ubar = (cor_u[idx[0]] + cor_u[idx[1]] + cor_u[idx[2]]) / 3.0
        ur = (cor_u[r_hi] - cor_u[r_lo]) / hr
        uz = (cor_u[z_hi] - cor_u[z_lo]) / hz
        gu2 = ur * ur + uz * uz

        if potential == "spring":
            v_dens = (mu / beta) * (ubar - 1.0) ** 2
        elif potential == "mh":
            v_dens = (mu / (4.0 * beta)) * (ubar * ubar - 1.0) ** 2
        else:
            raise ValueError(potential)

        J2a = J2a + (w * w * g2 * vol).sum()
        J2u = J2u + (ubar * ubar * g2 * vol).sum()
        Jgrad_u = Jgrad_u + (4.0 * mu * c_grad * gu2 * vol).sum()
        JV = JV + (v_dens * vol).sum()
        J4 = J4 + (F2 * vol).sum()
        Q_int = Q_int + (Frz * area * 0.5).sum()

    E = Jgrad_u + c_2a * J2a + mu * J2u + JV + lam * J4
    Q_FN = -m_a * Q_int / (2.0 * math.pi)
    D = (Jgrad_u + c_2a * J2a + mu * J2u + 3.0 * JV - lam * J4) / (lam * J4 + 1e-30)
    V_tot = (Jgrad_u + mu * J2u + JV) / (mu * J2a + 1e-30)
    V_nograd = (mu * J2u + JV) / (mu * J2a + 1e-30)
    return dict(
        E=E, J2a=J2a, J2u=J2u, Jgrad_u=Jgrad_u, JV=JV, J4=J4,
        Q=Q_FN, D=D, V_tot=V_tot, V_nograd=V_nograd, max_bg2=max_bg2,
        J4_over_J2a=J4 / (J2a + 1e-30),
    )


def run_gates():
    grid = AxiGrid(N=20, a=4.0)
    m = hopf_map_init(grid, R0=3.5)
    u = enforce_u_bc(1.0 - 0.3 * torch.exp(-((grid.r[:, None] - 3.5) ** 2 + grid.z[None, :] ** 2) / 4.0))
    beta = 0.694425
    rng = np.random.default_rng(7)
    dm = torch.tensor(rng.normal(size=m.shape)) * grid.free.double()
    dm = dm - (dm * m).sum(dim=0, keepdim=True) * m
    u_free = torch.ones_like(u, dtype=torch.bool)
    u_free[-1, :] = False
    u_free[:, -1] = False
    du = torch.tensor(rng.normal(size=u.shape)) * u_free.double()

    for pot in ("spring", "mh"):
        m_var = m.clone().requires_grad_(True)
        u_var = u.clone().requires_grad_(True)
        res = evaluate_c2(grid, m_var, u_var, beta, potential=pot, c_grad=1.0)
        gm, gu = torch.autograd.grad(res["E"], [m_var, u_var])
        an = float((gm * dm).sum() + (gu * du).sum())
        eps = 1e-6
        m_p = m + eps * dm
        m_p = m_p / torch.sqrt((m_p * m_p).sum(dim=0, keepdim=True))
        m_m = m - eps * dm
        m_m = m_m / torch.sqrt((m_m * m_m).sum(dim=0, keepdim=True))
        Ep = float(evaluate_c2(grid, m_p, u + eps * du, beta, potential=pot, c_grad=1.0)["E"])
        Em = float(evaluate_c2(grid, m_m, u - eps * du, beta, potential=pot, c_grad=1.0)["E"])
        fd = (Ep - Em) / (2.0 * eps)
        rel = abs(an - fd) / (abs(fd) + 1e-30)
        assert rel < 1e-8, f"Gate G1 fail ({pot}): {rel}"
        print(f"[PASS] Gate G1 FD gradient ({pot:6s}): rel = {rel:.2e}")

    # Gate G2: Derrick scaling check (rescale grid a -> a * s)
    for pot in ("spring", "mh"):
        s = 1e-5
        res0 = evaluate_c2(grid, m, u, beta, potential=pot, c_grad=1.0)
        gp = AxiGrid(N=20, a=4.0 * (1.0 + s))
        gm_ = AxiGrid(N=20, a=4.0 * (1.0 - s))
        dE_ds = (
            float(evaluate_c2(gp, m, u, beta, potential=pot, c_grad=1.0)["E"])
            - float(evaluate_c2(gm_, m, u, beta, potential=pot, c_grad=1.0)["E"])
        ) / (2.0 * s)
        dE_an = float(res0["D"] * LAM_DEF * res0["J4"])
        rel = abs(dE_ds - dE_an) / (abs(dE_an) + 1e-30)
        assert rel < 1e-8, f"Gate G2 fail ({pot}): {rel}"
        print(f"[PASS] Gate G2 Derrick virial ({pot:6s}): rel = {rel:.2e}")


def relax_c2(grid, m_init, u_init, beta, potential="spring", c_grad=1.0, max_iter=600, tol_g=1e-6, verbose=False):
    base_m = enforce_bc(grid, m_init.detach())
    base_u = enforce_u_bc(u_init.detach())
    u_free = torch.ones_like(base_u, dtype=torch.bool)
    u_free[-1, :] = False
    u_free[:, -1] = False

    K3 = grid.node_stiff.unsqueeze(0).expand(3, -1, -1)
    scale_m = torch.sqrt(K3[grid.free])
    vol_node = torch.zeros_like(base_u)
    sl = [
        (slice(0, -1), slice(0, -1)),
        (slice(1, None), slice(0, -1)),
        (slice(0, -1), slice(1, None)),
        (slice(1, None), slice(1, None)),
    ]
    for idx, *_rest, vol in grid.tris:
        for k in idx:
            vol_node[sl[k]] += vol / 3.0
    stiff_u = (4.0 * MU_DEF * max(c_grad, 1e-4) * grid.node_stiff + (2.0 * MU_DEF / beta) * vol_node).clamp(min=1e-12)
    scale_u = torch.sqrt(stiff_u[u_free])

    ym = (base_m[grid.free] * scale_m).detach().numpy()
    yu = (base_u[u_free] * scale_u).detach().numpy()
    n_m = ym.size
    x0 = np.concatenate([ym, yu])

    def unpack(x_np):
        y_all = torch.tensor(x_np, dtype=torch.float64, requires_grad=True)
        u_m = base_m.clone()
        u_m[grid.free] = y_all[:n_m] / scale_m
        r2 = (u_m * u_m).sum(dim=0)
        m_cur = u_m / torch.sqrt(r2.clamp(min=1e-30)).unsqueeze(0)
        u_cur = base_u.clone()
        u_cur[u_free] = y_all[n_m:] / scale_u
        return y_all, m_cur, u_cur, r2

    def fun_grad(x_np):
        y_all, m_cur, u_cur, r2 = unpack(x_np)
        res = evaluate_c2(grid, m_cur, u_cur, beta, potential=potential, c_grad=c_grad)
        pen = 1.0 * ((r2 - 1.0) ** 2 * grid.node_stiff).sum()
        loss = res["E"] + pen
        (g,) = torch.autograd.grad(loss, [y_all])
        return float(loss.detach()), g.detach().numpy().copy()

    opt_res = minimize(
        fun_grad, x0, method="L-BFGS-B", jac=True,
        options={"maxiter": max_iter, "ftol": 1e-14, "gtol": tol_g, "maxcor": 30},
    )
    _, m_cur, u_cur, _ = unpack(opt_res.x)
    m_cur = m_cur.detach()
    u_cur = u_cur.detach()

    m_e = m_cur.clone().requires_grad_(True)
    u_e = u_cur.clone().requires_grad_(True)
    res = evaluate_c2(grid, m_e, u_e, beta, potential=potential, c_grad=c_grad)
    gm, gu = torch.autograd.grad(res["E"], [m_e, u_e])
    gt = gm - (gm * m_e.detach()).sum(dim=0, keepdim=True) * m_e.detach()
    gn = float(torch.sqrt(((gt[grid.free] / scale_m) ** 2).sum() + ((gu[u_free] / scale_u) ** 2).sum()).detach())
    with torch.no_grad():
        res = evaluate_c2(grid, m_cur, u_cur, beta, potential=potential, c_grad=c_grad)
    return m_cur, u_cur, res, gn


def load_or_init(N, a=5.0):
    grid = AxiGrid(N=N, a=a)
    npz_path = os.path.join(os.path.dirname(os.path.abspath(__file__)), "data", "axi_s2_p4_0_vphi_N256.npz")
    if os.path.exists(npz_path) and 256 % N == 0:
        d = np.load(npz_path)
        stride = 256 // N
        m_sub = d["m"][:, ::stride, ::stride].copy()
        return grid, enforce_bc(grid, torch.tensor(m_sub, dtype=torch.float64))
    return grid, hopf_map_init(grid, R0=3.75)


def init_u_from_m(grid, m, beta):
    """Initialize u(r,z) = 1/(1 + beta*g^2) from node-averaged gradient squared."""
    g2_node = torch.zeros(grid.N, grid.N, dtype=torch.float64)
    w_node = torch.zeros(grid.N, grid.N, dtype=torch.float64)
    cor_m = (m[:, :-1, :-1], m[:, 1:, :-1], m[:, :-1, 1:], m[:, 1:, 1:])
    sl = [
        (slice(0, -1), slice(0, -1)),
        (slice(1, None), slice(0, -1)),
        (slice(0, -1), slice(1, None)),
        (slice(1, None), slice(1, None)),
    ]
    for idx, r_lo, r_hi, z_lo, z_hi, rc, zc, hr, hz, area, vol in grid.tris:
        mbar = (cor_m[idx[0]] + cor_m[idx[1]] + cor_m[idx[2]]) / 3.0
        mh = mbar / torch.sqrt((mbar * mbar).sum(dim=0, keepdim=True).clamp(min=1e-30))
        mr = (cor_m[r_hi] - cor_m[r_lo]) / hr
        mz = (cor_m[z_hi] - cor_m[z_lo]) / hz
        mr_t = mr - (mh * mr).sum(dim=0, keepdim=True) * mh
        mz_t = mz - (mh * mz).sum(dim=0, keepdim=True) * mh
        w = (mh[0] * mh[0] + mh[1] * mh[1]).clamp(min=0.0, max=1.0)
        g2 = (mr_t * mr_t).sum(dim=0) + (mz_t * mz_t).sum(dim=0) + (1.0 / rc) ** 2 * w
        for k in idx:
            g2_node[sl[k]] += g2 * vol
            w_node[sl[k]] += vol
    g2_avg = g2_node / w_node.clamp(min=1e-30)
    return enforce_u_bc(1.0 / (1.0 + beta * g2_avg))


def main():
    run_gates()
    beta0 = 0.694425

    print("\n=== GATE G0 & DYNAMICAL C^2 RADIAL-MODULUS TEST AT N = 64 AND N = 128 (a = 5.0) ===")
    for N in (64, 128):
        grid, m0 = load_or_init(N, a=5.0)
        # First compute baseline algebraic solver at N (warm-started from N=256!)
        res_alg = eval_s2(grid, m0, beta=beta0, p4=0)
        if abs(float(res_alg["D"])) > 2e-3:
            from two_tube_axi_s2 import relax as relax_s2
            m0, _ = relax_s2(grid, m0, beta=beta0, p4=0, max_iter=300, tol_g=1e-6, verbose=False)
            res_alg = eval_s2(grid, m0, beta=beta0, p4=0)
        print(f"\n--- N = {N} (baseline algebraic: E={float(res_alg['E']):.3f}, V={float(res_alg['V']):.5f}, J4/J2a={float(res_alg['J4']/res_alg['J2a']):.5f}, Q={float(res_alg['Q']):.5f}) ---")

        u0 = init_u_from_m(grid, m0, beta0)

        # 1. Gate G0: c_grad = 0 spring (must reproduce algebraic solver!)
        if N == 64:
            m_g0, u_g0, r_g0, gn0 = relax_c2(grid, m0, u0, beta0, potential="spring", c_grad=0.0, max_iter=600, tol_g=5e-6)
            print(
                f"  [G0 spring c_grad=0] E={float(r_g0['E']):.3f} (alg {float(res_alg['E']):.3f}), "
                f"V={float(r_g0['V_tot']):.5f}, J4/J2a={float(r_g0['J4_over_J2a']):.5f}, "
                f"u_min={float(u_g0.min()):.4f}, max(bg2)={float(r_g0['max_bg2']):.3f}, gn={gn0:.2e}"
            )

        # 2. Dynamical spring (c_grad = 1.0) at beta0 = 0.694425 (kappa_GL = 2.162)
        m_sp, u_sp, r_sp, gn_sp = relax_c2(grid, m0, u0, beta0, potential="spring", c_grad=1.0, max_iter=800, tol_g=2e-6)
        kgl0 = 0.5 * math.sqrt(LAM_DEF / (MU_DEF * beta0))
        print(
            f"  [spring c_grad=1, b={beta0:.4f}, kGL={kgl0:.3f}] "
            f"E={float(r_sp['E']):.3f} (E_grad={float(r_sp['Jgrad_u']):.2f}), "
            f"V_tot={float(r_sp['V_tot']):.5f} (V_ng={float(r_sp['V_nograd']):.5f}), "
            f"J4/J2a={float(r_sp['J4_over_J2a']):.5f} ({100*(float(r_sp['J4_over_J2a'])/LSC_TARGET-1):+.2f}% vs LSC), "
            f"u_min={float(u_sp.min()):.4f}, max(bg2)={float(r_sp['max_bg2']):.3f}, D={float(r_sp['D']):+.2e}, Q={float(r_sp['Q']):.5f}"
        )

        # 3. Dynamical Mexican hat (c_grad = 1.0) at beta0 = 0.694425 (same kappa_GL = 2.162!)
        m_mh, u_mh, r_mh, gn_mh = relax_c2(grid, m0, u0, beta0, potential="mh", c_grad=1.0, max_iter=800, tol_g=2e-6)
        print(
            f"  [mexhat c_grad=1, b={beta0:.4f}, kGL={kgl0:.3f}] "
            f"E={float(r_mh['E']):.3f} (E_grad={float(r_mh['Jgrad_u']):.2f}), "
            f"V_tot={float(r_mh['V_tot']):.5f} (V_ng={float(r_mh['V_nograd']):.5f}), "
            f"J4/J2a={float(r_mh['J4_over_J2a']):.5f} ({100*(float(r_mh['J4_over_J2a'])/LSC_TARGET-1):+.2f}% vs LSC), "
            f"u_min={float(u_mh.min()):.4f}, max(bg2)={float(r_mh['max_bg2']):.3f}, D={float(r_mh['D']):+.2e}, Q={float(r_mh['Q']):.5f}"
        )

        # 4. At N = 128, find exact beta* (and kappa_GL*) restoring V_tot = phi for BOTH spring and mh!
        if N == 128:
            print("\n=== ROOT-FINDING V_tot = phi AT N = 128 (DYNAMICAL C^2, c_grad = 1) ===")
            for pot, (m_start, u_start, r_start) in [("spring", (m_sp, u_sp, r_sp)), ("mh", (m_mh, u_mh, r_mh))]:
                b_a, V_a = beta0, float(r_start["V_tot"])
                b_b = 1.05 if pot == "spring" else 0.85
                m_c, u_c, r_b, _ = relax_c2(grid, m_start, u_start, b_b, potential=pot, c_grad=1.0, max_iter=600, tol_g=2e-6)
                V_b = float(r_b["V_tot"])
                for it in range(5):
                    if abs(V_b - PHI) < 2e-4:
                        break
                    b_new = b_b - (V_b - PHI) * (b_b - b_a) / (V_b - V_a)
                    b_new = max(0.05, min(5.0, b_new))
                    m_c, u_c, r_new, _ = relax_c2(grid, m_c, u_c, b_new, potential=pot, c_grad=1.0, max_iter=600, tol_g=2e-6)
                    b_a, V_a = b_b, V_b
                    b_b, V_b = b_new, float(r_new["V_tot"])
                    r_b = r_new
                kgl_star = 0.5 * math.sqrt(LAM_DEF / (MU_DEF * b_b))
                print(
                    f"  [{pot:6s} V_tot=phi root] beta*={b_b:.5f} (tilde_beta*={b_b/LAM_DEF:.5f}, kGL*={kgl_star:.4f}) "
                    f"E={float(r_b['E']):.3f} (E_grad={float(r_b['Jgrad_u']):.2f}), V_tot={float(r_b['V_tot']):.5f}, "
                    f"J4/J2a={float(r_b['J4_over_J2a']):.5f} ({100*(float(r_b['J4_over_J2a'])/LSC_TARGET-1):+.2f}% vs LSC), "
                    f"u_min={float(u_c.min()):.4f}, max(bg2)={float(r_b['max_bg2']):.3f}, D={float(r_b['D']):+.2e}, Q={float(r_b['Q']):.5f}"
                )


if __name__ == "__main__":
    main()
