#!/usr/bin/env python3.11
"""two_tube_axi_c2_spinning.py -- Dynamical spinning Q-DFH (isospinning trapped-light Hopfion)
on the 2-derivative Mexican-hat C^2 density-feedback functional, plus exact 3D thick-torus
gyromagnetic ratio diagnostics.

Covariant Lagrangian (mostly-minus signature, m(r,phi,z,t) = R_3(omega t) m_0(r,phi,z)):
    L = 4*mu*(d u)^2 + (mu*u^2 + w^2)*(d m)^2 - V_MH(u) - (lam/2)*H_{mu nu} H^{mu nu} - V_gap(m)
      = omega^2 * Lambda_rot[m, u] - E_static[m, u]

where:
    w = 1 - m_3^2 = m_1^2 + m_2^2,
    E_i = H_{0i} = -omega * d_i m_3   =>   E . H = 0 IDENTICALLY POINTWISE everywhere in R^3!
    S_phi = (E x H)_phi = (omega / r) * |grad m_3|^2   =>   L_z^EM = omega * I_E EXACTLY!
    Lambda_rot = Lambda_2 + Lambda_4,   Lambda_2 = int (mu*u^2*w + w^3) dV,   Lambda_4 = lam * int |grad m_3|^2 dV.

Fixed-Noether-spin Hamiltonian (J = dL/d(omega) = 2 * omega * Lambda_rot):
    H[m, u; J] = J^2 / (4 * Lambda_rot[m, u]) + E_static[m, u]
               = omega^2 * Lambda_rot + E_static.

Exact Spinning Derrick Virial Identity (under x -> s*x at fixed J):
    E_2 + 3*E_V + 3*E_gap - E_4 - omega^2 * (3*Lambda_2 + Lambda_4) = 0.

Automated Gates (ALL must pass before sweeps):
  - Gate S1: Autograd gradient of H[m, u; J] vs central finite differences (rel < 1e-8).
  - Gate S2: Exact spinning Derrick virial D_spin vs numerical dilation dH(s)/ds|_{s=1} (rel < 1e-9).
  - Gate S3: Pointwise |E . H| < 1e-15 and exact Poynting identity L_z^EM / (omega * I_E) == 1.
"""

import math
import os
import sys
import time
import numpy as np
from scipy.optimize import minimize
import torch

torch.set_default_dtype(torch.float64)
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
from two_tube_axi_s2 import AxiGrid, PHI, MU_DEF, LAM_DEF, enforce_bc, hopf_map_init
from two_tube_axi_c2_radial import enforce_u_bc, init_u_from_m, load_or_init, relax_c2

LSC_TARGET = (2.0 ** (4.0 / 3.0)) / (PHI ** 5)


def evaluate_spinning(grid, m, u, beta, J_spin=0.0, m_gap=0.0, c_grad=1.0, mu=MU_DEF, lam=LAM_DEF):
    """Evaluate exact fixed-spin Hamiltonian H[m, u; J] and all trapped-light diagnostics."""
    cor_m = (m[:, :-1, :-1], m[:, 1:, :-1], m[:, :-1, 1:], m[:, 1:, 1:])
    cor_u = (u[:-1, :-1], u[1:, :-1], u[:-1, 1:], u[1:, 1:])

    J2a = J2u = Jgrad_u = JV = Jgap = J4 = torch.zeros((), dtype=torch.float64)
    I_wu2 = I_w3 = I_E = Q_int = torch.zeros((), dtype=torch.float64)
    Lz_EM_unit = torch.zeros((), dtype=torch.float64)
    max_EH = 0.0
    # Moment-of-inertia / <r^2> integrals for g-factor check:
    r2_E = r2_J4 = r2_w = torch.zeros((), dtype=torch.float64)
    tot_w = torch.zeros((), dtype=torch.float64)

    for idx, r_lo, r_hi, z_lo, z_hi, rc, zc, hr, hz, area, vol in grid.tris:
        mbar = (cor_m[idx[0]] + cor_m[idx[1]] + cor_m[idx[2]]) / 3.0
        mh = mbar / torch.sqrt((mbar * mbar).sum(0, keepdim=True).clamp(min=1e-30))
        mr = (cor_m[r_hi] - cor_m[r_lo]) / hr
        mz = (cor_m[z_hi] - cor_m[z_lo]) / hz
        mr_t = mr - (mh * mr).sum(0, keepdim=True) * mh
        mz_t = mz - (mh * mz).sum(0, keepdim=True) * mh

        w = (mh[0] * mh[0] + mh[1] * mh[1]).clamp(0.0, 1.0)
        inv_r = 1.0 / rc
        g2 = (mr_t * mr_t).sum(0) + (mz_t * mz_t).sum(0) + (inv_r * inv_r) * w

        # Exact magnetic Hopf field H = (H_r, H_phi, H_z)
        H_phi = (mh * torch.linalg.cross(mr_t, mz_t, dim=0)).sum(0)
        H_r = -inv_r * mz_t[2]
        H_z = +inv_r * mr_t[2]
        H2 = H_r * H_r + H_phi * H_phi + H_z * H_z

        # Unit-omega electric field E = -grad(m_3) (using tangential projections mr_t[2], mz_t[2])
        # Note: exact d_r m_3 = mr[2] (for unit m, mh . mr = 0 in continuum; use mr_t[2] for consistency with H_r, H_z!)
        E_r = -mr_t[2]
        E_z = -mz_t[2]
        E2 = E_r * E_r + E_z * E_z

        if not m.requires_grad:
            eh_abs = float((E_r * H_r + E_z * H_z).abs().max())
            if eh_abs > max_EH:
                max_EH = eh_abs
            S_phi = E_z * H_r - E_r * H_z
            Lz_EM_unit = Lz_EM_unit + (rc * S_phi * vol).sum()

        ubar = (cor_u[idx[0]] + cor_u[idx[1]] + cor_u[idx[2]]) / 3.0
        ur = (cor_u[r_hi] - cor_u[r_lo]) / hr
        uz = (cor_u[z_hi] - cor_u[z_lo]) / hz
        gu2 = ur * ur + uz * uz
        v_dens = (mu / (4.0 * beta)) * (ubar * ubar - 1.0) ** 2
        gap_dens = (mu * m_gap * m_gap) * (1.0 - mh[2]) if m_gap > 0.0 else torch.zeros_like(w)

        e_loc = 4.0 * mu * c_grad * gu2 + w * w * g2 + mu * ubar * ubar * g2 + v_dens + gap_dens + lam * H2

        J2a = J2a + (w * w * g2 * vol).sum()
        J2u = J2u + (ubar * ubar * g2 * vol).sum()
        Jgrad_u = Jgrad_u + (4.0 * mu * c_grad * gu2 * vol).sum()
        JV = JV + (v_dens * vol).sum()
        Jgap = Jgap + (gap_dens * vol).sum()
        J4 = J4 + (H2 * vol).sum()
        Q_int = Q_int + (H_phi * area * 0.5).sum()

        I_wu2 = I_wu2 + (ubar * ubar * w * vol).sum()
        I_w3 = I_w3 + (w * w * w * vol).sum()
        I_E = I_E + (E2 * vol).sum()

        if not m.requires_grad:
            rc2 = rc * rc
            r2_E = r2_E + (rc2 * e_loc * vol).sum()
            r2_J4 = r2_J4 + (rc2 * H2 * vol).sum()
            r2_w = r2_w + (rc2 * w * vol).sum()
            tot_w = tot_w + (w * vol).sum()

    E_stat = Jgrad_u + J2a + mu * J2u + JV + Jgap + lam * J4
    Lam2 = mu * I_wu2 + I_w3
    Lam4 = lam * I_E
    Lam_tot = Lam2 + Lam4

    if J_spin > 0.0:
        T_rot = (J_spin * J_spin) / (4.0 * Lam_tot + 1e-30)
        omega = J_spin / (2.0 * Lam_tot + 1e-30)
    else:
        T_rot = torch.zeros((), dtype=torch.float64)
        omega = torch.zeros((), dtype=torch.float64)

    H_tot = E_stat + T_rot
    Q_FN = -Q_int / (2.0 * math.pi)
    E2_tot = Jgrad_u + J2a + mu * J2u
    D_spin = (E2_tot + 3.0 * (JV + Jgap) - lam * J4 - (omega * omega) * (3.0 * Lam2 + Lam4)) / (lam * J4 + 1e-30)
    V_tot = (Jgrad_u + mu * J2u + JV) / (mu * J2a + 1e-30)
    # Null-light ratio: int |E|^2 / int |H|^2 = omega^2 * I_E / J4
    null_ratio = (omega * omega) * I_E / (J4 + 1e-30)

    out = dict(
        H=H_tot, E_stat=E_stat, T_rot=T_rot, omega=omega,
        J2a=J2a, J2u=J2u, Jgrad_u=Jgrad_u, JV=JV, Jgap=Jgap, J4=J4,
        Lam2=Lam2, Lam4=Lam4, Lam_tot=Lam_tot, I_E=I_E,
        Q=Q_FN, D_spin=D_spin, V_tot=V_tot,
        J4_over_J2a=J4 / (J2a + 1e-30), null_ratio=null_ratio,
        max_EH=max_EH, Lz_EM_unit=Lz_EM_unit,
    )
    if not m.requires_grad:
        # Classical g-factor: g = E_stat * <r^2>_rho / (2 * Lam_tot)
        out['r2_E'] = r2_E / (E_stat + 1e-30)
        out['r2_J4'] = r2_J4 / (J4 + 1e-30)
        out['r2_w'] = r2_w / (tot_w + 1e-30)
        out['g_E'] = E_stat * out['r2_E'] / (2.0 * Lam_tot + 1e-30)
        out['g_J4'] = E_stat * out['r2_J4'] / (2.0 * Lam_tot + 1e-30)
        out['g_w'] = E_stat * out['r2_w'] / (2.0 * Lam_tot + 1e-30)
    return out


def relax_spinning(grid, m_init, u_init, beta, J_spin=0.0, m_gap=0.0, max_iter=350, tol_g=1e-6):
    """Minimize H[m, u; J] jointly over (m, u) via preconditioned L-BFGS-B."""
    N = grid.N
    base_m = enforce_bc(grid, m_init)
    base_u = enforce_u_bc(u_init)
    u_free = torch.ones((N, N), dtype=torch.bool)
    u_free[-1, :] = False; u_free[:, -1] = False

    vol_node = torch.zeros((N, N), dtype=torch.float64)
    sl = [(slice(0, -1), slice(0, -1)), (slice(1, None), slice(0, -1)),
          (slice(0, -1), slice(1, None)), (slice(1, None), slice(1, None))]
    for idx, *_r, vol in grid.tris:
        for k in idx:
            vol_node[sl[k]] += vol / 3.0

    scale_m = torch.sqrt(grid.node_stiff.unsqueeze(0).expand(3, -1, -1)[grid.free])
    stiff_u = (4.0 * MU_DEF * grid.node_stiff + (2.0 * MU_DEF / beta) * vol_node).clamp(min=1e-12)
    scale_u = torch.sqrt(stiff_u[u_free])

    ym = (base_m[grid.free] * scale_m).detach().numpy()
    yu = (base_u[u_free] * scale_u).detach().numpy()
    n_m = ym.size
    x0 = np.concatenate([ym, yu])

    def unpack(x_np):
        y = torch.tensor(x_np, dtype=torch.float64, requires_grad=True)
        um = base_m.clone(); um[grid.free] = y[:n_m] / scale_m
        r2 = (um * um).sum(0)
        mc = um / torch.sqrt(r2.clamp(min=1e-30)).unsqueeze(0)
        uc = base_u.clone(); uc[u_free] = y[n_m:] / scale_u
        return y, mc, uc, r2

    def fg(x_np):
        y, mc, uc, r2 = unpack(x_np)
        res = evaluate_spinning(grid, mc, uc, beta, J_spin=J_spin, m_gap=m_gap)
        loss = res['H'] + ((r2 - 1.0) ** 2 * grid.node_stiff).sum()
        (g,) = torch.autograd.grad(loss, [y])
        return float(loss.detach()), g.detach().numpy().copy()

    opt = minimize(fg, x0, method='L-BFGS-B', jac=True,
                   options={'maxiter': max_iter, 'ftol': 1e-14, 'gtol': tol_g, 'maxcor': 30})
    _, mc, uc, _ = unpack(opt.x)
    mc = mc.detach(); uc = uc.detach()
    with torch.no_grad():
        res = evaluate_spinning(grid, mc, uc, beta, J_spin=J_spin, m_gap=m_gap)
    return mc, uc, res, opt.nit


def run_gates():
    print("=" * 84)
    print("GATES S1-S3: Spinning Q-DFH Gradient, Spinning Derrick Virial & Null-Light Identities")
    print("=" * 84)
    grid = AxiGrid(N=18, a=4.0)
    m0 = hopf_map_init(grid, R0=2.5)
    u0 = enforce_u_bc(1.0 - 0.35 * torch.exp(-((grid.r[:, None] - 2.5) ** 2 + grid.z[None, :] ** 2) / 4.0))
    beta = 0.72235
    J_test = 1500.0
    m_gap = 0.25

    # Gate S1: Autograd vs central FD
    me = m0.clone().requires_grad_(True)
    ue = u0.clone().requires_grad_(True)
    res = evaluate_spinning(grid, me, ue, beta, J_spin=J_test, m_gap=m_gap)
    gm, gu = torch.autograd.grad(res['H'], [me, ue])
    rng = np.random.default_rng(123)
    dm = torch.zeros_like(m0); dm[grid.free] = torch.tensor(rng.normal(size=int(grid.free.sum())))
    du = torch.zeros_like(u0); du[:-1, :-1] = torch.tensor(rng.normal(size=(17, 17)))
    eps = 1e-4
    with torch.no_grad():
        Hp1 = float(evaluate_spinning(grid, m0 + eps * dm, u0 + eps * du, beta, J_spin=J_test, m_gap=m_gap)['H'])
        Hm1 = float(evaluate_spinning(grid, m0 - eps * dm, u0 - eps * du, beta, J_spin=J_test, m_gap=m_gap)['H'])
        Hp2 = float(evaluate_spinning(grid, m0 + 2 * eps * dm, u0 + 2 * eps * du, beta, J_spin=J_test, m_gap=m_gap)['H'])
        Hm2 = float(evaluate_spinning(grid, m0 - 2 * eps * dm, u0 - 2 * eps * du, beta, J_spin=J_test, m_gap=m_gap)['H'])
    fd = (8.0 * (Hp1 - Hm1) - (Hp2 - Hm2)) / (12.0 * eps)
    an = float((gm * dm).sum() + (gu * du).sum())
    rel_s1 = abs(fd - an) / max(abs(an), 1e-12)
    assert rel_s1 < 1e-9, f"Gate S1 failed: {rel_s1}"
    print(f"  [PASS S1] Autograd vs FD: rel = {rel_s1:.2e} (an={an:+.6f}, fd={fd:+.6f})")

    # Gate S2: Exact spinning Derrick virial vs numerical spatial dilation x -> s*x
    with torch.no_grad():
        r0 = evaluate_spinning(grid, m0, u0, beta, J_spin=J_test, m_gap=m_gap)
        ds = 1e-5
        gp = AxiGrid(N=18, a=4.0 * (1.0 + ds))
        gm_grid = AxiGrid(N=18, a=4.0 * (1.0 - ds))
        Hp_s = float(evaluate_spinning(gp, m0, u0, beta, J_spin=J_test, m_gap=m_gap)['H'])
        Hm_s = float(evaluate_spinning(gm_grid, m0, u0, beta, J_spin=J_test, m_gap=m_gap)['H'])
    dH_fd = (Hp_s - Hm_s) / (2 * ds)
    dH_an = float(r0['D_spin'] * LAM_DEF * r0['J4'])
    rel_s2 = abs(dH_fd - dH_an) / max(abs(dH_an), 1e-12)
    assert rel_s2 < 1e-9, f"Gate S2 failed: {rel_s2}"
    print(f"  [PASS S2] Spinning Derrick virial vs dilation: rel = {rel_s2:.2e} (an={dH_an:+.6f}, fd={dH_fd:+.6f})")

    # Gate S3: Pointwise E . H == 0 and Poynting L_z^EM / (omega * I_E) == 1
    poynt_ratio = float(r0['Lz_EM_unit'] / r0['I_E'])
    assert r0['max_EH'] < 1e-15 and abs(poynt_ratio - 1.0) < 1e-12
    print(f"  [PASS S3] max|E.H| = {r0['max_EH']:.2e}, Poynting L_z^EM/(omega*I_E) = {poynt_ratio:.12f}")


def main():
    run_gates()
    beta = 0.72235

    print("\n" + "=" * 116)
    print("SPINNING Q-DFH SWEEP ON CONVERGED N = 64 & N = 128 DYNAMICAL MEXICAN-HAT C^2 SOLITON (beta* = 0.72235)")
    print("=" * 116)

    # First: N = 128 static baseline + physical J = 1/2 quantum spin + exact 3D thick-torus g-factor diagnostics!
    grid128, m_init128 = load_or_init(N=128, a=5.0)
    u_init128 = init_u_from_m(grid128, m_init128, beta)
    m_st, u_st, d_st, _ = relax_spinning(grid128, m_init128, u_init128, beta, J_spin=0.0, m_gap=0.0, max_iter=250)
    R_c128 = float(grid128.r[int(torch.argmin(m_st[2, :, 0]))])
    I_phys = 2.0 * float(d_st['Lam_tot'])
    Lam2_f, Lam4_f = float(d_st['Lam2']), float(d_st['Lam4'])
    w_null = math.sqrt(float(d_st['J4']) / float(d_st['I_E']))
    J_null_est = I_phys * w_null

    print(f"\n--- N = 128 Static Baseline & Rigid-Body Spin/g-Factor Diagnostics ---")
    print(f"  E_static = {float(d_st['E_stat']):.2f}, R_core = {R_c128:.3f}, Q_H = {float(d_st['Q']):.5f}")
    print(f"  Total rotational inertia I_phys = 2*Lam_tot = {I_phys:.2f}  [2*Lam2 (director) = {2*Lam2_f:.2f} ({100*Lam2_f/(Lam2_f+Lam4_f):.1f}%), 2*Lam4 (EM electric) = {2*Lam4_f:.2f} ({100*Lam4_f/(Lam2_f+Lam4_f):.1f}%)]")
    print(f"  At physical quantum spin J = 1/2 (hbar=1): omega_(1/2) = {0.5/I_phys:.3e}, T_rot = {0.25/(2*I_phys):.3e} ({100*(0.25/(2*I_phys))/float(d_st['E_stat']):.2e}% of E_stat)")
    print(f"  Average-null trapped-light spin scale:     omega_null  = {w_null:.4f} (omega_null*R_c = {w_null*R_c128:.4f}), J_null ~ {J_null_est:.1f}")
    print(f"  Classical 3D thick-torus g-factor g = E_stat * <r^2>_rho / (2*Lam_tot):")
    print(f"    * Charge ~ total energy density E(x):     <r^2>_E  = {float(d_st['r2_E']):6.2f} (sqrt={math.sqrt(float(d_st['r2_E'])):.3f}) => g_E  = {float(d_st['g_E']):.4f}")
    print(f"    * Charge ~ magnetic light density |H|^2:  <r^2>_J4 = {float(d_st['r2_J4']):6.2f} (sqrt={math.sqrt(float(d_st['r2_J4'])):.3f}) => g_J4 = {float(d_st['g_J4']):.4f}")
    print(f"    * Charge ~ isospin density w=1-m_3^2:     <r^2>_w  = {float(d_st['r2_w']):6.2f} (sqrt={math.sqrt(float(d_st['r2_w'])):.3f}) => g_w  = {float(d_st['g_w']):.4f}")
    print(f"    * EM-only spin fraction L_z^EM / J_tot = Lam4 / Lam_tot = {Lam4_f/(Lam2_f+Lam4_f):.4f}  (= {100*Lam4_f/(Lam2_f+Lam4_f):.1f}% of the soliton's spin is carried by the EM Poynting field!)")

    # Second: Full dynamical spinning Q-DFH relaxation sweep at N = 64 (and key points at N = 128)
    # Test BOTH (A) realistic A_5-scale mass gap m_gap = 0.05 (small J) and (B) confined mass gap m_gap = 0.65 > omega_null (full branch up to null light!)
    grid64, m_init64 = load_or_init(N=64, a=5.0)
    u_init64 = init_u_from_m(grid64, m_init64, beta)

    for label, mg, J_list in [
        ("Regime A: Tiny A5-scale gap m_gap = 0.05 (omega << m_gap -> strictly bound)", 0.05, [0.0, 0.5, 50.0, 200.0, 400.0]),
        ("Regime B: Confined gap m_gap = 0.65 > omega_null (full Q-DFH branch toward null light)", 0.65, [0.0, 500.0, 1500.0, 3000.0, 5000.0, 7500.0]),
    ]:
        print(f"\n--- {label} (N = 64) ---")
        print(f"  {'J':>6s} | {'omega':>7s} | {'H_tot':>8s} | {'E_stat':>8s} | {'T_rot':>7s} | {'V_tot':>7s} | {'J4/J2a':>8s} | {'vs LSC':>7s} | {'|E|2/|H|2':>9s} | {'R_c':>5s} | {'u_min':>6s} | {'D_spin':>9s} | {'Q_H':>7s}")
        print("  " + "-" * 120)
        mc, uc = m_init64.clone(), u_init64.clone()
        for Jv in J_list:
            mc, uc, res, nit = relax_spinning(grid64, mc, uc, beta, J_spin=Jv, m_gap=mg, max_iter=300)
            Rc = float(grid64.r[int(torch.argmin(mc[2, :, 0]))])
            rj = float(res['J4_over_J2a'])
            print(f"  {Jv:6.1f} | {float(res['omega']):7.4f} | {float(res['H']):8.2f} | {float(res['E_stat']):8.2f} | "
                  f"{float(res['T_rot']):7.2f} | {float(res['V_tot']):7.4f} | {rj:8.5f} | {100*(rj/LSC_TARGET-1):+6.2f}% | "
                  f"{float(res['null_ratio']):9.5f} | {Rc:5.3f} | {float(uc.min()):6.4f} | {float(res['D_spin']):+9.2e} | {float(res['Q']):7.5f}", flush=True)


if __name__ == '__main__':
    main()
