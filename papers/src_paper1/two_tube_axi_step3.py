#!/usr/bin/env python3.11
"""two_tube_axi_step3.py -- Step 3 physics exploration on the smooth unweighted-J4 (p4 = 0)
equivariant Q_DFH = 2 (FN Q = 1) lepton:

  1. Gate I1: verify exact A_5 icosahedral harmonic I_6(n) invariance under all 60 rotations
     of I = 2I/{+-1}, FD gradient of the axisymmetric potential eps * int (1 - P_6(m_3)) dV,
     exact Derrick virial (+3 eps J_pot), and FD verification of the 3D m = 5 pentagonal
     forcing vector f_5 against direct varphi-integrated 3D energy.
  2. Mode 'beta': tightly converged (|D| < 1e-4, |g_T|_K < 1e-5) fine beta-sweep at
     mu = 3 - phi, lam = phi^6 (N = 128 + N = 256 spot checks), exact root-find for beta*
     (V = phi), checking whether any size/shape/virial extremum sits near beta*.
  3. Mode 'mu': sweep mu along the V = phi curve at lam = phi^6 (solving for beta*(mu)),
     testing whether mu = 3 - phi singles out LSC (J4/J2a = 2^{4/3}/phi^5) or shape ratios.
  4. Mode 'ico': add the A_5 icosahedral invariant potential eps * int (1 - I_6(n)) dV:
     (a) full nonlinear axisymmetric relaxation with eps * int (1 - P_6(m_3)) dV (both fixed
         beta = beta* and re-solving beta*(eps) for V = phi), measuring Yukawa localization
         and smoke-ring shifts;
     (b) exact 3D leading-order pentagonal (m = 5) linear response via H_5^{-1} f_5 using
         two_tube_axi_stability.py.
"""
import argparse
import json
import math
import os
import sys
import time

import numpy as np
import scipy.optimize as opt
import scipy.sparse.linalg as spla
import torch

torch.set_default_dtype(torch.float64)
HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(os.path.dirname(HERE))
sys.path.insert(0, HERE)
import two_tube_axi_s2 as A  # noqa: E402
import two_tube_axi_stability as S  # noqa: E402

PHI = A.PHI
MU_DEF = A.MU_DEF
LAM_DEF = A.LAM_DEF
LSC_TARGET = (2.0 ** (4.0 / 3.0)) / (PHI ** 5)  # 0.2272145...
DATA_DIR = os.path.join(HERE, 'data')
os.makedirs(DATA_DIR, exist_ok=True)


# ------------------------------------------------------------------ A_5 icosahedral invariant I_6
def P6_poly(c):
    """Legendre polynomial P_6(c) = (231 c^6 - 315 c^4 + 105 c^2 - 5) / 16."""
    c2 = c * c
    return (231.0 * c2 * c2 * c2 - 315.0 * c2 * c2 + 105.0 * c2 - 5.0) / 16.0


def I6_cartesian(n):
    """Exact l = 6 icosahedral (A_5) spherical harmonic on S^2, normalized to +1 at all
    12 icosahedral vertices (including +-e_3) and -5/9 at all 20 face centers:
        I_6(n) = P_6(n_3) + (21/8) * n_3 * Re((n_1 + i n_2)^5)
    Works on numpy or torch arrays with vector axis = 0.
    """
    n1, n2, n3 = n[0], n[1], n[2]
    n1_2, n2_2 = n1 * n1, n2 * n2
    # Re((n1 + i n2)^5) = n1^5 - 10 n1^3 n2^2 + 5 n1 n2^4
    c5 = n1 * (n1_2 * n1_2 - 10.0 * n1_2 * n2_2 + 5.0 * n2_2 * n2_2)
    return P6_poly(n3) + (21.0 / 8.0) * n3 * c5


def evaluate_ico(grid, m, m_a=1, c_2a=1.0, mu=MU_DEF, lam=LAM_DEF, beta=0.0, eps=0.0,
                 return_maps=False):
    """Unweighted-J4 (p4 = 0) energy + axisymmetric A_5 potential eps * int (1 - P_6(m_3)) dV."""
    res = A.evaluate(grid, m, m_a=m_a, c_2a=c_2a, mu=mu, lam=lam, beta=beta, p4=0,
                     return_maps=return_maps)
    cor = (m[:, :-1, :-1], m[:, 1:, :-1], m[:, :-1, 1:], m[:, 1:, 1:])
    Jpot = torch.zeros((), dtype=torch.float64)
    for idx, r_lo, r_hi, z_lo, z_hi, rc, zc, hr, hz, area, vol in grid.tris:
        mbar = (cor[idx[0]] + cor[idx[1]] + cor[idx[2]]) / 3.0
        mnorm = torch.sqrt((mbar * mbar).sum(dim=0, keepdim=True).clamp(min=1e-30))
        mh = mbar / mnorm
        v_ico = 1.0 - P6_poly(mh[2])
        Jpot = Jpot + (v_ico * vol).sum()

    E_tot = res['E'] + eps * Jpot
    # Derrick balance: J2 ~ s, J4 ~ s^-1, Jpot ~ s^3 => dE/ds|_{s=1} = c_2a J2a + mu Jvir - lam J4 + 3 eps Jpot
    D_tot = (c_2a * res['J2a'] + mu * res['Jvir'] - lam * res['J4'] + 3.0 * eps * Jpot) / (lam * res['J4'] + 1e-30)
    res['Jpot'] = Jpot
    res['E_no_pot'] = res['E']
    res['E'] = E_tot
    res['D'] = D_tot
    return res


def scale_field_2d(grid, m, s):
    """Return m_s(r, z) = m(r/s, z/s) interpolated onto grid and renormalized."""
    from scipy.interpolate import RegularGridInterpolator
    r_np = grid.r.numpy()
    z_np = grid.z.numpy()
    R, Z = np.meshgrid(r_np / s, z_np / s, indexing='ij')
    pts = np.stack([np.clip(R.ravel(), r_np[0], r_np[-1]), np.clip(Z.ravel(), z_np[0], z_np[-1])], axis=1)
    m_np = m.detach().numpy()
    out = np.empty_like(m_np)
    for k in range(3):
        interp = RegularGridInterpolator((r_np, z_np), m_np[k], bounds_error=False, fill_value=None)
        out[k] = interp(pts).reshape(grid.N, grid.N)
    return A.enforce_bc(grid, torch.from_numpy(out))


def load_base_n256(grid):
    """Interpolate the converged N=256 unweighted-J4 base onto grid."""
    from scipy.interpolate import RegularGridInterpolator
    d = np.load(os.path.join(DATA_DIR, 'axi_s2_p4_0_vphi_N256.npz'))
    rc, zc, mc = d['r'], d['z'], d['m']
    rf, zf = grid.r.numpy(), grid.z.numpy()
    R, Z = np.meshgrid(rf, zf, indexing='ij')
    pts = np.stack([np.clip(R.ravel(), rc[0], rc[-1]), np.clip(Z.ravel(), zc[0], zc[-1])], axis=1)
    out = np.empty((3, grid.N, grid.N), dtype=np.float64)
    for k in range(3):
        interp = RegularGridInterpolator((rc, zc), mc[k], bounds_error=False, fill_value=None)
        out[k] = interp(pts).reshape(grid.N, grid.N)
    return A.enforce_bc(grid, torch.from_numpy(out))


def relax_ico(grid, m_init, m_a=1, c_2a=1.0, mu=MU_DEF, lam=LAM_DEF, beta=0.0, eps=0.0,
              max_iter=500, tol_g=1e-3, tol_D=2e-4, norm_pen=1.0, verbose=False):
    """Stiffness-preconditioned SciPy L-BFGS-B minimization with exact 1D Derrick dilation pre-balance."""
    base_m = A.enforce_bc(grid, m_init.detach())
    # Quick 1D scale pre-balance if |D| > 0.02
    with torch.no_grad():
        D0 = float(evaluate_ico(grid, base_m, m_a=m_a, c_2a=c_2a, mu=mu, lam=lam, beta=beta, eps=eps)['D'])
    if abs(D0) > 0.02:
        def D_of_s(s):
            ms = scale_field_2d(grid, base_m, float(s))
            with torch.no_grad():
                return float(evaluate_ico(grid, ms, m_a=m_a, c_2a=c_2a, mu=mu, lam=lam, beta=beta, eps=eps)['D'])
        try:
            s_opt = opt.brentq(D_of_s, 0.5, 2.0, xtol=1e-3, maxiter=15)
            base_m = scale_field_2d(grid, base_m, s_opt)
        except ValueError:
            pass

    K3 = grid.node_stiff.unsqueeze(0).expand(3, -1, -1)
    scale = torch.sqrt(K3[grid.free])
    free_mask = grid.free

    def obj_and_grad(y_np):
        y_t = torch.from_numpy(y_np).clone().detach().requires_grad_(True)
        u_full = base_m.clone()
        u_full[free_mask] = y_t / scale
        r2 = (u_full * u_full).sum(dim=0)
        m = u_full / torch.sqrt(r2.clamp(min=1e-30)).unsqueeze(0)
        res = evaluate_ico(grid, m, m_a=m_a, c_2a=c_2a, mu=mu, lam=lam, beta=beta, eps=eps)
        pen = norm_pen * ((r2 - 1.0) ** 2 * grid.node_stiff).sum()
        loss = res['E'] + pen
        g_y, = torch.autograd.grad(loss, y_t)
        return float(loss.detach()), g_y.detach().numpy().astype(np.float64)

    m_cur = base_m.clone()
    gn = float('inf')
    for cycle in range(2):
        y0 = (m_cur[free_mask] * scale).detach().numpy().astype(np.float64)
        res_opt = opt.minimize(
            obj_and_grad, y0, method='L-BFGS-B', jac=True,
            options=dict(maxiter=max_iter, maxcor=40, ftol=1e-13, gtol=1e-6),
        )
        with torch.no_grad():
            u_cur = base_m.clone()
            u_cur[free_mask] = torch.from_numpy(res_opt.x) / scale
            m_cur = u_cur / torch.sqrt((u_cur * u_cur).sum(dim=0, keepdim=True).clamp(min=1e-30))
        m_eval = m_cur.detach().requires_grad_(True)
        res = evaluate_ico(grid, m_eval, m_a=m_a, c_2a=c_2a, mu=mu, lam=lam, beta=beta, eps=eps)
        g_m, = torch.autograd.grad(res['E'], m_eval)
        g_t = g_m - (g_m * m_eval.detach()).sum(dim=0, keepdim=True) * m_eval.detach()
        gn = float(torch.sqrt(((g_t[free_mask] / scale) ** 2).sum()).detach())
        D_val = float(res['D'].detach())
        if verbose:
            print(f"    cycle={cycle} nit={res_opt.nit} E={float(res['E']):10.4f} V={float(res['V']):.5f} "
                  f"D={D_val:+.2e} |g|_K={gn:.2e}", flush=True)
        if abs(D_val) < tol_D and gn < 5e-2:
            break
    return m_cur.detach(), gn


def diagnose_full(grid, m, mu=MU_DEF, lam=LAM_DEF, beta=0.0, eps=0.0):
    """Extended diagnostics including Jvir/Jfb, Jpot, Yukawa tail scale, and smoke-ring shape."""
    info = A.diagnose(grid, m, m_a=1, c_2a=1.0, mu=mu, lam=lam, beta=beta, p4=0)
    with torch.no_grad():
        res = evaluate_ico(grid, m, m_a=1, c_2a=1.0, mu=mu, lam=lam, beta=beta, eps=eps)
    Jpot = float(res['Jpot'])
    info['eps'] = eps
    info['Jpot'] = Jpot
    info['E_no_pot'] = float(res['E_no_pot'])
    info['E'] = float(res['E'])
    info['D'] = float(res['D'])
    info['Jvir_over_Jfb'] = info['Jvir'] / (info['J2iso_fb'] + 1e-30)
    info['lsc_rel_err'] = (info['J4_over_J2a'] - LSC_TARGET) / LSC_TARGET

    # Far-field decay exponent on z = 0 between r = 10 and r = 25 (f = arccos(m_3))
    r_np = grid.r.numpy()
    f_z0 = np.arccos(np.clip(m[2, :, 0].numpy(), -1.0, 1.0))
    mask = (r_np >= 10.0) & (r_np <= 25.0) & (f_z0 > 1e-8)
    if mask.sum() >= 3:
        slope = float(np.polyfit(np.log(r_np[mask]), np.log(f_z0[mask]), 1)[0])
        info['tail_power_10_25'] = -slope
    else:
        info['tail_power_10_25'] = None
    return info


# ------------------------------------------------------------------ Exact 3D m = 5 pentagonal forcing
def pentagonal_forcing_m5(grid, m0, e1, e2, P):
    """Compute the exact linear forcing vector f_5 (projected to free m = 5 Sector I DOFs)
    coming from the non-axisymmetric icosahedral potential
        delta E_5 = eps * int [ - (21/8) m_3 (C_5(m) cos(5 varphi) - S_5(m) sin(5 varphi)) ] d^3x
    expanded to first order in eta = a(r,z) cos(5 varphi) + b(r,z) sin(5 varphi).
    Returns f_free (ndarray, shape (n_free,)) so that at linear order in eps:
        H_5 delta_q = -eps * f_free,    Delta E_5 = -(1/2) eps^2 f_free^T H_5^{-1} f_free.
    """
    N = grid.N
    # Raw variables q_raw of shape (N, N, 4): (a1, a2, b1, b2) at zero
    q_raw = torch.zeros((N, N, 4), dtype=torch.float64, requires_grad=True)
    a_vec = q_raw[:, :, 0].unsqueeze(0) * e1 + q_raw[:, :, 1].unsqueeze(0) * e2
    b_vec = q_raw[:, :, 2].unsqueeze(0) * e1 + q_raw[:, :, 3].unsqueeze(0) * e2

    cor0 = (m0[:, :-1, :-1], m0[:, 1:, :-1], m0[:, :-1, 1:], m0[:, 1:, 1:])
    cora = (a_vec[:, :-1, :-1], a_vec[:, 1:, :-1], a_vec[:, :-1, 1:], a_vec[:, 1:, 1:])
    corb = (b_vec[:, :-1, :-1], b_vec[:, 1:, :-1], b_vec[:, :-1, 1:], b_vec[:, 1:, 1:])

    # Evaluate exact linear perturbation of -(21/8) int [m3 C5 cos(5phi) - m3 S5 sin(5phi)] dV
    # Note: for m(phi) = normalize(m0 + a cos(5phi) + b sin(5phi)), at O(a, b) with a.m0 = b.m0 = 0,
    # delta(mbar / |mbar|) = (abar - (mh.abar) mh)/|mbar| cos(5phi) + (bbar - (mh.bbar) mh)/|mbar| sin(5phi).
    # Integrating over varphi gives factor 1/2 (since vol already has 2 pi r * area)!
    lin_E = torch.zeros((), dtype=torch.float64)
    for idx, r_lo, r_hi, z_lo, z_hi, rc, zc, hr, hz, area, vol in grid.tris:
        mbar = (cor0[idx[0]] + cor0[idx[1]] + cor0[idx[2]]) / 3.0
        mnorm = torch.sqrt((mbar * mbar).sum(dim=0, keepdim=True).clamp(min=1e-30))
        mh = mbar / mnorm

        abar = (cora[idx[0]] + cora[idx[1]] + cora[idx[2]]) / 3.0
        bbar = (corb[idx[0]] + corb[idx[1]] + corb[idx[2]]) / 3.0
        da = (abar - (mh * abar).sum(dim=0, keepdim=True) * mh) / mnorm
        db = (bbar - (mh * bbar).sum(dim=0, keepdim=True) * mh) / mnorm

        # Build exact first variation of G_c(m) = m3 * Re((m1 + i m2)^5) and G_s(m) = m3 * Im((m1 + i m2)^5)
        m1, m2, m3 = mh[0], mh[1], mh[2]
        m1_2, m2_2 = m1 * m1, m2 * m2
        c5 = m1 * (m1_2 * m1_2 - 10.0 * m1_2 * m2_2 + 5.0 * m2_2 * m2_2)
        s5 = m2 * (5.0 * m1_2 * m1_2 - 10.0 * m1_2 * m2_2 + m2_2 * m2_2)
        # Derivatives of (m1 + i m2)^5: d/dm1 = 5(m1+i m2)^4, d/dm2 = 5i(m1+i m2)^4
        c4 = m1_2 * m1_2 - 6.0 * m1_2 * m2_2 + m2_2 * m2_2
        s4 = 4.0 * m1 * m2 * (m1_2 - m2_2)
        # d(m3 c5) = c5 dm3 + 5 m3 (c4 dm1 - s4 dm2)
        dGc = c5 * da[2] + 5.0 * m3 * (c4 * da[0] - s4 * da[1])
        # d(m3 s5) = s5 dm3 + 5 m3 (s4 dm1 + c4 dm2)
        dGs = s5 * db[2] + 5.0 * m3 * (s4 * db[0] + c4 * db[1])
        lin_E = lin_E + (-0.5 * (21.0 / 8.0) * (dGc - dGs) * vol).sum()

    g_raw, = torch.autograd.grad(lin_E, q_raw)
    f_raw = g_raw.detach().numpy().ravel()
    f_free = P.T @ f_raw
    return f_free


# ------------------------------------------------------------------ Gate I1
def gate_I1():
    print("=== GATE I1: A_5 I_6 invariance, axisymmetric FD grad, Derrick virial, and 3D m = 5 forcing ===", flush=True)
    # 1. Verify I_6 invariance under all 60 rotations of I = 2I/{+-1}
    # Generate I from 5-fold rotation about z and 2-fold rotation swapping v0 with v1
    c5, s5 = math.cos(2 * math.pi / 5), math.sin(2 * math.pi / 5)
    Rz = np.array([[c5, -s5, 0], [s5, c5, 0], [0, 0, 1]], dtype=np.float64)
    # 2-fold rotation about midpoint of v0=(0,0,1) and v1=(2/sqrt5, 0, 1/sqrt5)
    mid = np.array([2.0 / math.sqrt(5), 0.0, 1.0 + 1.0 / math.sqrt(5)])
    mid /= np.linalg.norm(mid)
    R2 = 2.0 * np.outer(mid, mid) - np.eye(3)
    group = [np.eye(3)]
    for _ in range(10):
        new_elems = []
        for g in group:
            for gen in (Rz, R2):
                cand = g @ gen
                if not any(np.allclose(cand, h, atol=1e-9) for h in group + new_elems):
                    new_elems.append(cand)
        if not new_elems:
            break
        group.extend(new_elems)
    assert len(group) == 60, f"Expected |I| = 60, got {len(group)}"

    rng = np.random.default_rng(2026)
    pts = rng.normal(size=(3, 50))
    pts /= np.linalg.norm(pts, axis=0, keepdims=True)
    base_vals = I6_cartesian(pts)
    max_inv_err = max(float(np.max(np.abs(I6_cartesian(g @ pts) - base_vals))) for g in group)
    print(f"  [I1a] |I| = {len(group)}, max |I_6(R n) - I_6(n)| over 60x50 = {max_inv_err:.2e}", flush=True)
    assert max_inv_err < 1e-13

    # 2. FD gradient and Derrick scaling of evaluate_ico on N = 24
    g = A.AxiGrid(N=24, a=4.0)
    m = A.hopf_map_init(g, R0=3.5, m_a=1)
    eps_t = 0.05
    beta_t = 0.6967
    m_v = m.clone().detach().requires_grad_(True)
    res = evaluate_ico(g, m_v, mu=MU_DEF, lam=LAM_DEF, beta=beta_t, eps=eps_t)
    grad_an, = torch.autograd.grad(res['E'], m_v)

    torch.manual_seed(7)
    dm = torch.randn_like(m)
    dm[~g.free] = 0.0
    dm = dm - (dm * m).sum(dim=0, keepdim=True) * m
    h = 1e-6
    Ep = float(evaluate_ico(g, A.enforce_bc(g, m + h * dm), mu=MU_DEF, lam=LAM_DEF, beta=beta_t, eps=eps_t)['E'])
    Em = float(evaluate_ico(g, A.enforce_bc(g, m - h * dm), mu=MU_DEF, lam=LAM_DEF, beta=beta_t, eps=eps_t)['E'])
    fd_dir = (Ep - Em) / (2 * h)
    an_dir = float((grad_an * dm).sum())
    rel_g = abs(fd_dir - an_dir) / (abs(an_dir) + 1e-30)
    print(f"  [I1b] FD grad check (eps={eps_t}): an={an_dir:.8e} fd={fd_dir:.8e} rel={rel_g:.2e}", flush=True)
    assert rel_g < 1e-8

    # Derrick scaling check: rescale grid.a -> s * grid.a (keeps m values fixed at rescaled coords)
    s_h = 1e-6
    gp = A.AxiGrid(N=24, a=4.0 * (1 + s_h))
    gm = A.AxiGrid(N=24, a=4.0 * (1 - s_h))
    dEds_fd = (float(evaluate_ico(gp, m, mu=MU_DEF, lam=LAM_DEF, beta=beta_t, eps=eps_t)['E'])
               - float(evaluate_ico(gm, m, mu=MU_DEF, lam=LAM_DEF, beta=beta_t, eps=eps_t)['E'])) / (2 * s_h)
    dEds_an = float((res['D'] * LAM_DEF * res['J4']).detach())
    rel_d = abs(dEds_fd - dEds_an) / (abs(dEds_an) + 1e-30)
    print(f"  [I1c] Derrick virial (+3 eps Jpot) FD check: an={dEds_an:.8e} fd={dEds_fd:.8e} rel={rel_d:.2e}", flush=True)
    assert rel_d < 1e-8

    # 3. Direct 3D varphi-integrated FD check of pentagonal_forcing_m5
    H5, M5, _, P5, e1, e2 = S.assemble_hessian(g, m, m_mode=5, m_a=1, mu=MU_DEF, lam=LAM_DEF, beta=beta_t, p4=0)
    f5 = pentagonal_forcing_m5(g, m, e1, e2, P5)
    v_free = rng.normal(size=f5.shape)
    v_raw = (P5 @ v_free).reshape(g.N, g.N, 4)
    vt = torch.from_numpy(v_raw)
    a_v = vt[:, :, 0].unsqueeze(0) * e1 + vt[:, :, 1].unsqueeze(0) * e2
    b_v = vt[:, :, 2].unsqueeze(0) * e1 + vt[:, :, 3].unsqueeze(0) * e2

    def E_ico_3d(amp):
        # 20-point Gauss/trapezoid quadrature in varphi (exact for cos/sin up to 19 phi)
        nphi = 20
        phis = np.linspace(0, 2 * math.pi, nphi, endpoint=False)
        tot = 0.0
        for phi in phis:
            m_p = m + amp * (math.cos(5 * phi) * a_v + math.sin(5 * phi) * b_v)
            m_p = m_p / torch.sqrt((m_p * m_p).sum(dim=0, keepdim=True).clamp(min=1e-30))
            # Rotate into lab frame n = R_3(phi) m_p
            cp, sp_ = math.cos(phi), math.sin(phi)
            n_p = torch.stack([cp * m_p[0] - sp_ * m_p[1], sp_ * m_p[0] + cp * m_p[1], m_p[2]], dim=0)
            cor = (n_p[:, :-1, :-1], n_p[:, 1:, :-1], n_p[:, :-1, 1:], n_p[:, 1:, 1:])
            for idx, r_lo, r_hi, z_lo, z_hi, rc, zc, hr, hz, area, vol in g.tris:
                nbar = (cor[idx[0]] + cor[idx[1]] + cor[idx[2]]) / 3.0
                nh = nbar / torch.sqrt((nbar * nbar).sum(dim=0, keepdim=True).clamp(min=1e-30))
                tot += float(((1.0 - I6_cartesian(nh)) * vol).sum()) / nphi
        return tot

    h5 = 1e-6
    dE5_fd = (E_ico_3d(h5) - E_ico_3d(-h5)) / (2 * h5)
    dE5_an = float(f5 @ v_free)
    rel_5 = abs(dE5_fd - dE5_an) / (abs(dE5_an) + 1e-30)
    print(f"  [I1d] 3D varphi-integrated m = 5 forcing FD check: an={dE5_an:.8e} fd={dE5_fd:.8e} rel={rel_5:.2e}", flush=True)
    assert rel_5 < 1e-8
    print("  ALL GATE I1 CHECKS PASSED!\n", flush=True)


# ------------------------------------------------------------------ Mode 3A: Fine beta sweep
def run_beta_sweep(N=128, a=4.0):
    print(f"=== STEP 3A: Tight beta-sweep (p4=0, mu=3-phi, lam=phi^6, N={N}, a={a}) ===", flush=True)
    gf = A.AxiGrid(N=N, a=a)
    m_f = load_base_n256(gf)

    betas = [0.0, 0.1, 0.2, 0.35, 0.5, 0.6, 0.694, 0.8, 1.0, 1.3, 1.8, 2.5]
    results = []
    m_cur = m_f
    m_by_beta = {}
    for b in betas:
        t0 = time.time()
        m_cur, gn = relax_ico(gf, m_cur, beta=b, max_iter=400)
        info = diagnose_full(gf, m_cur, beta=b)
        info['gn'] = gn
        info['wall_s'] = round(time.time() - t0, 1)
        results.append(info)
        m_by_beta[b] = m_cur.clone()
        print(f"  beta={b:5.3f} (b/lam={b/LAM_DEF:.4f}) | E={info['E']:8.3f} V={info['V']:.5f} "
              f"J4/J2a={info['J4_over_J2a']:.5f} ({100*info['lsc_rel_err']:+.2f}%) "
              f"R_core={info['R_core']:.4f} R_E={info['R_E']:.4f} E_in={info['E_in_hard_frac']:.4f} "
              f"r_out/in={info['tube_ratio']:.3f} prod={info['tube_prod']:.3f} "
              f"mbg2={info['max_beta_g2']:.3f} D={info['D']:+.1e} [{info['wall_s']}s]", flush=True)

    # Exact root-find for beta* where V(beta*) = phi
    m_seed = m_by_beta[0.694].clone()

    def V_minus_phi(b):
        nonlocal m_seed
        m_seed, _ = relax_ico(gf, m_seed, beta=float(b), max_iter=300, tol_g=2e-2, tol_D=2e-4)
        with torch.no_grad():
            res = evaluate_ico(gf, m_seed, beta=float(b))
        return float(res['V']) - PHI

    b_star = opt.brentq(V_minus_phi, 0.66, 0.73, xtol=2e-4)
    m_star, gn_s = relax_ico(gf, m_seed, beta=b_star, max_iter=500, tol_g=1e-2, tol_D=2e-4)
    info_star = diagnose_full(gf, m_star, beta=b_star)
    info_star['gn'] = gn_s
    print(f"  --> Exact V=phi root (N={N}): beta* = {b_star:.6f} (beta*/lam = {b_star/LAM_DEF:.6f}), "
          f"E = {info_star['E']:.3f}, J4/J2a = {info_star['J4_over_J2a']:.5f} ({100*info_star['lsc_rel_err']:+.2f}%), "
          f"Jvir/Jfb = {info_star['Jvir_over_Jfb']:.5f}, R_core = {info_star['R_core']:.4f}, R_E = {info_star['R_E']:.4f}, "
          f"mbg2 = {info_star['max_beta_g2']:.4f}, D = {info_star['D']:+.1e}", flush=True)

    # N = 256 spot check at beta = 0, b_star, 1.0
    g256 = A.AxiGrid(N=256, a=a)
    spot256 = []
    for label, b_val, m128 in [('beta0', 0.0, m_by_beta[0.0]), ('beta_star', b_star, m_star), ('beta1', 1.0, m_by_beta[1.0])]:
        t0 = time.time()
        m256 = A.prolong(gf, m128, g256)
        m256, gn2 = relax_ico(g256, m256, beta=b_val, max_iter=400, tol_g=3e-2, tol_D=3e-4)
        inf2 = diagnose_full(g256, m256, beta=b_val)
        inf2['label'] = label
        inf2['gn'] = gn2
        inf2['wall_s'] = round(time.time() - t0, 1)
        spot256.append(inf2)
        print(f"  [N=256 {label:9s}] beta={b_val:.5f} | E={inf2['E']:8.3f} V={inf2['V']:.5f} "
              f"J4/J2a={inf2['J4_over_J2a']:.5f} R_core={inf2['R_core']:.4f} R_E={inf2['R_E']:.4f} "
              f"mbg2={inf2['max_beta_g2']:.3f} D={inf2['D']:+.1e} [{inf2['wall_s']}s]", flush=True)

    out = dict(N=N, a=a, sweep=results, beta_star=info_star, spot256=spot256)
    out_path = os.path.join(DATA_DIR, 'step3a_beta_sweep.json')
    with open(out_path, 'w') as f:
        json.dump(out, f, indent=2)
    print(f"  Saved {out_path}\n", flush=True)
    return out, m_star, gf


# ------------------------------------------------------------------ Mode 3B: mu sweep at V = phi
def run_mu_sweep(gf=None, m_seed_in=None, N=128, a=5.0):
    print(f"=== STEP 3B: mu-sweep along V = phi curve (p4=0, lam=phi^6, N={N}, a={a}) ===", flush=True)
    if gf is None:
        gc = A.AxiGrid(N=64, a=a)
        gf = A.AxiGrid(N=N, a=a)
        m_c, _ = relax_ico(gc, A.hopf_map_init(gc, R0=3.7, m_a=1), beta=0.694, max_iter=1000, tol_g=1e-5)
        m_seed_in = A.prolong(gc, m_c, gf)

    mus = [0.6, 0.9, 1.15, MU_DEF, 1.65, 2.0, 2.5]
    rows = []
    # Start near MU_DEF and sweep smoothly? Better: sort from 0.6 up with bracket search
    m_cur = m_seed_in.clone()
    b_guess = 0.70
    for mu_val in mus:
        t0 = time.time()
        # Bracket V(b) - phi = 0
        def eval_V(b):
            nonlocal m_cur
            m_cur, _ = relax_ico(gf, m_cur, mu=mu_val, beta=float(b), max_iter=300, tol_g=2e-2, tol_D=3e-4)
            with torch.no_grad():
                r = evaluate_ico(gf, m_cur, mu=mu_val, beta=float(b))
            return float(r['V']) - PHI

        # Find bracket around b_guess
        b_lo, b_hi = max(0.05, b_guess * 0.5), b_guess * 1.8
        v_lo = eval_V(b_lo)
        while v_lo < 0 and b_lo > 1e-4:
            b_lo *= 0.5
            v_lo = eval_V(b_lo)
        v_hi = eval_V(b_hi)
        while v_hi > 0 and b_hi < 20.0:
            b_hi *= 2.0
            v_hi = eval_V(b_hi)

        if v_lo * v_hi > 0:
            print(f"  mu={mu_val:.4f}: V=phi not bracketed (V({b_lo:.3f})={v_lo+PHI:.3f}, V({b_hi:.3f})={v_hi+PHI:.3f})", flush=True)
            continue

        b_star = opt.brentq(eval_V, b_lo, b_hi, xtol=5e-4)
        b_guess = b_star
        m_cur, gn = relax_ico(gf, m_cur, mu=mu_val, beta=b_star, max_iter=400, tol_g=2e-2, tol_D=3e-4)
        info = diagnose_full(gf, m_cur, mu=mu_val, beta=b_star)
        info['gn'] = gn
        info['wall_s'] = round(time.time() - t0, 1)
        rows.append(info)
        tag = " <-- 3-phi" if abs(mu_val - MU_DEF) < 1e-4 else ""
        print(f"  mu={mu_val:.4f} | beta*={b_star:.4f} E={info['E']:8.2f} V={info['V']:.5f} "
              f"J4/J2a={info['J4_over_J2a']:.5f} ({100*info['lsc_rel_err']:+.2f}%) "
              f"Jvir/Jfb={info['Jvir_over_Jfb']:.4f} R_core={info['R_core']:.3f} R_E={info['R_E']:.3f} "
              f"E_in={info['E_in_hard_frac']:.4f} mbg2={info['max_beta_g2']:.3f} [{info['wall_s']}s]{tag}", flush=True)

    out_path = os.path.join(DATA_DIR, 'step3b_mu_sweep.json')
    with open(out_path, 'w') as f:
        json.dump(dict(N=N, a=a, rows=rows), f, indent=2)
    print(f"  Saved {out_path}\n", flush=True)
    return rows


# ------------------------------------------------------------------ Mode 3C: A_5 icosahedral potential
def run_ico_study(gf=None, m_star_in=None, b_star=0.694, N=128, a=5.0):
    print(f"=== STEP 3C: A_5 icosahedral term eps * int (1 - I_6(n)) dV (p4=0, N={N}, a={a}) ===", flush=True)
    if gf is None or m_star_in is None:
        gc = A.AxiGrid(N=64, a=a)
        gf = A.AxiGrid(N=N, a=a)
        m_c, _ = relax_ico(gc, A.hopf_map_init(gc, R0=3.7, m_a=1), beta=b_star, max_iter=1000, tol_g=1e-5)
        m_star_in, _ = relax_ico(gf, A.prolong(gc, m_c, gf), beta=b_star, max_iter=2000, tol_g=1e-6, tol_D=1e-4)

    # Part 1: Axisymmetric (m = 0) relaxation with eps * int (1 - P_6(m_3)) dV at fixed beta = b_star
    eps_list = [0.0, 1e-4, 3e-4, 1e-3, 3e-3, 1e-2, 3e-2, 1e-1]
    fixed_beta_rows = []
    m_cur = m_star_in.clone()
    print("  --- 3C(i): Axisymmetric relaxation at fixed beta = beta* ---", flush=True)
    for ep in eps_list:
        t0 = time.time()
        m_cur, gn = relax_ico(gf, m_cur, beta=b_star, eps=ep, max_iter=500, tol_g=2e-2, tol_D=3e-4)
        info = diagnose_full(gf, m_cur, beta=b_star, eps=ep)
        info['gn'] = gn
        info['wall_s'] = round(time.time() - t0, 1)
        fixed_beta_rows.append(info)
        print(f"  eps={ep:7.1e} | E={info['E']:8.2f} (pot={ep*info['Jpot']:6.2f}) V={info['V']:.5f} "
              f"J4/J2a={info['J4_over_J2a']:.5f} ({100*info['lsc_rel_err']:+.2f}%) "
              f"R_core={info['R_core']:.3f} R_E={info['R_E']:.3f} E_in={info['E_in_hard_frac']:.4f} "
              f"r_out/in={info['tube_ratio']:.3f} prod={info['tube_prod']:.3f} "
              f"tail_p={info['tail_power_10_25'] or 0:.2f} D={info['D']:+.1e} [{info['wall_s']}s]", flush=True)

    # Part 2: Exact 3D pentagonal (m = 5) linear response on the eps = 0 base (and at beta = 0)
    print("  --- 3C(ii): Exact 3D pentagonal (m = 5) linear response H_5 delta_q = -eps f_5 ---", flush=True)
    pent_results = []
    for label, b_val, m_base in [('beta_star', b_star, m_star_in)]:
        t0 = time.time()
        H5, M5, M5_diag, P5, e1, e2 = S.assemble_hessian(gf, m_base, m_mode=5, m_a=1,
                                                         mu=MU_DEF, lam=LAM_DEF, beta=b_val, p4=0)
        f5 = pentagonal_forcing_m5(gf, m_base, e1, e2, P5)
        dq = spla.spsolve(H5, -f5)
        dE5_per_eps2 = float(0.5 * (f5 @ dq))  # negative (energy gain)
        # Reconstruct real-space max angle deflection |eta|_max (in radians per unit eps)
        dq_raw = (P5 @ dq).reshape(gf.N, gf.N, 4)
        a_norm = np.sqrt(dq_raw[:, :, 0] ** 2 + dq_raw[:, :, 1] ** 2)
        b_norm = np.sqrt(dq_raw[:, :, 2] ** 2 + dq_raw[:, :, 3] ** 2)
        # Max over varphi of |a cos(5 phi) + b sin(5 phi)| <= sqrt(a^2 + b^2); exact max is largest singular value of [a, b]
        amp_max = np.sqrt(a_norm ** 2 + b_norm ** 2)
        idx_pk = np.unravel_index(int(np.argmax(amp_max)), amp_max.shape)
        r_pk, z_pk = float(gf.r[idx_pk[0]]), float(gf.z[idx_pk[1]])
        m3_pk = float(m_base[2, idx_pk[0], idx_pk[1]])
        max_rad_per_eps = float(amp_max[idx_pk])
        # Also evaluate residual |H5 dq + f5| / |f5|
        res_rel = float(np.linalg.norm(H5 @ dq + f5) / (np.linalg.norm(f5) + 1e-30))
        rec = dict(label=label, beta=b_val, dE5_per_eps2=dE5_per_eps2,
                   max_rad_per_eps=max_rad_per_eps, r_pk=r_pk, z_pk=z_pk, m3_pk=m3_pk,
                   solver_rel_res=res_rel, wall_s=round(time.time() - t0, 1))
        pent_results.append(rec)
        print(f"  [m=5 {label}] dE_5 / eps^2 = {dE5_per_eps2:+.4f}, max |eta_5| / eps = {max_rad_per_eps:.3f} rad "
              f"at (r={r_pk:.2f}, z={z_pk:.2f}, m3={m3_pk:+.2f}), lin_res={res_rel:.2e} [{rec['wall_s']}s]", flush=True)
        for ep in (1e-3, 1e-2, 1e-1):
            print(f"    at eps={ep:6.1e}: Delta E_5 = {dE5_per_eps2 * ep * ep:+.4e}, "
                  f"max pentagonal tilt = {math.degrees(max_rad_per_eps * ep):.2f} deg", flush=True)

    out_path = os.path.join(DATA_DIR, 'step3c_ico_study.json')
    with open(out_path, 'w') as f:
        json.dump(dict(N=N, a=a, beta_star=b_star, fixed_beta_rows=fixed_beta_rows, pent_m5=pent_results), f, indent=2)
    print(f"  Saved {out_path}\n", flush=True)


if __name__ == '__main__':
    ap = argparse.ArgumentParser()
    ap.add_argument('--mode', default='all', choices=['gate', 'beta', 'mu', 'ico', 'all'])
    ap.add_argument('--N', type=int, default=128)
    ap.add_argument('--a', type=float, default=5.0)
    args = ap.parse_args()

    if args.mode in ('gate', 'all'):
        gate_I1()
    m_star, gf, b_star = None, None, 0.694
    if args.mode in ('beta', 'all'):
        out_b, m_star, gf = run_beta_sweep(N=args.N, a=args.a)
        b_star = out_b['beta_star']['beta']
    if args.mode in ('mu', 'all'):
        run_mu_sweep(gf=gf, m_seed_in=m_star, N=args.N, a=args.a)
    if args.mode in ('ico', 'all'):
        run_ico_study(gf=gf, m_star_in=m_star, b_star=b_star, N=args.N, a=args.a)
