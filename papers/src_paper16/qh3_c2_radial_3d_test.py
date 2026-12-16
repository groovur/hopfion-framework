#!/usr/bin/env python3.11
"""qh3_c2_radial_3d_test.py -- Controlled 3D comparison of Q_H = 3 trefoil (3_1, det=3) vs
Q_H = 3 unknot ring (det=1) under:
  (A) Baseline static algebraic P(X) = mu*g^2/(1 + beta*g^2)  [Paper XVI benchmark, beta=0.6855]
  (B) Dynamical C^2 Mexican-hat radial modulus u(x) = rho/rho_0  [beta=0.720, c_eff=1 everywhere!]

Functional (B):
  E[n, u] = int [ 4*mu*|grad u|^2 + sum_i w_i^2 |d_i n|^2 + mu * sum_i u_mid_i^2 |d_i n|^2
                  + (mu/(4*beta))*(u^2 - 1)^2 + lam*|F|^2 + eps*(1 - I_6(n)) ] d^3x

Exact 8-corner mirror-averaged stretched-grid stencil matching papers/src_paper16/qh3_additive_2I_test.py.

Gates (ALL must pass before relaxation):
  - Gate Q1: Analytical gradient (G_n, G_u) vs central finite differences on N = 16 (rel < 1e-7).
  - Gate Q2: Exact 3D Derrick virial D_c2 vs numerical spatial dilation h -> s*h (rel < 1e-9).
"""

import math
import os
import sys
import time
import numpy as np
import torch

HERE = os.path.dirname(os.path.abspath(__file__))
PAPERS = os.path.dirname(HERE)
sys.path.insert(0, os.path.join(PAPERS, "src_paper13"))
sys.path.insert(0, os.path.join(PAPERS, "src_paper1"))
sys.path.insert(0, HERE)

import two_tube_link3d as L3   # noqa: E402
import two_tube_relax as TR    # noqa: E402
import qh3_additive_2I_test as Q16  # noqa: E402

PHI = (1.0 + 5.0 ** 0.5) / 2.0
MU = 3.0 - PHI
LAM = PHI ** 6
BETA_ALG = 0.6855
BETA_MH = 0.7200
EPS = 1.42e-4


def energy_grad_c2_core(n, u, h0, h1, h2, lam, beta, mu):
    """Single-corner unweighted-J4 + dynamical C^2 Mexican-hat radial modulus u(x).

    n: (3, N, N, N), u: (N, N, N), h0/h1/h2: stretched cell widths.
    Returns (parts_tensor[J2a, J2u, Jgu, JV, J4], G_n, G_u).
    """
    cr = torch.linalg.cross
    dV = h0 * h1 * h2
    c = n[:, :-1, :-1, :-1]
    nb = [n[:, 1:, :-1, :-1], n[:, :-1, 1:, :-1], n[:, :-1, :-1, 1:]]
    d = [(nb[0] - c) / h0, (nb[1] - c) / h1, (nb[2] - c) / h2]
    s0, s1, s2 = (d[0] * d[0]).sum(0), (d[1] * d[1]).sum(0), (d[2] * d[2]).sum(0)

    # Midpoint link weights w_i = 1 - m_i^2 for J2a
    m0 = 0.5 * (c[2] + nb[0][2])
    m1 = 0.5 * (c[2] + nb[1][2])
    m2_ = 0.5 * (c[2] + nb[2][2])
    w0, w1, w2 = 1.0 - m0 * m0, 1.0 - m1 * m1, 1.0 - m2_ * m2_

    # Radial modulus u links: midpoint u_mid_i = 0.5*(uc + u_{c+e_i}) and forward diffs du_i
    uc = u[:-1, :-1, :-1]
    unb = [u[1:, :-1, :-1], u[:-1, 1:, :-1], u[:-1, :-1, 1:]]
    du0, du1, du2 = (unb[0] - uc) / h0, (unb[1] - uc) / h1, (unb[2] - uc) / h2
    um0, um1, um2 = 0.5 * (uc + unb[0]), 0.5 * (uc + unb[1]), 0.5 * (uc + unb[2])
    u2_0, u2_1, u2_2 = um0 * um0, um1 * um1, um2 * um2

    # Unweighted J4 = int |F|^2 dV
    x01, x02, x12 = cr(d[0], d[1], dim=0), cr(d[0], d[2], dim=0), cr(d[1], d[2], dim=0)
    F01, F02, F12 = (c * x01).sum(0), (c * x02).sum(0), (c * x12).sum(0)

    # Energy parts (float64 reduction)
    J2a = ((w0 * w0 * s0 + w1 * w1 * s1 + w2 * w2 * s2) * dV).sum(dtype=torch.float64)
    J2u = ((u2_0 * s0 + u2_1 * s1 + u2_2 * s2) * dV).sum(dtype=torch.float64)
    Jgu = (4.0 * mu * (du0 * du0 + du1 * du1 + du2 * du2) * dV).sum(dtype=torch.float64)
    v_fac = mu / (4.0 * beta)
    u2m1 = uc * uc - 1.0
    JV = (v_fac * u2m1 * u2m1 * dV).sum(dtype=torch.float64)
    J4 = ((F01 * F01 + F02 * F02 + F12 * F12) * dV).sum(dtype=torch.float64)

    # Gradient wrt n:
    l2 = 2.0 * lam * dV
    cx0, cx1, cx2 = cr(c, d[0], dim=0), cr(c, d[1], dim=0), cr(c, d[2], dim=0)
    gd0 = (2.0 * (w0 * w0 + mu * u2_0) * dV * d[0] + l2 * (-F01 * cx1 - F02 * cx2)) / h0
    gd1 = (2.0 * (w1 * w1 + mu * u2_1) * dV * d[1] + l2 * (F01 * cx0 - F12 * cx2)) / h1
    gd2 = (2.0 * (w2 * w2 + mu * u2_2) * dV * d[2] + l2 * (F02 * cx0 + F12 * cx1)) / h2
    q0 = 2.0 * w0 * s0 * dV * m0
    q1 = 2.0 * w1 * s1 * dV * m1
    q2 = 2.0 * w2 * s2 * dV * m2_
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

    # Gradient wrt u:
    # From 4*mu*(du_i)^2 dV: d/du_{c+e_i} = +8*mu*du_i*dV/h_i, d/du_c = -sum
    # From mu*u_mid_i^2*s_i*dV: d/du_c = d/du_{c+e_i} = mu*u_mid_i*s_i*dV
    # From v_fac*(uc^2-1)^2*dV: d/du_c = 4*v_fac*uc*(uc^2-1)*dV
    gu0_diff = (8.0 * mu * du0 * dV) / h0
    gu1_diff = (8.0 * mu * du1 * dV) / h1
    gu2_diff = (8.0 * mu * du2 * dV) / h2
    gu0_mid = mu * um0 * s0 * dV
    gu1_mid = mu * um1 * s1 * dV
    gu2_mid = mu * um2 * s2 * dV
    guc_pot = 4.0 * v_fac * uc * u2m1 * dV

    Gu = torch.zeros_like(u)
    Gu[:-1, :-1, :-1] += guc_pot + gu0_mid + gu1_mid + gu2_mid - (gu0_diff + gu1_diff + gu2_diff)
    Gu[1:, :-1, :-1] += gu0_mid + gu0_diff
    Gu[:-1, 1:, :-1] += gu1_mid + gu1_diff
    Gu[:-1, :-1, 1:] += gu2_mid + gu2_diff

    return torch.stack([J2a, J2u, Jgu, JV, J4]), Gn, Gu


def energy_grad_c2_avg(n, u, Ggrid, lam=LAM, beta=BETA_MH, mu=MU, eps=EPS):
    """Exact 8-corner mirror-averaged dynamical C^2 MH energy + 2I potential + Derrick virial."""
    h0, h1, h2 = Ggrid.H
    Jtot = torch.zeros(5, dtype=torch.float64)
    Gntot = torch.zeros_like(n)
    Gutot = torch.zeros_like(u)
    # FLIPS in L3 are on axes (1, 2, 3) of n (shape 3, N, N, N) -> axes (0, 1, 2) of u (shape N, N, N)!
    for fl in L3.FLIPS:
        if fl:
            fl_u = tuple(ax - 1 for ax in fl)
            nf = torch.flip(n, fl).contiguous()
            uf = torch.flip(u, fl_u).contiguous()
            hf = (torch.flip(h0, (0,)) if 1 in fl else h0,
                  torch.flip(h1, (1,)) if 2 in fl else h1,
                  torch.flip(h2, (2,)) if 3 in fl else h2)
            J, Gn, Gu = energy_grad_c2_core(nf, uf, hf[0], hf[1], hf[2], lam, beta, mu)
            Gntot += torch.flip(Gn, fl)
            Gutot += torch.flip(Gu, fl_u)
        else:
            J, Gn, Gu = energy_grad_c2_core(n.contiguous(), u.contiguous(), h0, h1, h2, lam, beta, mu)
            Gntot += Gn
            Gutot += Gu
        Jtot += J

    Jtot /= 8.0
    Gntot /= 8.0
    Gutot /= 8.0
    J2a, J2u, Jgu, JV, J4 = (float(v) for v in Jtot)
    Epot, Gpot = Q16.pot_2I_grad(n, Ggrid.mass, eps)
    Gntot = Gntot + Gpot
    E = Jgu + J2a + mu * J2u + JV + Epot + lam * J4
    V_tot = (Jgu + mu * J2u + JV) / (mu * J2a + 1e-30)
    D = (Jgu + J2a + mu * J2u + 3.0 * (JV + Epot) - lam * J4) / (lam * J4 + 1e-30)
    parts = dict(E=E, J2a=J2a, J2u=J2u, Jgu=Jgu, JV=JV, Epot=Epot, J4=J4, V=V_tot, D=D)
    return E, parts, Gntot, Gutot


def init_u_from_n_3d(n, Ggrid, beta):
    """Initialize smooth u(x) = 1 / (1 + beta * g^2) from node-centered gradients, clipped to [0.25, 1.0]."""
    h0, h1, h2 = Ggrid.H
    # Central interior differences
    gx = torch.zeros_like(n[0])
    gy = torch.zeros_like(n[0])
    gz = torch.zeros_like(n[0])
    # Simple forward/backward average
    dx = (n[:, 1:, :, :] - n[:, :-1, :, :]) / h0[:, 0, 0][None, :, None, None]
    dy = (n[:, :, 1:, :] - n[:, :, :-1, :]) / h1[0, :, 0][None, None, :, None]
    dz = (n[:, :, :, 1:] - n[:, :, :, :-1]) / h2[0, 0, :][None, None, None, :]
    g2 = torch.zeros_like(n[0])
    g2[:-1, :, :] += 0.5 * (dx * dx).sum(0); g2[1:, :, :] += 0.5 * (dx * dx).sum(0)
    g2[:, :-1, :] += 0.5 * (dy * dy).sum(0); g2[:, 1:, :] += 0.5 * (dy * dy).sum(0)
    g2[:, :, :-1] += 0.5 * (dz * dz).sum(0); g2[:, :, 1:] += 0.5 * (dz * dz).sum(0)
    u = (1.0 / (1.0 + beta * g2)).clamp(0.25, 1.0)
    u[0, :, :] = u[-1, :, :] = 1.0
    u[:, 0, :] = u[:, -1, :] = 1.0
    u[:, :, 0] = u[:, :, -1] = 1.0
    return u


def run_gates():
    print("=" * 84)
    print("GATES Q1-Q2: 3D Dynamical C^2 MH Gradient & 3D Derrick Virial Verification")
    print("=" * 84)
    G = L3.SGrid(16, 0.5, torch.float64)
    torch.manual_seed(11)
    n0 = TR.renorm(torch.from_numpy(Q16.make_initial("Q3_trefoil", G, scale=2.2)) + 0.04 * torch.randn(3, 16, 16, 16))
    u0 = init_u_from_n_3d(n0, G, BETA_MH)

    # Gate Q1: Gradient vs central FD for BOTH n and u
    E0, p0, Gn, Gu = energy_grad_c2_avg(n0, u0, G, LAM, BETA_MH, MU, EPS)
    vn = TR.project(torch.randn_like(n0), n0)
    vu = torch.randn_like(u0)
    vu[0, :, :] = vu[-1, :, :] = vu[:, 0, :] = vu[:, -1, :] = vu[:, :, 0] = vu[:, :, -1] = 0.0
    e = 1e-6
    Ep_n = energy_grad_c2_avg(TR.renorm(n0 + e * vn), u0, G, LAM, BETA_MH, MU, EPS)[0]
    Em_n = energy_grad_c2_avg(TR.renorm(n0 - e * vn), u0, G, LAM, BETA_MH, MU, EPS)[0]
    rel_n = abs((Ep_n - Em_n) / (2 * e) - float((Gn * vn).sum())) / abs(float((Gn * vn).sum()))
    Ep_u = energy_grad_c2_avg(n0, u0 + e * vu, G, LAM, BETA_MH, MU, EPS)[0]
    Em_u = energy_grad_c2_avg(n0, u0 - e * vu, G, LAM, BETA_MH, MU, EPS)[0]
    rel_u = abs((Ep_u - Em_u) / (2 * e) - float((Gu * vu).sum())) / abs(float((Gu * vu).sum()))
    assert rel_n < 1e-7 and rel_u < 1e-7, f"Gate Q1 failed: rel_n={rel_n}, rel_u={rel_u}"
    print(f"  [PASS Q1] 3D FD gradient: rel_n = {rel_n:.2e}, rel_u = {rel_u:.2e}")

    # Gate Q2: Exact 3D Derrick virial vs spatial dilation h -> s*h
    ds = 1e-5
    Gp = L3.SGrid(16, 0.5 * (1.0 + ds), torch.float64)
    Gm = L3.SGrid(16, 0.5 * (1.0 - ds), torch.float64)
    dE_fd = (energy_grad_c2_avg(n0, u0, Gp, LAM, BETA_MH, MU, EPS)[0]
             - energy_grad_c2_avg(n0, u0, Gm, LAM, BETA_MH, MU, EPS)[0]) / (2 * ds)
    dE_an = p0['D'] * LAM * p0['J4']
    rel_d = abs(dE_fd - dE_an) / abs(dE_an)
    assert rel_d < 1e-9, f"Gate Q2 failed: rel_d={rel_d}"
    print(f"  [PASS Q2] 3D Derrick virial vs dilation: rel = {rel_d:.2e} (an={dE_an:+.4f}, fd={dE_fd:+.4f})")


def run_relax_c2(kind, N=64, h0=0.25, steps=450, scale=5.5, beta=BETA_MH, eps=EPS,
                 dtfac=0.09, max_dth=0.04, diag_every=75):
    """Joint damped accelerated gradient flow (FIRE-style) for (n, u) on 3D stretched grid."""
    G = L3.SGrid(N, h0, torch.float32)
    G64 = G.to(torch.float64)
    n0 = Q16.make_initial(kind, G64, scale=scale)
    n = torch.from_numpy(n0).float()
    u = init_u_from_n_3d(n, G, beta)
    fm = TR.frozen_mask(N)
    fmf = fm[None].expand(3, N, N, N)
    fz = n.clone()
    ufz = torch.ones_like(u)
    m = G.mass
    # Effective mass for u: 4*mu*m (matches kinetic stiffness 4*mu*|grad u|^2 vs ~1*|grad n|^2)
    mu_mass = (4.0 * MU) * m

    dt = dtfac * h0
    dt_max = dt
    E, p, Gn, Gu = energy_grad_c2_avg(n, u, G, LAM, beta, MU, eps)
    an = -TR.project(Gn, n).masked_fill(fmf, 0) / m
    au = (-Gu).masked_fill(fm, 0) / mu_mass
    vn = torch.zeros_like(n)
    vu = torch.zeros_like(u)
    Eprev = E
    t0 = time.time()
    topo0 = Q16.diagnose_topology(n.double().numpy(), G64)
    print(f"\n=== DYN C^2 MH: {kind} (N={N}, h0={h0}, sc={scale}, beta={beta}, eps={eps}) ===", flush=True)
    print(f"  step    0: E={E:9.2f}  V={p['V']:.4f}  D={p['D']:+.4f}  u_min={float(u.min()):.4f}  Epot={p['Epot']:.2f}  topo={topo0}", flush=True)
    nrej = 0
    topo = topo0
    for s in range(1, steps + 1):
        vn = vn + 0.5 * dt * an
        vu = vu + 0.5 * dt * au
        if float((vn * an).sum() + (vu * au).sum()) < 0.0:
            vn.zero_(); vu.zero_()
        dn = dt * vn
        du = dt * vu
        dmax = max(float(dn.norm(dim=0).max()), float(du.abs().max()))
        if dmax > max_dth:
            fac = max_dth / dmax
            dn = dn * fac; du = du * fac
            vn = dn / dt; vu = du / dt
        n_new = torch.where(fmf, fz, TR.renorm(n + dn))
        u_new = torch.where(fm, ufz, (u + du).clamp(0.0, 1.5))
        E_new, p_new, Gn_new, Gu_new = energy_grad_c2_avg(n_new, u_new, G, LAM, beta, MU, eps)
        if E_new > Eprev * (1.0 + 1e-5) or not math.isfinite(E_new):
            nrej += 1
            vn.zero_(); vu.zero_()
            dt *= 0.5
            if dt < 1e-6:
                print(f"  step {s:4d}: dt underflow, stopping", flush=True)
                break
            continue
        an_new = -TR.project(Gn_new, n_new).masked_fill(fmf, 0) / m
        au_new = (-Gu_new).masked_fill(fm, 0) / mu_mass
        vn = vn + 0.5 * dt * an_new
        vu = vu + 0.5 * dt * au_new
        if float((vn * an_new).sum() + (vu * au_new).sum()) < 0.0:
            vn.zero_(); vu.zero_()
        n, u, E, p, an, au, Eprev = n_new, u_new, E_new, p_new, an_new, au_new, E_new
        dt = min(dt_max, dt * 1.05)
        if s % diag_every == 0 or s == steps:
            E64, p64, _, _ = energy_grad_c2_avg(n.double(), u.double(), G64, LAM, beta, MU, eps)
            topo = Q16.diagnose_topology(n.double().numpy(), G64)
            print(f"  step {s:4d} ({time.time()-t0:5.1f}s, rej={nrej:2d}): E={E64:9.2f}  V={p64['V']:.4f}  D={p64['D']:+.4f}  u_min={float(u.min()):.4f}  Epot={p64['Epot']:.2f}  topo={topo}", flush=True)
    return E, p, topo, float(u.min())


def main():
    torch.set_num_threads(4)
    run_gates()

    print("\n" + "=" * 100)
    print("CONTROLLED 3D Q_H = 3 TREFOIL vs UNKNOT RING: ALGEBRAIC P(X) vs DYNAMICAL C^2 MEXICAN HAT (N = 64)")
    print("=" * 100)

    # 1. Dynamical C^2 Mexican Hat (beta = 0.720, eps = 1.42e-4): Q3_trefoil & Q3_ring
    E_tr_mh, p_tr_mh, top_tr_mh, umin_tr = run_relax_c2("Q3_trefoil", N=64, h0=0.25, steps=500, scale=5.5, diag_every=100)
    E_rg_mh, p_rg_mh, top_rg_mh, umin_rg = run_relax_c2("Q3_ring",    N=64, h0=0.25, steps=500, scale=5.5, diag_every=100)

    # 2. Apples-to-apples baseline Algebraic P(X) (beta = 0.6855, eps = 1.42e-4) at identical N=64, 500 steps
    E_tr_alg, p_tr_alg, top_tr_alg = Q16.run_relax("Q3_trefoil", N=64, h0=0.25, steps=500, scale=5.5, diag_every=100)
    E_rg_alg, p_rg_alg, top_rg_alg = Q16.run_relax("Q3_ring",    N=64, h0=0.25, steps=500, scale=5.5, diag_every=100)

    print("\n" + "=" * 100)
    print("FINAL SIDE-BY-SIDE SUMMARY (N = 64, 500 STEPS)")
    print("=" * 100)
    print(f"  Model                  |   E(trefoil)  det   lk    jump  |   E(ring)     det   lk    jump  |  E_tref/E_ring")
    print("  " + "-" * 102)
    print(f"  Alg P(X) b=0.6855      | {E_tr_alg:11.2f}   {top_tr_alg['det']:3d}  {top_tr_alg['lk']:5.2f}  {top_tr_alg['jump_max']:5.2f} | {E_rg_alg:11.2f}   {top_rg_alg['det']:3d}  {top_rg_alg['lk']:5.2f}  {top_rg_alg['jump_max']:5.2f} |  {E_tr_alg/E_rg_alg:.4f}")
    print(f"  Dyn MH C^2 b=0.720     | {E_tr_mh:11.2f}   {top_tr_mh['det']:3d}  {top_tr_mh['lk']:5.2f}  {top_tr_mh['jump_max']:5.2f} | {E_rg_mh:11.2f}   {top_rg_mh['det']:3d}  {top_rg_mh['lk']:5.2f}  {top_rg_mh['jump_max']:5.2f} |  {E_tr_mh/E_rg_mh:.4f}")
    print(f"  Dyn MH u_min: trefoil = {umin_tr:.4f}, ring = {umin_rg:.4f}")


if __name__ == "__main__":
    main()
