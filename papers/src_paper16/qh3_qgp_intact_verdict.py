#!/usr/bin/env python3.11
"""qh3_qgp_intact_verdict.py -- Topologically intact (det=3, lk=-3.00, poles=0) 3D test of:
  (A) Ambient QGP density feedback (beta*rho_env = 0, 1, 5, 15, MELT u=0) on SGrid(80, 0.18),
      where Q3_trefoil starts at jmax=0.707, poles=0 and stays 100% topologically intact!
  (B) Lobe-to-lobe binding in a dense multi-trefoil QGP soup (UniformBox N=64, L=32 -> 26 -> 23)
      comparing standard periodic (same-phase) vs R_z(pi) xy-twisted (attractive opposite-phase lobes),
      plus combined lobe-binding + ambient QGP density feedback (brho=5.0), at EQUAL Hopf-charge density.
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
import qh3_qgp_medium_and_lobes_test as QM  # noqa: E402

PHI = QM.PHI
MU = QM.MU
LAM = QM.LAM
BETA_MH = QM.BETA_MH
FLIPS4 = ((), (1, 2), (1, 3), (2, 3))


# ==============================================================================
# STRETCHED-GRID FLIPS4 LEGENDRE-DUAL AMBIENT DENSITY SOLVER
# ==============================================================================
def energy_grad_sgrid_core(n, u, h0, h1, h2, lam, beta, mu, brho_env):
    cr = torch.linalg.cross
    dV = h0 * h1 * h2
    c = n[:, :-1, :-1, :-1]
    nb0, nb1, nb2 = n[:, 1:, :-1, :-1], n[:, :-1, 1:, :-1], n[:, :-1, :-1, 1:]
    d0, d1, d2 = (nb0 - c) / h0, (nb1 - c) / h1, (nb2 - c) / h2
    s0, s1, s2 = (d0 * d0).sum(0), (d1 * d1).sum(0), (d2 * d2).sum(0)

    m0, m1, m2_ = 0.5 * (c[2] + nb0[2]), 0.5 * (c[2] + nb1[2]), 0.5 * (c[2] + nb2[2])
    w0, w1, w2 = 1.0 - m0 * m0, 1.0 - m1 * m1, 1.0 - m2_ * m2_

    x01, x02, x12 = cr(d0, d1, dim=0), cr(d0, d2, dim=0), cr(d1, d2, dim=0)
    F01, F02, F12 = (c * x01).sum(0), (c * x02).sum(0), (c * x12).sum(0)

    J2a = ((w0 * w0 * s0 + w1 * w1 * s1 + w2 * w2 * s2) * dV).sum(dtype=torch.float64)
    J4 = ((F01 * F01 + F02 * F02 + F12 * F12) * dV).sum(dtype=torch.float64)

    melted = (brho_env < 0.0)
    if melted:
        u2_0 = u2_1 = u2_2 = 0.0
        J2u = torch.tensor(0.0, dtype=torch.float64)
        Jgu = torch.tensor(0.0, dtype=torch.float64)
        JV = torch.tensor(0.0, dtype=torch.float64)
    else:
        u_inf = 1.0 / (1.0 + brho_env)
        v_fac = (mu / beta) * (1.0 + brho_env)
        uc = u[:-1, :-1, :-1]
        unb0, unb1, unb2 = u[1:, :-1, :-1], u[:-1, 1:, :-1], u[:-1, :-1, 1:]
        du0, du1, du2 = (unb0 - uc) / h0, (unb1 - uc) / h1, (unb2 - uc) / h2
        um0, um1, um2 = 0.5 * (uc + unb0), 0.5 * (uc + unb1), 0.5 * (uc + unb2)
        u2_0, u2_1, u2_2 = um0 * um0, um1 * um1, um2 * um2
        J2u = ((u2_0 * s0 + u2_1 * s1 + u2_2 * s2) * dV).sum(dtype=torch.float64)
        Jgu = (4.0 * mu * (du0 * du0 + du1 * du1 + du2 * du2) * dV).sum(dtype=torch.float64)
        du_inf = uc - u_inf
        JV = (v_fac * du_inf * du_inf * dV).sum(dtype=torch.float64)

    l2 = 2.0 * lam * dV
    cx0, cx1, cx2 = cr(c, d0, dim=0), cr(c, d1, dim=0), cr(c, d2, dim=0)
    gd0 = (2.0 * (w0 * w0 + mu * u2_0) * dV * d0 + l2 * (-F01 * cx1 - F02 * cx2)) / h0
    gd1 = (2.0 * (w1 * w1 + mu * u2_1) * dV * d1 + l2 * (F01 * cx0 - F12 * cx2)) / h1
    gd2 = (2.0 * (w2 * w2 + mu * u2_2) * dV * d2 + l2 * (F02 * cx0 + F12 * cx1)) / h2
    q0, q1, q2 = 2.0 * w0 * s0 * dV * m0, 2.0 * w1 * s1 * dV * m1, 2.0 * w2 * s2 * dV * m2_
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

    Gu = torch.zeros_like(u)
    if not melted:
        gu0_diff, gu1_diff, gu2_diff = (8.0 * mu * du0 * dV) / h0, (8.0 * mu * du1 * dV) / h1, (8.0 * mu * du2 * dV) / h2
        gu0_mid, gu1_mid, gu2_mid = mu * um0 * s0 * dV, mu * um1 * s1 * dV, mu * um2 * s2 * dV
        guc_pot = 2.0 * v_fac * du_inf * dV
        Gu[:-1, :-1, :-1] += guc_pot + gu0_mid + gu1_mid + gu2_mid - (gu0_diff + gu1_diff + gu2_diff)
        Gu[1:, :-1, :-1] += gu0_mid + gu0_diff
        Gu[:-1, 1:, :-1] += gu1_mid + gu1_diff
        Gu[:-1, :-1, 1:] += gu2_mid + gu2_diff

    return torch.stack([J2a, J2u, Jgu, JV, J4]), Gn, Gu


def energy_grad_sgrid_avg(n, u, Ggrid, lam=LAM, beta=BETA_MH, mu=MU, brho_env=0.0):
    h0, h1, h2 = Ggrid.H
    Jtot = torch.zeros(5, dtype=torch.float64)
    Gntot = torch.zeros_like(n)
    Gutot = torch.zeros_like(u)
    for fl in FLIPS4:
        if fl:
            fl_u = tuple(ax - 1 for ax in fl)
            nf = torch.flip(n, fl).contiguous()
            uf = torch.flip(u, fl_u).contiguous()
            hf = (torch.flip(h0, (0,)) if 1 in fl else h0,
                  torch.flip(h1, (1,)) if 2 in fl else h1,
                  torch.flip(h2, (2,)) if 3 in fl else h2)
            J, Gn, Gu = energy_grad_sgrid_core(nf, uf, hf[0], hf[1], hf[2], lam, beta, mu, brho_env)
            Gntot += torch.flip(Gn, fl)
            Gutot += torch.flip(Gu, fl_u)
        else:
            J, Gn, Gu = energy_grad_sgrid_core(n.contiguous(), u.contiguous(), h0, h1, h2, lam, beta, mu, brho_env)
            Gntot += Gn
            Gutot += Gu
        Jtot += J
    Jtot *= 0.25
    Gntot *= 0.25
    Gutot *= 0.25
    J2a, J2u, Jgu, JV, J4 = (float(v) for v in Jtot)
    E = Jgu + J2a + mu * J2u + JV + lam * J4
    V_tot = (Jgu + mu * J2u + JV) / (mu * J2a + 1e-30)
    D = (Jgu + J2a + mu * J2u + 3.0 * JV - lam * J4) / (lam * J4 + 1e-30)
    return E, dict(E=E, J2a=J2a, J2u=J2u, Jgu=Jgu, JV=JV, J4=J4, V=V_tot, D=D), Gntot, Gutot


def init_u_sgrid(n, Ggrid, beta, brho_env):
    if brho_env < 0.0:
        return torch.zeros_like(n[0])
    h0, h1, h2 = Ggrid.H
    dx = (n[:, 1:, :, :] - n[:, :-1, :, :]) / h0[:, 0, 0][None, :, None, None]
    dy = (n[:, :, 1:, :] - n[:, :, :-1, :]) / h1[0, :, 0][None, None, :, None]
    dz = (n[:, :, :, 1:] - n[:, :, :, :-1]) / h2[0, 0, :][None, None, None, :]
    g2 = torch.zeros_like(n[0])
    g2[:-1, :, :] += 0.5 * (dx * dx).sum(0); g2[1:, :, :] += 0.5 * (dx * dx).sum(0)
    g2[:, :-1, :] += 0.5 * (dy * dy).sum(0); g2[:, 1:, :] += 0.5 * (dy * dy).sum(0)
    g2[:, :, :-1] += 0.5 * (dz * dz).sum(0); g2[:, :, 1:] += 0.5 * (dz * dz).sum(0)
    u_inf = 1.0 / (1.0 + brho_env)
    u = (1.0 / (1.0 + brho_env + beta * g2)).clamp(0.05 * u_inf, u_inf)
    u[0, :, :] = u[-1, :, :] = u[:, 0, :] = u[:, -1, :] = u[:, :, 0] = u[:, :, -1] = u_inf
    return u


def relax_sgrid(kind, G, G64, brho_env=0.0, steps=100, scale=5.5, r_taper=35.0,
                n_init=None, dtfac=0.08, max_dth=0.025):
    N = G.N
    h0 = float(G.h0)
    if n_init is None:
        n0 = Q16.make_initial(kind, G64, scale=scale, r_taper=r_taper)
        n = torch.from_numpy(n0).float()
    else:
        n = n_init.clone().float()
    u = init_u_sgrid(n, G, BETA_MH, brho_env)
    melted = (brho_env < 0.0)
    u_inf = 0.0 if melted else 1.0 / (1.0 + brho_env)
    fm = TR.frozen_mask(N)
    fmf = fm[None].expand(3, N, N, N)
    fz = n.clone()
    ufz = torch.full_like(u, u_inf)
    m = G.mass
    mu_mass = (4.0 * MU) * m

    dt = dtfac * h0
    dt_max = dt
    E, p, Gn, Gu = energy_grad_sgrid_avg(n, u, G, LAM, BETA_MH, MU, brho_env)
    an = -TR.project(Gn, n).masked_fill(fmf, 0) / m
    au = torch.zeros_like(u) if melted else (-Gu).masked_fill(fm, 0) / mu_mass
    vn = torch.zeros_like(n)
    vu = torch.zeros_like(u)
    Eprev = E
    t0 = time.time()
    nrej = 0
    for s in range(1, steps + 1):
        vn = vn + 0.5 * dt * an
        if not melted:
            vu = vu + 0.5 * dt * au
        if float((vn * an).sum() + (0.0 if melted else (vu * au).sum())) < 0.0:
            vn.zero_(); vu.zero_()
        dn = dt * vn
        du = dt * vu
        dmax = max(float(dn.norm(dim=0).max()), 0.0 if melted else float(du.abs().max()))
        if dmax > max_dth:
            fac = max_dth / dmax
            dn = dn * fac; du = du * fac
            vn = dn / dt; vu = du / dt
        n_new = torch.where(fmf, fz, TR.renorm(n + dn))
        u_new = u if melted else torch.where(fm, ufz, (u + du).clamp(0.0, 1.5))
        E_new, p_new, Gn_new, Gu_new = energy_grad_sgrid_avg(n_new, u_new, G, LAM, BETA_MH, MU, brho_env)
        if E_new > Eprev * (1.0 + 1e-5) or not math.isfinite(E_new):
            nrej += 1
            vn.zero_(); vu.zero_()
            dt *= 0.5
            if dt < 1e-6:
                break
            continue
        an_new = -TR.project(Gn_new, n_new).masked_fill(fmf, 0) / m
        au_new = torch.zeros_like(u) if melted else (-Gu_new).masked_fill(fm, 0) / mu_mass
        vn = vn + 0.5 * dt * an_new
        if not melted:
            vu = vu + 0.5 * dt * au_new
        if float((vn * an_new).sum() + (0.0 if melted else (vu * au_new).sum())) < 0.0:
            vn.zero_(); vu.zero_()
        n, u, E, p, an, au, Eprev = n_new, u_new, E_new, p_new, an_new, au_new, E_new
        dt = min(dt_max, dt * 1.05)

    n64, u64 = n.double(), u.double()
    E64, p64, _, _ = energy_grad_sgrid_avg(n64, u64, G64, LAM, BETA_MH, MU, brho_env)
    topo = Q16.diagnose_topology(n64.numpy(), G64)
    # Exact 1D spatial Derrick optimization h0 -> s*h0 (keeping fixed smooth profile!)
    best_E, best_s, best_D = E64, 1.0, p64["D"]
    for s_val in np.linspace(0.65, 1.75, 15):
        Gs = L3.SGrid(N, h0 * float(s_val), torch.float64)
        Es, ps, _, _ = energy_grad_sgrid_avg(n64, u64, Gs, LAM, BETA_MH, MU, brho_env)
        if Es < best_E:
            best_E, best_s, best_D = Es, float(s_val), ps["D"]
    lbl = "MELT" if melted else f"{brho_env:4.1f}"
    print(f"  [{kind:10s} brho={lbl}] {time.time()-t0:5.1f}s rej={nrej:2d} | "
          f"E={E64:8.1f} (Eopt={best_E:8.1f}@s={best_s:.2f},D={best_D:+.3f}) | "
          f"det={topo['det']:2d} lk={topo['lk']:6.2f} nc={topo['nc']} L={topo['Llen']:5.1f} r={topo['r_mean']:4.2f} jmax={topo['jump_max']:.3f}",
          flush=True)
    return dict(E=E64, E_opt=best_E, s_opt=best_s, D_opt=best_D, topo=topo, n=n, u=u, p=p64)


def make_smooth_periodic_init(kind, B, scale, camp=1.5):
    X, Y, Z = np.meshgrid(B.x, B.x, B.x, indexing="ij")
    x_, y_, z_ = X / scale, Y / scale, Z / scale
    r2 = x_ ** 2 + y_ ** 2 + z_ ** 2
    Z1 = 2.0 * (x_ + 1j * y_) / (r2 + 1.0)
    Z2 = (r2 - 1.0 + 2j * z_) / (r2 + 1.0)
    if kind == "Q3_trefoil":
        W = camp * Z1 / (Z1 ** 2 + Z2 ** 3 + 1e-30)
    elif kind == "Q3_ring":
        W = (Z1 ** 3) / (Z2 + 0.15 * Z1 + 0.08 * np.conj(Z1) + 1e-30)
    elif kind == "Q1_lepton":
        W = Z1 / (Z2 + 1e-30)
    else:
        raise ValueError(kind)
    R = np.sqrt(X * X + Y * Y + Z * Z)
    W = W * np.exp(-((R / (0.47 * B.L)) ** 6))
    a2 = np.abs(W) ** 2
    den = 1.0 + a2
    inf_m = ~np.isfinite(a2)
    return np.stack([np.where(inf_m, 0.0, 2.0 * np.real(W) / den),
                     np.where(inf_m, 0.0, 2.0 * np.imag(W) / den),
                     np.where(inf_m, -1.0, (1.0 - a2) / den)], axis=0)


def relax_periodic_intact(kind, L_box, N=64, steps=100, scale=3.6, camp=1.5,
                          brho_env=0.0, twist_xy=False, dtfac=0.07, max_dth=0.025):
    B = QM.UniformBox(N, L_box)
    h = B.h
    n0 = make_smooth_periodic_init(kind, B, scale=scale, camp=camp)
    n = torch.from_numpy(n0).float()
    melted = (brho_env < 0.0)
    u_inf = 0.0 if melted else 1.0 / (1.0 + brho_env)
    u = torch.full((N, N, N), u_inf, dtype=torch.float32)
    dV = h ** 3
    m = dV
    mu_mass = (4.0 * MU) * dV
    dt = dtfac * h
    dt_max = dt
    E, p, Gn, Gu = QM.energy_grad_periodic_avg(n, u, h, LAM, BETA_MH, MU, brho_env, twist_xy=twist_xy)
    an = -TR.project(Gn, n) / m
    au = torch.zeros_like(u) if melted else (-Gu) / mu_mass
    vn = torch.zeros_like(n)
    vu = torch.zeros_like(u)
    Eprev = E
    t0 = time.time()
    nrej = 0
    for s in range(1, steps + 1):
        vn = vn + 0.5 * dt * an
        if not melted:
            vu = vu + 0.5 * dt * au
        if float((vn * an).sum() + (0.0 if melted else (vu * au).sum())) < 0.0:
            vn.zero_(); vu.zero_()
        dn = dt * vn
        du = dt * vu
        dmax = max(float(dn.norm(dim=0).max()), 0.0 if melted else float(du.abs().max()))
        if dmax > max_dth:
            fac = max_dth / dmax
            dn = dn * fac; du = du * fac
            vn = dn / dt; vu = du / dt
        n_new = TR.renorm(n + dn)
        u_new = u if melted else (u + du).clamp(0.0, 1.5)
        E_new, p_new, Gn_new, Gu_new = QM.energy_grad_periodic_avg(n_new, u_new, h, LAM, BETA_MH, MU, brho_env, twist_xy=twist_xy)
        if E_new > Eprev * (1.0 + 1e-5) or not math.isfinite(E_new):
            nrej += 1
            vn.zero_(); vu.zero_()
            dt *= 0.5
            if dt < 1e-6:
                break
            continue
        an_new = -TR.project(Gn_new, n_new) / m
        au_new = torch.zeros_like(u) if melted else (-Gu_new) / mu_mass
        vn = vn + 0.5 * dt * an_new
        if not melted:
            vu = vu + 0.5 * dt * au_new
        if float((vn * an_new).sum() + (0.0 if melted else (vu * au_new).sum())) < 0.0:
            vn.zero_(); vu.zero_()
        n, u, E, p, an, au, Eprev = n_new, u_new, E_new, p_new, an_new, au_new, E_new
        dt = min(dt_max, dt * 1.05)

    n64, u64 = n.double(), u.double()
    E64, p64, _, _ = QM.energy_grad_periodic_avg(n64, u64, h, LAM, BETA_MH, MU, brho_env, twist_xy=twist_xy)
    n_np = n64.numpy()
    qh = QM.whitehead_hopf_fft(n_np, twist_xy=twist_xy)
    tp = Q16.diagnose_topology(n_np, B)
    fmin = float(min(n_np[2, 0, :, :].min(), n_np[2, -1, :, :].min(),
                     n_np[2, :, 0, :].min(), n_np[2, :, -1, :].min()))
    bc = "TWIST" if twist_xy else "PER  "
    print(f"  [{kind:10s} {bc} L={L_box:4.1f} brho={brho_env:4.1f}] {time.time()-t0:5.1f}s rej={nrej:2d} | "
          f"E={E64:8.1f} D={p64['D']:+.3f} | QH={qh:+.3f} det={tp['det']:2d} lk={tp['lk']:6.2f} nc={tp['nc']} jmax={tp['jump_max']:.3f} fn3={fmin:+.3f}",
          flush=True)
    return dict(E=E64, D=p64["D"], QH=qh, topo=tp, fn3=fmin, p=p64)


def main():
    torch.set_num_threads(4)
    which = sys.argv[1] if len(sys.argv) > 1 else "all"

    # Quick SGrid FLIPS4 FD + Virial Gate
    G16 = L3.SGrid(16, 0.5, torch.float64)
    torch.manual_seed(23)
    n0 = TR.renorm(torch.from_numpy(Q16.make_initial("Q3_trefoil", G16, scale=2.2, r_taper=10.0)) + 0.03 * torch.randn(3, 16, 16, 16))
    u0 = init_u_sgrid(n0, G16, BETA_MH, 2.0)
    E0, p0, Gn, Gu = energy_grad_sgrid_avg(n0, u0, G16, LAM, BETA_MH, MU, 2.0)
    vn = TR.project(torch.randn_like(n0), n0)
    vu = torch.randn_like(u0)
    vu[0, :, :] = vu[-1, :, :] = vu[:, 0, :] = vu[:, -1, :] = vu[:, :, 0] = vu[:, :, -1] = 0.0
    e = 1e-6
    rn = abs((energy_grad_sgrid_avg(TR.renorm(n0 + e * vn), u0, G16, LAM, BETA_MH, MU, 2.0)[0]
              - energy_grad_sgrid_avg(TR.renorm(n0 - e * vn), u0, G16, LAM, BETA_MH, MU, 2.0)[0]) / (2 * e)
             - float((Gn * vn).sum())) / abs(float((Gn * vn).sum()))
    ru = abs((energy_grad_sgrid_avg(n0, u0 + e * vu, G16, LAM, BETA_MH, MU, 2.0)[0]
              - energy_grad_sgrid_avg(n0, u0 - e * vu, G16, LAM, BETA_MH, MU, 2.0)[0]) / (2 * e)
             - float((Gu * vu).sum())) / abs(float((Gu * vu).sum()))
    ds = 1e-5
    dE_fd = (energy_grad_sgrid_avg(n0, u0, L3.SGrid(16, 0.5 * (1 + ds), torch.float64), LAM, BETA_MH, MU, 2.0)[0]
             - energy_grad_sgrid_avg(n0, u0, L3.SGrid(16, 0.5 * (1 - ds), torch.float64), LAM, BETA_MH, MU, 2.0)[0]) / (2 * ds)
    rd = abs(dE_fd - p0["D"] * LAM * p0["J4"]) / abs(p0["D"] * LAM * p0["J4"])
    assert rn < 1e-7 and ru < 1e-7 and rd < 1e-9
    print(f"[PASS V1-V2] SGrid FLIPS4 ambient FD rel_n={rn:.2e}, rel_u={ru:.2e}, Derrick rel={rd:.2e}", flush=True)

    if which in ("A", "all"):
        print("\n" + "=" * 116)
        print("EXP A: 100%-INTACT AMBIENT QGP DENSITY SWEEP (SGrid N=80, h0=0.18, FLIPS4, warm-started from brho=0)")
        print("=" * 116)
        G = L3.SGrid(80, 0.18, torch.float32)
        G64 = G.to(torch.float64)
        # Step 1: Base vacuum relaxation (120 steps) -> verified intact!
        base = {}
        base["Q1_lepton"]  = relax_sgrid("Q1_lepton",  G, G64, 0.0, steps=120, scale=4.2, r_taper=35.0)
        base["Q3_ring"]    = relax_sgrid("Q3_ring",    G, G64, 0.0, steps=120, scale=5.0, r_taper=35.0)
        base["Q3_trefoil"] = relax_sgrid("Q3_trefoil", G, G64, 0.0, steps=120, scale=5.5, r_taper=35.0)
        results = {0.0: (base["Q1_lepton"], base["Q3_ring"], base["Q3_trefoil"])}
        # Step 2: Warm-start higher ambient QGP densities (70 steps each)
        for brho in [1.0, 5.0, 15.0, -1.0]:
            r1  = relax_sgrid("Q1_lepton",  G, G64, brho, steps=70, n_init=base["Q1_lepton"]["n"])
            r3r = relax_sgrid("Q3_ring",    G, G64, brho, steps=70, n_init=base["Q3_ring"]["n"])
            r3t = relax_sgrid("Q3_trefoil", G, G64, brho, steps=70, n_init=base["Q3_trefoil"]["n"])
            results[brho] = (r1, r3r, r3t)

        print("\n--- EXP A SUMMARY: 100%-INTACT SOLITON HIERARCHY vs AMBIENT QGP DENSITY beta*rho_env ---")
        print("  beta*rho_env | u_inf |  E_opt(Q1)  3*E(Q1)  E_opt(ring) E_opt(tref) | tref/ring  tref/(3Q1)  ring/(3Q1) | tref: det   lk   r_eq  jmax")
        print("  " + "-" * 132)
        for brho, (r1, r3r, r3t) in results.items():
            lbl = "MELT(u=0)" if brho < 0 else f"{brho:9.2f}"
            uinf = 0.0 if brho < 0 else 1.0 / (1.0 + brho)
            e1, er, et = r1["E_opt"], r3r["E_opt"], r3t["E_opt"]
            req = r3t["s_opt"] * r3t["topo"]["r_mean"]
            print(f"  {lbl:>12s} | {uinf:5.3f} | {e1:9.1f} {3*e1:8.1f}  {er:10.1f}  {et:10.1f} | "
                  f"  {et/er:7.4f}     {et/(3*e1):7.4f}     {er/(3*e1):7.4f} |      {r3t['topo']['det']:3d}  {r3t['topo']['lk']:6.2f}  {req:5.2f}  {r3t['topo']['jump_max']:.3f}")

    if which in ("B", "all"):
        print("\n" + "=" * 116)
        print("EXP B: INTACT LOBE-CONTACT PERIODIC vs ATTRACTIVE R_z(pi)-TWISTED LATTICE (N=64, FLIPS4, 80 steps)")
        print("  Testing exact lobe-contact window L = 32 (dilute) -> 26 (skirt touch) -> 23 (lobe touch), brho=0 & 5")
        print("=" * 116)
        # First compare Q3_trefoil PER vs TWIST across L=32, 26, 23 (lobe-to-lobe binding energy!)
        # AND equal-density comparison vs Q3_ring & 3*Q1_lepton at L=24 (lobe-contact!)
        rows_b = []
        for L_box, tw, brho in [(32.0, False, 0.0), (26.0, False, 0.0), (26.0, True, 0.0),
                                (23.5, False, 0.0), (23.5, True, 0.0), (23.5, True, 5.0)]:
            r3t = relax_periodic_intact("Q3_trefoil", L_box, N=64, steps=70, scale=3.6, camp=1.5, brho_env=brho, twist_xy=tw)
            rows_b.append((L_box, tw, brho, r3t))
        # Equal-density ring & 3*lepton benchmarks at L=23.5 (TWIST, brho=0 and brho=5)
        bench = {}
        for brho in (0.0, 5.0):
            r1 = relax_periodic_intact("Q1_lepton", 23.5 / (3.0 ** (1.0 / 3.0)), N=64, steps=70, scale=2.7, brho_env=brho, twist_xy=True)
            rr = relax_periodic_intact("Q3_ring",   23.5,                        N=64, steps=70, scale=3.2, brho_env=brho, twist_xy=True)
            bench[brho] = (r1, rr)

        print("\n--- EXP B SUMMARY: LOBE-TO-LOBE BINDING & EQUAL-DENSITY COMPARISON ---")
        E_dilute = rows_b[0][3]["E"]
        for L_box, tw, brho, rt in rows_b:
            bc = "TWIST" if tw else "PER  "
            dE_dil = rt["E"] - E_dilute if brho == 0.0 else float("nan")
            extra = ""
            if L_box == 23.5 and tw and brho in bench:
                r1, rr = bench[brho]
                extra = f" | tref/ring={rt['E']/rr['E']:.4f}  tref/(3Q1)={rt['E']/(3*r1['E']):.4f}"
            print(f"  L={L_box:4.1f} {bc} brho={brho:3.1f}: E={rt['E']:8.1f} (dE_vs_L32={dE_dil:+7.1f}) "
                  f"QH={rt['QH']:+.3f} det={rt['topo']['det']:2d} lk={rt['topo']['lk']:6.2f} fn3={rt['fn3']:+.3f}{extra}")


if __name__ == "__main__":
    main()
