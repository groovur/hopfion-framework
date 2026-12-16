#!/usr/bin/env python3.11
"""two_tube_axi_s2.py -- Exact SO(2)-equivariant 2D solver for axisymmetric Hopfions.

Field ansatz (exact for SO(2)-equivariant fields, no phase restriction Phi = chi + varphi,
no core pin at R0, no f in [0, pi] penalty):

    n(r, z, varphi) = R_3(m_a * varphi) m(r, z),    |m(r, z)| = 1,

with z-reflection symmetry m_1(r, -z) = m_1(r, z), m_2(r, -z) = -m_2(r, z), m_3(r, -z) = m_3(r, z).
Boundary conditions on the compactified quadrant r, z >= 0:
    - r = 0, r = r_max, z = z_max: m = (0, 0, +1) (vacuum)
    - z = 0: m_2 = 0; (m_1, m_3) free on the circle (core radius R_core moves freely)

Every scalar density is strictly independent of varphi (exact analytical azimuthal integral):
    w     = 1 - m_3^2 = m_1^2 + m_2^2 = 4 f_in f_out   (two-tube overlap weight, f_in = (1-m_3)/2)
    g^2   = |m_r|^2 + |m_z|^2 + (m_a / r)^2 (m_1^2 + m_2^2)
    F_rz  = m . (m_r x m_z),   F_{r,phi} = (m_a / r) d_r m_3,   F_{z,phi} = (m_a / r) d_z m_3
    F^2   = F_rz^2 + F_{r,phi}^2 + F_{z,phi}^2

Energy functional:
    E = c_2a * J_2a + mu * J_2iso_fb + lam * J_4
    J_2a      = int w^2 g^2 dV
    J_2iso_fb = int g^2 / (1 + beta g^2) dV
    J_4       = int w^{p4} F^2 dV      (p4 = 0: standard unweighted FN; p4 = 1: Paper I weighted)

With c_2a = 0, mu = 1, beta = 0, lam = 1, p4 = 0 this reduces to standard Faddeev-Niemi
(Battye-Sutcliffe benchmark: E_FN / (32 pi^2 sqrt(2)) = 1.215 for Q=1, ~1.95 for A_{2,1}).
"""
import argparse
import json
import math
import os
import sys
import time

import numpy as np
import torch

torch.set_default_dtype(torch.float64)

PHI = (1.0 + 5.0 ** 0.5) / 2.0
MU_DEF = 3.0 - PHI
LAM_DEF = PHI ** 6
BS_NORM = 32.0 * math.pi ** 2 * math.sqrt(2.0)


class AxiGrid:
    """Compactified stretched grid on r, z >= 0: r_i = a * xi_i / (1 - xi_i), xi_i = i / N."""

    def __init__(self, N=128, a=4.0):
        self.N = N
        self.a = float(a)
        xi = torch.arange(N, dtype=torch.float64) / N
        self.r = self.a * xi / (1.0 - xi)
        self.z = self.r.clone()
        self.hr = self.r[1:] - self.r[:-1]
        self.hz = self.z[1:] - self.z[:-1]

        # Precompute P1 triangle geometry (4 triangles = average of both diagonal cell splits)
        hr, hz = torch.meshgrid(self.hr, self.hz, indexing='ij')
        r0, z0 = torch.meshgrid(self.r[:-1], self.z[:-1], indexing='ij')
        area = 0.5 * hr * hz
        # Mirror-doubled (z >= 0 -> full R^3) and averaged over the 2 diagonal splits: 2 * 0.5 = 1
        self.tris = []
        tri_defs = [
            ((0, 1, 3), 0, 1, 1, 3, (2.0 / 3.0, 1.0 / 3.0)),  # a, b, e: dr = b-a, dz = e-b
            ((0, 3, 2), 2, 3, 0, 2, (1.0 / 3.0, 2.0 / 3.0)),  # a, e, c: dr = e-c, dz = c-a
            ((0, 1, 2), 0, 1, 0, 2, (1.0 / 3.0, 1.0 / 3.0)),  # a, b, c: dr = b-a, dz = c-a
            ((1, 3, 2), 2, 3, 1, 3, (2.0 / 3.0, 2.0 / 3.0)),  # b, e, c: dr = e-c, dz = e-b
        ]
        for idx, r_lo, r_hi, z_lo, z_hi, (or_, oz_) in tri_defs:
            rc = r0 + or_ * hr
            zc = z0 + oz_ * hz
            vol = 2.0 * math.pi * rc * area  # already includes 2 (mirror) * 0.5 (2-split avg)
            self.tris.append((idx, r_lo, r_hi, z_lo, z_hi, rc, zc, hr, hz, area, vol))

        # Free masks: (3, N, N)
        fixed = torch.zeros(3, N, N, dtype=torch.bool)
        fixed[:, 0, :] = True    # r = 0 axis -> (0, 0, 1)
        fixed[:, -1, :] = True   # r = r_max -> (0, 0, 1)
        fixed[:, :, -1] = True   # z = z_max -> (0, 0, 1)
        fixed[1, :, 0] = True    # z = 0 mirror plane -> m_2 = 0
        self.fixed = fixed
        self.free = ~fixed

        # Precompute P1 diagonal stiffness per node for conditioning on the stretched grid
        stiff = torch.zeros(N, N, dtype=torch.float64)
        sl = [
            (slice(0, -1), slice(0, -1)),
            (slice(1, None), slice(0, -1)),
            (slice(0, -1), slice(1, None)),
            (slice(1, None), slice(1, None)),
        ]
        for idx, r_lo, r_hi, z_lo, z_hi, rc, zc, hr, hz, area, vol in self.tris:
            # Diagonal contribution to int (|grad u|^2 + u^2 / r^2) dV from this triangle
            kr = vol / (hr * hr)
            kz = vol / (hz * hz)
            ka = vol / (9.0 * rc * rc)
            stiff[sl[r_lo]] += kr
            stiff[sl[r_hi]] += kr
            stiff[sl[z_lo]] += kz
            stiff[sl[z_hi]] += kz
            for k in idx:
                stiff[sl[k]] += ka
        self.node_stiff = stiff.clamp(min=1e-12)


def hopf_map_init(grid, R0=2.0, width=1.5, m_a=1, profile='hopf'):
    """Initial smooth unit-vector field m(r, z) with Q_FN = m_a."""
    R, Z = torch.meshgrid(grid.r, grid.z, indexing='ij')
    if profile == 'hopf':
        # Exact stereographic Hopf map of scale R0:
        # z1 = 2 R0 (x + i y) / (R0^2 + r^2 + z^2), z2 = (2 R0 z + i (r^2 + z^2 - R0^2)) / (R0^2 + r^2 + z^2)
        # Setting varphi = 0 gives m = (sin f cos chi_h, sin f sin chi_h, cos f)
        r2 = R * R + Z * Z
        den = r2 + R0 * R0
        # For exact stereographic map: core circle at r = R0, z = 0 has m_3 = -1; axis r = 0 has m_3 = +1.
        # n = z^dag sigma z with u = (r^2+z^2 - R0^2) + 2 i R0 z, v = 2 R0 r:
        # |u|^2 + |v|^2 = (r^2+z^2+R0^2)^2; m_3 = (|u|^2 - |v|^2)/den^2 -> -1 at (R0,0), +1 at r=0 & inf!
        u_re = r2 - R0 * R0
        u_im = 2.0 * R0 * Z
        v_re = 2.0 * R0 * R
        den2 = den * den
        m1 = 2.0 * u_re * v_re / den2
        m2 = 2.0 * u_im * v_re / den2
        m3 = (u_re * u_re + u_im * u_im - v_re * v_re) / den2
    else:
        # Toroidal arctan profile around (R0, 0)
        d = torch.sqrt((R - R0) ** 2 + Z ** 2 + 1e-24)
        f = 2.0 * torch.atan(width / d)
        chi = torch.atan2(Z, R - R0)
        m1 = torch.sin(f) * torch.cos(chi)
        m2 = torch.sin(f) * torch.sin(chi)
        m3 = torch.cos(f)
    m = torch.stack([m1, m2, m3], dim=0)
    return enforce_bc(grid, m)


def enforce_bc(grid, m):
    """Apply Dirichlet BCs and unit-normalize every node."""
    m = m.clone()
    m[0, 0, :] = 0.0; m[1, 0, :] = 0.0; m[2, 0, :] = 1.0
    m[0, -1, :] = 0.0; m[1, -1, :] = 0.0; m[2, -1, :] = 1.0
    m[0, :, -1] = 0.0; m[1, :, -1] = 0.0; m[2, :, -1] = 1.0
    m[1, :, 0] = 0.0
    norm = torch.sqrt((m * m).sum(dim=0, keepdim=True).clamp(min=1e-30))
    return m / norm


def evaluate(grid, m, m_a=1, c_2a=1.0, mu=MU_DEF, lam=LAM_DEF, beta=0.0, p4=0,
             return_maps=False):
    """Compute energy, integrals, Derrick residual, exact 2D Hopf charge, and optional density maps."""
    # Corners of each cell: shape (3, N-1, N-1)
    cor = (m[:, :-1, :-1], m[:, 1:, :-1], m[:, :-1, 1:], m[:, 1:, 1:])

    J2a = torch.zeros((), dtype=torch.float64)
    J2iso = torch.zeros((), dtype=torch.float64)
    J2iso_fb = torch.zeros((), dtype=torch.float64)
    Jvir = torch.zeros((), dtype=torch.float64)
    J4 = torch.zeros((), dtype=torch.float64)
    Q_int = torch.zeros((), dtype=torch.float64)

    maps = [] if return_maps else None

    for idx, r_lo, r_hi, z_lo, z_hi, rc, zc, hr, hz, area, vol in grid.tris:
        mbar = (cor[idx[0]] + cor[idx[1]] + cor[idx[2]]) / 3.0
        mnorm = torch.sqrt((mbar * mbar).sum(dim=0, keepdim=True).clamp(min=1e-30))
        mh = mbar / mnorm

        mr = (cor[r_hi] - cor[r_lo]) / hr
        mz = (cor[z_hi] - cor[z_lo]) / hz

        # Project triangle derivatives onto tangent plane of mh (exact to O(h^2), removes norm drift)
        mr_t = mr - (mh * mr).sum(dim=0, keepdim=True) * mh
        mz_t = mz - (mh * mz).sum(dim=0, keepdim=True) * mh

        w = (mh[0] * mh[0] + mh[1] * mh[1]).clamp(min=0.0, max=1.0)  # = 1 - m3^2 = 4 f_in f_out
        inv_r = 1.0 / rc
        g2 = (mr_t * mr_t).sum(dim=0) + (mz_t * mz_t).sum(dim=0) + (m_a * inv_r) ** 2 * w

        # Hopf curvature F_{rz}, F_{r,phi}, F_{z,phi}
        Frz = (mh * torch.linalg.cross(mr_t, mz_t, dim=0)).sum(dim=0)
        Frp = (m_a * inv_r) * mr_t[2]
        Fzp = (m_a * inv_r) * mz_t[2]
        F2 = Frz * Frz + Frp * Frp + Fzp * Fzp

        den = 1.0 + beta * g2
        e_2a = w * w * g2
        e_fb = g2 / den
        e_vir = g2 * (1.0 + 3.0 * beta * g2) / (den * den)
        e_4 = (w * F2) if p4 == 1 else ((w ** p4) * F2 if p4 != 0 else F2)

        J2a = J2a + (e_2a * vol).sum()
        J2iso = J2iso + (g2 * vol).sum()
        J2iso_fb = J2iso_fb + (e_fb * vol).sum()
        Jvir = Jvir + (e_vir * vol).sum()
        J4 = J4 + (e_4 * vol).sum()

        # Degree of m: (1/(2 pi)) int_{z>=0} m.(m_r x m_z) dr dz, averaged across the 2 diagonal splits
        Q_int = Q_int + (Frz * area * 0.5).sum()

        if return_maps:
            e_tot = c_2a * e_2a + mu * e_fb + lam * e_4
            maps.append((rc, zc, vol, mh, w, g2, F2, e_2a, e_fb, e_4, e_tot))

    E = c_2a * J2a + mu * J2iso_fb + lam * J4
    Q_FN = -m_a * Q_int / (2.0 * math.pi)
    D = (c_2a * J2a + mu * Jvir - lam * J4) / (lam * J4 + 1e-30)
    V = J2iso_fb / (J2a + 1e-30)

    out = dict(E=E, J2a=J2a, J2iso=J2iso, J2iso_fb=J2iso_fb, Jvir=Jvir, J4=J4,
               Q=Q_FN, D=D, V=V)
    if return_maps:
        out['maps'] = maps
    return out


def unpack_field(grid, u_free, base_m):
    """Map unconstrained free-DOF vector to unit-normalized field m(r, z)."""
    u = base_m.clone()
    u[grid.free] = u_free
    norm = torch.sqrt((u * u).sum(dim=0, keepdim=True).clamp(min=1e-30))
    return u / norm


def relax(grid, m_init, m_a=1, c_2a=1.0, mu=MU_DEF, lam=LAM_DEF, beta=0.0, p4=0,
          max_iter=1500, tol_g=1e-7, norm_pen=1.0, verbose=True):
    """Minimize E over m(r, z) in S^2 using stiffness-preconditioned L-BFGS."""
    base_m = enforce_bc(grid, m_init.detach())
    K3 = grid.node_stiff.unsqueeze(0).expand(3, -1, -1)
    scale = torch.sqrt(K3[grid.free])
    y_vec = (base_m[grid.free] * scale).clone().detach().requires_grad_(True)
    t0 = time.time()

    opt = torch.optim.LBFGS(
        [y_vec], lr=1.0, max_iter=25, history_size=50,
        tolerance_grad=0.0, tolerance_change=0.0, line_search_fn='strong_wolfe'
    )

    def build_u():
        u_full = base_m.clone()
        u_full[grid.free] = y_vec / scale
        return u_full

    def closure():
        opt.zero_grad()
        u_full = build_u()
        r2 = (u_full * u_full).sum(dim=0)
        m = u_full / torch.sqrt(r2.clamp(min=1e-30)).unsqueeze(0)
        res = evaluate(grid, m, m_a=m_a, c_2a=c_2a, mu=mu, lam=lam, beta=beta, p4=p4)
        # Soft radial gauge fixing scaled by node stiffness -> O(1) radial Hessian everywhere
        pen = norm_pen * ((r2 - 1.0) ** 2 * grid.node_stiff).sum()
        loss = res['E'] + pen
        loss.backward()
        return loss

    done = 0
    gn = float('inf')
    step_idx = 0
    while done < max_iter:
        opt.step(closure)
        done = opt.state[opt._params[0]]['n_iter']
        step_idx += 1

        with torch.no_grad():
            u_cur = build_u()
            m_cur = u_cur / torch.sqrt((u_cur * u_cur).sum(dim=0, keepdim=True).clamp(min=1e-30))

        # True stiffness-scaled tangent gradient norm on S^2 (no gauge penalty)
        m_eval = m_cur.detach().requires_grad_(True)
        res = evaluate(grid, m_eval, m_a=m_a, c_2a=c_2a, mu=mu, lam=lam, beta=beta, p4=p4)
        g_m, = torch.autograd.grad(res['E'], m_eval)
        g_t = g_m - (g_m * m_eval.detach()).sum(dim=0, keepdim=True) * m_eval.detach()
        gn = float(torch.sqrt(((g_t[grid.free] / scale) ** 2).sum()).detach())
        E_val = float(res['E'].detach())

        if verbose and (step_idx <= 3 or step_idx % 4 == 0 or gn < tol_g or done >= max_iter):
            print(
                f"  iter={done:4d}  E={E_val:10.4f}  D={float(res['D'].detach()):+.2e}  "
                f"V={float(res['V'].detach()):.5f}  Q={float(res['Q'].detach()):+.5f}  "
                f"|g_T|_K={gn:.2e}  [{time.time()-t0:.1f}s]",
                flush=True,
            )
        if gn < tol_g and abs(float(res['D'].detach())) < 1e-4:
            break
        # Periodically re-center radial gauge if |u| drifted
        if step_idx % 20 == 0:
            with torch.no_grad():
                r_dev = float((torch.sqrt((u_cur * u_cur).sum(dim=0)) - 1.0).abs().max())
                if r_dev > 0.25:
                    y_vec.copy_(m_cur[grid.free] * scale)

    return m_cur.detach(), gn


def diagnose(grid, m, m_a=1, c_2a=1.0, mu=MU_DEF, lam=LAM_DEF, beta=0.0, p4=0):
    """Separate vortex (two-tube) diagnostics from energy-field ('smoke ring') diagnostics."""
    with torch.no_grad():
        res = evaluate(grid, m, m_a=m_a, c_2a=c_2a, mu=mu, lam=lam, beta=beta, p4=p4, return_maps=True)

    maps = res['maps']
    E_tot = float(res['E'])

    # 1. Vortex / two-tube geometry on z = 0 line
    r_np = grid.r.numpy()
    m3_z0 = m[2, :, 0].numpy()
    i_core = int(np.argmin(m3_z0))
    # Quadratic refinement for R_core around i_core
    if 0 < i_core < len(r_np) - 1:
        x0, x1, x2 = r_np[i_core - 1], r_np[i_core], r_np[i_core + 1]
        y0, y1, y2 = m3_z0[i_core - 1], m3_z0[i_core], m3_z0[i_core + 1]
        denom = (x0 - x1) * (x0 - x2) * (x1 - x2)
        A = (x2 * (y1 - y0) + x1 * (y0 - y2) + x0 * (y2 - y1)) / denom
        B = (x2**2 * (y0 - y1) + x1**2 * (y2 - y0) + x0**2 * (y1 - y2)) / denom
        R_core = float(-B / (2 * A)) if A > 0 else float(x1)
    else:
        R_core = float(r_np[i_core])
    min_m3 = float(m3_z0[i_core])

    # Crossings of m_3 = 0 (inner/outer tube interface torus) on z = 0
    crossings = []
    for i in range(len(r_np) - 1):
        if m3_z0[i] * m3_z0[i + 1] <= 0 and (m3_z0[i] != m3_z0[i + 1]):
            t = -m3_z0[i] / (m3_z0[i + 1] - m3_z0[i])
            crossings.append(float(r_np[i] + t * (r_np[i + 1] - r_np[i])))
    r_in = crossings[0] if len(crossings) >= 2 else None
    r_out = crossings[-1] if len(crossings) >= 2 else None

    # Max z of the m_3 < 0 inner tube
    R2, Z2 = torch.meshgrid(grid.r, grid.z, indexing='ij')
    inner_mask = (m[2] < 0)
    z_max_in = float(Z2[inner_mask].max()) if inner_mask.any() else 0.0

    # Max neighbour jump on the grid (resolution / smoothness monitor)
    jr = torch.sqrt(((m[:, 1:, :] - m[:, :-1, :]) ** 2).sum(dim=0)).max()
    jz = torch.sqrt(((m[:, :, 1:] - m[:, :, :-1]) ** 2).sum(dim=0)).max()
    jump_max = float(max(jr, jz))

    # 2. Energy-field ('smoke ring') diagnostics across all triangles
    R_E = 0.0
    Z2_E = 0.0
    R2_E = 0.0
    E_inner_hard = 0.0      # energy where m_3 < 0
    E_inner_soft = 0.0      # energy weighted by f_in = (1 - m_3)/2
    V_inner = 0.0
    max_g2 = 0.0
    max_bg2 = 0.0
    vol_sat = 0.0
    peaks = {}
    for key in ('e_tot', 'e_2a', 'e_fb', 'e_4'):
        peaks[key] = (-1.0, 0.0, 0.0, 0.0)  # val, r, z, m3

    for rc, zc, vol, mh, w, g2, F2, e_2a, e_fb, e_4, e_t in maps:
        ev = e_t * vol
        R_E += float((rc * ev).sum())
        R2_E += float((rc * rc * ev).sum())
        Z2_E += float((zc * zc * ev).sum())
        f_in = 0.5 * (1.0 - mh[2])
        E_inner_hard += float(ev[mh[2] < 0].sum())
        E_inner_soft += float((f_in * ev).sum())
        V_inner += float(vol[mh[2] < 0].sum())
        g2m = float(g2.max())
        if g2m > max_g2:
            max_g2 = g2m
        if beta > 0:
            bg2 = beta * g2
            bgm = float(bg2.max())
            if bgm > max_bg2:
                max_bg2 = bgm
            vol_sat += float(vol[bg2 > 10.0].sum())
        for key, arr in (('e_tot', e_t), ('e_2a', e_2a), ('e_fb', e_fb), ('e_4', e_4)):
            idx_max = int(arr.argmax())
            val = float(arr.reshape(-1)[idx_max])
            if val > peaks[key][0]:
                peaks[key] = (
                    val,
                    float(rc.reshape(-1)[idx_max]),
                    float(zc.reshape(-1)[idx_max]),
                    float(mh[2].reshape(-1)[idx_max]),
                )

    R_E /= E_tot
    sig_r = math.sqrt(max(0.0, R2_E / E_tot - R_E * R_E))
    sig_z = math.sqrt(max(0.0, Z2_E / E_tot))

    J2a = float(res['J2a'])
    J2iso = float(res['J2iso'])
    J2fb = float(res['J2iso_fb'])
    J4 = float(res['J4'])

    info = dict(
        N=grid.N, a=grid.a, m_a=m_a, c_2a=c_2a, mu=mu, lam=lam, beta=beta, p4=p4,
        E=E_tot, E_BS=E_tot / BS_NORM,
        J2a=J2a, J2iso=J2iso, J2iso_fb=J2fb, Jvir=float(res['Jvir']), J4=J4,
        V=float(res['V']), J4_over_J2a=J4 / (J2a + 1e-30),
        D=float(res['D']), Q=float(res['Q']),
        # Vortex (two-tube) diagnostics
        R_core=R_core, min_m3=min_m3, r_in=r_in, r_out=r_out,
        tube_prod=(r_in * r_out / R_core**2) if (r_in and r_out and R_core > 0) else None,
        tube_ratio=(r_out / r_in) if (r_in and r_out and r_in > 0) else None,
        tube_a_over_R=((r_out - r_in) / (r_out + r_in)) if (r_in and r_out) else None,
        z_max_in=z_max_in, V_inner=V_inner,
        # Smoke-ring (energy field) diagnostics
        R_E=R_E, sig_r=sig_r, sig_z=sig_z,
        E_in_hard_frac=E_inner_hard / E_tot,
        E_in_soft_frac=E_inner_soft / E_tot,
        peaks={k: dict(val=v[0], r=v[1], z=v[2], m3=v[3]) for k, v in peaks.items()},
        # Smoothness / core-stiffness monitors
        jump_max=jump_max, max_g2=max_g2, max_beta_g2=max_bg2, vol_sat_gt10=vol_sat,
    )
    return info


def prolong(grid_c, m_c, grid_f):
    """Interpolate a converged coarse-grid field onto a finer AxiGrid (same compactification a) and renormalize."""
    from scipy.interpolate import RegularGridInterpolator
    rc, zc = grid_c.r.numpy(), grid_c.z.numpy()
    rf, zf = grid_f.r.numpy(), grid_f.z.numpy()
    R, Z = np.meshgrid(rf, zf, indexing='ij')
    pts = np.stack([np.clip(R.ravel(), rc[0], rc[-1]), np.clip(Z.ravel(), zc[0], zc[-1])], axis=1)
    mc_np = m_c.detach().numpy()
    mf = np.stack([
        RegularGridInterpolator((rc, zc), mc_np[k], bounds_error=False, fill_value=None)(pts).reshape(R.shape)
        for k in range(3)
    ], axis=0)
    return enforce_bc(grid_f, torch.from_numpy(mf))


def relax_multigrid(N_list, a, m_init_fn, m_a=1, c_2a=1.0, mu=MU_DEF, lam=LAM_DEF, beta=0.0, p4=0,
                    max_iter=2500, tol_g=1e-5, verbose=True):
    """Coarse-to-fine L-BFGS relaxation across a list of grid sizes (e.g. [64, 128] or [64, 128, 256])."""
    G_prev, m_prev = None, None
    for idx, N in enumerate(N_list):
        G = AxiGrid(N=N, a=a)
        m0 = m_init_fn(G) if G_prev is None else prolong(G_prev, m_prev, G)
        if verbose:
            print(f" [Level N={N}, a={a}]", flush=True)
        # Tighter tolerance on final level
        tg = tol_g if idx == len(N_list) - 1 else max(tol_g * 5.0, 1e-4)
        mi = max_iter if idx == len(N_list) - 1 else min(max_iter, 1500)
        m_prev, gn = relax(G, m0, m_a=m_a, c_2a=c_2a, mu=mu, lam=lam, beta=beta, p4=p4,
                           max_iter=mi, tol_g=tg, verbose=verbose)
        G_prev = G
    return G_prev, m_prev, gn


def run_gates(N=128):
    """Independent verification gates:
    G1: Exact stereographic Hopf map (Q=1): J2iso = 32 pi^2, J4 = 32 pi^2 (sum_{i<j} F_ij^2), Q = +1.
    G2: Autograd vs central finite difference on a perturbed field (both p4=0 and p4=1, beta>0).
    G3: Battye-Sutcliffe standard FN minimum for Q=1 (m_a=1: E/BS ~ 1.215-1.22) and A_{2,1} (m_a=2: E/BS ~ 1.95-1.97).
    """
    print("=" * 72)
    print(f"GATES for two_tube_axi_s2.py (N={N})")
    print("=" * 72)
    G = AxiGrid(N=N, a=3.0)

    # G1: Exact stereographic Hopf map (for F^2 = sum_{i<j} F_ij^2 = (1/2) sum_{i,j} F_ij^2: J2 = J4 = 32 pi^2)
    m_hopf = hopf_map_init(G, R0=1.0, m_a=1, profile='hopf')
    r1 = evaluate(G, m_hopf, m_a=1, c_2a=0.0, mu=1.0, lam=1.0, beta=0.0, p4=0)
    j2_ex = 32.0 * math.pi ** 2
    j4_ex = 32.0 * math.pi ** 2
    print(f"G1 Hopf map (exact: J2={j2_ex:.4f}, J4={j4_ex:.4f}, Q=1):")
    print(f"   J2 = {float(r1['J2iso']):.4f} ({float(r1['J2iso'])/j2_ex - 1:+.4%})  "
          f"J4 = {float(r1['J4']):.4f} ({float(r1['J4'])/j4_ex - 1:+.4%})  "
          f"Q = {float(r1['Q']):+.6f}")

    # G2: Finite-difference gradient check on perturbed field (p4=0 and p4=1, beta=0.5)
    Gs = AxiGrid(N=32, a=3.0)
    torch.manual_seed(7)
    m0 = hopf_map_init(Gs, R0=2.5, m_a=1, profile='hopf')
    noise = 0.1 * torch.randn_like(m0)
    m0 = enforce_bc(Gs, m0 + noise)
    v = torch.randn_like(m0)
    v = v - (v * m0).sum(dim=0, keepdim=True) * m0
    v = torch.where(Gs.free, v, torch.zeros_like(v))
    for p4 in (0, 1):
        m_var = m0.clone().requires_grad_(True)
        E0 = evaluate(Gs, m_var, m_a=1, c_2a=1.0, mu=MU_DEF, lam=LAM_DEF, beta=0.5, p4=p4)['E']
        g, = torch.autograd.grad(E0, m_var)
        an = float((g * v).sum())
        eps = 1e-6
        mp = enforce_bc(Gs, m0 + eps * v)
        mm = enforce_bc(Gs, m0 - eps * v)
        Ep = float(evaluate(Gs, mp, m_a=1, c_2a=1.0, mu=MU_DEF, lam=LAM_DEF, beta=0.5, p4=p4)['E'])
        Em = float(evaluate(Gs, mm, m_a=1, c_2a=1.0, mu=MU_DEF, lam=LAM_DEF, beta=0.5, p4=p4)['E'])
        fd = (Ep - Em) / (2.0 * eps)
        rel = abs(fd - an) / max(abs(an), 1e-30)
        print(f"G2 FD grad check (p4={p4}, beta=0.5): an={an:.8e}  fd={fd:.8e}  rel={rel:.2e}")

    # G3: Battye-Sutcliffe standard FN benchmarks (Q=1 and A_{2,1}) via coarse-to-fine [64, N]
    levels = [64, N] if N > 64 else [N]
    for m_a, target in ((1, 1.215), (2, 1.95)):
        print(f"\nG3 Battye-Sutcliffe standard FN (m_a={m_a}, target E/BS ~ {target}):")
        G_opt, m_opt, gn = relax_multigrid(
            levels, a=3.0,
            m_init_fn=lambda g, ma=m_a: hopf_map_init(g, R0=1.2 if ma == 1 else 1.5, m_a=ma, profile='hopf'),
            m_a=m_a, c_2a=0.0, mu=1.0, lam=1.0, beta=0.0, p4=0,
            max_iter=2000, tol_g=1e-5,
        )
        info = diagnose(G_opt, m_opt, m_a=m_a, c_2a=0.0, mu=1.0, lam=1.0, beta=0.0, p4=0)
        print(f"   => E/BS = {info['E_BS']:.5f} (target ~{target}), D={info['D']:+.2e}, "
              f"Q={info['Q']:+.5f}, R_core={info['R_core']:.4f}, |g_T|_K={gn:.2e}")


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('cmd', choices=['gate', 'solve', 'scan'], default='gate', nargs='?')
    ap.add_argument('--N', type=int, default=128)
    ap.add_argument('--a', type=float, default=4.0)
    ap.add_argument('--ma', type=int, default=1)
    ap.add_argument('--p4', type=int, default=0, help='0=unweighted F^2, 1=weighted w*F^2')
    ap.add_argument('--mu', type=float, default=MU_DEF)
    ap.add_argument('--lam', type=float, default=LAM_DEF)
    ap.add_argument('--beta', type=float, default=0.43)
    ap.add_argument('--R0', type=float, default=3.0)
    ap.add_argument('--max-iter', type=int, default=800)
    ap.add_argument('--betas', type=str, default='0.0,0.2,0.4,0.43,0.6,0.8,1.0')
    ap.add_argument('--out', type=str, default=None)
    args = ap.parse_args()

    if args.cmd == 'gate':
        run_gates(args.N)
    elif args.cmd == 'solve':
        levels = [64, args.N] if args.N >= 128 else [args.N]
        if args.N >= 256:
            levels = [64, 128, args.N]
        G, m, gn = relax_multigrid(
            levels, a=args.a,
            m_init_fn=lambda g: hopf_map_init(g, R0=args.R0, m_a=args.ma, profile='hopf'),
            m_a=args.ma, c_2a=1.0, mu=args.mu, lam=args.lam, beta=args.beta, p4=args.p4,
            max_iter=args.max_iter, tol_g=1e-5,
        )
        info = diagnose(G, m, m_a=args.ma, c_2a=1.0, mu=args.mu, lam=args.lam, beta=args.beta, p4=args.p4)
        info['grad_T'] = gn
        print(json.dumps(info, indent=2))
        if args.out:
            np.savez(args.out, m=m.numpy(), r=G.r.numpy(), z=G.z.numpy(), info=json.dumps(info))
    elif args.cmd == 'scan':
        betas = [float(x) for x in args.betas.split(',')]
        levels = [64, args.N] if args.N >= 128 else [args.N]
        if args.N >= 256:
            levels = [64, 128, args.N]
        G = AxiGrid(N=args.N, a=args.a)
        m = None
        rows = []
        for idx_b, b in enumerate(betas):
            print(f"\n--- p4={args.p4} ma={args.ma} beta={b:.5f} lam={args.lam:.4f} mu={args.mu:.5f} ---", flush=True)
            if idx_b == 0:
                G, m, gn = relax_multigrid(
                    levels, a=args.a,
                    m_init_fn=lambda g: hopf_map_init(g, R0=args.R0, m_a=args.ma, profile='hopf'),
                    m_a=args.ma, c_2a=1.0, mu=args.mu, lam=args.lam, beta=b, p4=args.p4,
                    max_iter=args.max_iter, tol_g=1e-5,
                )
            else:
                m, gn = relax(G, m, m_a=args.ma, c_2a=1.0, mu=args.mu, lam=args.lam, beta=b, p4=args.p4,
                              max_iter=args.max_iter, tol_g=1e-5)
            info = diagnose(G, m, m_a=args.ma, c_2a=1.0, mu=args.mu, lam=args.lam, beta=b, p4=args.p4)
            info['grad_T'] = gn
            rows.append(info)
            print(f"  SUMMARY: E={info['E']:.3f} V={info['V']:.5f} J4/J2a={info['J4_over_J2a']:.5f} "
                  f"D={info['D']:+.2e} Q={info['Q']:+.5f} R_core={info['R_core']:.3f} R_E={info['R_E']:.3f} "
                  f"max_bg2={info['max_beta_g2']:.2f} jump={info['jump_max']:.3f}", flush=True)
        if args.out:
            with open(args.out, 'w') as fh:
                json.dump(rows, fh, indent=2)


if __name__ == '__main__':
    main()
