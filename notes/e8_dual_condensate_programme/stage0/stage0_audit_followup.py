#!/usr/bin/env python3.11
"""stage0_audit_followup.py -- Targeted audit follow-up checks for Stage 0:
  1. Sub-grid parabolic-interpolated R_core and energy-weighted R_E across alpha_B at N=64
     (verifying whether the quoted R_core shifts were grid-step quantization artifacts).
  2. Exact analytical zero-mode overlaps for BOTH x-translation AND x-tilt in m1_I
     (and z-translation & R_3 in m0_odd) at N=48 and N=64 for alpha_B = phi^12 and 64.
  3. Complete m = 2..5 eigenvalues at N=64 for alpha_B = 64.

Outputs: notes/e8_dual_condensate_programme/stage0/data/stage0_audit_followup/followup_summary.json
"""

from __future__ import annotations

import json
import math
import os
import sys
import time
from pathlib import Path

import numpy as np
import torch

SCRIPT_DIR = Path(__file__).resolve().parent
DATA_DIR = SCRIPT_DIR / "data" / "stage0_audit_followup"
DATA_DIR.mkdir(parents=True, exist_ok=True)
OUT_JSON = DATA_DIR / "followup_summary.json"

sys.path.insert(0, str(SCRIPT_DIR))
from axi_c2_4field_solver import (  # noqa: E402
    PHI, load_or_init, init_u_from_m, relax_c2, relax_4field, evaluate_4field,
)
from axi_c2_4field_stability import (  # noqa: E402
    build_tangent_frame, assemble_hessian_4f, solve_lowest_4f,
)


def subgrid_R_core(grid, m):
    """Parabolic 3-point sub-grid minimum of m_3(r, z=0) + exact grid argmin."""
    r_np = grid.r.numpy()
    m3_z0 = m[2, :, 0].numpy()
    idx = int(np.argmin(m3_z0))
    r_grid = float(r_np[idx])
    if 0 < idx < len(r_np) - 1:
        x0, x1, x2 = float(r_np[idx - 1]), float(r_np[idx]), float(r_np[idx + 1])
        y0, y1, y2 = float(m3_z0[idx - 1]), float(m3_z0[idx]), float(m3_z0[idx + 1])
        # Exact Lagrange parabola vertex through (x0,y0), (x1,y1), (x2,y2)
        d0 = (x0 - x1) * (x0 - x2)
        d1 = (x1 - x0) * (x1 - x2)
        d2 = (x2 - x0) * (x2 - x1)
        a = y0 / d0 + y1 / d1 + y2 / d2
        b = -(y0 * (x1 + x2) / d0 + y1 * (x0 + x2) / d1 + y2 * (x0 + x1) / d2)
        r_interp = -b / (2.0 * a) if a > 0 else r_grid
    else:
        r_interp = r_grid
    # Also compute smooth 1-m_3^2-weighted mean radius on z=0 equatorial slice
    w_eq = np.maximum(0.0, 1.0 - m3_z0) ** 2
    dr = np.gradient(r_np)
    r_w = float(np.sum(r_np * w_eq * r_np * dr) / max(np.sum(w_eq * r_np * dr), 1e-30))
    return r_grid, float(r_interp), r_w


def build_m1_zero_modes(grid, m0, uA0, uB0, C0, e1, e2, P):
    """Construct exact analytical infinitesimal generators in m=1 Sector I:
      1. x-translation: delta_x f = -cos(phi) df/dr + (sin(phi)/r) df/dphi (with azimuthal winding m_a=1)
      2. x-tilt (rotation about y-axis by angle theta: x -> x + theta*z, z -> z - theta*x):
         delta_tilt f = -cos(phi) * (z df/dr - r df/dz) + (sin(phi) z/r) df/dphi + vector spin rotation!
    Project both onto the free DOF vector via P^T (or least-squares) for exact M-inner-product overlaps!
    """
    N = grid.N
    r_np = grid.r.numpy()
    z_np = grid.z.numpy()
    R, Z = np.meshgrid(r_np, z_np, indexing="ij")
    invR = np.where(R > 1e-12, 1.0 / np.maximum(R, 1e-12), 0.0)

    m_np = m0.numpy()      # (3, N, N)
    e1_np = e1.numpy()     # (3, N, N)
    e2_np = e2.numpy()     # (3, N, N)
    uA_np = uA0.numpy()    # (N, N)
    uB_np = uB0.numpy()    # (N, N)
    C_np = C0.numpy()      # (3, N, N): (C_r, C_phi, C_z)

    # Central finite differences on non-uniform (r, z) grid
    def grad_rz(arr):
        dr = np.gradient(arr, r_np, axis=-2)
        dz = np.gradient(arr, z_np, axis=-1)
        return dr, dz

    dm_r, dm_z = grad_rz(m_np)
    duA_r, duA_z = grad_rz(uA_np)
    duB_r, duB_z = grad_rz(uB_np)
    dC_r, dC_z = grad_rz(C_np)

    # For equivariant m(r,z,phi) = R_z(phi) m_base(r,z), (d/dphi m_lab)|_{phi=0} = (-m2, +m1, 0).
    # Under x-translation delta_x = cos(phi) d/dr - (sin(phi)/r) d/dphi:
    #   - For a scalar f(r,z): cos(phi) coefficient is df/dr, sin(phi) coefficient is 0.
    #   - For a spatial 3-vector C in cylindrical basis (e_r, e_phi, e_z):
    #     d_phi(e_r) = e_phi, d_phi(e_phi) = -e_r, so -(sin(phi)/r) d_phi C adds
    #     sin(phi) * (+C_phi/r, -C_r/r, 0).
    #   - For the target-space director m with m_a = 1: -(sin(phi)/r) dm/dphi = -(sin(phi)/r)(-m2, m1, 0).
    # Assemble the 14-component perturbations q_raw[i, j, 0..13] directly:
    def project_tangent(vec3):
        return np.sum(vec3 * e1_np, axis=0), np.sum(vec3 * e2_np, axis=0)

    dm_phi = np.stack([-m_np[1], m_np[0], np.zeros_like(m_np[2])], axis=0)
    # 1. x-translation generator (exact for m=1 Sector I):
    #    a (cos phi): dm_r, duA_r, duB_r, dC_r
    #    b (sin phi): -(1/r) dm_phi, 0, 0, -(1/r) * (-C_phi, +C_r, 0)
    q_xtrans = np.zeros((N, N, 14), dtype=np.float64)
    a_e1, a_e2 = project_tangent(dm_r)
    b_e1, b_e2 = project_tangent(-invR * dm_phi)
    q_xtrans[:, :, 0] = a_e1
    q_xtrans[:, :, 1] = a_e2
    q_xtrans[:, :, 2] = duA_r
    q_xtrans[:, :, 3] = duB_r
    q_xtrans[:, :, 4] = dC_r[0]
    q_xtrans[:, :, 5] = dC_r[1]
    q_xtrans[:, :, 6] = dC_r[2]
    q_xtrans[:, :, 7] = b_e1
    q_xtrans[:, :, 8] = b_e2
    # C is a spatial vector: (d_phi C)_cyl = (-C_phi, C_r, 0), so -sin(phi)/r * d_phi C has b-components (+C_phi/r, -C_r/r, 0)
    q_xtrans[:, :, 11] = +invR * C_np[1]
    q_xtrans[:, :, 12] = -invR * C_np[0]

    # 2. Initial tilt candidate (infinitesimal rotation in x-z plane: dx = z, dz = -x = -r cos(phi)).
    #    Note: this x-z rotation belongs to Sector II (m1_II), not Sector I (m1_I), so its projection
    #    onto Sector I is incomplete (0-0.2% overlap with mode[1]). The exact Sector-I y-tilt zero mode
    #    is constructed and validated in stage0_tilt_check.py (98.2%-98.4% overlap with mode[1]).
    #    For the spatial vector C = (C_r, C_phi, C_z), the infinitesimal rotation contributes
    #    delta_vec C_r = +cos(phi) C_z, delta_vec C_phi = -sin(phi) C_z,
    #    delta_vec C_z = -cos(phi) C_r + sin(phi) C_phi.
    q_xtilt = np.zeros((N, N, 14), dtype=np.float64)
    dm_tilt_a = Z[None] * dm_r - R[None] * dm_z
    dm_tilt_b = -(Z * invR)[None] * dm_phi
    ta_e1, ta_e2 = project_tangent(dm_tilt_a)
    tb_e1, tb_e2 = project_tangent(dm_tilt_b)
    q_xtilt[:, :, 0] = ta_e1
    q_xtilt[:, :, 1] = ta_e2
    q_xtilt[:, :, 2] = Z * duA_r - R * duA_z
    q_xtilt[:, :, 3] = Z * duB_r - R * duB_z
    q_xtilt[:, :, 4] = Z * dC_r[0] - R * dC_z[0] + C_np[2]
    q_xtilt[:, :, 5] = Z * dC_r[1] - R * dC_z[1]
    q_xtilt[:, :, 6] = Z * dC_r[2] - R * dC_z[2] - C_np[0]
    q_xtilt[:, :, 7] = tb_e1
    q_xtilt[:, :, 8] = tb_e2
    q_xtilt[:, :, 11] = +(Z * invR) * C_np[1]
    q_xtilt[:, :, 12] = -(Z * invR) * C_np[0] - C_np[2]
    q_xtilt[:, :, 13] = +C_np[1]

    # Map raw vectors to free DOF vectors using P (note columns of P are orthogonal with norm^2 = 1 or 2)
    col_norm2 = np.asarray(P.T.multiply(P.T).sum(axis=1)).ravel()
    v_xtrans = (P.T @ q_xtrans.ravel()) / col_norm2
    v_xtilt = (P.T @ q_xtilt.ravel()) / col_norm2
    return v_xtrans, v_xtilt


def M_overlap_subspace(vecs, M_mat, gen_vecs):
    """Compute M-inner-product overlap of each eigenmode with individual generators and their 2D span."""
    # M-orthonormalize gen_vecs via Gram-Schmidt
    basis = []
    for g in gen_vecs:
        u = g.copy()
        for b in basis:
            u = u - float(b @ (M_mat @ u)) * b
        nrm = math.sqrt(max(float(u @ (M_mat @ u)), 1e-30))
        basis.append(u / nrm)

    indiv_norms = [math.sqrt(max(float(g @ (M_mat @ g)), 1e-30)) for g in gen_vecs]
    out = []
    for k in range(vecs.shape[1]):
        vk = vecs[:, k]
        vn = math.sqrt(max(float(vk @ (M_mat @ vk)), 1e-30))
        ind = []
        for g, gn in zip(gen_vecs, indiv_norms):
            c = float(vk @ (M_mat @ g)) / (vn * gn)
            ind.append(c * c)
        span = sum((float(vk @ (M_mat @ b)) / vn) ** 2 for b in basis)
        out.append({"indiv_r2": [round(x, 4) for x in ind], "span_r2": round(float(span), 4)})
    return out


def main():
    t0 = time.time()
    print("=" * 80)
    print("STAGE 0 AUDIT FOLLOW-UP: SUB-GRID R_core, TILT OVERLAPS, & alpha_B=64 m=2..5")
    print("=" * 80)

    # 1. Sub-grid R_core across alpha_B at N = 64 (equal quartic gamma_B = alpha_B)
    sweep_pts = [
        ("alphaB_64", 64.0, 1.7730913495631564),
        ("alphaB_phi10", PHI ** 10, 1.0994),
        ("alphaB_256", 256.0, 0.8761),
        ("alphaB_phi12", PHI ** 12, 0.8409708235752288),
        ("MH_inf", None, 0.72235),
    ]
    grid64, m_base64 = load_or_init(64, a=5.0)
    r_table = {}
    sols_64 = {}
    print("\n--- 1. SUB-GRID INTERPOLATED R_core AT N = 64 ---")
    for label, aB, beta in sweep_pts:
        u_init = init_u_from_m(grid64, m_base64, beta)
        m_mh, u_mh, _, _ = relax_c2(grid64, m_base64, u_init, beta, potential="mh", c_grad=1.0, max_iter=400)
        if aB is None:
            m_sol, uA_sol = m_mh, u_mh
            E_val = float(evaluate_4field(grid64, m_sol, uA_sol, torch.ones_like(uA_sol),
                                          torch.zeros(3, 64, 64, dtype=torch.float64), beta, "mh", 64.0, 64.0)["E"].item())
        else:
            C_init = torch.zeros(3, 64, 64, dtype=torch.float64)
            uB_init = torch.ones(64, 64, dtype=torch.float64)
            m_sol, uA_sol, uB_sol, C_sol, res, _, _ = relax_4field(
                grid64, m_mh, u_mh, uB_init, C_init, beta, alpha_B=aB, gamma_B=aB, max_iter=1000, gtol=1e-8
            )
            E_val = float(res["E"].item())
            if label in ("alphaB_64", "alphaB_phi12"):
                sols_64[label] = (m_sol, uA_sol, uB_sol, C_sol, aB, beta)
        rg, ri, rw = subgrid_R_core(grid64, m_sol)
        r_table[label] = {"E": round(E_val, 3), "R_grid": round(rg, 4), "R_interp": round(ri, 4), "R_eq_weighted": round(rw, 4)}
        print(f"  {label:14s}: E={E_val:8.2f} | R_grid={rg:.4f} | R_interp={ri:.4f} | R_eq_weighted={rw:.4f}")

    # Relative shifts of R_interp vs MH_inf
    ri_inf = r_table["MH_inf"]["R_interp"]
    for label, rec in r_table.items():
        rec["dR_interp_vs_inf_pct"] = round(100.0 * (rec["R_interp"] - ri_inf) / ri_inf, 2)
    print("  Sub-grid R_interp shifts vs MH_inf:", {k: f"{v['dR_interp_vs_inf_pct']:+.2f}%" for k, v in r_table.items()})

    # 2. Exact x-translation AND x-tilt overlaps at N = 48 (alpha_B = 64 & phi^12) and N = 64 (alpha_B = 64 & phi^12)
    print("\n--- 2. m1_I ZERO-MODE OVERLAPS (x-trans & x-tilt) + N=64 alpha_B=64 m=2..5 ---")
    stab_checks = {}
    for N_chk in (48, 64):
        grid = grid64 if N_chk == 64 else load_or_init(48, a=5.0)[0]
        for label, aB, beta in [("alphaB_phi12", PHI ** 12, 0.8409708235752288), ("alphaB_64", 64.0, 1.7730913495631564)]:
            if N_chk == 64:
                m0, uA0, uB0, C0, _, _ = sols_64[label]
            else:
                g48, mb48 = load_or_init(48, a=5.0)
                grid = g48
                ui = init_u_from_m(g48, mb48, beta)
                mm, um, _, _ = relax_c2(g48, mb48, ui, beta, potential="mh", c_grad=1.0, max_iter=400)
                m0, uA0, uB0, C0, _, _, _ = relax_4field(
                    g48, mm, um, torch.ones_like(um), torch.zeros(3, 48, 48, dtype=torch.float64),
                    beta, alpha_B=aB, gamma_B=aB, max_iter=1000, gtol=1e-8
                )
            H, M_mat, P, e1, e2, _ = assemble_hessian_4f(grid, m0, uA0, uB0, C0, 1, sector="I", beta=beta, alpha_B=aB, gamma_B=aB)
            vals, vecs, _, _ = solve_lowest_4f(H, M_mat, k=5, sigma=-0.05)
            vx, vt = build_m1_zero_modes(grid, m0, uA0, uB0, C0, e1, e2, P)
            # Rayleigh quotients of the analytical generators themselves!
            rq_x = float((vx @ (H @ vx)) / max(float(vx @ (M_mat @ vx)), 1e-30))
            rq_t = float((vt @ (H @ vt)) / max(float(vt @ (M_mat @ vt)), 1e-30))
            ov = M_overlap_subspace(vecs[:, :4], M_mat, [vx, vt])
            key = f"N{N_chk}_{label}"
            stab_checks[key] = {
                "eigs_m1": [float(v) for v in vals[:5]],
                "rayleigh_xtrans": rq_x,
                "rayleigh_xtilt": rq_t,
                "overlaps_top4": ov,
            }
            print(f"  {key:18s} m1_I eigs={[round(float(v), 6) for v in vals[:4]]}")
            print(f"    RQ(x_trans)={rq_x:+.3e}, RQ(x_tilt)={rq_t:+.3e}")
            for j in range(4):
                print(f"    mode[{j}]={vals[j]:+.4e}: x_trans={ov[j]['indiv_r2'][0]*100:5.1f}%, "
                      f"x_tilt={ov[j]['indiv_r2'][1]*100:5.1f}%, span={ov[j]['span_r2']*100:5.1f}%")

    # 3. Complete m = 2..5 at N = 64 for alpha_B = 64
    m0, uA0, uB0, C0, aB, beta = sols_64["alphaB_64"]
    aB64_m25 = {}
    print("\n--- 3. COMPLETE N = 64, alpha_B = 64, m = 2..5 ---")
    for m_mode in (2, 3, 4, 5):
        H, M_mat, P, _, _, _ = assemble_hessian_4f(grid64, m0, uA0, uB0, C0, m_mode, sector="I", beta=beta, alpha_B=aB, gamma_B=aB)
        vals, _, _, _ = solve_lowest_4f(H, M_mat, k=4, sigma=-0.05)
        aB64_m25[f"m{m_mode}_I"] = [float(v) for v in vals]
        print(f"  m{m_mode}_I: {[f'{v:+.4e}' for v in vals[:3]]}")

    summary = {
        "subgrid_R_core_N64": r_table,
        "m1_zero_mode_overlaps": stab_checks,
        "N64_alphaB64_m2_to_m5": aB64_m25,
        "elapsed_sec": round(time.time() - t0, 1),
    }
    OUT_JSON.write_text(json.dumps(summary, indent=2) + "\n", encoding="utf-8")
    print(f"\nSaved -> {OUT_JSON} ({summary['elapsed_sec']}s)")


if __name__ == "__main__":
    main()
