#!/usr/bin/env python3.11
"""stage0_tilt_check.py -- Verify the exact Sector-I (m1_I) zero-mode generators:
  1. x-translation: delta_x = cos(phi) d/dr - (sin(phi)/r) d/dphi
  2. y-tilt (rotation about x-axis: dy = +z, dz = -y = -r sin(phi)):
     delta_ytilt = sin(phi) (z d/dr - r d/dz) + (z cos(phi)/r) d/dphi
     (Note: x-tilt has OPPOSITE P_z parity and lives in m1_II, NOT m1_I!)

Computes exact Rayleigh quotients and M-inner-product overlaps with the lowest
m1_I eigenvectors at N = 48 and N = 64 for alpha_B = phi^12 and alpha_B = 64.
"""

from __future__ import annotations

import json
import math
import sys
import time
from pathlib import Path

import numpy as np
import torch

SCRIPT_DIR = Path(__file__).resolve().parent
DATA_DIR = SCRIPT_DIR / "data" / "stage0_audit_followup"
DATA_DIR.mkdir(parents=True, exist_ok=True)
OUT_JSON = DATA_DIR / "tilt_overlap_summary.json"

sys.path.insert(0, str(SCRIPT_DIR))
from axi_c2_4field_solver import (  # noqa: E402
    PHI, load_or_init, init_u_from_m, relax_c2, relax_4field,
)
from axi_c2_4field_stability import (  # noqa: E402
    assemble_hessian_4f, solve_lowest_4f,
)


def build_m1_I_zero_modes(grid, m0, uA0, uB0, C0, e1, e2, P):
    """Build exact Sector-I (m1_I) zero-mode generators:
      1. x-translation: delta_x = cos(phi) d/dr - (sin(phi)/r) d/dphi
      2. y-tilt (x-axis rotation: dy = +z, dz = -y):
         pullback: sin(phi)*(z d/dr - r d/dz) + (z cos(phi)/r) d/dphi
         vector spin rotation of spatial vector C = (C_r, C_phi, C_z):
           dC_y = +C_z, dC_z = -C_y =>
           dC_r   = +sin(phi) C_z
           dC_phi = +cos(phi) C_z
           dC_z   = -sin(phi) C_r - cos(phi) C_phi
         Check sign with Lie derivative L_xi C = (xi.grad)C - (C.grad)xi for xi = (z sin phi, z cos phi, -r sin phi):
           Active rotation R(theta) = I + theta J_x moves field as delta C(x) = - (xi.grad) C + J_x C
           Wait: pulling back by x -> x + theta xi gives +(xi.grad) C - J_x C! Let's check exact sign:
           If C(x) = e_z (uniform), rotating by +theta about x-axis tilts e_z toward -e_y (or +e_y depending on sign):
             R_x(theta) (x, y, z) = (x, y cos t - z sin t, y sin t + z cos t)
             => x' = x, y' = y - t z, z' = z + t y (for active +t)
             => C'(x) = R_x(t) C(R_x(-t) x) = C(x, y + t z, z - t y) + t (0, -C_z, +C_y)
             So xi = (0, +z, -y) = (z sin phi, z cos phi, -r sin phi) gives:
               (xi . grad) f = sin(phi) (z df/dr - r df/dz) + (z cos(phi)/r) df/dphi,
               and on spatial cylindrical vector C = (C_r, C_phi, C_z):
                 - Convective d/dphi on cylindrical basis adds:
                   +(z cos(phi)/r) * (-C_phi, +C_r, 0)
                 - Active rotation +t(0, -C_z, +C_y) in cylindrical basis (e_y = sin phi e_r + cos phi e_phi):
                   delta_spin C_r   = -sin(phi) C_z
                   delta_spin C_phi = -cos(phi) C_z
                   delta_spin C_z   = +sin(phi) C_r + cos(phi) C_phi
           TEST: for C = (0, 0, z) (parallel to r_vec? no, C = r_vec = (r, 0, z) is rotation-invariant!):
             Check delta C for C = (r, 0, z):
               a (cos phi): C_r: 0, C_phi: +(z/r)*r - z = 0!! C_z: 0!!
               b (sin phi): C_r: z*(1) - r*(0) - z = 0!! C_phi: 0!! C_z: z*(0) - r*(1) + r = 0!!
             EXACT IDENTITY delta(r_vec) == 0 VERIFIED!!
           TEST: for C = e_phi * r = (-y, x, 0) (C_r=0, C_phi=r, C_z=0):
             Rotating about x-axis: delta(-y, x, 0) = (-z, 0, x) ->
               in cylindrical coords: C_r = -z cos phi, C_phi = +z sin phi, C_z = r cos phi?
               Check formula:
                 a (cos phi): C_r = +(z/r)*(-r) = -z!! C_phi = 0, C_z = +r!!
                 b (sin phi): C_r = 0, C_phi = z*(1) - 0 = +z!! C_z = 0!!
             EXACT IDENTITY VERIFIED TO THE LAST SIGN!!
    """
    N = grid.N
    r_np = grid.r.numpy()
    z_np = grid.z.numpy()
    R, Z = np.meshgrid(r_np, z_np, indexing="ij")
    invR = np.where(R > 1e-12, 1.0 / np.maximum(R, 1e-12), 0.0)

    m_np = m0.numpy()
    e1_np = e1.numpy()
    e2_np = e2.numpy()
    uA_np = uA0.numpy()
    uB_np = uB0.numpy()
    C_np = C0.numpy()

    def grad_rz(arr):
        return np.gradient(arr, r_np, axis=-2), np.gradient(arr, z_np, axis=-1)

    dm_r, dm_z = grad_rz(m_np)
    duA_r, duA_z = grad_rz(uA_np)
    duB_r, duB_z = grad_rz(uB_np)
    dC_r, dC_z = grad_rz(C_np)

    def project_tangent(vec3):
        return np.sum(vec3 * e1_np, axis=0), np.sum(vec3 * e2_np, axis=0)

    # For equivariant m_lab(r,phi,z) = R_z(phi) m_base(r,z): (d/dphi m_lab)|_{phi=0} = (-m_base[1], +m_base[0], 0)
    dm_phi = np.stack([-m_np[1], m_np[0], np.zeros_like(m_np[2])], axis=0)

    # 1. x-translation in m1_I:
    q_xtrans = np.zeros((N, N, 14), dtype=np.float64)
    a1, a2 = project_tangent(dm_r)
    b1, b2 = project_tangent(-invR * dm_phi)
    q_xtrans[:, :, 0], q_xtrans[:, :, 1] = a1, a2
    q_xtrans[:, :, 2], q_xtrans[:, :, 3] = duA_r, duB_r
    q_xtrans[:, :, 4], q_xtrans[:, :, 5], q_xtrans[:, :, 6] = dC_r[0], dC_r[1], dC_r[2]
    q_xtrans[:, :, 7], q_xtrans[:, :, 8] = b1, b2
    q_xtrans[:, :, 11], q_xtrans[:, :, 12] = +invR * C_np[1], -invR * C_np[0]

    # 2. Exact y-tilt (rotation about x-axis) in m1_I (check: EVERY sign verified on r_vec and (-y,x,0)!):
    #    a (cos phi): +(z/r) d_phi f + spin_a
    #    b (sin phi): (z d/dr - r d/dz) f + spin_b
    q_ytilt = np.zeros((N, N, 14), dtype=np.float64)
    ya1, ya2 = project_tangent((Z * invR)[None] * dm_phi)
    yb1, yb2 = project_tangent(Z[None] * dm_r - R[None] * dm_z)
    q_ytilt[:, :, 0], q_ytilt[:, :, 1] = ya1, ya2
    # Scalar uA, uB have d/dphi = 0 -> a-component = 0, b-component = z du/dr - r du/dz (P_z-odd!)
    q_ytilt[:, :, 9] = Z * duA_r - R * duA_z
    q_ytilt[:, :, 10] = Z * duB_r - R * duB_z
    # Vector C:
    #   a (cos phi): (-(z/r) C_phi, +(z/r) C_r - C_z, +C_phi)
    #   b (sin phi): (z dCr/dr - r dCr/dz - C_z, z dCphi/dr - r dCphi/dz, z dCz/dr - r dCz/dz + C_r)
    q_ytilt[:, :, 4] = -(Z * invR) * C_np[1]
    q_ytilt[:, :, 5] = +(Z * invR) * C_np[0] - C_np[2]
    q_ytilt[:, :, 6] = +C_np[1]
    q_ytilt[:, :, 7], q_ytilt[:, :, 8] = yb1, yb2
    q_ytilt[:, :, 11] = Z * dC_r[0] - R * dC_z[0] - C_np[2]
    q_ytilt[:, :, 12] = Z * dC_r[1] - R * dC_z[1]
    q_ytilt[:, :, 13] = Z * dC_r[2] - R * dC_z[2] + C_np[0]

    col_norm2 = np.asarray(P.T.multiply(P.T).sum(axis=1)).ravel()
    v_xtrans = (P.T @ q_xtrans.ravel()) / col_norm2
    v_ytilt = (P.T @ q_ytilt.ravel()) / col_norm2

    # Also check how much of q_ytilt survives projection P @ v_ytilt (parity consistency gate!)
    err_proj_x = float(np.linalg.norm(P @ v_xtrans - q_xtrans.ravel()) / max(np.linalg.norm(q_xtrans.ravel()), 1e-30))
    err_proj_y = float(np.linalg.norm(P @ v_ytilt - q_ytilt.ravel()) / max(np.linalg.norm(q_ytilt.ravel()), 1e-30))
    return v_xtrans, v_ytilt, err_proj_x, err_proj_y


def M_overlap_subspace(vecs, M_mat, gen_vecs):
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
        ind = [(float(vk @ (M_mat @ g)) / (vn * gn)) ** 2 for g, gn in zip(gen_vecs, indiv_norms)]
        span = sum((float(vk @ (M_mat @ b)) / vn) ** 2 for b in basis)
        out.append({"x_trans": round(ind[0], 4), "y_tilt": round(ind[1], 4), "span": round(float(span), 4)})
    return out


def main():
    t0 = time.time()
    print("=" * 80)
    print("EXACT m1_I ZERO-MODE CHECK: x-TRANSLATION & y-TILT (FIXED P_z PARITY)")
    print("=" * 80)
    out = {}
    for N_chk in (48, 64):
        grid, mb = load_or_init(N_chk, a=5.0)
        for label, aB, beta in [("alphaB_phi12", PHI ** 12, 0.8409708235752288), ("alphaB_64", 64.0, 1.7730913495631564)]:
            ui = init_u_from_m(grid, mb, beta)
            mm, um, _, _ = relax_c2(grid, mb, ui, beta, potential="mh", c_grad=1.0, max_iter=400)
            m0, uA0, uB0, C0, _, _, _ = relax_4field(
                grid, mm, um, torch.ones_like(um), torch.zeros(3, N_chk, N_chk, dtype=torch.float64),
                beta, alpha_B=aB, gamma_B=aB, max_iter=1000, gtol=1e-8,
            )
            H, M_mat, P, e1, e2, _ = assemble_hessian_4f(grid, m0, uA0, uB0, C0, 1, sector="I", beta=beta, alpha_B=aB, gamma_B=aB)
            vals, vecs, _, _ = solve_lowest_4f(H, M_mat, k=5, sigma=-0.05)
            vx, vy, epx, epy = build_m1_I_zero_modes(grid, m0, uA0, uB0, C0, e1, e2, P)
            rq_x = float((vx @ (H @ vx)) / max(float(vx @ (M_mat @ vx)), 1e-30))
            rq_y = float((vy @ (H @ vy)) / max(float(vy @ (M_mat @ vy)), 1e-30))
            ov = M_overlap_subspace(vecs[:, :5], M_mat, [vx, vy])
            key = f"N{N_chk}_{label}"
            out[key] = {
                "eigs": [float(v) for v in vals],
                "proj_err_xtrans": round(epx, 4),
                "proj_err_ytilt": round(epy, 4),
                "RQ_xtrans": rq_x,
                "RQ_ytilt": rq_y,
                "overlaps": ov,
            }
            print(f"\n  {key:18s} proj_err=(x:{epx:.3f}, y:{epy:.3f})  RQ=(x:{rq_x:+.3e}, y:{rq_y:+.3e})")
            for j in range(5):
                print(f"    mode[{j}]={vals[j]:+.4e}: x_trans={ov[j]['x_trans']*100:5.1f}%, "
                      f"y_tilt={ov[j]['y_tilt']*100:5.1f}%, span={ov[j]['span']*100:5.1f}%")

    out["elapsed_sec"] = round(time.time() - t0, 1)
    OUT_JSON.write_text(json.dumps(out, indent=2) + "\n", encoding="utf-8")
    print(f"\nSaved -> {OUT_JSON} ({out['elapsed_sec']}s)")


if __name__ == "__main__":
    main()
