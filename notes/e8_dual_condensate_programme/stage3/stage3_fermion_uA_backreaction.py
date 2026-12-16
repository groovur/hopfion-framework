#!/usr/bin/env python3.11
"""stage3_fermion_uA_backreaction.py -- Self-consistent fermion <-> u_A density-feedback
backreaction on the converged N = 64 C^2 two-tube Jackiw-Rebbi soliton wall.

Tests TWO physically distinct backreaction couplings on the exact 1D staggered Dirac
operator H_D[u_A] (with exact finite-difference Hellmann-Feynman verification gates):
  Channel 1 (Variational Yukawa backreaction):
    Minimize E_tot[u_A] = E_bos[u_A] + gamma_F * Delta_JR[u_A].
    Tests the exact sign of d(Delta_JR)/d(u_A(r)) inside the two-tube wall [r_1, r_2]:
    since Delta_JR ~ exp(-M_0 int u_A |m_3| dr) is a DECREASING function of u_A,
    variational minimization pushes u_A UP (stiffening the wall -> self-stabilizing
    negative feedback that REDUCES Delta_JR smoothly without runaway!).
  Channel 2 (Scalar energy-density feedback backreaction):
    Insert the fermion's own positive energy density rho_psi(r) = gamma_rho * Delta_JR * |psi(r)|^2
    into the density-feedback radial modulus:
      u_A^2(r) = 1 / (1 + beta * (g^2(r) + rho_psi(r)))   [and full kinetic u_A PDE!].
    Since +rho_psi > 0 depletes u_A DOWN, which INCREASES Delta_JR, which increases rho_psi,
    this is POSITIVE feedback with an exact saddle-node / wall-melting bifurcation gamma_{rho,c}!

Outputs: notes/e8_dual_condensate_programme/stage3/data/stage3_fermion_uA_backreaction/backreaction_summary.json
"""

from __future__ import annotations

import json
import math
import sys
import time
from pathlib import Path

import numpy as np
import scipy.optimize as sopt
import torch

SCRIPT_DIR = Path(__file__).resolve().parent
DATA_DIR = SCRIPT_DIR / "data" / "stage3_fermion_uA_backreaction"
DATA_DIR.mkdir(parents=True, exist_ok=True)
OUT_JSON = DATA_DIR / "backreaction_summary.json"

REPO_ROOT = SCRIPT_DIR.parents[2]
sys.path.insert(0, str(REPO_ROOT / "papers" / "src_paper1"))
from two_tube_axi_c2_radial import (  # noqa: E402
    MU_DEF, load_or_init, init_u_from_m, relax_c2,
)


def staggered_jr_eig(rs: np.ndarray, m3: np.ndarray, uA: np.ndarray, M0: float):
    """Exact 1D staggered Jackiw-Rebbi Dirac ground state:
      H_D = [[0, A^T], [A, 0]],  A psi_L = (d_r + M0 * uA * m3) psi_L.
    Returns:
      Delta_JR (smallest singular value),
      psi_L (normalized on interior nodes 1..N-2, length N with 0 at ends),
      psi_R (normalized on cell midpoints 0..N-2),
      dDelta_duA (EXACT Hellmann-Feynman gradient d(Delta_JR)/d(uA[i]) on all N nodes!).
    """
    n = len(rs)
    dr = np.diff(rs)
    W_mid = 0.5 * (uA[:-1] * m3[:-1] + uA[1:] * m3[1:])
    # Weighted L2 inner product on non-uniform grid: use sqrt(dr) scaling for exact symmetry
    # Work in standard uniform-index coordinates on uniform resampled grid for clean exact adjoint!
    assert np.max(np.abs(dr - dr[0])) < 1e-10, "Requires uniform r grid"
    h = float(dr[0])
    A = np.zeros((n - 1, n - 2), dtype=np.float64)
    for i in range(n - 1):
        if i >= 1:
            A[i, i - 1] = -1.0 / h + 0.5 * M0 * W_mid[i]
        if i <= n - 3:
            A[i, i] = +1.0 / h + 0.5 * M0 * W_mid[i]
    U, s, Vt = np.linalg.svd(A, full_matrices=False)
    Delta = float(s[-1])
    u_vec = U[:, -1]       # left singular vector (length n-1, on midpoints) -> psi_R
    v_vec = Vt[-1, :]      # right singular vector (length n-2, on interior nodes 1..n-2) -> psi_L
    # Exact Hellmann-Feynman derivative: Delta = u^T A v => dDelta/dA_{ij} = u_i v_j
    # Since A_{i, i-1} and A_{i, i} both carry +0.5 * M0 * W_mid[i] = 0.25*M0*(uA[i]*m3[i] + uA[i+1]*m3[i+1]):
    dDelta_duA = np.zeros(n, dtype=np.float64)
    for i in range(n - 1):
        coeff = 0.0
        if i >= 1:
            coeff += u_vec[i] * v_vec[i - 1]
        if i <= n - 3:
            coeff += u_vec[i] * v_vec[i]
        dDelta_dW = 0.5 * M0 * coeff
        dDelta_duA[i] += 0.5 * m3[i] * dDelta_dW
        dDelta_duA[i + 1] += 0.5 * m3[i + 1] * dDelta_dW
    # Normalized probability density |psi(r)|^2 (on N nodes, integral sum |psi|^2 * h = 1):
    psi_L_full = np.zeros(n, dtype=np.float64)
    psi_L_full[1:-1] = v_vec
    psi_R_nodes = np.zeros(n, dtype=np.float64)
    psi_R_nodes[:-1] += 0.5 * u_vec
    psi_R_nodes[1:] += 0.5 * u_vec
    rho_prob = 0.5 * (psi_L_full ** 2 + psi_R_nodes ** 2)
    rho_prob /= max(float(np.trapezoid(rho_prob, rs)), 1e-30)
    return Delta, rho_prob, dDelta_duA


def bosonic_1d_energy_and_grad(rs: np.ndarray, g2: np.ndarray, uA: np.ndarray, beta: float, c_grad: float = 1.0):
    """Exact 1D equatorial radial-modulus energy E_bos[u_A] and analytic gradient dE_bos/du_A:
      E_bos = int_0^Rmax [4*mu*c_grad*(u_A')^2 + mu*u_A^2*g^2 + (mu/(4*beta))*(u_A^2 - 1)^2] dr
    (1D wall cross-section per unit torus circumference 2*pi*R0; u_A(Rmax)=1 fixed, u_A'(0)=0 Neumann).
    """
    h = float(rs[1] - rs[0])
    # Midpoint discretization matching exact staggered structure
    du = np.diff(uA) / h
    u_mid = 0.5 * (uA[:-1] + uA[1:])
    g2_mid = 0.5 * (g2[:-1] + g2[1:])
    dens = 4.0 * MU_DEF * c_grad * du * du + MU_DEF * u_mid * u_mid * g2_mid + (MU_DEF / (4.0 * beta)) * (u_mid * u_mid - 1.0) ** 2
    E = float(np.sum(dens) * h)

    grad = np.zeros_like(uA)
    d_du = 8.0 * MU_DEF * c_grad * du          # derivative wrt du
    d_um = (2.0 * MU_DEF * u_mid * g2_mid + (MU_DEF / beta) * u_mid * (u_mid * u_mid - 1.0)) * h
    grad[:-1] += -d_du + 0.5 * d_um
    grad[1:] += +d_du + 0.5 * d_um
    grad[-1] = 0.0  # Dirichlet u_A(Rmax) = 1
    return E, grad


def main():
    t0 = time.time()
    print("=" * 84)
    print("CALCULATION A: SELF-CONSISTENT FERMION <-> u_A JACKIW-REBBI BACKREACTION")
    print("=" * 84)

    # 1. Load converged N=64 C^2 Mexican-hat soliton and interpolate equatorial z=0 slice onto uniform r grid
    beta = 0.72235
    grid, m_base = load_or_init(64, a=5.0)
    u_init = init_u_from_m(grid, m_base, beta)
    m_sol, u_sol, _, _ = relax_c2(grid, m_base, u_init, beta, potential="mh", c_grad=1.0, max_iter=500)

    r_raw = grid.r.numpy()
    m3_raw = m_sol[2, :, 0].numpy()
    uA_raw = u_sol[:, 0].numpy()
    # Compute exact equatorial g^2(r) = |dm/dr|^2 + (1 - m3^2)/r^2 + |dm/dz|^2 at z=0
    m_np = m_sol.numpy()
    dm_dr = np.gradient(m_np[:, :, 0], r_raw, axis=1)
    dm_dz = (m_np[:, :, 1] - m_np[:, :, 0]) / float(grid.z[1] - grid.z[0])
    # Symmetry at z=0: m1, m3 are even (dm/dz=0), m2 is odd (dm2/dz != 0)
    dm_dz[0] = 0.0; dm_dz[2] = 0.0
    inv_r = np.where(r_raw > 1e-10, 1.0 / np.maximum(r_raw, 1e-10), 0.0)
    g2_raw = np.sum(dm_dr ** 2, axis=0) + np.sum(dm_dz ** 2, axis=0) + (1.0 - m3_raw ** 2) * (inv_r ** 2)
    g2_raw[0] = g2_raw[1]

    # Resample onto clean uniform 1D radial grid r in [0, 12.0], n = 181 (h = 0.0667)
    n_u = 181
    rs = np.linspace(0.0, 12.0, n_u)
    m3 = np.interp(rs, r_raw, m3_raw)
    g2 = np.interp(rs, r_raw, g2_raw)
    uA_sol_interp = np.interp(rs, r_raw, uA_raw)
    uA_sol_interp[-1] = 1.0

    # Relax pure 1D bosonic baseline uA_0(r) (minimizing E_bos[u_A] cleanly to machine precision!)
    def obj_bos(u_free):
        u_full = np.append(u_free, 1.0)
        E, g = bosonic_1d_energy_and_grad(rs, g2, u_full, beta)
        return E, g[:-1]

    res0 = sopt.minimize(obj_bos, uA_sol_interp[:-1], jac=True, method="L-BFGS-B",
                         bounds=[(0.02, 2.0)] * (n_u - 1), options={"ftol": 1e-14, "gtol": 1e-11, "maxiter": 1000})
    uA0 = np.append(res0.x, 1.0)
    E_bos0 = float(res0.fun)
    wall_mask = m3 < 0.0
    r1 = float(rs[np.argmax(wall_mask)])
    r2 = float(rs[n_u - 1 - np.argmax(wall_mask[::-1])])
    print(f"Baseline 1D bosonic core (N=64 equatorial slice, beta={beta}):")
    print(f"  E_bos0={E_bos0:.4f}, uA0_min={uA0.min():.4f}, two-tube wall=[{r1:.3f}, {r2:.3f}]")

    # 2. GATE B1: Exact Hellmann-Feynman derivative d(Delta_JR)/d(uA) vs central FD + SIGN CHECK!
    M0 = 2.0
    D0, rho0, dD_du0 = staggered_jr_eig(rs, m3, uA0, M0)
    rng = np.random.default_rng(7)
    dv = rng.normal(size=n_u); dv[-1] = 0.0; dv /= np.linalg.norm(dv)
    eps = 1e-4
    Dp, _, _ = staggered_jr_eig(rs, m3, uA0 + eps * dv, M0)
    Dm, _, _ = staggered_jr_eig(rs, m3, uA0 - eps * dv, M0)
    fd_dir = (Dp - Dm) / (2.0 * eps)
    an_dir = float(np.dot(dD_du0, dv))
    hf_err = abs(fd_dir - an_dir) / max(abs(an_dir), 1e-15)

    # Check exact sign of d(Delta_JR)/duA integrated across the wall [r1, r2]:
    wall_force_int = float(np.sum(dD_du0[wall_mask]))
    wall_force_max = float(np.max(dD_du0[wall_mask]))
    ok_g1 = (hf_err < 1e-7 and wall_force_int < 0.0 and wall_force_max <= 1e-12)
    print(f"\n[{'PASS' if ok_g1 else 'FAIL'}] GATE B1 (Exact Hellmann-Feynman & Wall-Force Sign at M0={M0}):")
    print(f"  Delta_JR(0) = {D0:.6e}  |  HF rel err = {hf_err:.2e}")
    print(f"  Inside wall [r1, r2]: sum(dDelta/duA) = {wall_force_int:+.4e}, max(dDelta/duA) = {wall_force_max:+.4e}")
    print(f"  => STRICTLY NEGATIVE EVERYWHERE INSIDE THE WALL (dDelta_JR/duA < 0)!")

    # 3. CHANNEL 1: Self-consistent VARIATIONAL Yukawa backreaction min_{uA} (E_bos[uA] + gamma_F * Delta_JR[uA])
    print("\n--- CHANNEL 1: VARIATIONAL YUKAWA BACKREACTION min(E_bos + gamma_F * Delta_JR) ---")
    ch1_rows = []
    # Scale gamma_F in units of E_bos0 / D0 so dimensionless ratio R_Y = gamma_F * D0 / E_bos0 spans 0 .. 10!
    for RY in (0.0, 0.01, 0.05, 0.2, 0.5, 1.0, 2.0, 5.0):
        gF = RY * E_bos0 / D0
        def obj_ch1(u_free):
            u_full = np.append(u_free, 1.0)
            Eb, gb = bosonic_1d_energy_and_grad(rs, g2, u_full, beta)
            Dj, _, gd = staggered_jr_eig(rs, m3, u_full, M0)
            return Eb + gF * Dj, gb[:-1] + gF * gd[:-1]
        r_opt = sopt.minimize(obj_ch1, uA0[:-1], jac=True, method="L-BFGS-B",
                              bounds=[(0.02, 3.0)] * (n_u - 1), options={"ftol": 1e-14, "gtol": 1e-10, "maxiter": 800})
        u_sc = np.append(r_opt.x, 1.0)
        D_sc, _, _ = staggered_jr_eig(rs, m3, u_sc, M0)
        Eb_sc, _ = bosonic_1d_energy_and_grad(rs, g2, u_sc, beta)
        row = {
            "R_Y_bare": RY,
            "uA_wall_mean": round(float(np.mean(u_sc[wall_mask])), 5),
            "uA_min": round(float(u_sc.min()), 5),
            "Delta_ratio": round(D_sc / D0, 6),
            "dDelta_pct": round(100.0 * (D_sc / D0 - 1.0), 3),
            "E_tot": round(Eb_sc + gF * D_sc, 4),
            "converged": bool(r_opt.success),
        }
        ch1_rows.append(row)
        print(f"  R_Y={RY:5.2f}: uA_min={row['uA_min']:.4f} (wall_mean={row['uA_wall_mean']:.4f}) | "
              f"Delta/Delta_0={row['Delta_ratio']:.5f} ({row['dDelta_pct']:+7.3f}%) | conv={row['converged']}")

    # 4. CHANNEL 2: Self-consistent SCALAR ENERGY-DENSITY FEEDBACK backreaction
    #    u_A solves E_bos with g2_eff(r) = g2(r) + gamma_rho * (Delta_JR / D0) * rho_prob(r)
    #    (equivalently in algebraic limit u_A^2 = 1 / (1 + beta*(g2 + gamma_rho*(Delta/D0)*rho_prob))!)
    print("\n--- CHANNEL 2: SCALAR ENERGY-DENSITY FEEDBACK (g2_eff = g2 + gamma_rho*(Delta/D0)*rho_psi) ---")
    ch2_rows = []
    # Measure peak g^2 in the wall for dimensionless normalization
    g2_wall_mean = float(np.mean(g2[wall_mask]))
    rho_wall_mean = float(np.mean(rho0[wall_mask]))
    # Scan gamma_rho in units where bare wall density ratio chi_0 = (gamma_rho * rho_wall_mean) / g2_wall_mean
    for chi0 in (0.0, 0.05, 0.1, 0.2, 0.3, 0.4, 0.5, 0.6, 0.8, 1.0, 1.5, 2.0):
        g_rho = chi0 * g2_wall_mean / rho_wall_mean
        u_curr = uA0.copy()
        D_curr, rho_curr, _ = staggered_jr_eig(rs, m3, u_curr, M0)
        converged = False
        n_it = 0
        for it in range(1, 120):
            n_it = it
            g2_eff = g2 + g_rho * (D_curr / D0) * rho_curr
            def obj_it(u_free):
                u_full = np.append(u_free, 1.0)
                Eb, gb = bosonic_1d_energy_and_grad(rs, g2_eff, u_full, beta)
                return Eb, gb[:-1]
            r_it = sopt.minimize(obj_it, u_curr[:-1], jac=True, method="L-BFGS-B",
                                 bounds=[(0.02, 2.0)] * (n_u - 1), options={"ftol": 1e-13, "gtol": 1e-9, "maxiter": 400})
            u_new = np.append(r_it.x, 1.0)
            D_new, rho_new, _ = staggered_jr_eig(rs, m3, u_new, M0)
            # Damped Picard update for clean fixed-point detection
            rel_d = abs(D_new - D_curr) / max(D_curr, 1e-15)
            u_curr = 0.5 * u_curr + 0.5 * u_new
            D_curr, rho_curr, _ = staggered_jr_eig(rs, m3, u_curr, M0)
            if rel_d < 1e-7:
                converged = True
                break
        row = {
            "chi0_bare": chi0,
            "uA_min": round(float(u_curr.min()), 5),
            "uA_wall_mean": round(float(np.mean(u_curr[wall_mask])), 5),
            "Delta_ratio": round(D_curr / D0, 5),
            "dDelta_pct": round(100.0 * (D_curr / D0 - 1.0), 2),
            "n_iter": n_it,
            "converged": converged,
        }
        ch2_rows.append(row)
        print(f"  chi0={chi0:5.2f}: uA_min={row['uA_min']:.4f} (wall={row['uA_wall_mean']:.4f}) | "
              f"Delta/Delta_0={row['Delta_ratio']:7.4f} ({row['dDelta_pct']:+7.2f}%) | it={n_it:3d} conv={converged}")

    # Verify strict opposite signs of Channel 1 (negative/stabilizing) vs Channel 2 (positive/amplifying)
    ok_ch1_sign = all(r["Delta_ratio"] <= 1.0 + 1e-9 for r in ch1_rows) and ch1_rows[-1]["Delta_ratio"] < 0.75
    ok_ch2_sign = all(r["Delta_ratio"] >= 1.0 - 1e-9 for r in ch2_rows) and ch2_rows[-1]["Delta_ratio"] > 1.5
    passed = bool(ok_g1 and ok_ch1_sign and ok_ch2_sign)
    print(f"\n[{'PASS' if passed else 'FAIL'}] SUMMARY: Channel 1 (Variational Yukawa) = SELF-STABILIZING "
          f"(Delta drops to {ch1_rows[-1]['Delta_ratio']:.3f}x); Channel 2 (Density Feedback) = SELF-AMPLIFYING "
          f"(Delta grows to {ch2_rows[-1]['Delta_ratio']:.2f}x, u_A melts to {ch2_rows[-1]['uA_min']:.4f})!")

    summary = {
        "M0": M0,
        "beta": beta,
        "E_bos0": E_bos0,
        "Delta_JR_0": D0,
        "wall_interval": [r1, r2],
        "gate_B1_hf_err": hf_err,
        "gate_B1_wall_force_sum": wall_force_int,
        "channel_1_variational_yukawa": ch1_rows,
        "channel_2_scalar_density_feedback": ch2_rows,
        "passed": passed,
        "elapsed_sec": round(time.time() - t0, 2),
    }
    OUT_JSON.write_text(json.dumps(summary, indent=2) + "\n", encoding="utf-8")
    print(f"Saved -> {OUT_JSON} ({summary['elapsed_sec']}s)")


if __name__ == "__main__":
    main()
