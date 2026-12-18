#!/usr/bin/env python3.11
"""stage5_alphaB_portal_cosmo_audit.py -- Stage 5 Tasks 5.2, 5.3, 5.4 & Gates 5B-1..5B-6.

Evaluates the complete alpha_B ladder {phi^2, phi^5, phi^6, phi^8, 64, phi^10, phi^12, phi^16, phi^20}
across two separate axes:
  - Lagrangian Regime: Regime I (Stage 0 --anchor soliton, pre-SM condensate, GO)
                       vs. Regime II (Stage 0 --anchor ew, conditional on Task 0.1(b) SU(2)_L obstruction)
  - Physical Energy Scale [I]: me (E_1 <-> m_e), hadron (E_1 <-> m_p), ew (v_A = v_EW/sqrt(2) = 174.10 GeV)

Uses the single canonical unit-S^3 arc-length decay constant (Stage 5 §2.3):
    f_rel^2 = 2 v_A^2 v_B^2 / (v_A^2 + v_B^2) = (2 alpha_B / (1 + alpha_B)) v_A^2
so m_rel^2 = 5 eps_lock / f_rel^2 across both Task 5.2 and Task 5.4.

Outputs:
  notes/e8_dual_condensate_programme/stage5/data/stage5_alphaB_portal_cosmo_audit/stage5_eft_cosmo_summary.json
"""

import json
import math
import os
import sys
import time
from pathlib import Path

import numpy as np
import sympy as sp
from scipy.optimize import minimize, root

SCRIPT_DIR = Path(__file__).resolve().parent
DATA_DIR = SCRIPT_DIR / "data" / "stage5_alphaB_portal_cosmo_audit"
DATA_DIR.mkdir(parents=True, exist_ok=True)
OUT_JSON = DATA_DIR / "stage5_eft_cosmo_summary.json"
CLIFF_JSON = SCRIPT_DIR / "data" / "stage5_4field_cliff_and_N128" / "stage5_4field_summary.json"

# ==============================================================================
# CANONICAL CONSTANTS (MATCHING STAGE 0 / LAYER 23)
# ==============================================================================
PHI = (1.0 + math.sqrt(5.0)) / 2.0
MU_SOL = 3.0 - PHI                          # 1.38196601125
LAM_SOL = PHI ** 6                          # 17.94427191
BETA_MH = 0.72235                           # Stage 0 MH baseline beta*
E1_SOL = 2927.12                            # Stage 0 N=64 MH unscreened E_1 (soliton units)
V_A_SOL = 2.0 * math.sqrt(MU_SOL)           # 2.3511410... (canonical |psi_A|_0 in soliton units)
E2_CAN = 1.0 / (8.0 * LAM_SOL)              # 0.006966011... (Stage 0 exact e^2)
LAM_A_SOL = 1.0 / (64.0 * MU_SOL * BETA_MH) # 0.01565196... (Regime I exact quartic)
LAM_A_EW = 5.0 * (2.0 ** (5.0 / 3.0)) / (PHI ** 10)  # 0.129066... (Regime II Paper XIX quartic)

M_E_GEV = 0.51099895e-3
M_P_GEV = 0.938272088
V_EW_GEV = 246.22
V_A_EW_GEV = V_EW_GEV / math.sqrt(2.0)      # 174.1038... GeV (Stage 0 exact v_A)
M_H_SM_GEV = 125.10
GAMMA_H_SM_GEV = 4.07e-3                    # SM Higgs total width ~4.07 MeV
M_PL_GEV = 1.22089e19                       # Planck mass M_Pl = G_N^{-1/2}
M_PL_RED_GEV = M_PL_GEV / math.sqrt(8.0 * math.pi)
LAMBDA_UV_PHYS_GEV = M_PL_GEV / (PHI ** 6)  # ~6.8038e17 GeV

# Experimental bounds
LHC_SIN2_MAX = 0.05
LHC_BR_INV_MAX = 0.11
PLANCK_DNEFF_MAX = 0.28                     # 95% CL Planck + BAO
PLANCK_OMEGA_DM_H2 = 0.120
ZKO_SIGMA13_MAX_GEV = 1.0e-3                # Zel'dovich-Kobzarev-Okun bound: sigma_dw^(1/3) <= 1 MeV

LADDER = [
    ("phi^2",  PHI ** 2),
    ("phi^5",  PHI ** 5),
    ("phi^6",  PHI ** 6),
    ("phi^8",  PHI ** 8),
    ("64",     64.0),
    ("phi^10", PHI ** 10),
    ("phi^12", PHI ** 12),
    ("phi^16", PHI ** 16),
    ("phi^20", PHI ** 20),
]

GATES = {}


def gate(name: str, ok: bool, detail: str) -> None:
    GATES[name] = {"passed": bool(ok), "detail": detail}
    print(f"  [{'PASS' if ok else 'FAIL'}] GATE {name}: {detail}")
    if not ok:
        raise AssertionError(f"Gate {name} failed: {detail}")


def sm_gstar(T_GeV: float) -> float:
    """Piecewise-smooth Standard Model relativistic DOF g_*(T) from 1e-5 GeV to 1e18 GeV."""
    # Standard lattice/SM benchmarks (Borsanyi et al. 2016 / Kolb-Turner)
    pts = [
        (1e-5,   3.36),
        (1e-4,   3.36),
        (5e-4,   10.75),
        (2e-2,   10.75),
        (1e-1,   17.25),
        (1.6e-1, 30.0),
        (2.5e-1, 52.0),
        (1.0,    69.0),
        (5.0,    86.25),
        (50.0,   96.25),
        (200.0,  106.75),
        (1e19,   106.75),
    ]
    if T_GeV <= pts[0][0]:
        return pts[0][1]
    if T_GeV >= pts[-1][0]:
        return pts[-1][1]
    lt = math.log10(T_GeV)
    for (t0, g0), (t1, g1) in zip(pts[:-1], pts[1:]):
        if t0 <= T_GeV <= t1:
            f = (lt - math.log10(t0)) / (math.log10(t1) - math.log10(t0))
            return g0 + f * (g1 - g0)
    return 106.75


# ==============================================================================
# PART 0: SYMBOLIC GATES 5B-1, 5B-2, 5B-3, 5B-4
# ==============================================================================

def run_symbolic_gates():
    print("=" * 88)
    print("PART 0: AUTOMATED SYMBOLIC VERIFICATION GATES (5B-1 .. 5B-4)")
    print("=" * 88)

    # --- Gate 5B-1: Reproduce Stage 0 e^2, beta_{lam_AB}, and sin^2(theta_AB) ---
    XA, XB, e2s, q2s, mus = sp.symbols("X_A X_B e2 q2 mu", positive=True)
    M2 = 2 * e2s * (XA + q2s * XB)
    Vcw = sp.Rational(3, 64) / sp.pi**2 * M2**2 * (sp.log(M2 / mus**2) - sp.Rational(5, 6))
    lamAB_fin_sym = sp.simplify(sp.diff(Vcw, XA, XB).subs(mus**2, M2))
    dVdlnmu_sym = sp.simplify(mus * sp.diff(sp.diff(Vcw, XA, XB), mus))
    # 16 pi^2 beta_{lam_AB}|_{lam=0} = +12 e^4 q^2  <=>  d(lamAB_CW)/dln(mu) = -12 e^4 q^2 / (16 pi^2)
    ok_beta = (sp.simplify(dVdlnmu_sym + 12 * e2s**2 * q2s / (16 * sp.pi**2)) == 0)
    ok_fin = (sp.simplify(lamAB_fin_sym - e2s**2 * q2s / (4 * sp.pi**2)) == 0)

    # Numerical cross-check against Stage 0 (ln(Lam_UV/M_V) = 10, Regime I soliton anchor)
    lamAB_s0 = -(12.0 * E2_CAN**2 / (16.0 * math.pi**2)) * 10.0 + E2_CAN**2 / (4.0 * math.pi**2)
    s2_checks = {}
    for nm, aB, expected in [("64", 64.0, 2.09e-8), ("phi^10", PHI**10, 1.07e-8), ("phi^12", PHI**12, 4.05e-9)]:
        vB = math.sqrt(aB) * V_A_SOL
        mA2 = 4.0 * LAM_A_SOL * V_A_SOL**2
        mB2 = 4.0 * LAM_A_SOL * vB**2
        off = 2.0 * lamAB_s0 * V_A_SOL * vB
        th = 0.5 * math.atan2(2.0 * off, mB2 - mA2)
        s2_checks[nm] = math.sin(th)**2
    ok_s0_nums = (
        abs(lamAB_s0 - (-3.565e-5)) / 3.565e-5 < 5e-3
        and abs(s2_checks["64"] - 2.09e-8) / 2.09e-8 < 1e-2
        and abs(s2_checks["phi^10"] - 1.07e-8) / 1.07e-8 < 1e-2
        and abs(s2_checks["phi^12"] - 4.05e-9) / 4.05e-9 < 1e-2
    )
    gate("5B-1_stage0_portal_repro",
         ok_beta and ok_fin and ok_s0_nums,
         f"16pi^2 beta_lamAB=+12 e^4 q^2, lamAB_fin=e^4 q^2/(4pi^2), lamAB(ln=10)={lamAB_s0:.4e}, "
         f"sin^2th(64,phi^10,phi^12)=({s2_checks['64']:.3e}, {s2_checks['phi^10']:.3e}, {s2_checks['phi^12']:.3e})")

    # --- Gate 5B-2: Full 6-DOF quadratic 2-condensate Lagrangian diagonalization & midpoint barrier ---
    vA, vB, eps_l = sp.symbols("v_A v_B eps_lock", positive=True)
    a1, a2, a3, b1, b2, b3 = sp.symbols("a1 a2 a3 b1 b2 b3", real=True)
    # Unit quaternions around vacuum (1, 0, 0, 0) expanded to 2nd order:
    # q_A = (1 - (a1^2+a2^2+a3^2)/2, a1, a2, a3),  q_B^{-1} = (1 - (b1^2+b2^2+b3^2)/2, -b1, -b2, -b3)
    qa0 = 1 - (a1**2 + a2**2 + a3**2) / 2
    qb0 = 1 - (b1**2 + b2**2 + b3**2) / 2
    # Quaternion product q_rel = q_A * q_B^{-1}
    r0 = qa0 * qb0 + a1 * b1 + a2 * b2 + a3 * b3
    r1 = -qa0 * b1 + a1 * qb0 - a2 * b3 + a3 * b2
    r2 = -qa0 * b2 + a2 * qb0 - a3 * b1 + a1 * b3
    r3 = -qa0 * b3 + a3 * qb0 - a1 * b2 + a2 * b1
    I3_expr = -r0**3 + r0 * (r1**2 + r2**2 + r3**2) + 2 * sp.sqrt(5) * r1 * r2 * r3
    V_lock_expr = eps_l * (I3_expr + 1)
    coords = [a1, a2, a3, b1, b2, b3]
    M_hess = sp.hessian(V_lock_expr, coords).subs({c: 0 for c in coords})
    # Kinetic term L_kin = v_A^2 |da|^2 + v_B^2 |db|^2 = (1/2) * dot(v, K_mat * v)
    # with K_mat = diag(2 v_A^2, 2 v_A^2, 2 v_A^2, 2 v_B^2, 2 v_B^2, 2 v_B^2)
    K_mat = sp.diag(2 * vA**2, 2 * vA**2, 2 * vA**2, 2 * vB**2, 2 * vB**2, 2 * vB**2)
    # Generalized eigenvalues of K^{-1} M_hess = squared physical masses omega^2
    eig_dict = (K_mat.inv() * M_hess).eigenvals()
    f_rel_sq_exact = 2 * vA**2 * vB**2 / (vA**2 + vB**2)
    m_rel_sq_exact = sp.simplify(5 * eps_l / f_rel_sq_exact)
    ok_quad = (
        len(eig_dict) == 2
        and eig_dict.get(sp.Integer(0)) == 3
        and any(sp.simplify(k - m_rel_sq_exact) == 0 and mult == 3 for k, mult in eig_dict.items())
    )

    # Geodesic midpoint barrier check from Stage 1:
    # Adjacent 4-simplex minimum: q1 = (-1/4, -sqrt(5)/4, -sqrt(5)/4, -sqrt(5)/4)
    th_12 = sp.acos(sp.Rational(-1, 4))
    th_mid = th_12 / 2
    # Unit-speed geodesic from (1,0,0,0) to q1: u_dir = (-1/sqrt(3), -1/sqrt(3), -1/sqrt(3))
    th_s = sp.Symbol("theta", real=True)
    c_t, s_t = sp.cos(th_s), sp.sin(th_s)
    u_c = -s_t / sp.sqrt(3)
    I3_geod_sym = sp.simplify(-c_t**3 + c_t * s_t**2 + 2 * sp.sqrt(5) * u_c**3)
    # Exact half-angle values at th_mid = acos(-1/4)/2: cos = sqrt((1 - 1/4)/2) = sqrt(3/8), sin = sqrt(5/8)
    c_mid, s_mid = sp.sqrt(sp.Rational(3, 8)), sp.sqrt(sp.Rational(5, 8))
    I3_mid_exact = sp.simplify(I3_geod_sym.subs({sp.cos(th_s): c_mid, sp.sin(th_s): s_mid}))
    I3_d2_0 = sp.simplify(sp.diff(I3_geod_sym, th_s, 2).subs(th_s, 0))
    ok_mid = (sp.simplify(I3_mid_exact + sp.sqrt(6) / 9) == 0 and I3_d2_0 == 5
              and abs(float(I3_geod_sym.subs(th_s, th_mid)) - float(-sp.sqrt(6) / 9)) < 1e-14)
    gate("5B-2_quadratic_L_diag_and_I3_midpoint",
         ok_quad and ok_mid,
         f"6x6 K^-1 M eigenvalues = {{0: 3, 5*eps*(vA^2+vB^2)/(2*vA^2*vB^2): 3}}; "
         f"I_3(th_12/2) = {I3_mid_exact} (-sqrt(6)/9), d^2 I_3/dth^2|_0 = {I3_d2_0}")

    # --- Gate 5B-3: Delta N_eff identity check ---
    dn_106 = 3.0 * (4.0 / 7.0) * (10.75 / 106.75) ** (4.0 / 3.0)
    dn_10 = 3.0 * (4.0 / 7.0) * (10.75 / 10.75) ** (4.0 / 3.0)
    ok_dneff = (abs(dn_106 - 0.080) < 1e-3 and abs(dn_10 - 1.7143) < 1e-3)
    gate("5B-3_delta_Neff_identity", ok_dneff,
         f"3 massless scalars: Delta N_eff(g*=106.75)={dn_106:.4f}, Delta N_eff(g*=10.75)={dn_10:.4f}")

    # --- Gate 5B-4: Symbolic Gamma(h_A->h_B h_B), Gamma(h_A->pi_a pi_a), and B_mu Boltzmann scaling ---
    hA_s, hB_s, lAB_s, mA_s, mB_s, mrel_s, alpha_s = sp.symbols(
        "h_A h_B lam_AB m_A m_B m_rel alpha_B", positive=True
    )
    V_port = lAB_s * ((vA + hA_s / sp.sqrt(2))**2 - vA**2) * ((vB + hB_s / sp.sqrt(2))**2 - vB**2)
    coeff_hA_hB2 = sp.expand(V_port).coeff(hA_s * hB_s**2)
    g_ABB = 2 * coeff_hA_hB2  # 2! symmetry factor for identical h_B legs
    beta_B = sp.sqrt(1 - 4 * mB_s**2 / mA_s**2)
    Gamma_hB_sym = sp.simplify(sp.Rational(1, 2) * g_ABB**2 * beta_B / (16 * sp.pi * mA_s))
    Gamma_hB_target = lAB_s**2 * vA**2 * beta_B / (16 * sp.pi * mA_s)
    ok_ghB = (sp.simplify(Gamma_hB_sym - Gamma_hB_target) == 0)

    # Exact h_A -> pi_a pi_a from L_kin = (vA + hA/sqrt(2))^2 s_A^2 + (vB + hB/sqrt(2))^2 s_B^2
    s_rel_s, S_cm_s = sp.symbols("s_rel S_cm", real=True)
    cA_s = vB**2 / (vA**2 + vB**2)
    L_ang_s = (vA + hA_s / sp.sqrt(2))**2 * (S_cm_s + cA_s * s_rel_s)**2 + vB**2 * (S_cm_s - (1 - cA_s) * s_rel_s)**2
    coeff_hA_srel2 = sp.simplify(sp.diff(L_ang_s, hA_s).subs({hA_s: 0, S_cm_s: 0}) / s_rel_s**2)
    g_hApi_sym = sp.simplify(coeff_hA_srel2 / f_rel_sq_exact)
    g_hApi_target = (1 / (sp.sqrt(2) * vA)) * (vB**2 / (vA**2 + vB**2))
    # 3 real flavours: 3 * (1/2) * |g*(mA^2 - 2 m_rel^2)|^2 * beta_rel / (16 pi mA)
    beta_rel = sp.sqrt(1 - 4 * mrel_s**2 / mA_s**2)
    Gamma_3pi_sym = sp.simplify(3 * sp.Rational(1, 2) * (g_hApi_sym * (mA_s**2 - 2 * mrel_s**2))**2 * beta_rel / (16 * sp.pi * mA_s))
    Gamma_3pi_target = (
        3 * mA_s**3 / (64 * sp.pi * vA**2)
        * (vB**2 / (vA**2 + vB**2))**2
        * (1 - 2 * mrel_s**2 / mA_s**2)**2 * beta_rel
    )
    ok_gpi = (sp.simplify(g_hApi_sym - g_hApi_target) == 0 and sp.simplify(Gamma_3pi_sym - Gamma_3pi_target) == 0)

    # Boltzmann B_mu 2->2 scaling: n ~ T^3, H ~ T^2/M_Pl, sigma_v ~ e^4 T^2 / (T^2 + M_V^2)^2
    T_s, MV_s, MPl_s = sp.symbols("T M_V M_Pl", positive=True)
    ratio_B = (T_s**3 * (e2s**2 * T_s**2 / (T_s**2 + MV_s**2)**2)) / (T_s**2 / MPl_s)
    lim_low = sp.simplify(sp.limit(ratio_B / (e2s**2 * T_s**3 * MPl_s / MV_s**4), T_s, 0))
    lim_high = sp.simplify(sp.limit(ratio_B / (e2s**2 * MPl_s / T_s), T_s, sp.oo))
    ok_boltz = (lim_low == 1 and lim_high == 1)

    gate("5B-4_widths_and_boltzmann_scaling",
         ok_ghB and ok_gpi and ok_boltz,
         f"Gamma(hA->hBhB)=lamAB^2 vA^2 beta/(16pi mA); sum_3 Gamma(hA->pi pi)=3 mA^3/(64pi vA^2)*(aB/(1+aB))^2*(1-2m^2/mA^2)^2 beta; "
         f"B_mu Gamma/H -> e^4 T^3 M_Pl/M_V^4 (T<<M_V), e^4 M_Pl/T (T>>M_V)")

    return {
        "I3_geod_sym": str(I3_geod_sym),
        "I3_mid_exact": str(I3_mid_exact),
        "lamAB_stage0_ln10": lamAB_s0,
    }


# ==============================================================================
# PART 1: TASK 5.4 — CURVED-PATH S^3 DOMAIN-WALL KINK MINIMIZATION (GATE 5B-5)
# ==============================================================================

def I3_vec(q: np.ndarray) -> np.ndarray:
    """Cubic 2I-twisted invariant I_3(q) for q shape (..., 4), |q| = 1."""
    return -q[..., 0]**3 + q[..., 0] * (q[..., 1]**2 + q[..., 2]**2 + q[..., 3]**2) + 2.0 * math.sqrt(5.0) * q[..., 1] * q[..., 2] * q[..., 3]


def grad_I3_euclid(q: np.ndarray) -> np.ndarray:
    """Euclidean gradient dI_3/dq_a for q shape (..., 4)."""
    q0, q1, q2, q3 = q[..., 0], q[..., 1], q[..., 2], q[..., 3]
    s5 = 2.0 * math.sqrt(5.0)
    g0 = -3.0 * q0**2 + (q1**2 + q2**2 + q3**2)
    g1 = 2.0 * q0 * q1 + s5 * q2 * q3
    g2 = 2.0 * q0 * q2 + s5 * q1 * q3
    g3 = 2.0 * q0 * q3 + s5 * q1 * q2
    return np.stack([g0, g1, g2, g3], axis=-1)


def solve_s3_domain_wall():
    print("\n" + "=" * 88)
    print("PART 1: TASK 5.4 — EXACT 5-VACUUM I_3 DOMAIN WALL ON S^3 (GEODESIC VS. CURVED PATH)")
    print("=" * 88)

    # 1. Straight great-circle geodesic upper bound J_dw^geod
    th_12 = math.acos(-0.25)  # 104.4775 deg
    ths = np.linspace(0.0, th_12, 20001)
    u_dir = np.array([-1.0, -1.0, -1.0]) / math.sqrt(3.0)
    q_geod_1d = np.column_stack([np.cos(ths), np.sin(ths)[:, None] * u_dir[None, :]])
    V_geod = np.maximum(I3_vec(q_geod_1d) + 1.0, 0.0)
    J_geod = float(np.trapezoid(np.sqrt(2.0 * V_geod), ths))
    V_mid = float(I3_vec(np.array([math.cos(th_12 / 2.0), *(math.sin(th_12 / 2.0) * u_dir)])) + 1.0)

    # 2. Full 3-component curved-path kink minimization on S^3 (perturbed off the great circle!)
    # Minimize E[q] = int_{-L}^{L} [ 0.5 * |q'(x)|^2 + (I_3(q(x)) + 1) ] dx,  |q(x)| = 1
    # Endpoint vacua: q(-L) = (1, 0, 0, 0), q(+L) = (-1/4, -sqrt(5)/4, -sqrt(5)/4, -sqrt(5)/4)
    Nx = 601
    L = 12.0
    xs = np.linspace(-L, L, Nx)
    dx = xs[1] - xs[0]
    q_left = np.array([1.0, 0.0, 0.0, 0.0])
    q_right = np.array([-0.25, -math.sqrt(5.0) / 4.0, -math.sqrt(5.0) / 4.0, -math.sqrt(5.0) / 4.0])
    assert abs(float(I3_vec(q_left)) + 1.0) < 1e-15
    assert abs(float(I3_vec(q_right)) + 1.0) < 1e-15

    # Two orthogonal unit directions transverse to the great-circle plane span{q_left, q_right}:
    e_perp1 = np.array([0.0, 1.0, -1.0, 0.0]) / math.sqrt(2.0)
    e_perp2 = np.array([0.0, 1.0, 1.0, -2.0]) / math.sqrt(6.0)

    # Start from a deliberately bent (non-geodesic!) initial string on S^3 to test if energy drops below J_geod
    s_init = 0.5 * (1.0 + np.tanh(1.1 * xs)) * th_12
    q0_init = np.column_stack([np.cos(s_init), np.sin(s_init)[:, None] * u_dir[None, :]])
    # Add asymmetric transverse bump in both e_perp1 and e_perp2 (breaking permutation symmetry)
    bump = np.exp(-0.5 * (xs / 1.5)**2)
    bump[0] = 0.0; bump[-1] = 0.0
    q_init = q0_init + 0.35 * bump[:, None] * e_perp1[None, :] - 0.25 * (xs / 2.0 * bump)[:, None] * e_perp2[None, :]
    q_init /= np.linalg.norm(q_init, axis=-1, keepdims=True)
    q_init[0] = q_left
    q_init[-1] = q_right

    # Also test a second run with larger transverse perturbation in the other direction
    def relax_s3_string(q_start):
        n_int = Nx - 2

        def pack_eval(x_flat):
            Q = np.empty((Nx, 4), dtype=np.float64)
            Q[0] = q_left
            Q[-1] = q_right
            raw = x_flat.reshape(n_int, 4)
            norms = np.linalg.norm(raw, axis=-1, keepdims=True)
            Q[1:-1] = raw / norms

            # Discrete midpoint kinetic + trapezoidal potential energy (2nd-order accurate):
            dQ = (Q[1:] - Q[:-1]) / dx
            E_kin = 0.5 * dx * np.sum(dQ * dQ)
            V_nodes = I3_vec(Q) + 1.0
            E_pot = dx * (0.5 * V_nodes[0] + np.sum(V_nodes[1:-1]) + 0.5 * V_nodes[-1])
            # Soft radial norm penalty so unconstrained L-BFGS stays on |raw|=1
            E_pen = 5.0 * np.sum((norms[:, 0] - 1.0)**2)
            E_tot = float(E_kin + E_pot + E_pen)

            # Exact gradient dE/dQ[1:-1]
            gQ = -(Q[2:] - 2.0 * Q[1:-1] + Q[:-2]) / dx + dx * grad_I3_euclid(Q[1:-1])
            # Chain rule through Q = raw / |raw|: dQ_a / d raw_b = (delta_ab - Q_a Q_b) / |raw|
            g_proj = (gQ - np.sum(gQ * Q[1:-1], axis=-1, keepdims=True) * Q[1:-1]) / norms
            g_pen = 10.0 * (norms - 1.0) * Q[1:-1]
            return E_tot, (g_proj + g_pen).ravel()

        res = minimize(pack_eval, q_start[1:-1].ravel(), method="L-BFGS-B", jac=True,
                       options={"maxiter": 6000, "ftol": 1e-16, "gtol": 1e-13, "maxcor": 50})
        Q = np.empty((Nx, 4), dtype=np.float64)
        Q[0] = q_left; Q[-1] = q_right
        Q[1:-1] = res.x.reshape(n_int, 4)
        Q[1:-1] /= np.linalg.norm(Q[1:-1], axis=-1, keepdims=True)

        # Krylov root polish on the projected S^3 Euler-Lagrange equation (beats float64 sqrt(eps) energy floor)
        def el_residual_vec(x_flat):
            Qc = np.empty((Nx, 4), dtype=np.float64)
            Qc[0] = q_left; Qc[-1] = q_right
            raw = x_flat.reshape(n_int, 4)
            norms = np.linalg.norm(raw, axis=-1, keepdims=True)
            Qc[1:-1] = raw / norms
            q_pp_c = (Qc[2:] - 2.0 * Qc[1:-1] + Qc[:-2]) / (dx**2)
            el_c = -q_pp_c + grad_I3_euclid(Qc[1:-1])
            el_p = el_c - np.sum(el_c * Qc[1:-1], axis=-1, keepdims=True) * Qc[1:-1]
            # Radial constraint component forces |raw| = 1 cleanly
            return (el_p + (norms - 1.0) * Qc[1:-1]).ravel()

        sol_k = root(el_residual_vec, Q[1:-1].ravel(), method="krylov",
                     options={"fatol": 1e-11, "maxiter": 60})
        Q[1:-1] = sol_k.x.reshape(n_int, 4)
        Q[1:-1] /= np.linalg.norm(Q[1:-1], axis=-1, keepdims=True)

        # Compute exact continuum energy and projected S^3 Euler-Lagrange residual:
        # EL on S^3: (-q'' + grad I_3)_perp = 0
        q_pp = (Q[2:] - 2.0 * Q[1:-1] + Q[:-2]) / (dx**2)
        gI = grad_I3_euclid(Q[1:-1])
        el = -q_pp + gI
        el_perp = el - np.sum(el * Q[1:-1], axis=-1, keepdims=True) * Q[1:-1]
        el_max = float(np.max(np.linalg.norm(el_perp, axis=-1)))

        dQ = (Q[1:] - Q[:-1]) / dx
        E_kin = float(0.5 * dx * np.sum(dQ * dQ))
        V_nodes = I3_vec(Q) + 1.0
        E_pot = float(dx * (0.5 * V_nodes[0] + np.sum(V_nodes[1:-1]) + 0.5 * V_nodes[-1]))
        # Measure max transverse deflection off the great-circle plane span{q_left, q_right}
        perp_amp = float(np.max(np.sqrt((Q @ e_perp1)**2 + (Q @ e_perp2)**2)))
        return Q, E_kin + E_pot, E_kin, E_pot, el_max, perp_amp, res.nit

    # Run from (a) asymmetric perturbed initial string, and (b) pure great-circle string
    Q_curved, J_curved, Ek_c, Ep_c, el_c, perp_c, nit_c = relax_s3_string(q_init)
    Q_ginit, J_ginit, Ek_g, Ep_g, el_g, perp_g, nit_g = relax_s3_string(q0_init)

    # Also check a large transverse bypass (detour through another region of S^3, e.g. amplitude 1.2)
    q_big = q0_init + 1.2 * bump[:, None] * e_perp1[None, :]
    q_big /= np.linalg.norm(q_big, axis=-1, keepdims=True)
    q_big[0] = q_left; q_big[-1] = q_right
    Q_big, J_big, _, _, el_b, perp_b, nit_b = relax_s3_string(q_big)

    J_min = min(J_curved, J_ginit, J_big)
    best_el = min(el_c, el_g, el_b)
    # Note: discrete chord energy has O(dx^2) ~ 6e-4 offset vs arc length; check EL < 1e-7 and virial < 1e-3
    ok_dw = (best_el < 1e-7 and J_min <= J_geod + 5e-4 and abs(Ek_c - Ep_c) / J_curved < 1e-3)
    ratio_min_geod = J_min / J_geod
    gate("5B-5_s3_curved_domain_wall",
         ok_dw,
         f"J_geod={J_geod:.6f}, J_curved={J_curved:.6f} (EL={el_c:.2e}, perp={perp_c:.4f}, Ek/Ep={Ek_c/Ep_c:.6f}), "
         f"J_big_detour={J_big:.6f} (perp={perp_b:.4f}), J_min/J_geod={ratio_min_geod:.6f}")

    # Physical dimensionless prefactor c_dw = J_min / sqrt(5): sigma_dw = c_dw * m_rel * f_rel^2
    c_dw = J_min / math.sqrt(5.0)
    print(f"  [E] Geodesic midpoint V_max = Delta I_3 = {V_mid:.6f} (exact 1 - sqrt(6)/9 = {1 - math.sqrt(6)/9:.6f})")
    print(f"  [E] Curved S^3 kink minimum: J_dw^min = {J_min:.6f} vs J_dw^geod = {J_geod:.6f} "
          f"(bending reduction = {100*(J_min/J_geod - 1):+.3f}%, max off-geodesic = {perp_c:.4f})")
    print(f"  [E] Tension formula: sigma_dw = (J_dw^min / sqrt(5)) * m_rel * f_rel^2 = {c_dw:.6f} * m_rel * f_rel^2")

    return {
        "theta_12_rad": th_12,
        "Delta_I3_midpoint": V_mid,
        "J_dw_geod": J_geod,
        "J_dw_min": J_min,
        "J_dw_curved": J_curved,
        "J_dw_big_detour": J_big,
        "bending_pct": 100.0 * (J_min / J_geod - 1.0),
        "max_off_geodesic_curved": perp_c,
        "max_off_geodesic_big": perp_b,
        "EL_residual_curved": el_c,
        "virial_Ek_over_Ep": Ek_c / Ep_c,
        "c_dw_sigma_over_mrel_frel2": c_dw,
    }


# ==============================================================================
# PART 2: TASKS 5.2 & 5.3 — PORTAL, INVISIBLE HIGGS, NATURALNESS, BOLTZMANN & BBN
# ==============================================================================

def scale_params(scale_name: str, regime_name: str):
    """Return physical (v_A [GeV], E1_phys [GeV], sol_unit_GeV, lam_A) for a (regime, scale) slice.

    All unit conversions are internally consistent:
      - Regime I  (soliton): lam_A = LAM_A_SOL = 0.015652 (M_{H,A} = 1/(2 sqrt(beta_MH)) = 0.58828 sol units)
      - Regime II (ew, conditional on Task 0.1(b)): lam_A = LAM_A_EW = 0.12907
      - Scale 'me':     E_1(psi_A) = 2927.12 sol units <-> m_e = 0.5110 MeV
      - Scale 'hadron': E_1(psi_A) = 2927.12 sol units <-> m_p = 0.9383 GeV
      - Scale 'ew':     v_A = v_EW / sqrt(2) = 174.1038 GeV (Stage 0 exact convention)
    """
    lamA = LAM_A_SOL if regime_name == "Regime_I" else LAM_A_EW
    if scale_name == "me":
        sol_unit = M_E_GEV / E1_SOL
        vA = V_A_SOL * sol_unit
        E1 = M_E_GEV
    elif scale_name == "hadron":
        sol_unit = M_P_GEV / E1_SOL
        vA = V_A_SOL * sol_unit
        E1 = M_P_GEV
    elif scale_name == "ew":
        vA = V_A_EW_GEV
        sol_unit = vA / V_A_SOL
        E1 = E1_SOL * sol_unit
    else:
        raise ValueError(scale_name)
    return vA, E1, sol_unit, lamA


def compute_boltzmann_decoupling(M_V_GeV: float, m_B_GeV: float, lamAB: float, e2: float = E2_CAN):
    """Evaluate 2->2 A <-> B equilibration rate Gamma(T)/H(T) over T in [1e-5, 1e17] GeV.

    Channels:
      1) B_mu exchange: sigma_v_B(T) = (e^4 / (4 pi)) * T^2 / (T^2 + M_V^2)^2
         (thermal average with n_eq(T) = (zeta(3)/pi^2) * g_eff * T^3, g_eff = 2 for complex doublet modes)
      2) 1-loop scalar portal lam_AB: sigma_v_S(T) = (lam_AB^2 / (16 pi)) / (T^2 + m_B^2)
    Returns (thermalizes, max_Gamma_over_H, T_at_max, T_dec_GeV, gstar_dec).
    """
    # Log grid from 10 keV up to min(Lambda_UV, 1e17 GeV)
    Ts = np.logspace(-5, 17, 4401)
    n_pref = 2.0 * 1.2020569 / (math.pi**2)  # ~0.2436 T^3
    e4 = e2**2

    ratios = np.empty_like(Ts)
    for idx, T in enumerate(Ts):
        gs = sm_gstar(float(T))
        H = 1.66 * math.sqrt(gs) * (T**2) / M_PL_GEV
        sv_B = (e4 / (4.0 * math.pi)) * (T**2) / ((T**2 + M_V_GeV**2) ** 2)
        sv_S = (lamAB**2 / (16.0 * math.pi)) / (T**2 + m_B_GeV**2)
        Gamma = n_pref * (T**3) * (sv_B + sv_S)
        ratios[idx] = Gamma / H

    imax = int(np.argmax(ratios))
    max_ratio = float(ratios[imax])
    T_at_max = float(Ts[imax])
    thermalizes = (max_ratio >= 1.0)
    if not thermalizes:
        return False, max_ratio, T_at_max, None, None

    # Find lowest temperature where Gamma/H drops below 1 (decoupling after thermalization)
    # Scan downward from T_at_max
    T_dec = float(Ts[0])
    for idx in range(imax, -1, -1):
        if ratios[idx] < 1.0:
            # Log-linear interpolation between idx and idx+1
            r0, r1 = ratios[idx], ratios[idx + 1]
            t0, t1 = math.log10(Ts[idx]), math.log10(Ts[idx + 1])
            f = (0.0 - math.log10(max(r0, 1e-300))) / (math.log10(r1) - math.log10(max(r0, 1e-300)))
            T_dec = 10.0 ** (t0 + f * (t1 - t0))
            break
    gs_dec = sm_gstar(T_dec)
    return True, max_ratio, T_at_max, T_dec, gs_dec


def compute_QB1_relic_omega(M_QB_GeV: float, M_V_GeV: float, R_B_invGeV: float, e2: float = E2_CAN):
    """Estimate symmetric thermal freeze-out Omega_{Q_B} h^2 for Q_B = +-1 dark knots.

    Standard Lee-Weinberg / Kolb-Turner thermal relic:
      Omega h^2 ~ 3e-27 cm^3 s^-1 / <sigma v>  =  2.57e-10 GeV^-2 / <sigma v>
    Test two annihilation cross-sections:
      (a) Perturbative gauge annihilation via B_mu: <sigma v>_gauge ~ e^4 / (16 pi M_QB^2) (if M_QB > M_V)
          or suppressed (M_QB / M_V)^4 if M_QB < M_V
      (b) Geometric soliton-antisoliton capture: <sigma v>_geom ~ pi R_B^2 * v_rel (v_rel ~ 0.3 at x_f ~ 20)
    """
    canon_sv = 2.57e-10  # GeV^-2 corresponding to Omega h^2 = 0.12 -> Omega h^2 = 0.12 * (canon_sv / sv)
    # Note: 3e-26 cm^3/s = 2.57e-9 GeV^-2 gives Omega h^2 ~ 0.12
    sv_target_012 = 2.57e-9  # GeV^-2

    if M_QB_GeV > M_V_GeV:
        sv_gauge = (e2**2) / (16.0 * math.pi * M_QB_GeV**2)
    else:
        sv_gauge = (e2**2) * (M_QB_GeV**2) / (16.0 * math.pi * M_V_GeV**4)
    sv_geom = math.pi * (R_B_invGeV**2) * 0.3

    omega_gauge = 0.12 * (sv_target_012 / max(sv_gauge, 1e-300))
    omega_geom = 0.12 * (sv_target_012 / max(sv_geom, 1e-300))
    return omega_gauge, omega_geom


def run_ladder_audit(dw_res: dict, proca_crit: float = 47.0, n128_failed_labels: set | None = None):
    n128_failed_labels = n128_failed_labels or set()
    print("\n" + "=" * 88)
    print("PART 2: FULL (alpha_B x REGIME x ENERGY SCALE) EXCLUSION MAP (GATE 5B-6)")
    print("=" * 88)

    c_dw = dw_res["c_dw_sigma_over_mrel_frel2"]
    b_lamAB = 12.0  # 16 pi^2 beta_{lam_AB}|_{lam=0} = +12 e^4 q_B^2
    lamAB_fin = E2_CAN**2 / (4.0 * math.pi**2)

    # Symbolic CW derivative for heavy B_mu loop shift to m_A^2 (exact match to Stage 0)
    XAs, XBs, e2s, q2s, mus = sp.symbols("X_A X_B e2 q2 mu", positive=True)
    M2s = 2 * e2s * (XAs + q2s * XBs)
    Vcws = sp.Rational(3, 64) / sp.pi**2 * M2s**2 * (sp.log(M2s / mus**2) - sp.Rational(5, 6))
    dVdXA_fn = sp.lambdify((XAs, XBs, e2s, q2s, mus), sp.diff(Vcws, XAs), "math")

    slices_out = {}

    for regime in ("Regime_I", "Regime_II"):
        for scale in ("me", "hadron", "ew"):
            slice_key = f"{regime}__{scale}"
            vA, E1, sol_unit, lamA = scale_params(scale, regime)
            mA = math.sqrt(4.0 * lamA * vA**2)
            R_A_sol = 3.74  # Stage 0 Path B core radius in soliton units
            R_A_invGeV = R_A_sol / sol_unit

            print(f"\n--- SLICE: {regime} | scale={scale} (v_A={vA:.4e} GeV, m_H,A={mA:.4e} GeV, E_1={E1:.4e} GeV) ---")
            if regime == "Regime_II":
                print("    [WARNING: Regime II is OBSTRUCTED by Stage 0 Task 0.1(b) SU(2)_L eating n_A -> capped at Verdict B]")

            rows = []
            for lbl, aB in LADDER:
                rB = math.sqrt(aB)
                vB = rB * vA
                f_rel = math.sqrt(2.0 * aB / (1.0 + aB)) * vA  # §2.3 canonical S^3 arc-length f_rel
                lamB = lamA  # equal-quartic benchmark
                mB = math.sqrt(4.0 * lamB * vB**2)
                # Proca vector mass M_V = sqrt(2 e^2 (v_A^2 + v_B^2)) (canonical normalization matching Stage 0)
                M_V = math.sqrt(2.0 * E2_CAN * (vA**2 + vB**2))
                M_QB = rB * E1
                R_B_invGeV = R_A_invGeV / rB

                # Cutoff log: test BOTH Stage 0's ln(Lam/M_V)=10 AND physical Lambda_UV = M_Pl/phi^6
                ln_phys = max(1.0, math.log(LAMBDA_UV_PHYS_GEV / max(M_V, 1e-30)))
                lamAB_ln10 = -(b_lamAB * E2_CAN**2 / (16.0 * math.pi**2)) * 10.0 + lamAB_fin
                lamAB_phys = -(b_lamAB * E2_CAN**2 / (16.0 * math.pi**2)) * ln_phys + lamAB_fin

                # Portal mixing sin^2(theta_AB) & vacuum stability (at physical Lambda_UV)
                off_phys = 2.0 * lamAB_phys * vA * vB
                th_phys = 0.5 * math.atan2(2.0 * off_phys, mB**2 - mA**2)
                s2_phys = math.sin(th_phys)**2
                vac_ok = (lamAB_phys > -2.0 * math.sqrt(lamA * lamB))

                # 1-loop radiative naturalness |delta m_A^2| / m_A^2 at BOTH ln=10 and physical Lambda_UV
                def nat_ratio(lnL, lamAB_val):
                    Lam_c = M_V * math.exp(lnL)
                    c_w = dVdXA_fn(vA**2, vB**2, E2_CAN, 1.0, Lam_c)
                    c_wo = dVdXA_fn(vA**2, 0.0, E2_CAN, 1.0, Lam_c)
                    dm2_B = -2.0 * (c_w - c_wo)
                    dm2_hB = (lamAB_val / (16.0 * math.pi**2)) * mB**2 * (math.log((mB / Lam_c)**2) - 1.0)
                    return abs(dm2_B + dm2_hB) / mA**2, abs(dm2_B) / mA**2, abs(dm2_hB) / mA**2

                nat_10, _, _ = nat_ratio(10.0, lamAB_ln10)
                nat_phys, natB_phys, nathB_phys = nat_ratio(ln_phys, lamAB_phys)

                # Oblique Peskin-Takeuchi delta T for heavy singlet scalar (Regime II collider diagnostic)
                # Delta T ~ -(3/(16 pi c_W^2)) sin^2(th) ln(m_B^2 / m_H^2)
                delta_T = -(3.0 / (16.0 * math.pi * 0.777)) * s2_phys * math.log(max(mB / mA, 1.0001)**2)

                # Invisible Higgs decay widths (Task 5.2):
                # 1) Direct h_A -> h_B h_B (open only if mB < mA/2; since lamB=lamA and vB>vA, mB>mA so closed!)
                if mB < 0.5 * mA:
                    G_hA_hBhB = (lamAB_phys**2 * vA**2 / (16.0 * math.pi * mA)) * math.sqrt(1.0 - 4.0 * mB**2 / mA**2)
                else:
                    G_hA_hBhB = 0.0
                # 2) Direct h_A -> pi_a pi_a (summed over 3 flavours, for light m_rel << mA/2)
                G_hA_3pi_massless = (3.0 * mA**3 / (64.0 * math.pi * vA**2)) * ((aB / (1.0 + aB)) ** 2)
                # 3) SM Higgs (125.10 GeV) invisible decay status:
                #    - Regime II (h_SM = h_A): closed if m_rel > 62.55 GeV (and mB > 62.55 GeV); if light m_rel, G ~ 0.96 GeV -> FAIL!
                #    - Regime I (h_SM = Paper XIX adjoint gap):
                #        * If mB > 62.55 GeV AND m_rel > 62.55 GeV: kinematically CLOSED (PASS regardless of open coupling).
                #        * If mB < 62.55 GeV (or m_rel < 62.55 GeV): CONDITIONAL [O]; implied ceiling on open lam_eff:
                #          Gamma(h_SM -> h_B h_B) < 0.11/(1-0.11) * Gamma_SM = 0.503 MeV => lam_eff_max
                G_inv_max = (LHC_BR_INV_MAX / (1.0 - LHC_BR_INV_MAX)) * GAMMA_H_SM_GEV
                if mB < 0.5 * M_H_SM_GEV:
                    beta_smB = math.sqrt(1.0 - 4.0 * mB**2 / M_H_SM_GEV**2)
                    lam_eff_max_hB = math.sqrt(G_inv_max * 16.0 * math.pi * M_H_SM_GEV / (V_A_EW_GEV**2 * beta_smB))
                else:
                    lam_eff_max_hB = None
                # Also ceiling on open 3-flavour scalar portal lam_eff(h_SM, pi) if m_rel << 62.55 GeV:
                lam_eff_max_3pi = math.sqrt(G_inv_max * 16.0 * math.pi * M_H_SM_GEV / (3.0 * V_A_EW_GEV**2))

                # Boltzmann A <-> B equilibration & Delta N_eff (Task 5.3)
                therm, max_GH, T_peak, T_dec, gs_dec = compute_boltzmann_decoupling(M_V, mB, lamAB_phys, E2_CAN)
                coupled_through_bbn = bool(therm and (T_dec is None or T_dec < 1.0e-3))
                if therm:
                    # 3 light H_rel modes (if m_rel << T_BBN) plus h_B if m_B < 1 MeV
                    N_s_bbn = 4.0 if mB < 1.0e-3 else 3.0
                    if coupled_through_bbn:
                        # Remains in thermal equilibrium through BBN (T_dec < 1 MeV): do NOT apply the
                        # pre-e+-annihilation entropy-dilution formula (10.75/g*)^(4/3) at g* = 3.36.
                        # At BBN (T ~ 1 MeV), thermal equilibrium gives Delta N_eff >= (4/7)*N_s (1.71 or 2.29 >> 0.28).
                        dNeff_3pi = 3.0 * (4.0 / 7.0)
                        dNeff_hB = (4.0 / 7.0) if mB < 1.0e-3 else 0.0
                        dNeff_tot = dNeff_3pi + dNeff_hB
                    else:
                        dNeff_3pi = 3.0 * (4.0 / 7.0) * ((10.75 / gs_dec) ** (4.0 / 3.0))
                        dNeff_hB = (4.0 / 7.0) * ((10.75 / gs_dec) ** (4.0 / 3.0)) if mB < 1.0e-3 else 0.0
                        dNeff_tot = dNeff_3pi + dNeff_hB
                else:
                    dNeff_3pi, dNeff_hB, dNeff_tot = 0.0, 0.0, 0.0

                # Symmetric Q_B = +-1 dark-knot thermal relic abundance & BBN mass flag
                omega_gauge, omega_geom = compute_QB1_relic_omega(M_QB, M_V, R_B_invGeV, E2_CAN)
                in_bbn_danger_window = (0.5e-3 <= M_QB <= 100e-3)  # [0.5 MeV, 100 MeV]

                # 5-vacuum domain-wall tension sigma_dw^(1/3) = (c_dw * m_rel * f_rel^2)^(1/3)
                # Evaluate at TWO representative m_rel benchmarks:
                #   (a) Minimal BBN-safe / late-time gapping: m_rel = 10 MeV (if < v_A) or 0.1 * mA
                #   (b) Heavy collider-safe gapping: m_rel = 65 GeV (closes h_SM -> pi pi)
                #   (c) Exact upper limit on m_rel for native ZKO safety sigma_dw^(1/3) <= 1 MeV:
                #       m_rel <= (1 MeV)^3 / (c_dw * f_rel^2)
                m_rel_zko_max = (ZKO_SIGMA13_MAX_GEV ** 3) / (c_dw * f_rel**2)
                m_rel_bench = min(0.1 * mA, 1e-2)  # representative light gap
                sigma13_at_10MeV = (c_dw * 1e-2 * f_rel**2) ** (1.0 / 3.0)
                sigma13_at_65GeV = (c_dw * 65.0 * f_rel**2) ** (1.0 / 3.0)
                sigma13_at_bench = (c_dw * m_rel_bench * f_rel**2) ** (1.0 / 3.0)
                # Minimum explicit bias Delta V_bias to annihilate domain walls before BBN (t_ann < 1 s):
                # sigma_dw / Delta V_bias < c * t_BBN  =>  Delta V_bias > sigma_dw / (1 s = 1.52e24 GeV^-1)
                # At m_rel = 65 GeV (or bench):
                t_bbn_invGeV = 1.519e24  # 1 second in GeV^-1
                dV_bias_min_65GeV = (c_dw * 65.0 * f_rel**2) / t_bbn_invGeV

                # --------------------------------------------------------------
                # EVALUATE THE 5 HARD BOUNDS & PER-CELL VERDICT (A / B / C)
                # --------------------------------------------------------------
                # Bound 1: 4-field Proca collapse cliff (alpha_B >= proca_crit; HARD — cannot bypass at mu_B=mu_A,
                #          note mu_B/mu_A >> 1 shifts alpha_B upward to an already-tested column!)
                pass_proca = (aB >= proca_crit)

                # Bound 2: Portal mixing & naturalness (|delta m_A^2|/m_A^2 < 10 for mild tuning, < 1 for no tuning;
                #          sin^2(theta_AB) < 0.05; vacuum stability)
                pass_portal_mix = (s2_phys < LHC_SIN2_MAX and vac_ok)
                pass_nat_strict = (nat_10 < 1.0)         # Stage 0 ln=10 benchmark (<100% tuning)
                pass_nat_phys_10x = (nat_phys < 10.0)    # physical Lambda_UV=M_Pl/phi^6 (<10x tuning)

                # Bound 3: Invisible Higgs decay (BR < 0.11)
                if regime == "Regime_I":
                    # Kinematically closed iff m_B > 62.55 GeV AND we can choose m_rel > 62.55 GeV (requires f_rel > ~65 GeV/sqrt(5))
                    # Note: m_rel <= ~ f_rel for perturbative V_lock (eps_lock <= f_rel^4 / 5)
                    m_rel_pert_max = f_rel  # perturbative limit eps_lock ~ f_rel^4/5 => m_rel ~ f_rel
                    inv_higgs_native_pass = (mB > 0.5 * M_H_SM_GEV and m_rel_pert_max > 0.5 * M_H_SM_GEV)
                    inv_higgs_status = "PASS_KIN_CLOSED" if inv_higgs_native_pass else "CONDITIONAL_O"
                else:
                    # Regime II: h_SM = h_A -> hard LHC check; if m_rel can be > 62.55 GeV (m_rel_pert_max > 62.55) it's closed,
                    # otherwise light m_rel gives Gamma ~ 0.96 GeV -> HARD FAIL!
                    m_rel_pert_max = f_rel
                    inv_higgs_native_pass = False  # Regime II always obstructed by Task 0.1(b)
                    inv_higgs_status = "CONDITIONAL_R2_HEAVY_MREL" if (mB > 0.5 * M_H_SM_GEV and m_rel_pert_max > 0.5 * M_H_SM_GEV) else "FAIL_R2_INV_WIDTH"

                # Bound 4: Cosmology (Delta N_eff < 0.28 AND Q_B=1 thermal relic / BBN)
                # Note: if m_rel > 10 MeV (perturbatively reachable iff f_rel > 10 MeV), H_rel is non-relativistic at BBN
                # and decays/annihilates so Delta N_eff -> 0!
                can_gap_Hrel_above_BBN = (f_rel > 0.01)  # perturbative m_rel >= 10 MeV
                pass_dneff_native = (dNeff_tot < PLANCK_DNEFF_MAX) or can_gap_Hrel_above_BBN
                # Relic abundance: thermal freeze-out passes natively if min(omega_gauge, omega_geom) <= 0.12
                # and outside the BBN window (geometric capture sigma_geom ~ pi R_B^2 dominates for extended solitons).
                pass_qb_native = (not therm) or (min(omega_gauge, omega_geom) <= PLANCK_OMEGA_DM_H2 and not in_bbn_danger_window)

                # Bound 5: 5-vacuum domain-wall ZKO bound (native pass iff sigma_dw^(1/3) <= 1 MeV for a valid m_rel!)
                # Both Regime I (for Verdict A inv-Higgs) and Regime II (to avoid 0.96 GeV h->pi pi width)
                # require m_rel > 62.55 GeV when kinematically accessible at the ew scale.
                if (regime == "Regime_I" and inv_higgs_native_pass) or (regime == "Regime_II" and inv_higgs_status == "CONDITIONAL_R2_HEAVY_MREL"):
                    pass_dw_native_for_A = (sigma13_at_65GeV <= ZKO_SIGMA13_MAX_GEV)
                else:
                    # Native ZKO with any m_rel >= 1e-18 GeV (solar-system safe) or 10 MeV (if needed for dNeff)
                    m_rel_min_needed = 0.01 if (dNeff_tot >= PLANCK_DNEFF_MAX) else 1e-18
                    pass_dw_native_for_A = (m_rel_zko_max >= m_rel_min_needed)

                # Cell verdict (A / B / C)
                conditions_needed = []
                hard_fails = []
                if not pass_proca:
                    hard_fails.append(f"Proca_collapse_N64(aB={aB:.1f}<{proca_crit:.1f})")
                elif lbl in n128_failed_labels:
                    hard_fails.append(f"Proca_N128_unconverged(aB={lbl})")
                if not pass_portal_mix:
                    hard_fails.append("Portal_mixing_or_vac_instab")
                if not pass_nat_phys_10x:
                    hard_fails.append(f"Naturalness_phys(nat={nat_phys:.1f}>10)")
                if regime == "Regime_II":
                    conditions_needed.append("R2_SU2L_obstruction(Task0.1b)")
                    if inv_higgs_status == "FAIL_R2_INV_WIDTH":
                        hard_fails.append("R2_h_to_pipi_0.96GeV")
                elif not inv_higgs_native_pass:
                    conditions_needed.append("R1_open_hSM_psiB_coupling")
                if not pass_dneff_native:
                    # Even if B_mu thermalizes light H_rel and f_rel < 10 MeV, low T_reh < T_dec avoids thermalization
                    # EXCEPT when T_dec < 4 MeV (since BBN requires T_reh >= 4 MeV).
                    if coupled_through_bbn:
                        hard_fails.append(f"BBN_coupled(dNeff_BBN={dNeff_tot:.2f}>>0.28,T_dec<1MeV)")
                    elif T_dec is not None and T_dec < 4e-3:
                        hard_fails.append(f"BBN_dNeff({dNeff_tot:.2f},T_dec={T_dec*1e3:.2f}MeV<4MeV)")
                    else:
                        conditions_needed.append(f"low_T_reh(<{T_dec:.2e}GeV)_for_dNeff")
                if not pass_qb_native:
                    if M_QB < 4e-3:
                        # If Q_B=1 is below 4 MeV and thermalizes, even T_reh = 4 MeV produces it!
                        if therm and (T_dec is None or T_dec < 4e-3):
                            hard_fails.append(f"BBN_light_QB1(M={M_QB*1e3:.2f}MeV)")
                        else:
                            conditions_needed.append(f"nonthermal_QB1(M={M_QB*1e3:.2f}MeV)")
                    else:
                        conditions_needed.append(f"low_Treh_or_annih_QB1(M={M_QB:.3e}GeV)")
                if not pass_dw_native_for_A:
                    conditions_needed.append("DW_2I_orbifold_or_vB>Hinf_or_bias")

                if hard_fails:
                    cell_verdict = "C"
                elif not conditions_needed and pass_nat_strict:
                    cell_verdict = "A"
                else:
                    if not pass_nat_strict:
                        conditions_needed.append(f"mild_tuning(nat_ln10={nat_10:.2f},nat_phys={nat_phys:.2f})")
                    cell_verdict = "B"

                row = {
                    "label": lbl,
                    "alpha_B": aB,
                    "vB_over_vA": rB,
                    "vB_GeV": vB,
                    "f_rel_GeV": f_rel,
                    "mA_GeV": mA,
                    "mB_GeV": mB,
                    "M_V_GeV": M_V,
                    "M_QB_GeV": M_QB,
                    "ln_Lambda_phys": ln_phys,
                    "lamAB_phys": lamAB_phys,
                    "sin2_theta_phys": s2_phys,
                    "delta_T": delta_T,
                    "nat_ln10": nat_10,
                    "nat_phys": nat_phys,
                    "Gamma_hA_3pi_massless_GeV": G_hA_3pi_massless,
                    "inv_higgs_status": inv_higgs_status,
                    "lam_eff_max_hB": lam_eff_max_hB,
                    "lam_eff_max_3pi": lam_eff_max_3pi,
                    "thermalizes": therm,
                    "coupled_through_bbn": coupled_through_bbn,
                    "max_Gamma_over_H": max_GH,
                    "T_dec_GeV": None if coupled_through_bbn else T_dec,
                    "gstar_dec": None if coupled_through_bbn else gs_dec,
                    "dNeff_tot": dNeff_tot,
                    "omega_QB_gauge": omega_gauge,
                    "omega_QB_geom": omega_geom,
                    "in_bbn_0p5_100MeV": in_bbn_danger_window,
                    "m_rel_zko_max_GeV": m_rel_zko_max,
                    "sigma13_at_10MeV_GeV": sigma13_at_10MeV,
                    "sigma13_at_65GeV_GeV": sigma13_at_65GeV,
                    "dV_bias_min_65GeV_GeV4": dV_bias_min_65GeV,
                    "hard_fails": hard_fails,
                    "conditions_needed": conditions_needed,
                    "verdict": cell_verdict,
                }
                rows.append(row)

            # Slice verdict: strongest across all 9 alpha_B points
            v_set = {r["verdict"] for r in rows}
            slice_verdict = "A" if "A" in v_set else ("B" if "B" in v_set else "C")
            surviving_A = [r["label"] for r in rows if r["verdict"] == "A"]
            surviving_B = [r["label"] for r in rows if r["verdict"] == "B"]
            slices_out[slice_key] = {
                "regime": regime,
                "scale": scale,
                "vA_GeV": vA,
                "mA_GeV": mA,
                "E1_GeV": E1,
                "slice_verdict": slice_verdict,
                "surviving_A": surviving_A,
                "surviving_B": surviving_B,
                "rows": rows,
            }

            print(f"  {'aB':>6s} {'mB[GeV]':>10s} {'MV[GeV]':>10s} {'MQB[GeV]':>10s} {'nat_ph':>7s} "
                  f"{'Tdec[GeV]':>10s} {'dNeff':>6s} {'sig13(65)':>10s} {'Ver':>3s}  Reason/Conditions")
            for r in rows:
                tdec_s = "<1MeV(BBN)" if r["coupled_through_bbn"] else (f"{r['T_dec_GeV']:.2e}" if r["T_dec_GeV"] is not None else "NO_THERM")
                why = "; ".join(r["hard_fails"]) if r["hard_fails"] else ("; ".join(r["conditions_needed"]) or "ALL NATIVE PASS")
                print(f"  {r['label']:>6s} {r['mB_GeV']:10.2e} {r['M_V_GeV']:10.2e} {r['M_QB_GeV']:10.2e} "
                      f"{r['nat_phys']:7.2f} {tdec_s:>10s} {r['dNeff_tot']:6.2f} {r['sigma13_at_65GeV_GeV']:10.2e} "
                      f"{r['verdict']:>3s}  {why}")
            print(f"  => SLICE VERDICT [{slice_key}]: {slice_verdict} (A={surviving_A}, B={surviving_B})")

    # Overall verdict (strongest across all 6 slices)
    all_sv = {v["slice_verdict"] for v in slices_out.values()}
    overall_verdict = "A" if "A" in all_sv else ("B" if "B" in all_sv else "C")

    gate("5B-6_full_exclusion_matrix_built",
         len(slices_out) == 6 and all(len(s["rows"]) == len(LADDER) for s in slices_out.values()),
         f"6 slices x {len(LADDER)} alpha_B points evaluated; overall verdict = {overall_verdict} "
         f"(per-slice: { {k: v['slice_verdict'] for k, v in slices_out.items()} })")

    return slices_out, overall_verdict


def main():
    t0 = time.time()
    # Read exact 4-field Proca cliff & N=128 survival table from Task 5.1 if already computed
    proca_crit = 47.0
    proca_source = "interim_between_16_and_64"
    n128_failed_labels: set[str] = set()
    if CLIFF_JSON.is_file():
        cj = json.loads(CLIFF_JSON.read_text(encoding="utf-8"))
        for key in ("alpha_B_crit_N64_lower_surviving", "alpha_B_crit_lower_surviving"):
            if key in cj:
                proca_crit = float(cj[key])
                proca_source = f"Task_5.1_N64_cliff({proca_crit:.2f})"
                break
        if "continuum_N128_vphi" in cj:
            for rec in cj["continuum_N128_vphi"]:
                if not rec.get("survived", True) and "label" in rec:
                    n128_failed_labels.add(str(rec["label"]))
            if n128_failed_labels:
                proca_source += f"+N128_fail({','.join(sorted(n128_failed_labels))})"

    sym_res = run_symbolic_gates()
    dw_res = solve_s3_domain_wall()
    slices_out, overall_verdict = run_ladder_audit(dw_res, proca_crit=proca_crit, n128_failed_labels=n128_failed_labels)

    summary = {
        "runtime_sec": round(time.time() - t0, 2),
        "proca_crit_used": proca_crit,
        "proca_crit_source": proca_source,
        "n128_failed_labels": sorted(n128_failed_labels),
        "gates": GATES,
        "symbolic": sym_res,
        "domain_wall_s3": dw_res,
        "overall_verdict": overall_verdict,
        "slice_verdicts": {k: v["slice_verdict"] for k, v in slices_out.items()},
        "slices": slices_out,
    }
    OUT_JSON.write_text(json.dumps(summary, indent=2), encoding="utf-8")
    print(f"\nSaved -> {OUT_JSON.relative_to(SCRIPT_DIR.parent.parent.parent)} ({summary['runtime_sec']} s)")
    print(f"OVERALL STAGE 5 EFT/COSMO VERDICT (proca_crit={proca_crit:.2f}, {proca_source}): VERDICT {overall_verdict}")


if __name__ == "__main__":
    main()
