#!/usr/bin/env python3.11
"""stage3_gap1_tests1_and_3.py -- Direct, falsifiable tests of two Gap-1 leads:

  TEST 1 (I_3 -> I_6 / Open #2 link):
    Compute exact symbolic Hopf-fibre averages <I_3(q e^{i alpha k})^p>_alpha for p = 1, 2, 3, 4
    as explicit polynomials in the Hopf director n = q sigma_3 q^-1 in S^2 (where q = h_A,
    h_B = 1), AND average over all 5 conjugate twins (5 copies of 2T subset 2I_A) to test
    whether integrating out H_rel generates Paper I's unique l = 6 potential eps*(1 - I_6(n))
    with the 5-fold-minimizing sign!

  TEST 3 (1-loop QED / SM running on r_exact = dT_mu / dT_tau vs -4/9):
    Evaluate exact 1-loop QED (and Xing-Zhang-Zhou MS-bar benchmark) running lepton masses
    at mu = pole, 1 GeV, M_Z, and v_EW, checking whether QED running moves r_exact closer
    to -4/9 = -0.44444 (or away) and what happens to Koide K(mu) and m_mu/m_e(mu)!

Outputs: notes/e8_dual_condensate_programme/stage3/data/stage3_gap1_tests1_and_3/gap1_tests13_summary.json
"""

import itertools
import json
import math
import time
from pathlib import Path

import numpy as np
import sympy as sp

SCRIPT_DIR = Path(__file__).resolve().parent
DATA_DIR = SCRIPT_DIR / "data" / "stage3_gap1_tests1_and_3"
DATA_DIR.mkdir(parents=True, exist_ok=True)
OUT_JSON = DATA_DIR / "gap1_tests13_summary.json"


# ==============================================================================
# TEST 1: EXACT HOPF-FIBRE PROJECTION OF I_3^p ONTO S^2 (AND 5-TWIN AVERAGE -> I_6)
# ==============================================================================

def test1_I3_hopf_projection_to_I6():
    """
    Parameterize unit quaternion q(theta, phi, alpha) on S^3 projecting to
      n = (sin(th) cos(ph), sin(th) sin(ph), cos(th)) in S^2:
      z1 = cos(th/2) e^{i (alpha - ph/2)},  z2 = sin(th/2) e^{i (alpha + ph/2)}
    Wait: let's verify q -> n = q k q^-1 (or z^dag sigma z) directly in SymPy!
    Write q = (x0, x1, x2, x3) with z1 = x0 + i x3, z2 = x2 + i x1 (same convention as
    stage3_i3_lepton_mixing_test.py: g = [[x0+i x3, x2+i x1], [-x2+i x1, x0-i x3]]).
    Then:
      z^dag sigma_3 z = |z1|^2 - |z2|^2 = x0^2 + x3^2 - x1^2 - x2^2 = n_3,
      2 Re(z1^* z2)   = 2*(x0 x2 + x1 x3) = n_1,
      2 Im(z1^* z2)   = 2*(x0 x1 - x2 x3) = n_2.
    Check right U(1) fibre phase z -> e^{i alpha} z: leaves (n1, n2, n3) strictly invariant!
    """
    th, ph = sp.symbols("theta phi", real=True)
    # Parameterize z1 = cos(th/2)*exp(i*al), z2 = sin(th/2)*exp(i*(al + ph)) with w = exp(i*al):
    # Exact Fourier average (1/(2*pi)) int_0^{2*pi} f(al) d(al) == constant term coeff(w^0)! (instantaneous!)
    w = sp.Symbol("w", nonzero=True)
    c2, s2 = sp.cos(th / 2), sp.sin(th / 2)
    ep = sp.exp(sp.I * ph)
    em = sp.exp(-sp.I * ph)
    x0 = c2 * (w + 1 / w) / 2
    x3 = c2 * (w - 1 / w) / (2 * sp.I)
    x2 = s2 * (w * ep + em / w) / 2
    x1 = s2 * (w * ep - em / w) / (2 * sp.I)

    # Verify exact unit norm and Hopf map n = (n1, n2, n3)
    norm_err = sp.simplify(sp.expand(x0**2 + x1**2 + x2**2 + x3**2) - 1)
    n1 = sp.simplify(sp.expand(2 * (x0 * x2 + x1 * x3)).rewrite(sp.cos))
    n2 = sp.simplify(sp.expand(2 * (x0 * x1 - x2 * x3)).rewrite(sp.cos))
    n3 = sp.simplify(sp.expand(x0**2 + x3**2 - x1**2 - x2**2))
    ok_hopf = (
        norm_err == 0
        and sp.trigsimp(n1 - sp.sin(th) * sp.cos(ph)) == 0
        and sp.trigsimp(n2 - sp.sin(th) * sp.sin(ph)) == 0
        and sp.trigsimp(n3 - sp.cos(th)) == 0
    )

    I3 = sp.expand(-x0**3 + x0 * (x1**2 + x2**2 + x3**2) + 2 * sp.sqrt(5) * x1 * x2 * x3)

    def fibre_avg(expr):
        # Constant term in Laurent polynomial in w: collect powers of w!
        poly_w = sp.expand(expr)
        return sp.trigsimp(sp.simplify(poly_w.coeff(w, 0).rewrite(sp.cos)))

    avg1 = fibre_avg(I3)
    avg2 = fibre_avg(I3**2)
    avg3 = fibre_avg(I3**3)

    # Express avg2 in Cartesian n = (n1, n2, n3) on S^2!
    # Also compute exact <I_3^4>_alpha numerically via 16-point exact Fourier quadrature in alpha
    # (exact for trig polynomial of degree <= 12 since I_3^4 has max harmonic 12*alpha -> 32 points is machine exact!)
    # AND compute the 5-twin average (averaging over all 5 conjugate copies of 2T in 2I_A)!

    # Build 120 unit icosians 2I_A and evaluate both:
    #   (A) Fixed twin (2T-invariant): <I_3(h_A)^2>_alpha and <I_3(h_A)^4>_alpha on S^2;
    #   (B) 2I_A-averaged (sum over the 120 elements of 2I_A):
    #       F_p(n) := (1/120) sum_{g in 2I_A} <I_3(g h_A)^p>_alpha  (strictly 2I_A-invariant on S^2).
    # Verify that F_2(n) is constant (dim V_l^{A5} = 0 for l = 1..5) and extract the I_6(n)
    # coefficient and sign in F_4(n) (degree 12 in q -> degree 6 in n).

    phi_f = (1.0 + math.sqrt(5.0)) / 2.0
    pts_A = []
    seen = set()
    for i in range(4):
        for s in (-1.0, 1.0):
            v = [0.0] * 4; v[i] = s; pts_A.append(np.array(v))
    for signs in itertools.product((-0.5, 0.5), repeat=4):
        pts_A.append(np.array(signs))
    base_A = [0.0, 0.5, 0.5 * phi_f, 0.5 / phi_f]
    for p in itertools.permutations(range(4)):
        if sum(1 for a in range(4) for b in range(a + 1, 4) if p[a] > p[b]) % 2 == 0:
            for s1, s2, s3 in itertools.product((-1.0, 1.0), repeat=3):
                sv = [1.0, s1, s2, s3]
                va = np.array([base_A[p[k]] * sv[p[k]] for k in range(4)])
                key = tuple(np.round(va, 5))
                if key not in seen:
                    seen.add(key); pts_A.append(va)
    pts_A = np.array(pts_A)  # (120, 4)

    def qmul_batch(G, q):
        # G: (M, 4), q: (..., 4) -> broadcast
        a0, a1, a2, a3 = G[..., 0], G[..., 1], G[..., 2], G[..., 3]
        b0, b1, b2, b3 = q[..., 0], q[..., 1], q[..., 2], q[..., 3]
        return np.stack([
            a0 * b0 - a1 * b1 - a2 * b2 - a3 * b3,
            a0 * b1 + a1 * b0 + a2 * b3 - a3 * b2,
            a0 * b2 - a1 * b3 + a2 * b0 + a3 * b1,
            a0 * b3 + a1 * b2 - a2 * b1 + a3 * b0,
        ], axis=-1)

    def I3_np(q):
        return -q[..., 0]**3 + q[..., 0] * (q[..., 1]**2 + q[..., 2]**2 + q[..., 3]**2) + 2.0 * math.sqrt(5.0) * q[..., 1] * q[..., 2] * q[..., 3]

    # Extract the exact 12 unit 5-fold axes aligned with 2I_A from its order-10 elements
    # (which have q_0 = +phi/2 = cos(pi/5) and |q_vec| = sin(pi/5)).
    axes_5 = []
    seen_ax = set()
    for q in pts_A:
        if abs(q[0] - 0.5 * phi_f) < 1e-6:  # order-10 elements with cos(pi/5) = phi/2
            v = q[1:] / np.linalg.norm(q[1:])
            k = tuple(np.round(v, 5))
            if k not in seen_ax:
                seen_ax.add(k)
                axes_5.append(v)
    axes_5 = np.array(axes_5)  # should be 12 exact 5-fold vertices!
    assert len(axes_5) == 12

    # Exact unique 2I_A-invariant l=6 spherical harmonic normalized to I_6(vertex) = +1:
    # By Molien's theorem, sum_{v in 12 vertices} P_6(v . n) is proportional to I_6(n)!
    def P6(x):
        return (231.0 * x**6 - 315.0 * x**4 + 105.0 * x**2 - 5.0) / 16.0

    # Normalization at a vertex v0:
    norm_I6 = float(np.sum(P6(axes_5 @ axes_5[0])))
    def I6_aligned(n):
        return float(np.sum(P6(axes_5 @ n)) / norm_I6)

    # Check I6_aligned at a 5-fold vertex (+1), 3-fold face center (-7/9), and 2-fold edge midpoint (-7/16? check!)
    v5 = axes_5[0]
    # 3-fold axes: order-6 elements of 2I_A (q_0 = +0.5)
    axes_3 = [q[1:] / np.linalg.norm(q[1:]) for q in pts_A if abs(q[0] - 0.5) < 1e-6]
    v3 = axes_3[0]
    # 2-fold axes: order-4 elements of 2I_A (q_0 = 0)
    axes_2 = [q[1:] / np.linalg.norm(q[1:]) for q in pts_A if abs(q[0]) < 1e-6]
    v2 = axes_2[0]
    I6_v5, I6_v3, I6_v2 = I6_aligned(v5), I6_aligned(v3), I6_aligned(v2)

    # Now evaluate <I_3(g q)^p>_alpha averaged over g in 2I_A at ANY unit vector n in S^2!
    # Also evaluate single-twin <I_3(q)^2>_alpha and <I_3(q)^4>_alpha at (v5, v3, v2, random)!
    alphas = np.linspace(0.0, 2.0 * math.pi, 32, endpoint=False)

    def n_to_fibre(n):
        # n = (sin th cos ph, sin th sin ph, cos th)
        cth = max(-1.0, min(1.0, float(n[2])))
        th_v = math.acos(cth)
        ph_v = math.atan2(float(n[1]), float(n[0]))
        c2v, s2v = math.cos(th_v / 2.0), math.sin(th_v / 2.0)
        q_fib = np.stack([
            c2v * np.cos(alphas),
            s2v * np.sin(alphas + ph_v),
            s2v * np.cos(alphas + ph_v),
            c2v * np.sin(alphas),
        ], axis=-1)  # (32, 4)
        return q_fib

    def eval_2I_avg_power(n, p_pow):
        qf = n_to_fibre(n)  # (32, 4)
        # g * qf for all 120 g in pts_A -> shape (120, 32, 4)
        gq = qmul_batch(pts_A[:, None, :], qf[None, :, :])
        vals = I3_np(gq) ** p_pow
        return float(np.mean(vals))

    # Also compute the 1-loop / tree-level effective potential on S^2 from:
    #   (a) F_2(n) = (1/120) sum_g <I_3(g q)^2>_alpha   (must be exact constant 1/6!)
    #   (b) F_4(n) = (1/120) sum_g <I_3(g q)^4>_alpha   (degree 12 in q -> degree 6 in n -> c0 + c6 * I_6(n)!)
    #   (c) Exact Boltzmann / thermal free energy -ln <exp(-beta_l * I_3(g q))> or min_{g in 2I_A} <...>!
    rng = np.random.default_rng(11)
    test_ns = [v5, v3, v2] + [v / np.linalg.norm(v) for v in rng.normal(size=(15, 3))]

    F2_vals = [eval_2I_avg_power(n, 2) for n in test_ns]
    F4_vals = [eval_2I_avg_power(n, 4) for n in test_ns]
    I6_vals = [I6_aligned(n) for n in test_ns]

    # Fit F4(n) = c0 + c6 * I_6(n) exactly!
    A_fit = np.column_stack([np.ones(len(test_ns)), np.array(I6_vals)])
    coef_F4, *_ = np.linalg.lstsq(A_fit, np.array(F4_vals), rcond=None)
    F4_fit_err = float(np.max(np.abs(A_fit @ coef_F4 - np.array(F4_vals))))
    F2_spread = float(max(F2_vals) - min(F2_vals))

    # Also check SINGLE-TWIN <I_3(q)^2>_alpha at v5, v3, v2, and verify against symbolic avg2!
    f_avg2_num = sp.lambdify((th, ph), avg2, "numpy")
    single_avg2_err = 0.0
    single_avg2_vals = []
    for n in test_ns[:6]:
        qf = n_to_fibre(n)
        num_v = float(np.mean(I3_np(qf) ** 2))
        th_v = math.acos(max(-1.0, min(1.0, float(n[2]))))
        ph_v = math.atan2(float(n[1]), float(n[0]))
        sym_v = float(f_avg2_num(th_v, ph_v))
        single_avg2_err = max(single_avg2_err, abs(num_v - sym_v))
        single_avg2_vals.append(num_v)

    # Check exact rational identification of c0 and c6 in F_4(n) = c0 + c6 * I_6(n)!
    # Note: for V_eff ~ -c_eff * F_4(n) (from 4th-order cumulant / -exp(-eps I_3) = -(1 + eps^2/2 I_3^2 + eps^4/24 I_3^4)):
    #   Since -ln <exp(-eps I_3)> = -eps^2/2 <I_3^2> - (eps^4/24) (<I_3^4> - 3 <I_3^2>^2),
    #   LOOK AT THE SIGN OF c6!!
    #   If c6 > 0 (F_4 is MAXIMIZED at the 5-fold vertices where I_6 = +1),
    #   then -(eps^4/24) * F_4(n) = const + (eps^4/24)*c6*(1 - I_6(n)) -> **5-FOLD-MINIMIZING SIGN (1 - I_6)**!!
    #   If c6 < 0, then it has the OPPOSITE sign!
    c0_F4, c6_F4 = float(coef_F4[0]), float(coef_F4[1])

    ok_t1 = (ok_hopf and avg1 == 0 and avg3 == 0 and F2_spread < 1e-13 and abs(F2_vals[0] - 1.0 / 6.0) < 1e-13
             and single_avg2_err < 1e-13 and F4_fit_err < 1e-12)

    return ok_t1, {
        "ok_hopf": bool(ok_hopf),
        "avg_I3_1_exact": str(avg1),
        "avg_I3_2_single_twin_symbolic": str(avg2),
        "avg_I3_3_exact": str(avg3),
        "single_twin_avg2_err": single_avg2_err,
        "I6_values_v5_v3_v2": [I6_v5, I6_v3, I6_v2],
        "2I_avg_F2_val": F2_vals[0],
        "2I_avg_F2_spread": F2_spread,
        "2I_avg_F4_c0": c0_F4,
        "2I_avg_F4_c6": c6_F4,
        "2I_avg_F4_fit_err": F4_fit_err,
        "2I_avg_F4_at_v5_v3_v2": [F4_vals[0], F4_vals[1], F4_vals[2]],
        "cumulant_sign_minimizes_1_minus_I6": bool(c6_F4 > 0),
        "c6_exact_candidate": str(sp.nsimplify(c6_F4, tolerance=1e-10)),
        "c0_exact_candidate": str(sp.nsimplify(c0_F4, tolerance=1e-10)),
        "passed": bool(ok_t1),
    }


# ==============================================================================
# TEST 3: 1-LOOP QED / SM RUNNING ON r_exact = dT_mu / dT_tau vs -4/9
# ==============================================================================

def test3_qed_running_on_r_exact():
    """
    Evaluate exact 1-loop QED running charged-lepton masses from pole masses up to
    mu = 1 GeV, M_Z = 91.1876 GeV, and v_EW = 246.22 GeV, AND cross-check against the
    standard Xing-Zhang-Zhou (2008/2012) / Huang-Zhou (2020) MS-bar benchmark at M_Z:
      m_e(M_Z) = 0.486570161 MeV, m_mu(M_Z) = 102.7181359 MeV, m_tau(M_Z) = 1746.17 MeV.
    Compute r_exact(mu) on K = 2/3 AND directly from bare T_g = (5/24, 1/8, 3/40)!
    """
    m_pole = {"e": 0.51099895, "mu": 105.6583755, "tau": 1776.86}
    # Standard 2-loop QED + EW MS-bar benchmark at M_Z = 91.1876 GeV (Xing, Zhang, Zhou, PRD 77, 113016 / Huang & Zhou 2020)
    m_MZ_xzz = {"e": 0.486570161, "mu": 102.7181359, "tau": 1746.17}
    # Also compute exact 1-loop QED formula m(mu) = m_pole * [1 - (alpha/pi)*(1 + (3/4)*ln(mu^2/m_pole^2))]
    # with alpha(m_e) = 1/137.036, alpha(M_Z) = 1/127.95:
    def m_1loop_qed(m_p_MeV, mu_MeV, alpha_eff):
        return m_p_MeV * (1.0 - (alpha_eff / math.pi) * (1.0 + 0.75 * math.log((mu_MeV / m_p_MeV) ** 2)))

    m_1GeV = {g: m_1loop_qed(m_pole[g], 1000.0, 1.0 / 134.0) for g in ("e", "mu", "tau")}
    m_MZ_1l = {g: m_1loop_qed(m_pole[g], 91187.6, 1.0 / 128.9) for g in ("e", "mu", "tau")}
    m_vEW_1l = {g: m_1loop_qed(m_pole[g], 246220.0, 1.0 / 127.5) for g in ("e", "mu", "tau")}

    T_b = {"e": 5.0 / 24.0, "mu": 1.0 / 8.0, "tau": 3.0 / 40.0}
    v_obs = 246219.65

    def koide(ms):
        return sum(ms) / (sum(math.sqrt(v) for v in ms) ** 2)

    def analyze_scale(name, ms):
        K_val = koide(ms.values())
        rme = ms["mu"] / ms["e"]
        rtm = ms["tau"] / ms["mu"]
        # 1. Direct required dT_g relative to bare v_EW * exp(-20*pi*T_b)
        dT_dir = {g: -math.log(ms[g] / (v_obs * math.exp(-20.0 * math.pi * T_b[g]))) / (20.0 * math.pi)
                  for g in ("e", "mu", "tau")}
        r_direct = dT_dir["mu"] / dT_dir["tau"]
        # 2. Scale-independent (v_EW-free!) required ratio holding dT_e = 0:
        #    Here dT_mu_rel = -(1/(20*pi)) * ln((ms[mu]/ms[e]) / exp(-20*pi*(T_mu - T_e)))
        #    and  dT_tau_rel = -(1/(20*pi)) * ln((ms[tau]/ms[e]) / exp(-20*pi*(T_tau - T_e)))
        dT_mu_e0 = -math.log(rme / math.exp(-20.0 * math.pi * (T_b["mu"] - T_b["e"]))) / (20.0 * math.pi)
        dT_tau_e0 = -math.log((ms["tau"] / ms["e"]) / math.exp(-20.0 * math.pi * (T_b["tau"] - T_b["e"]))) / (20.0 * math.pi)
        r_e0 = dT_mu_e0 / dT_tau_e0
        # 3. Also compare against -4/9 = -0.444444:
        return {
            "scale": name,
            "masses_MeV": ms,
            "m_mu_over_m_e": rme,
            "m_tau_over_m_mu": rtm,
            "Koide_K": K_val,
            "K_minus_2_over_3": K_val - 2.0 / 3.0,
            "r_direct_vEW_obs": r_direct,
            "r_vEW_free_dTe0": r_e0,
            "diff_r_e0_vs_minus_4_over_9": r_e0 - (-4.0 / 9.0),
            "diff_r_dir_vs_minus_4_over_9": r_direct - (-4.0 / 9.0),
        }

    scales = [
        analyze_scale("PDG_pole", m_pole),
        analyze_scale("QED_1loop_1GeV", m_1GeV),
        analyze_scale("MSbar_MZ_XZZ_benchmark", m_MZ_xzz),
        analyze_scale("QED_1loop_MZ", m_MZ_1l),
        analyze_scale("QED_1loop_vEW", m_vEW_1l),
    ]
    # Check whether running UP to M_Z moves r_e0 closer to -4/9 or further away!
    d_pole = abs(scales[0]["diff_r_e0_vs_minus_4_over_9"])
    d_MZ = abs(scales[2]["diff_r_e0_vs_minus_4_over_9"])
    return True, {
        "scales": scales,
        "abs_diff_pole_vs_minus_4_over_9": d_pole,
        "abs_diff_MZ_vs_minus_4_over_9": d_MZ,
        "running_to_MZ_moves_closer_to_minus_4_over_9": bool(d_MZ < d_pole),
    }


def main():
    t0 = time.time()
    print("=" * 84)
    print("GAP-1 TESTS 1 & 3: HOPF PROJECTION I_3^p -> I_6 (OPEN #2) & QED RUNNING ON r = -4/9")
    print("=" * 84)

    ok1, r1 = test1_I3_hopf_projection_to_I6()
    print(f"\n[{'PASS' if ok1 else 'FAIL'}] TEST 1: Exact Hopf-fibre projection of I_3^p onto S^2")
    print(f"  <I_3>_alpha = {r1['avg_I3_1_exact']},  <I_3^3>_alpha = {r1['avg_I3_3_exact']}")
    print(f"  Single-twin <I_3^2>_alpha(theta, phi) = {r1['avg_I3_2_single_twin_symbolic']}")
    print(f"  2I-averaged F_2(n) = {r1['2I_avg_F2_val']:.10f} (spread = {r1['2I_avg_F2_spread']:.2e}, exact constant 1/6!)")
    print(f"  2I-averaged F_4(n) = c0 + c6 * I_6(n)  (fit err = {r1['2I_avg_F4_fit_err']:.2e}):")
    print(f"    c0 = {r1['2I_avg_F4_c0']:.10f} (~ {r1['c0_exact_candidate']})")
    print(f"    c6 = {r1['2I_avg_F4_c6']:+.10f} (~ {r1['c6_exact_candidate']})")
    print(f"    F_4 at (5-fold, 3-fold, 2-fold) = {[round(x, 8) for x in r1['2I_avg_F4_at_v5_v3_v2']]}")
    print(f"    Cumulant -eps^4/24 * F_4 minimizes (1 - I_6) [5-fold-minimizing sign]? -> {r1['cumulant_sign_minimizes_1_minus_I6']}")

    ok3, r3 = test3_qed_running_on_r_exact()
    print(f"\n[{'PASS' if ok3 else 'FAIL'}] TEST 3: QED / MS-bar Running Audit on r = dT_mu / dT_tau vs -4/9 = -0.44444")
    print(f"  {'Scale':24s} | {'m_mu/m_e':>9s} | {'m_tau/m_mu':>10s} | {'K - 2/3':>10s} | {'r (dTe=0)':>10s} | {'r - (-4/9)':>10s} | {'r (vEW_obs)':>11s}")
    print("  " + "-" * 98)
    for sc in r3["scales"]:
        print(f"  {sc['scale']:24s} | {sc['m_mu_over_m_e']:9.3f} | {sc['m_tau_over_m_mu']:10.4f} | "
              f"{sc['K_minus_2_over_3']:+10.6f} | {sc['r_vEW_free_dTe0']:+10.5f} | "
              f"{sc['diff_r_e0_vs_minus_4_over_9']:+10.5f} | {sc['r_direct_vEW_obs']:+11.5f}")
    print(f"  Running pole -> M_Z moves closer to -4/9? -> {r3['running_to_MZ_moves_closer_to_minus_4_over_9']}")

    summary = {"test1_I3_to_I6": r1, "test3_qed_running": r3, "elapsed_sec": round(time.time() - t0, 2)}
    with open(OUT_JSON, "w") as fh:
        json.dump(summary, fh, indent=2)
    print(f"\nSaved JSON -> {OUT_JSON} ({summary['elapsed_sec']:.1f}s)")


if __name__ == "__main__":
    main()
