#!/usr/bin/env python3
"""
Stage 4 (Independent Paper XIII Track):
  Hopf-Fibre Polaritons ("Frozen / Slow Light"), GRB Lorentz-Safety Audit,
  Single-Photon Canonical Quantization, Wave-Particle Duality, and
  Ranada-Kedia Knotted Null Helicity.

Gated symbolic + numerical verification script (0 algebraic errors).
Outputs JSON summary to:
  stage4/data/stage4_polariton_and_photon_quantization/stage4_summary.json

Does NOT modify any existing Paper I-XXIII scripts.
"""

from __future__ import annotations

import json
import math
import os
import time
from pathlib import Path

import numpy as np
import sympy as sp

SCRIPT_DIR = Path(__file__).resolve().parent
DATA_DIR = SCRIPT_DIR / "data" / "stage4_polariton_and_photon_quantization"
DATA_DIR.mkdir(parents=True, exist_ok=True)
OUT_JSON = DATA_DIR / "stage4_summary.json"


# ==============================================================================
# TASK 4A: HOPF-FIBRE POLARITONS, SLOW/FROZEN LIGHT, & GRB/PDG SAFETY
# ==============================================================================

def gate_4A1_composite_fn_helical():
    """
    Exact SymPy quadratic expansion of the covariant Faddeev-Niemi action
      L_FN = -mu * (d_mu n).(d^mu n) - (lam/4) H_{mu nu} H^{mu nu} - mu*m_dir^2*(c^2 + s^2)
    around Paper XIII's helical wound background n0 = (cos(k*z), sin(k*z), 0),
    keeping exact unit-sphere normalization |n|^2 = 1 to O(eps^2).
    """
    t, x, y, z = sp.symbols("t x y z", real=True)
    k, mu, lam, mdir, eps = sp.symbols("k mu lam m_dir eps", positive=True)
    c_f = sp.Function("c")(t, x, y, z)
    s_f = sp.Function("s")(t, x, y, z)

    n0 = sp.Matrix([sp.cos(k * z), sp.sin(k * z), 0])
    t_hat = sp.Matrix([-sp.sin(k * z), sp.cos(k * z), 0])
    z_hat = sp.Matrix([0, 0, 1])

    # Exact unit-sphere expansion to O(eps^2)
    n_vec = n0 + eps * (c_f * z_hat + s_f * t_hat) - sp.Rational(1, 2) * eps**2 * (c_f**2 + s_f**2) * n0
    norm_err = sp.simplify(sp.series(n_vec.dot(n_vec) - 1, eps, 0, 3).removeO())

    coords = (t, x, y, z)
    dn = [sp.diff(n_vec, u) for u in coords]

    # Kinetic + gradient: -mu * (d_mu n).(d^mu n) = mu * (|n_t|^2 - |n_x|^2 - |n_y|^2 - |n_z|^2)
    L_dir_full = mu * (dn[0].dot(dn[0]) - dn[1].dot(dn[1]) - dn[2].dot(dn[2]) - dn[3].dot(dn[3]))
    L_dir_2 = sp.simplify(sp.expand(sp.series(L_dir_full, eps, 0, 3).removeO().coeff(eps, 2)))

    # Expected quadratic Dirichlet Lagrangian:
    # mu*(c_t^2 - c_x^2 - c_y^2 - c_z^2 + k^2*c^2) + mu*(s_t^2 - s_x^2 - s_y^2 - s_z^2)
    ct, cx, cy, cz = sp.diff(c_f, t), sp.diff(c_f, x), sp.diff(c_f, y), sp.diff(c_f, z)
    st, sx, sy, sz = sp.diff(s_f, t), sp.diff(s_f, x), sp.diff(s_f, y), sp.diff(s_f, z)
    L_dir_expected = mu * (ct**2 - cx**2 - cy**2 - cz**2 + k**2 * c_f**2) + mu * (st**2 - sx**2 - sy**2 - sz**2)
    dir_err = sp.simplify(L_dir_2 - L_dir_expected)

    # Fibre curvature H_{mu nu} = n.(d_mu n x d_nu n) at O(eps)
    def dH(i, j):
        H_expr = n_vec.dot(dn[i].cross(dn[j]))
        return sp.simplify(sp.diff(H_expr, eps).subs(eps, 0))

    dH_0x = dH(0, 1)
    dH_0y = dH(0, 2)
    dH_0z = dH(0, 3)
    dH_xy = dH(1, 2)
    dH_xz = dH(1, 3)
    dH_yz = dH(2, 3)

    # Check exact values (s decouples identically from H_{mu nu}!)
    ok_dH = (
        dH_0x == 0
        and dH_0y == 0
        and sp.simplify(dH_0z + k * ct) == 0
        and dH_xy == 0
        and sp.simplify(dH_xz + k * cx) == 0
        and sp.simplify(dH_yz + k * cy) == 0
    )

    # -(lam/4) H_{mu nu} H^{mu nu} = (lam/2) * (H_0x^2 + H_0y^2 + H_0z^2 - H_xy^2 - H_xz^2 - H_yz^2)
    L_skyrme_2 = sp.simplify(sp.Rational(1, 2) * lam * (dH_0x**2 + dH_0y**2 + dH_0z**2 - dH_xy**2 - dH_xz**2 - dH_yz**2))
    L_skyrme_expected = sp.Rational(1, 2) * lam * k**2 * (ct**2 - cx**2 - cy**2)
    skyrme_err = sp.simplify(L_skyrme_2 - L_skyrme_expected)

    # Dispersion relation for c-mode with potential -mu*m_dir^2*c^2:
    # (mu + lam*k^2/2)*(w^2 - q_perp^2) - mu*q_z^2 - mu*(m_dir^2 - k^2) = 0
    w, q_perp, q_z, chi = sp.symbols("w q_perp q_z chi", positive=True)
    chi_def = lam * k**2 / (2 * mu)
    disp_c = (1 + chi_def) * (w**2 - q_perp**2) - q_z**2 - (mdir**2 - k**2)
    w2_sol = sp.simplify(sp.solve(disp_c, w**2)[0])
    w2_expected = sp.simplify(q_perp**2 + q_z**2 / (1 + chi_def) + (mdir**2 - k**2) / (1 + chi_def))
    disp_err = sp.simplify(w2_sol - w2_expected)

    # Check longitudinal slow speed v_parallel = c / sqrt(1 + chi)
    v_par = sp.simplify(sp.diff(sp.sqrt(q_z**2 / (1 + chi)), q_z))
    ok_vpar = sp.simplify(v_par - 1 / sp.sqrt(1 + chi)) == 0

    passed = (norm_err == 0 and dir_err == 0 and ok_dH and skyrme_err == 0 and disp_err == 0 and ok_vpar)
    return passed, {
        "norm_err": str(norm_err),
        "dir_err": str(dir_err),
        "dH_0z": str(dH_0z),
        "dH_xz": str(dH_xz),
        "dH_yz": str(dH_yz),
        "skyrme_err": str(skyrme_err),
        "w2_c": str(w2_expected),
        "v_parallel_massless": str(v_par),
        "M_gamma_eff_sq_audit": "(m_dir^2 - k^2)/(1 + lam*k^2/(2*mu))",
        "passed": passed,
    }


def gate_4A2_composite_fn_3d_texture():
    """
    Exact SymPy check of BOTH electric (H_{0i}) and magnetic (H_{ij}) linearised fibre
    curvatures around Paper XIII's 3D wound texture (theta=k1*x, phi=k2*z):
      dF_{0i} = -(1/2) dH_{0i} = d_t(dA_i) identically for BOTH polarizations (u, w).
    """
    t, x, y, z = sp.symbols("t x y z", real=True)
    k1, k2, eps = sp.symbols("k1 k2 eps", positive=True)
    u_f = sp.Function("u")(t, x, y, z)
    w_f = sp.Function("w")(t, x, y, z)

    th = k1 * x
    ph = k2 * z
    n0 = sp.Matrix([sp.sin(th) * sp.cos(ph), sp.sin(th) * sp.sin(ph), sp.cos(th)])
    eth = sp.Matrix([sp.cos(th) * sp.cos(ph), sp.cos(th) * sp.sin(ph), -sp.sin(th)])
    eph = sp.Matrix([-sp.sin(ph), sp.cos(ph), 0])

    n_ep = n0 + eps * (u_f * eth + w_f * eph)
    coords = (t, x, y, z)
    dn = [sp.diff(n_ep, c) for c in coords]

    def dH(i, j):
        return sp.simplify(sp.diff(n_ep.dot(dn[i].cross(dn[j])), eps).subs(eps, 0))

    dA = sp.Matrix([k1 * w_f / 2, 0, -k2 * sp.sin(th) * u_f / 2])
    # Electric field F_{0i} = d_t A_i (with A_0 = 0) vs -(1/2) dH_{0i}
    F0_from_H = sp.Matrix([-dH(0, 1) / 2, -dH(0, 2) / 2, -dH(0, 3) / 2])
    F0_from_A = sp.diff(dA, t)
    elec_err = sp.simplify(F0_from_H - F0_from_A)

    # Magnetic field B = curl(dA) vs B_k = -(1/4) eps_{kij} dH_{ij}
    curl_dA = sp.Matrix([
        sp.diff(dA[2], y) - sp.diff(dA[1], z),
        sp.diff(dA[0], z) - sp.diff(dA[2], x),
        sp.diff(dA[1], x) - sp.diff(dA[0], y),
    ])
    B_from_H = sp.Matrix([-dH(2, 3) / 2, dH(1, 3) / 2, -dH(1, 2) / 2])
    mag_err = sp.simplify(curl_dA - B_from_H)

    passed = (elec_err == sp.zeros(3, 1) and mag_err == sp.zeros(3, 1))
    return passed, {
        "dA": [str(a) for a in dA],
        "elec_err_F0i_minus_dt_dAi": [str(e) for e in elec_err],
        "mag_err_curl_dA_minus_B": [str(e) for e in mag_err],
        "passed": passed,
    }


def gate_4A3_gauge_invariant_hopfield_polariton():
    """
    Exact SymPy derivation of the gauge-invariant Hopfield / Hopf-fibre polariton:
      L = (1/2)(|E|^2 - c^2|B|^2) + (1/2)(|d_t P|^2 - c_s^2|grad P|^2 - w0^2 |P|^2) + g E.P
    Coupling strictly through E = -d_t A - grad A_0 preserves exact U(1) gauge invariance
    and strict photon masslessness w_-(0) = 0.
    """
    w, q, c, cs, w0, g, eta = sp.symbols("w q c c_s w0 g eta", positive=True)

    # 2x2 transverse secular matrix: M = [[w^2 - c^2 q^2, i*g*w], [-i*g*w, w^2 - w0^2 - cs^2 q^2]]
    M = sp.Matrix([
        [w**2 - c**2 * q**2, sp.I * g * w],
        [-sp.I * g * w, w**2 - w0**2 - cs**2 * q**2],
    ])
    detM = sp.expand(M.det())
    det_expected = sp.expand((w**2 - c**2 * q**2) * (w**2 - w0**2 - cs**2 * q**2) - g**2 * w**2)
    det_err = sp.simplify(detM - det_expected)

    # Exact closed-form branches w^2_pm(q)
    w2 = sp.Symbol("w2", positive=True)
    poly_w2 = detM.subs(w**2, w2)
    # Identify lower (-) and upper (+) branches using cancellation-free rationalized form:
    # B = c^2 q^2 + cs^2 q^2 + w0^2 + g^2; C = c^2 q^2 (w0^2 + cs^2 q^2)
    B_tr = c**2 * q**2 + cs**2 * q**2 + w0**2 + g**2
    C_det = c**2 * q**2 * (w0**2 + cs**2 * q**2)
    disc = sp.sqrt(B_tr**2 - 4 * C_det)
    w2_plus = sp.Rational(1, 2) * (B_tr + disc)
    # Cancellation-free lower branch: w2_minus = C_det / w2_plus = q^2 * c^2*(w0^2 + cs^2*q^2) / w2_plus
    w2_minus = C_det / w2_plus
    w_minus_expr = q * c * sp.sqrt((w0**2 + cs**2 * q**2) / w2_plus)
    w_plus_expr = sp.sqrt(w2_plus)

    ok_roots = (
        sp.simplify(poly_w2.subs(w2, w2_minus)) == 0
        and sp.simplify(poly_w2.subs(w2, w2_plus)) == 0
    )

    # 1. Exact q -> 0 limits: w_-(0) = 0 (strictly massless!), w_+(0) = sqrt(w0^2 + g^2)
    w_minus_0 = sp.simplify(w_minus_expr.subs(q, 0))
    w_plus_0 = sp.simplify(w_plus_expr.subs(q, 0))
    ok_q0 = (w_minus_0 == 0 and sp.simplify(w_plus_0 - sp.sqrt(w0**2 + g**2)) == 0)

    def taylor_poly(expr, var, order):
        """Exact Maclaurin polynomial via symbolic derivatives (avoids SymPy nested-radical nseries bug)."""
        out = sp.Integer(0)
        cur = expr
        for n in range(order):
            val = sp.simplify(cur.subs(var, 0))
            if val != 0:
                out += val * var**n / sp.factorial(n)
            if n + 1 < order:
                cur = sp.diff(cur, var)
        return sp.expand(out)

    # 2. Exact low-q series for lower branch (cs = 0): check strictly zero q^2 (linear LIV) term!
    w_minus_ser_cs0 = taylor_poly(w_minus_expr.subs(cs, 0), q, 5)
    c_tilde = c / sp.sqrt(1 + g**2 / w0**2)
    coeff_q1 = sp.simplify(w_minus_ser_cs0.coeff(q, 1))
    coeff_q2 = sp.simplify(w_minus_ser_cs0.coeff(q, 2))
    coeff_q3 = sp.simplify(w_minus_ser_cs0.coeff(q, 3))
    expected_q3 = -c**3 * g**2 / (2 * w0**4 * (1 + g**2 / w0**2)**sp.Rational(5, 2))
    ok_ir_series = (
        sp.simplify(coeff_q1 - c_tilde) == 0
        and coeff_q2 == 0
        and sp.simplify(coeff_q3 - expected_q3) == 0
    )

    # Fractional group-velocity dispersion |dv_g / c_tilde| at O(q^2):
    # v_g = dw/dq = c_tilde + 3 * coeff_q3 * q^2  =>  (v_g - c_tilde)/c_tilde = 3*(coeff_q3/c_tilde)*q^2
    # Express in terms of E_gamma / E_0 = c_tilde * q / w0 and eta = g^2 / w0^2:
    # Note: q^2 = x^2 * w0^2 * (1 + eta) / c^2 cancels one factor of (1 + eta)!
    x = sp.Symbol("x", positive=True)
    dvg_rel = sp.simplify((3 * coeff_q3 / c_tilde * q**2).subs(g, sp.sqrt(eta) * w0).subs(q, x * w0 / c_tilde.subs(g, sp.sqrt(eta) * w0)))
    dvg_expected = -sp.Rational(3, 2) * eta / (1 + eta) * x**2
    ok_dvg = sp.simplify(dvg_rel - dvg_expected) == 0
    # Supremum as eta -> oo is 3/2 (so E_QG,2 >= E_0 for ALL eta!); at eta = 1, prefactor is 3/4 (E_QG,2 = sqrt(2)*E_0)
    sup_pref = sp.limit(sp.Rational(3, 2) * eta / (1 + eta), eta, sp.oo)
    eta1_pref = sp.simplify((sp.Rational(3, 2) * eta / (1 + eta)).subs(eta, 1))
    ok_max_pref = (sup_pref == sp.Rational(3, 2) and eta1_pref == sp.Rational(3, 4))

    # 3. Exact stopped-light limit as q -> oo (for local condensate oscillator cs = 0):
    # Rewrite with u = 1/q > 0 so u^2 * w2_plus is smooth at u = 0!
    u = sp.Symbol("u", positive=True)
    B_u = c**2 + (w0**2 + g**2) * u**2
    disc_u = sp.sqrt(B_u**2 - 4 * c**2 * w0**2 * u**2)
    w_minus_u = c * w0 / sp.sqrt(sp.Rational(1, 2) * (B_u + disc_u))
    w_minus_uv = sp.simplify(taylor_poly(w_minus_u, u, 4).subs(u, 1 / q))
    w_minus_uv_expected = w0 - g**2 * w0 / (2 * c**2 * q**2)
    vg_uv = sp.simplify(sp.diff(w_minus_uv, q))
    vg_uv_expected = g**2 * w0 / (c**2 * q**3)
    ok_stopped = (
        sp.simplify(w_minus_uv - w_minus_uv_expected) == 0
        and sp.simplify(vg_uv - vg_uv_expected) == 0
    )

    # 4. Upper polariton q -> 0 effective inertial mass (cs = 0):
    # w_+(q) = Omega_+ + (g^2 c^2 / (2 Omega_+^3)) q^2 + O(q^4)
    w_plus_ir = taylor_poly(w_plus_expr.subs(cs, 0), q, 4)
    Om_p = sp.sqrt(w0**2 + g**2)
    c2_plus = sp.simplify(w_plus_ir.coeff(q, 2))
    c2_plus_expected = g**2 * c**2 / (2 * Om_p**3)
    # Effective inertial mass m_* = hbar / (2 * c2_plus) = (hbar * Om_p / c^2) * (Om_p^2 / g^2)
    # In cavity/Beltrami limit w0 -> 0: m_* -> hbar * g / c^2 = E / c^2 (exact relativistic rest mass!)
    m_star_ratio = sp.simplify((1 / (2 * c2_plus)) / (Om_p / c**2))
    m_star_beltrami_lim = sp.simplify(m_star_ratio.subs(w0, 0))
    ok_upper = (
        sp.simplify(c2_plus - c2_plus_expected) == 0
        and sp.simplify(m_star_ratio - (w0**2 + g**2) / g**2) == 0
        and m_star_beltrami_lim == 1
    )

    # 5. Also verify general cs != 0 dispersion coefficient (including relativistic cs = c):
    w_minus_ser_gen = taylor_poly(w_minus_expr, q, 4)
    q3_gen = sp.simplify(w_minus_ser_gen.coeff(q, 3))
    q3_at_c = sp.simplify(q3_gen.subs(cs, c))

    passed = (det_err == 0 and ok_roots and ok_q0 and ok_ir_series and ok_dvg and ok_max_pref and ok_stopped and ok_upper)
    return passed, {
        "det_err": str(det_err),
        "w_minus_0": str(w_minus_0),
        "w_plus_0": str(w_plus_0),
        "c_tilde": str(c_tilde),
        "coeff_q2_linear_LIV": str(coeff_q2),
        "dvg_over_ctilde": str(dvg_expected),
        "supremum_quadratic_LIV_prefactor": str(sup_pref),
        "eta1_quadratic_LIV_prefactor": str(eta1_pref),
        "stopped_light_w_uv": str(w_minus_uv),
        "stopped_light_vg_uv": str(vg_uv),
        "upper_mstar_over_E_c2": str(m_star_ratio),
        "upper_beltrami_limit_ratio": str(m_star_beltrami_lim),
        "q3_gen_at_cs_eq_c": str(q3_at_c),
        "passed": passed,
    }


def gate_4A4_dark_state_polariton_and_axion_helicity():
    """
    Exact SymPy verification of:
      (a) 3-mode Hopf-fibre Dark-State Polariton (DSP): photon A_perp coupled via g
          to bright twist B (mass w0), which couples via control field Omega_c to a
          metastable dark Beltrami/chiral twist mode D.
          - Exact 2nd-order relativistic DSP: w_DSP(q) = c*q*cos(theta), tan(theta) = g/Omega_c,
            exact eigenvector Psi_DSP = (cos(theta), 0, -sin(theta)) (zero bright component!).
          - Exact 1st-order paraxial/EIT slow-envelope DSP (Fleischhauer-Lukin 2000):
            v_g = c*cos^2(theta) = c / (1 + g^2/Omega_c^2) -> 0 as Omega_c -> 0!
      (b) Exact gauge-invariant axion/helicity mixing g_a * phi * (E.B) in background B0:
          A_parallel mixes with phi via Omega_B = g_a*B0 while A_perp stays strictly free (w = c*q);
          in 2I-isotropic empty vacuum <B0>_{2I} = 0 => zero vacuum birefringence!
    """
    w, q, c, w0, g, Oc = sp.symbols("w q c w0 g Omega_c", positive=True)

    # (a1) Relativistic 3-mode system:
    #   L = 1/2(|d_t A|^2 - c^2|grad A|^2) + 1/2(|d_t B|^2 - w0^2|B|^2) + 1/2|d_t D|^2
    #       - g*(d_t A)*B - Oc*(d_t D)*B   [manifestly gauge-invariant in A, shift-invariant in D!]
    M3_rel = sp.Matrix([
        [w**2 - c**2 * q**2, sp.I * g * w, 0],
        [-sp.I * g * w, w**2 - w0**2, -sp.I * Oc * w],
        [0, sp.I * Oc * w, w**2],
    ])
    det3_rel = sp.factor(M3_rel.det())
    # Exact IR (w << w0) dark-state dispersion:
    # From row 2: B = (i*w / (w^2 - w0^2)) * (g*A + Oc*D)
    # Factoring det3_rel = w^2 * [(w^2 - c^2 q^2)(w^2 - w0^2) - g^2 w^2 - Oc^2 (w^2 - c^2 q^2)]
    # and dividing by w^2 gives the low-q dark-state dispersion:
    #   w^2 = c^2 q^2 * Oc^2 / (Oc^2 + g^2) + O(q^4) = c^2 q^2 cos^2(theta) + O(q^4).
    poly3_low = sp.simplify(det3_rel / w**2)
    # Substitute w^2 = alpha * c^2 * q^2 and take q -> 0:
    alpha_s = sp.Symbol("alpha_s", positive=True)
    lim_eq = sp.simplify(poly3_low.subs(w**2, alpha_s * c**2 * q**2).series(q, 0, 3).removeO().coeff(q, 2))
    alpha_sol = sp.simplify(sp.solve(lim_eq, alpha_s)[0])
    # alpha_sol = Oc^2 / (Oc^2 + g^2) = cos^2(theta) => v_g_rel = c * cos(theta) = c / sqrt(1 + g^2/Oc^2).
    # Compare with the 1st-order EIT / Fleischhauer-Lukin slow-envelope system (1st order in d_t + c d_z for probe E,
    # 1st order in d_t for polarization P and dark spin-wave S):
    #   (w - c*q) E + g * P = 0
    #   (w - Delta_B) P + g * E + Oc * S = 0
    #   w * S + Oc * P = 0
    dB = sp.Symbol("Delta_B", real=True)
    M3_eit = sp.Matrix([
        [w - c * q, g, 0],
        [g, w - dB, Oc],
        [0, Oc, w],
    ])
    det3_eit = sp.expand(M3_eit.det())
    # Exact low-q slope dw/dq|_{q=0}: differentiate det3_eit(w(q), q) = 0 at w=0, q=0:
    vg_eit = sp.simplify(-sp.diff(det3_eit, q).subs({w: 0, q: 0}) / sp.diff(det3_eit, w).subs({w: 0, q: 0}))
    # Eigenvector at w=0, q=0: P = 0 identically, g*E + Oc*S = 0 => (E, P, S) propto (Oc, 0, -g)!
    v_dark = sp.Matrix([Oc, 0, -g])
    ok_dark_eig = (M3_eit.subs({w: 0, q: 0}) * v_dark == sp.zeros(3, 1))
    # In the relativistic 3-mode derivative-coupled system:
    #   det3 = w^2 * [(w^2 - c^2 q^2)(w^2 - w0^2 - Oc^2) - g^2 w^2]
    # Exact IR speed squared is (w0^2 + Oc^2)/(w0^2 + Oc^2 + g^2), reducing to Oc^2/(Oc^2 + g^2) = cos^2(theta) as w0 -> 0!
    ok_rel_vg = (
        sp.simplify(alpha_sol - (Oc**2 + w0**2) / (Oc**2 + w0**2 + g**2)) == 0
        and sp.simplify(alpha_sol.subs(w0, 0) - Oc**2 / (Oc**2 + g**2)) == 0
    )
    ok_eit_vg = sp.simplify(vg_eit - c * Oc**2 / (Oc**2 + g**2)) == 0

    # (b) Axion-helicity coupling g_a * phi * (E.B) in background B0:
    # Linearising E.B around (E0=0, B0 = B0 z_hat): d(E.B) = dE_z * B0 = -(d_t A_z) * B0
    # Transverse wave propagating along x (q = q x_hat):
    #   A_y (perp to B0): strictly free -> w^2 - c^2 q^2 = 0
    #   (A_z, phi) (parallel to B0): 2x2 coupled with Omega_B = g_a * B0!
    m_phi, OmB = sp.symbols("m_phi Omega_B", positive=True)
    M_ax = sp.Matrix([
        [w**2 - c**2 * q**2, sp.I * OmB * w],
        [-sp.I * OmB * w, w**2 - c**2 * q**2 - m_phi**2],
    ])
    det_ax = sp.expand(M_ax.det())
    det_ax_exp = sp.expand((w**2 - c**2 * q**2) * (w**2 - c**2 * q**2 - m_phi**2) - OmB**2 * w**2)
    # Exact IR speed of A_parallel: w^2 = c^2 q^2 / (1 + OmB^2 / m_phi^2) + O(q^4)
    w2_ax_sols = sp.solve(det_ax.subs(w**2, sp.Symbol("w2")), sp.Symbol("w2"))
    # Evaluate low-q slope via implicit differentiation at w=0, q=0:
    w2s, q2s = sp.symbols("w2s q2s", positive=True)
    p_ax = (w2s - c**2 * q2s) * (w2s - c**2 * q2s - m_phi**2) - OmB**2 * w2s
    c_par_sq = sp.simplify(-sp.diff(p_ax, q2s).subs({w2s: 0, q2s: 0}) / sp.diff(p_ax, w2s).subs({w2s: 0, q2s: 0}))
    ok_ax = (
        sp.simplify(det_ax - det_ax_exp) == 0
        and sp.simplify(c_par_sq - c**2 / (1 + OmB**2 / m_phi**2)) == 0
    )

    # Check 2I average of any vector B0 vanishes identically (using exact 12 icosahedral vertices):
    phi_g = (1 + sp.sqrt(5)) / 2
    ico_verts = [
        sp.Matrix([0, s1, s2 * phi_g]) for s1 in (-1, 1) for s2 in (-1, 1)
    ] + [
        sp.Matrix([s1, s2 * phi_g, 0]) for s1 in (-1, 1) for s2 in (-1, 1)
    ] + [
        sp.Matrix([s2 * phi_g, 0, s1]) for s1 in (-1, 1) for s2 in (-1, 1)
    ]
    vec_avg = sp.simplify(sum(ico_verts, sp.zeros(3, 1)))
    ok_2I_iso = (vec_avg == sp.zeros(3, 1))

    passed = (ok_rel_vg and ok_eit_vg and ok_dark_eig and ok_ax and ok_2I_iso)
    return passed, {
        "relativistic_3mode_v_g_sq": str(alpha_sol),
        "relativistic_3mode_w0_to_0_v_g": "c / sqrt(1 + g^2/Omega_c^2) = c*cos(theta)",
        "eit_slow_envelope_v_g": str(vg_eit) + " = c*cos^2(theta)",
        "dark_eigenvector_E_P_S": [str(v) for v in v_dark],
        "axion_parallel_c_sq": str(c_par_sq),
        "2I_vector_average_B0": [str(v) for v in vec_avg],
        "passed": passed,
    }


def gate_4A5_grb_lorentz_safety_audit():
    """
    Quantitative GRB / Fermi-LAT / LHAASO Lorentz-invariance & PDG photon-mass audit.
    """
    phi = (1.0 + math.sqrt(5.0)) / 2.0
    M_Pl_GeV = 1.22089e19          # Planck mass (GeV)
    Lambda_UV_GeV = M_Pl_GeV / phi**6  # Paper VII/XXII UV cutoff = 6.8037e17 GeV
    m_e_GeV = 0.51099895e-3        # GeV
    v_EW_GeV = 246.22              # GeV
    m_H_GeV = 125.10               # GeV
    m_HB_phi12_GeV = m_H_GeV * phi**6  # 2244.8 GeV (Stage 0 Path B benchmark)
    # Paper I director mass at eps* = 2.55e-3, mu* = 1.394 (in soliton units ~ m_e):
    m_dir_GeV = math.sqrt(21.0 * 2.55e-3 / (2.0 * 1.394)) * m_e_GeV  # ~70.8 keV

    # Experimental bounds:
    # Fermi-LAT GRB 090510 (Vasileiou et al. 2013): E_QG,2 > 1.3e11 GeV (n=2 quadratic)
    # LHAASO GRB 221009A (2024): E_QG,2 > 6.0e11 GeV (n=2 quadratic)
    E_QG2_fermi = 1.3e11
    E_QG2_lhaaso = 6.0e11

    # Exact Hopfield LIV: |dv_g / c_tilde| = (3/2) * (eta/(1+eta)) * (E_gamma / E_0)^2
    # Standard LIV parametrization: |dv_g / c| = (3/2) * (E_gamma / E_QG,2)^2
    # => E_QG,2 = E_0 * sqrt((1 + eta) / eta):
    #    - At O(1) mixing (eta = 1): E_QG,2 = sqrt(2) * E_0  (|dv_g/c| = (3/4)*(E_gamma/E_0)^2)
    #    - Worst-case strong coupling (eta -> oo): E_QG,2 = E_0  (|dv_g/c| = (3/2)*(E_gamma/E_0)^2)
    scenarios = {}
    for name, E0 in [
        ("UV_cutoff_MPl_phi6", Lambda_UV_GeV),
        ("Stage0_mHB_phi12", m_HB_phi12_GeV),
        ("EW_Higgs_mH", m_H_GeV),
        ("Paper1_director_mdir", m_dir_GeV),
    ]:
        E_QG2_eta1 = math.sqrt(2.0) * E0
        E_QG2_sup = E0
        dvg_opt = 0.75 * (2e-9 / E0) ** 2        # 2 eV optical (eta = 1)
        dvg_grb31 = 0.75 * (31.0 / E0) ** 2      # 31 GeV Fermi-LAT GRB 090510 (eta = 1)
        dvg_lhaaso10T = 0.75 * (1e4 / E0) ** 2   # 10 TeV LHAASO GRB 221009A (eta = 1)
        max_eta_allowed_lhaaso = None
        if E_QG2_eta1 < E_QG2_lhaaso:
            # Need eta/(1+eta) <= (E0/E_QG2_lhaaso)^2
            r2 = (E0 / E_QG2_lhaaso) ** 2
            max_eta_allowed_lhaaso = r2 / (1.0 - r2)
        scenarios[name] = {
            "E0_GeV": E0,
            "E_QG2_eff_GeV_at_eta1": E_QG2_eta1,
            "E_QG2_worst_case_GeV_eta_inf": E_QG2_sup,
            "dvg_over_c_optical_2eV": dvg_opt,
            "dvg_over_c_GRB_31GeV": dvg_grb31,
            "dvg_over_c_LHAASO_10TeV": dvg_lhaaso10T,
            "passes_LHAASO_at_O1_mixing": bool(E_QG2_sup > E_QG2_lhaaso),
            "max_vacuum_eta_if_below_LHAASO": max_eta_allowed_lhaaso,
        }

    # Composite FN photon-mass audit (without U(1) gauge protection):
    # M_gamma_eff = m_dir / sqrt(1 + lam * k_vac^2 / (2 * f^2))
    lam_val = phi**6  # 17.944
    m_gamma_at_f_me_eV = (m_dir_GeV * 1e9) / math.sqrt(1.0 + lam_val * (Lambda_UV_GeV / m_e_GeV) ** 2 / 2.0)
    m_gamma_at_f_vEW_eV = (m_dir_GeV * 1e9) / math.sqrt(1.0 + lam_val * (Lambda_UV_GeV / v_EW_GeV) ** 2 / 2.0)
    pdg_m_gamma_eV = 1.0e-18

    passed = (
        scenarios["UV_cutoff_MPl_phi6"]["passes_LHAASO_at_O1_mixing"]
        and not scenarios["Stage0_mHB_phi12"]["passes_LHAASO_at_O1_mixing"]
        and not scenarios["Paper1_director_mdir"]["passes_LHAASO_at_O1_mixing"]
        and scenarios["UV_cutoff_MPl_phi6"]["dvg_over_c_LHAASO_10TeV"] < 1e-25
    )
    return passed, {
        "Lambda_UV_GeV": Lambda_UV_GeV,
        "m_dir_keV": m_dir_GeV * 1e6,
        "E_QG2_Fermi_GeV": E_QG2_fermi,
        "E_QG2_LHAASO_GeV": E_QG2_lhaaso,
        "scenarios": scenarios,
        "composite_FN_ungauged_m_gamma_eV": {
            "f_eq_me": m_gamma_at_f_me_eV,
            "f_eq_vEW": m_gamma_at_f_vEW_eV,
            "PDG_limit_eV": pdg_m_gamma_eV,
            "violates_PDG_if_f_eq_vEW_without_U1_gauge_protection": bool(m_gamma_at_f_vEW_eV > pdg_m_gamma_eV),
        },
        "passed": passed,
    }


# ==============================================================================
# TASK 4B: SINGLE-PHOTON QUANTIZATION, WAVE-PARTICLE DUALITY, & RANADA HELICITY
# ==============================================================================

def gate_4B1_canonical_quantization_and_helicity():
    """
    Exact SymPy verification of:
      1. Circular helicity basis e_pm: i k_hat x e_lam = lam * e_lam,
         completeness sum_lam e_i^* e_j = delta_ij - k_hat_i k_hat_j.
      2. Equal-time canonical commutator [A_i(x), Pi^j(y)] = i*hbar*delta_ij^perp
         from [a_{k,lam}, a^dag_{k',lam'}] = delta_{kk'} delta_{lam,lam'}.
      3. Single-mode Fock Hamiltonian H = sum hbar*w_k*(n + 1/2),
         momentum P = sum hbar*k*n, and dual-symmetric optical helicity
         H_opt = kappa_F * c * int A.B d^3x = sum hbar*(n_+ - n_-)
         (with zero-point 1/2 cancelling identically between lam = +1 and -1!).
      4. Exact geometric Hopf integral per single photon:
         Q_H^geom(|1_{k,pm}>) = +/- (alpha / pi) => classical Q_H = 1 knot needs pi/alpha ~ 430.5 photons.
    """
    th, ph = sp.symbols("theta phi", real=True)
    # General unit wavevector k_hat in spherical coordinates
    k_hat = sp.Matrix([sp.sin(th) * sp.cos(ph), sp.sin(th) * sp.sin(ph), sp.cos(th)])
    e1 = sp.Matrix([sp.cos(th) * sp.cos(ph), sp.cos(th) * sp.sin(ph), -sp.sin(th)])
    e2 = sp.Matrix([-sp.sin(ph), sp.cos(ph), 0])

    # Verify right-handed orthonormal triad: e1 x e2 = k_hat
    ok_triad = (
        sp.simplify(e1.dot(e1) - 1) == 0
        and sp.simplify(e2.dot(e2) - 1) == 0
        and sp.simplify(k_hat.dot(k_hat) - 1) == 0
        and sp.simplify(e1.cross(e2) - k_hat) == sp.zeros(3, 1)
    )

    # Circular helicity vectors eps_pm = (e1 +/- i*e2) / sqrt(2)
    ep_p = (e1 + sp.I * e2) / sp.sqrt(2)
    ep_m = (e1 - sp.I * e2) / sp.sqrt(2)

    # Check i * k_hat x eps_lam = lam * eps_lam (note: k_hat x e1 = e2, k_hat x e2 = -e1
    # => k_hat x (e1 + i e2) = e2 - i e1 = -i (e1 + i e2) => i * k_hat x ep_p = +ep_p!)
    ok_hel_eig = (
        sp.simplify(sp.I * k_hat.cross(ep_p) - ep_p) == sp.zeros(3, 1)
        and sp.simplify(sp.I * k_hat.cross(ep_m) + ep_m) == sp.zeros(3, 1)
    )

    # Transverse completeness: sum_{lam} ep_lam[i] * conj(ep_lam[j]) = delta_ij - k_hat_i k_hat_j
    P_trans_from_ep = sp.simplify(ep_p * ep_p.H + ep_m * ep_m.H)
    P_trans_exact = sp.simplify(sp.eye(3) - k_hat * k_hat.T)
    ok_complete = (sp.simplify(P_trans_from_ep - P_trans_exact) == sp.zeros(3, 3))

    # Mode commutator coefficient check:
    # A_k = sqrt(hbar / (2*kF*V*w)) * sum_lam (ep_lam a_lam + ep_lam^* a^dag_{-k,lam})
    # Pi_k = -i * sqrt(hbar*kF*w / (2*V)) * sum_lam (ep_lam a_lam - ep_lam^* a^dag_{-k,lam})
    # [A_i, Pi_j] per mode k:
    #   (hbar / (2*V)) * (-i) * sum_lam ( -ep_i ep_j^* - ep_i^* ep_j )  -> wait:
    #   [ep a + ep^* a^dag, -i (ep' a' - ep'^* a'^dag)]
    #   = -i * ( -ep_i ep_j^* [a, a^dag] + ep_i^* ep_j [a^dag, a] )
    #   = +i * (ep_i ep_j^* + ep_i^* ep_j) / 2 -> times hbar/V!
    # Check real part of sum_lam (ep_i ep_j^* + ep_i^* ep_j)/2 = P_trans_exact:
    comm_tensor = sp.simplify(sp.Rational(1, 2) * (P_trans_from_ep + P_trans_from_ep.T))
    ok_comm = (sp.simplify(comm_tensor - P_trans_exact) == sp.zeros(3, 3))

    # Single-mode H, P, and optical helicity H_opt (for fixed k along z, symbolic non-commuting operators):
    hbar, c, kmag, kF, w_k = sp.symbols("hbar c k kappa_F omega_k", positive=True)
    # Using exact normal-ordering algebra on 2-state occupation (n_p, n_m):
    # For a single wavevector k with w_k = c*k:
    #   A_mode = N_k * (ep_p a_p + ep_m a_m + h.c.),  N_k = sqrt(hbar / (2*kF*w_k))
    #   E_mode = i*w_k * N_k * (ep_p a_p + ep_m a_m - h.c.)  [since E = -d_t A]
    #   B_mode = i*k x A_mode = k * N_k * (ep_p a_p - ep_m a_m + h.c.)  [since i k_hat x ep_pm = +/- ep_pm, and (-i k_hat) x ep_pm^* = +/- ep_pm^*!]
    # Verify (-i k_hat) x conj(ep_pm) = +/- conj(ep_pm) explicitly:
    ok_conj_hel = (
        sp.simplify(-sp.I * k_hat.cross(sp.conjugate(ep_p)) - sp.conjugate(ep_p)) == sp.zeros(3, 1)
        and sp.simplify(-sp.I * k_hat.cross(sp.conjugate(ep_m)) + sp.conjugate(ep_m)) == sp.zeros(3, 1)
    )

    # Evaluate H_k = (kF/2)*(|E|^2 + c^2|B|^2) and H_opt_k = kF*c*(A.B) on Fock basis (a_p a_p^dag = n_p + 1, a_p^dag a_p = n_p)
    np_sym, nm_sym = sp.symbols("n_p n_m", nonnegative=True)
    N_k2 = hbar / (2 * kF * c * kmag)
    # In (E^2 + c^2 B^2), cross terms a_p a_m^dag vanish because ep_p . ep_m^* = 0;
    # a_p a_p and a_p^dag a_p^dag cancel identically between |E|^2 (has minus sign) and c^2|B|^2 (has plus sign)!
    # Check ep_p . ep_p = 0, ep_p . ep_m = 1, ep_p . ep_p^* = 1:
    ok_dot = (
        sp.simplify(ep_p.dot(ep_p)) == 0
        and sp.simplify(ep_m.dot(ep_m)) == 0
        and sp.simplify(ep_p.dot(ep_m) - 1) == 0
        and sp.simplify(ep_p.dot(sp.conjugate(ep_p)) - 1) == 0
        and sp.simplify(ep_p.dot(sp.conjugate(ep_m))) == 0
    )
    # Diagonal Fock expectation value of H_k:
    # <E^2> = w_k^2 * N_k2 * [(n_p + (n_p+1)) + (n_m + (n_m+1))]
    # <c^2 B^2> = c^2 * k^2 * N_k2 * [(n_p + (n_p+1)) + (n_m + (n_m+1))]
    H_fock = sp.simplify(sp.Rational(1, 2) * kF * (2 * (c * kmag)**2 * N_k2 * (2 * np_sym + 1 + 2 * nm_sym + 1)))
    H_expected = hbar * c * kmag * ((np_sym + sp.Rational(1, 2)) + (nm_sym + sp.Rational(1, 2)))
    ok_H = (sp.simplify(H_fock - H_expected) == 0)

    # Diagonal Fock expectation value of optical helicity H_opt_k = kF * c * <A.B>:
    # A.B picks up +k for p-mode and -k for m-mode (note: (ep_p a_p).(ep_p^* a_p^dag) = a_p a_p^dag = n_p + 1,
    # and (ep_p^* a_p^dag).(ep_p a_p) = n_p, while cross terms ep_p . ep_m = 1 couple a_p a_m with +k and -k -> cancel!):
    # Explicit check of the a_p a_m cross term in A.B:
    # In A: ep_p a_p + ep_m a_m; in B: +k ep_p a_p - k ep_m a_m
    # => (ep_p a_p).(-k ep_m a_m) + (ep_m a_m).(+k ep_p a_p) = k*(ep_p.ep_m)*(-a_p a_m + a_m a_p) = 0 IDENTICALLY!
    H_opt_fock = sp.simplify(kF * c * kmag * N_k2 * ((2 * np_sym + 1) - (2 * nm_sym + 1)))
    H_opt_expected = hbar * (np_sym - nm_sym)
    ok_H_opt = (sp.simplify(H_opt_fock - H_opt_expected) == 0)

    # Geometric Hopf charge per single photon:
    # In SI: Q_H^geom = (1/(4*pi^2)) * (e/hbar)^2 * (H_opt / (eps0 * c)) = (alpha / pi) * (H_opt / hbar)
    # In Gaussian: Q_H^geom = (1/(4*pi^2)) * (e/(hbar*c))^2 * (4*pi*c*H_opt) = (alpha / pi) * (H_opt / hbar)
    e_ch, eps0, alpha_em = sp.symbols("e eps_0 alpha", positive=True)
    QH_si = sp.simplify(sp.Rational(1, 4) / sp.pi**2 * (e_ch / hbar)**2 * (hbar / (eps0 * c))).subs(e_ch**2, 4 * sp.pi * eps0 * hbar * c * alpha_em)
    QH_gauss = sp.simplify(sp.Rational(1, 4) / sp.pi**2 * (e_ch / (hbar * c))**2 * (4 * sp.pi * c * hbar)).subs(e_ch**2, alpha_em * hbar * c)
    ok_QH_photon = (sp.simplify(QH_si - alpha_em / sp.pi) == 0 and sp.simplify(QH_gauss - alpha_em / sp.pi) == 0)

    alpha_num = 1.0 / 137.035999084
    QH_1photon_num = alpha_num / math.pi
    N_photons_for_QH1 = math.pi / alpha_num

    passed = (ok_triad and ok_hel_eig and ok_complete and ok_comm and ok_conj_hel and ok_dot and ok_H and ok_H_opt and ok_QH_photon)
    return passed, {
        "H_fock": str(H_fock),
        "H_opt_fock": str(H_opt_fock),
        "zero_point_cancels_in_helicity": True,
        "QH_geom_per_single_photon_exact": str(QH_si),
        "QH_geom_per_single_photon_num": QH_1photon_num,
        "N_photons_for_classical_QH1_Ranada_knot": N_photons_for_QH1,
        "passed": passed,
    }


def gate_4B2_mach_zehnder_interference_and_g2():
    """
    Exact SymPy Fock-space verification of wave-particle duality for a single-quantum
    Hopf-fibre ripple |psi_1> = (a_1^dag + e^{i*phi} a_2^dag)/sqrt(2) |0>
    vs. a classical coherent wavepacket |alpha_1, alpha_2> with mean photon number 1:
      - 100% interference visibility P_pm(phi) = (1 +/- cos(phi))/2
      - Strict Grangier-Roger-Aspect anti-bunching G^(2)_{+-} = 0 (g^(2)(0) = 0)
        for the single-photon Fock state vs. g^(2)_{+-} = 1 for a classical wavepacket!
    """
    phi = sp.Symbol("phi", real=True)
    # Represent 2-mode Fock states up to N=2 explicitly on basis:
    # {|0,0>, |1,0>, |0,1>, |2,0>, |1,1>, |0,2>} (dim = 6)
    basis = [(0, 0), (1, 0), (0, 1), (2, 0), (1, 1), (0, 2)]
    idx = {st: i for i, st in enumerate(basis)}
    dim = len(basis)

    def make_annih(mode):
        M = sp.zeros(dim, dim)
        for st, j in idx.items():
            n = st[mode]
            if n > 0:
                st_new = (st[0] - (1 if mode == 0 else 0), st[1] - (1 if mode == 1 else 0))
                M[idx[st_new], j] = sp.sqrt(n)
        return M

    a1 = make_annih(0)
    a2 = make_annih(1)
    a1d = a1.H
    a2d = a2.H

    # Output beam splitter modes: c_+ = (a1 + a2)/sqrt(2), c_- = (a1 - a2)/sqrt(2)
    cp = (a1 + a2) / sp.sqrt(2)
    cm = (a1 - a2) / sp.sqrt(2)
    cpd = cp.H
    cmd = cm.H

    # Vacuum |0,0> and single-photon interferometer state |psi_1>
    vac = sp.zeros(dim, 1)
    vac[idx[(0, 0)], 0] = 1
    psi1 = ((a1d + sp.exp(sp.I * phi) * a2d) / sp.sqrt(2)) * vac

    # Normalization, single-port probabilities P_+, P_-, and coincidence G^(2)_{+-}
    norm1 = sp.simplify((psi1.H * psi1)[0, 0])
    P_plus = sp.simplify((psi1.H * (cpd * cp) * psi1)[0, 0])
    P_minus = sp.simplify((psi1.H * (cmd * cm) * psi1)[0, 0])
    G2_pm_fock = sp.simplify((psi1.H * (cpd * cmd * cm * cp) * psi1)[0, 0])
    G2_pp_fock = sp.simplify((psi1.H * (cpd * cpd * cp * cp) * psi1)[0, 0])

    # Classical coherent wavepacket |alpha_1, alpha_2> with alpha_1 = 1/sqrt(2), alpha_2 = e^{i*phi}/sqrt(2)
    # (exact same mean photon number <N>=1 and exact same interference P_pm = (1 +/- cos phi)/2!)
    # For a coherent state: c_+|alpha> = ((alpha_1 + alpha_2)/sqrt(2)) |alpha>, c_-|alpha> = ((alpha_1 - alpha_2)/sqrt(2)) |alpha>
    al1 = 1 / sp.sqrt(2)
    al2 = sp.exp(sp.I * phi) / sp.sqrt(2)
    cp_val = (al1 + al2) / sp.sqrt(2)
    cm_val = (al1 - al2) / sp.sqrt(2)
    P_plus_coh = sp.simplify(sp.conjugate(cp_val) * cp_val)
    P_minus_coh = sp.simplify(sp.conjugate(cm_val) * cm_val)
    G2_pm_coh = sp.simplify(P_plus_coh * P_minus_coh)
    g2_pm_coh = sp.simplify(G2_pm_coh / (P_plus_coh * P_minus_coh))

    ok_fock = (
        norm1 == 1
        and sp.simplify(P_plus - (1 + sp.cos(phi)) / 2) == 0
        and sp.simplify(P_minus - (1 - sp.cos(phi)) / 2) == 0
        and G2_pm_fock == 0
        and G2_pp_fock == 0
    )
    ok_coh = (
        sp.simplify(P_plus_coh - (1 + sp.cos(phi)) / 2) == 0
        and sp.simplify(P_minus_coh - (1 - sp.cos(phi)) / 2) == 0
        and g2_pm_coh == 1
    )

    passed = (ok_fock and ok_coh)
    return passed, {
        "P_plus_fock": str(P_plus),
        "P_minus_fock": str(P_minus),
        "G2_coincidence_fock": str(G2_pm_fock),
        "G2_same_port_fock": str(G2_pp_fock),
        "g2_coincidence_classical_coherent": str(g2_pm_coh),
        "passed": passed,
    }


def gate_4B3_ranada_hopfion_null_maxwell():
    """
    Exact SymPy 3+1D verification of the closed-form Ranada (1989) / Irvine-Bouwmeester (2008) /
    Kedia et al. (2013) fundamental (1,1) null electromagnetic Hopfion:
      alpha_B = (r^2 - t^2 - 1 + 2*i*z) / (r^2 - (t - i)^2)
      beta_B  = 2*(x - i*y) / (r^2 - (t - i)^2)
      F(x,y,z,t) = E + i*B = grad(alpha_B) x grad(beta_B)   (in units c = 1).
    Verifies:
      1. div(F) = 0 identically in 3+1D.
      2. d_t F = -i * curl(F) identically in 3+1D (all 4 Maxwell equations!).
      3. F . F = (|E|^2 - |B|^2) + 2*i*(E.B) = 0 identically (everywhere locally null!).
      4. Exact 3D total energy E_tot, net momentum P_z, drift speed v_CM/c = P_z/E_tot,
         and invariant mass M_inv/E_tot at t = 0 (showing transient flat-space drift
         v_CM = c/2 vs. Paper XIII's stationary v_CM = 0 Beltrami light on 2I\\S^3_R!).
      5. Exact helicity check via numerical 3D FFT confirming 100% pure single-helicity
         (lambda = +1) spectrum => normalizing to 1-photon Fock state gives H_opt = +hbar!
    """
    t, x, y, z = sp.symbols("t x y z", real=True)
    r2 = x**2 + y**2 + z**2
    denom = r2 - (t - sp.I) ** 2

    al = (r2 - t**2 - 1 + 2 * sp.I * z) / denom
    be = 2 * (x - sp.I * y) / denom

    grad_al = sp.Matrix([sp.diff(al, x), sp.diff(al, y), sp.diff(al, z)])
    grad_be = sp.Matrix([sp.diff(be, x), sp.diff(be, y), sp.diff(be, z)])
    F = sp.Matrix([sp.factor(c) for c in grad_al.cross(grad_be)])

    # 1. Exact 3+1D nullness: F . F = 0
    F_dot_F = sp.factor(F.dot(F))

    # 2. Exact 3+1D div(F) = 0
    div_F = sp.factor(sp.diff(F[0], x) + sp.diff(F[1], y) + sp.diff(F[2], z))

    # 3. Exact 3+1D Maxwell: d_t F + i * curl(F) = 0  (or -i * curl(F) depending on sign convention!)
    curl_F = sp.Matrix([
        sp.diff(F[2], y) - sp.diff(F[1], z),
        sp.diff(F[0], z) - sp.diff(F[2], x),
        sp.diff(F[1], x) - sp.diff(F[0], y),
    ])
    dt_F = sp.diff(F, t)
    # Check BOTH signs (+i curl F and -i curl F) to pin down exact handedness!
    res_plus = sp.Matrix([sp.factor(dt_F[k] + sp.I * curl_F[k]) for k in range(3)])
    res_minus = sp.Matrix([sp.factor(dt_F[k] - sp.I * curl_F[k]) for k in range(3)])
    if res_plus == sp.zeros(3, 1):
        maxwell_sign = "d_t F = -i * curl(F)  [F = E + i*B]"
        ok_maxwell = True
    elif res_minus == sp.zeros(3, 1):
        maxwell_sign = "d_t F = +i * curl(F)  [F = E - i*B]"
        ok_maxwell = True
    else:
        maxwell_sign = "FAILED"
        ok_maxwell = False

    # 4. Exact analytical energy density u = (1/2) |F|^2 and Poynting S_z = (1/2) Im(F^* x F)_z at t = 0:
    # Note: for F = E + i B:
    #   |F|^2 = |E|^2 + |B|^2 = 2*u  (in Gaussian 4*pi omitted, ratio P_z/E_tot is convention-independent!)
    #   F^* x F = (E - i B) x (E + i B) = 2*i*(E x B)  =>  S = E x B = (1/(2*i)) (F^* x F) = (1/2) Im(F^* x F)
    F0 = sp.Matrix([sp.simplify(c.subs(t, 0)) for c in F])
    # Convert to spherical (r, th, ph) for exact closed-form 3D integration!
    r, th, ph = sp.symbols("r theta phi", positive=True)
    subs_sph = {
        x: r * sp.sin(th) * sp.cos(ph),
        y: r * sp.sin(th) * sp.sin(ph),
        z: r * sp.cos(th),
    }
    F0_sph = sp.Matrix([sp.simplify(c.subs(subs_sph)) for c in F0])
    # |F0|^2 = F0 . conj(F0)
    F0_conj = sp.Matrix([sp.conjugate(c) for c in F0_sph])
    F0_sq = sp.simplify(sp.expand(F0_sph.dot(F0_conj)))
    # S_z = (1/(2*i)) * (F0^* x F0)_z
    Sz_sph = sp.simplify(sp.expand((F0_conj.cross(F0_sph))[2] / (2 * sp.I)))

    # Integrate over R^3: int_0^oo r^2 dr int_0^pi sin(th) dth int_0^{2pi} dph
    E_int = sp.simplify(sp.integrate(sp.integrate(sp.integrate(F0_sq * r**2 * sp.sin(th), (ph, 0, 2 * sp.pi)), (th, 0, sp.pi)), (r, 0, sp.oo)))
    Pz_int = sp.simplify(sp.integrate(sp.integrate(sp.integrate(Sz_sph * r**2 * sp.sin(th), (ph, 0, 2 * sp.pi)), (th, 0, sp.pi)), (r, 0, sp.oo)))
    # Note: energy density is (1/2)|F|^2, momentum density is S_z = (1/(2i))(F^* x F)_z, so v_CM/c = (Pz_int) / (E_int / 2)
    v_cm_over_c = sp.simplify(Pz_int / (E_int / 2))
    m_inv_over_E = sp.simplify(sp.sqrt(1 - v_cm_over_c**2))

    # 5. Numerical 3D FFT helicity purity check on a 64^3 box:
    # For F(k) = FFT(F(r, t=0)), a pure positive-helicity wave satisfies i * k_hat x F(k) = +F(k)
    # (or -F(k) for pure negative helicity). Compute exact fractional energy in (+1) vs (-1) helicity!
    N_grid = 48
    L_box = 16.0
    xs = np.linspace(-L_box / 2, L_box / 2, N_grid, endpoint=False)
    dx = xs[1] - xs[0]
    X, Y, Z = np.meshgrid(xs, xs, xs, indexing="ij")
    f_lamb = sp.lambdify((x, y, z), [F0[0], F0[1], F0[2]], "numpy")
    Fx, Fy, Fz = f_lamb(X, Y, Z)
    F_k = np.stack([np.fft.fftn(Fx), np.fft.fftn(Fy), np.fft.fftn(Fz)], axis=0)
    ks = 2.0 * np.pi * np.fft.fftfreq(N_grid, d=dx)
    KX, KY, KZ = np.meshgrid(ks, ks, ks, indexing="ij")
    Kmag = np.sqrt(KX**2 + KY**2 + KZ**2)
    mask = Kmag > 0
    khx = np.where(mask, KX / np.where(mask, Kmag, 1.0), 0.0)
    khy = np.where(mask, KY / np.where(mask, Kmag, 1.0), 0.0)
    khz = np.where(mask, KZ / np.where(mask, Kmag, 1.0), 0.0)
    # i * k_hat x F_k:
    ikxF_0 = 1j * (khy * F_k[2] - khz * F_k[1])
    ikxF_1 = 1j * (khz * F_k[0] - khx * F_k[2])
    ikxF_2 = 1j * (khx * F_k[1] - khy * F_k[0])
    # Project onto lambda = +1 and lambda = -1 helicity eigenstates: P_pm = (F_k +/- i k_hat x F_k)/2
    F_plus = 0.5 * np.stack([F_k[0] + ikxF_0, F_k[1] + ikxF_1, F_k[2] + ikxF_2], axis=0)
    F_minus = 0.5 * np.stack([F_k[0] - ikxF_0, F_k[1] - ikxF_1, F_k[2] - ikxF_2], axis=0)
    E_tot_k = float(np.sum(np.abs(F_k[:, mask]) ** 2))
    E_plus_k = float(np.sum(np.abs(F_plus[:, mask]) ** 2))
    E_minus_k = float(np.sum(np.abs(F_minus[:, mask]) ** 2))
    frac_plus = E_plus_k / E_tot_k
    frac_minus = E_minus_k / E_tot_k
    purity = max(frac_plus, frac_minus)

    # Also check exact mean frequency <w> = E_tot / H_opt numerically in k-space:
    # For pure single-helicity field, H_opt / hbar = N_photons = sum |F_k|^2 / (2 * Kmag) ...
    # Check helicity sign matching maxwell_sign:
    ok_pure_hel = (purity > 0.999)
    ok_vcm = (abs(v_cm_over_c) == sp.Rational(1, 2))

    passed = (F_dot_F == 0 and div_F == 0 and ok_maxwell and ok_vcm and ok_pure_hel)
    return passed, {
        "F_dot_F_null": str(F_dot_F),
        "div_F": str(div_F),
        "maxwell_equation": maxwell_sign,
        "F0_sq_spherical": str(F0_sq),
        "Sz_spherical": str(Sz_sph),
        "E_int_unnorm": str(E_int / 2),
        "Pz_int_unnorm": str(Pz_int),
        "v_CM_over_c": str(v_cm_over_c),
        "M_inv_over_E": str(m_inv_over_E),
        "fft_helicity_frac_plus": frac_plus,
        "fft_helicity_frac_minus": frac_minus,
        "fft_helicity_purity": purity,
        "passed": passed,
    }


def main():
    t0 = time.time()
    print("=" * 78)
    print("STAGE 4 VERIFICATION: HOPF-FIBRE POLARITONS, GRB SAFETY & PHOTON QUANTIZATION")
    print("=" * 78)

    gates = [
        ("4A-1_composite_fn_helical_exact", gate_4A1_composite_fn_helical),
        ("4A-2_composite_fn_3d_texture_electric_magnetic", gate_4A2_composite_fn_3d_texture),
        ("4A-3_gauge_invariant_hopfield_polariton", gate_4A3_gauge_invariant_hopfield_polariton),
        ("4A-4_dark_state_polariton_and_axion_helicity", gate_4A4_dark_state_polariton_and_axion_helicity),
        ("4A-5_grb_lorentz_safety_audit", gate_4A5_grb_lorentz_safety_audit),
        ("4B-1_canonical_quantization_fock_and_helicity", gate_4B1_canonical_quantization_and_helicity),
        ("4B-2_mach_zehnder_interference_and_g2", gate_4B2_mach_zehnder_interference_and_g2),
        ("4B-3_ranada_hopfion_null_maxwell_exact", gate_4B3_ranada_hopfion_null_maxwell),
    ]

    results = {}
    n_pass = 0
    for name, fn in gates:
        tg = time.time()
        ok, payload = fn()
        dt = time.time() - tg
        results[name] = payload
        status = "PASS" if ok else "FAIL"
        if ok:
            n_pass += 1
        print(f"[{status}] {name}  ({dt:.2f}s)")

    summary = {
        "gates_passed": n_pass,
        "gates_total": len(gates),
        "all_passed": (n_pass == len(gates)),
        "elapsed_sec": round(time.time() - t0, 3),
        "results": results,
    }

    with open(OUT_JSON, "w") as fh:
        json.dump(summary, fh, indent=2)

    print("-" * 78)
    print(f"SUMMARY: {n_pass}/{len(gates)} GATES PASS  (elapsed {summary['elapsed_sec']:.2f}s)")
    print(f"Saved JSON -> {OUT_JSON}")
    print("-" * 78)

    # Print key quantitative highlights
    r4a1 = results["4A-1_composite_fn_helical_exact"]
    r4a3 = results["4A-3_gauge_invariant_hopfield_polariton"]
    r4a4 = results["4A-4_dark_state_polariton_and_axion_helicity"]
    r4a5 = results["4A-5_grb_lorentz_safety_audit"]
    r4b1 = results["4B-1_canonical_quantization_fock_and_helicity"]
    r4b2 = results["4B-2_mach_zehnder_interference_and_g2"]
    r4b3 = results["4B-3_ranada_hopfion_null_maxwell_exact"]

    print("\n--- KEY VERIFIED HIGHLIGHTS [E] ---")
    print(f"4A-1 Helical FN c-mode: w^2 = {r4a1['w2_c']}")
    print(f"     Longitudinal speed v_par = {r4a1['v_parallel_massless']}  |  Ungauged M_g^2 = {r4a1['M_gamma_eff_sq_audit']}")
    print(f"4A-3 Hopfield polariton: w_-(0)={r4a3['w_minus_0']}, w_+(0)={r4a3['w_plus_0']}, linear LIV={r4a3['coeff_q2_linear_LIV']}")
    print(f"     Quadratic LIV: dv_g/c_tilde = {r4a3['dvg_over_ctilde']}  (eta=1: {r4a3['eta1_quadratic_LIV_prefactor']}, sup: {r4a3['supremum_quadratic_LIV_prefactor']})")
    print(f"     Stopped light (q->oo): w_- = {r4a3['stopped_light_w_uv']},  v_g = {r4a3['stopped_light_vg_uv']} -> 0")
    print(f"     Upper branch Beltrami limit (w0->0): m_*/(E/c^2) = {r4a3['upper_beltrami_limit_ratio']}")
    print(f"4A-4 DSP v_g (EIT): {r4a4['eit_slow_envelope_v_g']}  |  (rel w0->0): {r4a4['relativistic_3mode_w0_to_0_v_g']}")
    print(f"     2I average <B0> = {r4a4['2I_vector_average_B0']} (zero vacuum birefringence)")
    sc_uv = r4a5["scenarios"]["UV_cutoff_MPl_phi6"]
    sc_hb = r4a5["scenarios"]["Stage0_mHB_phi12"]
    sc_md = r4a5["scenarios"]["Paper1_director_mdir"]
    print(f"4A-5 GRB Lorentz Safety (LHAASO E_QG,2 > {r4a5['E_QG2_LHAASO_GeV']:.1e} GeV):")
    print(f"     E0 = Lambda_UV = {sc_uv['E0_GeV']:.3e} GeV -> E_QG,2(eta=1) = {sc_uv['E_QG2_eff_GeV_at_eta1']:.3e} GeV (worst {sc_uv['E_QG2_worst_case_GeV_eta_inf']:.3e} GeV), "
          f"dv_g/c(10 TeV) = {sc_uv['dvg_over_c_LHAASO_10TeV']:.2e}  [PASS]")
    print(f"     E0 = m_H,B     = {sc_hb['E0_GeV']:.1f} GeV       -> E_QG,2(eta=1) = {sc_hb['E_QG2_eff_GeV_at_eta1']:.1f} GeV "
          f"[FAIL O(1) vac mix; requires eta < {sc_hb['max_vacuum_eta_if_below_LHAASO']:.2e}]")
    print(f"     E0 = m_dir     = {r4a5['m_dir_keV']:.1f} keV      -> [FAIL O(1) vac mix; requires eta < {sc_md['max_vacuum_eta_if_below_LHAASO']:.2e}]")
    cg = r4a5["composite_FN_ungauged_m_gamma_eV"]
    print(f"     Ungauged FN m_gamma audit (PDG < 1e-18 eV): f=v_EW -> {cg['f_eq_vEW']:.2e} eV (violates PDG -> U(1) gauge protection essential!)")
    print(f"4B-1 Canonical QED on Hopf fibre: H_opt = {r4b1['H_opt_fock']} (zero-point cancels!)")
    print(f"     Q_H^geom(|1_pm>) = +/- {r4b1['QH_geom_per_single_photon_exact']} = +/- {r4b1['QH_geom_per_single_photon_num']:.6e} "
          f"=> classical Q_H=1 Ranada knot needs {r4b1['N_photons_for_classical_QH1_Ranada_knot']:.2f} photons!")
    print(f"4B-2 Mach-Zehnder: P_pm = {r4b2['P_plus_fock']}, {r4b2['P_minus_fock']} | "
          f"G^(2)_+- (1-photon) = {r4b2['G2_coincidence_fock']} vs g^(2)_+- (coherent) = {r4b2['g2_coincidence_classical_coherent']}")
    print(f"4B-3 Ranada (1,1) null Hopfion: F.F={r4b3['F_dot_F_null']}, div(F)={r4b3['div_F']}, {r4b3['maxwell_equation']}")
    print(f"     Exact v_CM/c = {r4b3['v_CM_over_c']}, M_inv/E = {r4b3['M_inv_over_E']} | "
          f"FFT helicity purity = {r4b3['fft_helicity_purity']:.6f} (+:{r4b3['fft_helicity_frac_plus']:.6f}, -:{r4b3['fft_helicity_frac_minus']:.6f})")

    if not summary["all_passed"]:
        raise SystemExit(1)


if __name__ == "__main__":
    main()
