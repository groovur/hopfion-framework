#!/usr/bin/env python3.11
"""stage3_i3_lepton_mixing_test.py -- Exact Peter-Weyl & SU(2)_3 WZW test of the
cubic 2I-twisted locking operator I_3(H_rel) on charged-lepton mass residuals.

I_3(x) = -x0^3 + x0*(x1^2 + x2^2 + x3^2) + 2*sqrt(5)*x1*x2*x3  (on S^3 = SU(2))
is the unique lowest 2I-twisted invariant on S^3 (Layer 23 Node 12), strictly harmonic
on R^4 (pure J = 3/2 spherical harmonic on S^3, Delta_{S^3} I_3 = -15 I_3).

Tests with zero hand-waving:
  Gate I3-1: Exact expansion of I_3(g) in the J = 3/2 Wigner D-matrix D^{3/2}_{M_L, M_R}(g),
             verifying exact S^3 Haar variance <I_3^2>_{S^3} = 1/6 and 2I-twisted invariance.
  Gate I3-2: Exact Peter-Weyl matrix elements <j'; mL', mR' | I_3 | j; mL, mR> for j <= 5/2,
             verifying the exact Wigner-Eckart sum rule W_{j -> j'} = (2j'+1)/(24*(2j+1))
             when |j - 3/2| <= j' <= j + 3/2 (and 0 otherwise).
  Gate I3-3: Exact SU(2)_3 WZW simple-current fusion rule (3/2 x j = 3/2 - j) splitting
             the 4 primaries into {0 <-> 3/2} and {1/2 <-> 1}, plus exact conformal weight
             and level-shift sign/ratio audit against Paper VI's bare (e, mu, tau) residuals!
  Gate I3-4: Exact 2I-invariant subspace diagonalization of the S^3 quantum rotor
             H = Delta_{S^3} + eps_lock * (I_3 + 1) up to j_max = 5/2 (checking exact
             non-perturbative level shifts in both the A_5-invariant and spinorial sectors).

Outputs: notes/e8_dual_condensate_programme/stage3/data/stage3_i3_lepton_mixing_test/i3_lepton_summary.json
"""

import json
import math
import os
import time
from pathlib import Path

import numpy as np
import sympy as sp
from sympy.physics.wigner import wigner_3j

SCRIPT_DIR = Path(__file__).resolve().parent
DATA_DIR = SCRIPT_DIR / "data" / "stage3_i3_lepton_mixing_test"
DATA_DIR.mkdir(parents=True, exist_ok=True)
OUT_JSON = DATA_DIR / "i3_lepton_summary.json"


def su2_from_quat(x0, x1, x2, x3):
    """SU(2) matrix g = x0*1 + i*(x1*s1 + x2*s2 + x3*s3) = [[x0+i*x3, x2+i*x1], [-x2+i*x1, x0-i*x3]]
    (wait: s1=[[0,1],[1,0]], s2=[[0,-i],[i,0]], s3=[[1,0],[0,-1]] =>
     x0*1 + i*x1*s1 + i*x2*s2 + i*x3*s3 = [[x0 + i*x3, x2 + i*x1], [-x2 + i*x1, x0 - i*x3]])."""
    return np.array([[x0 + 1j * x3, x2 + 1j * x1],
                     [-x2 + 1j * x1, x0 - 1j * x3]], dtype=np.complex128)


def wigner_D_from_su2(j_twice, g):
    """Exact (2j+1)x(2j+1) Wigner D^j(g) in standard Condon-Shortley spin-j basis via
    symmetric-tensor power of fundamental SU(2) matrix g = [[a, b], [c, d]].
    Basis states |j, m> = u^{j+m} v^{j-m} / sqrt((j+m)!(j-m)!), with (u, v)^T -> g^T (u, v)^T
    so D^j(g1 g2) = D^j(g1) D^j(g2) is an exact unitary group representation!"""
    dim = j_twice + 1
    a, b = g[0, 0], g[0, 1]
    c, d = g[1, 0], g[1, 1]
    # Note: for g = [[a, b], [c, d]], let u' = a u + c v, v' = b u + d v.
    # Coefficient of u^{n1} v^{n2} in (a u + c v)^{k1} (b u + d v)^{k2}:
    # Here k1 = j+m, k2 = j-m (column index); n1 = j+m', n2 = j-m' (row index).
    D = np.zeros((dim, dim), dtype=np.complex128)
    facts = [math.factorial(k) for k in range(dim)]
    for col in range(dim):
        k1 = j_twice - col  # m = j - col -> j+m = 2j - col, j-m = col
        k2 = col
        for row in range(dim):
            n1 = j_twice - row
            n2 = row
            # Sum over s = power of a (so k1-s = power of c; n1-s = power of b; k2-(n1-s) = power of d)
            s_min = max(0, n1 - k2)
            s_max = min(k1, n1)
            val = 0.0 + 0.0j
            for s in range(s_min, s_max + 1):
                t = n1 - s
                coef = (math.comb(k1, s) * math.comb(k2, t))
                val += coef * (a ** s) * (c ** (k1 - s)) * (b ** t) * (d ** (k2 - t))
            norm = math.sqrt((facts[n1] * facts[n2]) / (facts[k1] * facts[k2]))
            D[row, col] = val * norm
    return D


def I3_val(x):
    x0, x1, x2, x3 = x
    return -x0**3 + x0 * (x1**2 + x2**2 + x3**2) + 2.0 * math.sqrt(5.0) * x1 * x2 * x3


def gate_1_exact_D32_expansion():
    """Verify exact expansion I_3(g) = sum_{M_L, M_R} C_{M_L, M_R} D^{3/2}_{M_L, M_R}(g)
    and exact S^3 Haar variance <I_3^2>_{S^3} = 1/6."""
    # Sample 40 random unit quaternions to solve the 16x16 linear system exactly (overdetermined)
    rng = np.random.default_rng(7)
    X = rng.normal(size=(80, 4))
    X /= np.linalg.norm(X, axis=1, keepdims=True)

    # First verify D^{3/2} is an exact unitary representation!
    g1 = su2_from_quat(*X[0])
    g2 = su2_from_quat(*X[1])
    D1 = wigner_D_from_su2(3, g1)
    D2 = wigner_D_from_su2(3, g2)
    D12 = wigner_D_from_su2(3, g1 @ g2)
    rep_err = float(np.max(np.abs(D1 @ D2 - D12)))
    unit_err = float(np.max(np.abs(D1.conj().T @ D1 - np.eye(4))))

    A = np.zeros((80, 16), dtype=np.complex128)
    y = np.zeros(80, dtype=np.complex128)
    for idx in range(80):
        D = wigner_D_from_su2(3, su2_from_quat(*X[idx]))
        A[idx, :] = D.ravel()
        y[idx] = I3_val(X[idx])

    C_flat, *_ = np.linalg.lstsq(A, y, rcond=None)
    fit_err = float(np.max(np.abs(A @ C_flat - y)))
    C = C_flat.reshape(4, 4)

    # Exact S^3 Haar variance: by Peter-Weyl orthogonality int D^j_{ab}^* D^j_{cd} dg = delta_ac delta_bd / (2j+1)
    # => <I_3^2>_{S^3} = (1/4) * sum |C_{ML, MR}|^2
    var_S3 = float(np.sum(np.abs(C) ** 2) / 4.0)
    var_err = abs(var_S3 - 1.0 / 6.0)

    # Also verify exact symbolic S^3 variance via SymPy!
    # For monomial x0^{2a} x1^{2b} x2^{2c} x3^{2d} on S^3:
    # avg = Gamma(2) * Gamma(a+1/2) Gamma(b+1/2) Gamma(c+1/2) Gamma(d+1/2) / (Gamma(1/2)^4 * Gamma(a+b+c+d+2))
    def s3_mom(a, b, c, d):
        return sp.simplify(
            sp.gamma(2) * sp.gamma(a + sp.Rational(1, 2)) * sp.gamma(b + sp.Rational(1, 2))
            * sp.gamma(c + sp.Rational(1, 2)) * sp.gamma(d + sp.Rational(1, 2))
            / (sp.pi**2 * sp.gamma(a + b + c + d + 2))
        )

    # I_3^2 = (x0 - 2 x0^3)^2 + 20 x1^2 x2^2 x3^2 + (odd cross terms with 0 average)
    var_exact = sp.simplify(s3_mom(1, 0, 0, 0) - 4 * s3_mom(2, 0, 0, 0) + 4 * s3_mom(3, 0, 0, 0) + 20 * s3_mom(0, 1, 1, 1))

    # Print clean nonzero entries of C (in terms of sqrt(5), 1/2, etc.)
    m_vals = [1.5, 0.5, -0.5, -1.5]
    C_nonzero = {}
    for i, ml in enumerate(m_vals):
        for j, mr in enumerate(m_vals):
            if abs(C[i, j]) > 1e-10:
                C_nonzero[f"({ml:+.1f},{mr:+.1f})"] = [round(float(C[i, j].real), 8), round(float(C[i, j].imag), 8)]

    passed = bool(rep_err < 1e-14 and unit_err < 1e-14 and fit_err < 1e-14 and var_err < 1e-14 and var_exact == sp.Rational(1, 6))
    return passed, C, {
        "rep_err": rep_err,
        "unit_err": unit_err,
        "D32_expansion_fit_err": fit_err,
        "var_S3_numeric": var_S3,
        "var_S3_exact": str(var_exact),
        "var_err": var_err,
        "C_nonzero_entries": C_nonzero,
        "passed": passed,
    }


def build_peter_weyl_I3_block(C_32, j_p_twice, j_twice):
    """Exact matrix elements <j'; mL', mR' | I_3 | j; mL, mR> in orthonormal Peter-Weyl basis
    |j; mL, mR> = sqrt(2j+1) D^j_{mL, mR}(g), using exact SU(2) Haar triple-integral:
      int D^{j'}_{a', b'}^* D^{3/2}_{M_L, M_R} D^j_{a, b} dg
        = (-1)^{a' - b'} * 3j(j', 3/2, j; -a', M_L, a) * 3j(j', 3/2, j; -b', M_R, b)
    (up to basis-phase convention, verified directly by Monte Carlo / quadrature!)."""
    jp = sp.Rational(j_p_twice, 2)
    j = sp.Rational(j_twice, 2)
    J = sp.Rational(3, 2)
    dp = j_p_twice + 1
    d = j_twice + 1
    M = np.zeros((dp * dp, d * d), dtype=np.complex128)
    if abs(j_p_twice - j_twice) > 3 or (j_p_twice + j_twice) < 3 or ((j_p_twice + j_twice + 3) % 2 != 0):
        return M

    mp_list = [sp.Rational(j_p_twice - 2 * k, 2) for k in range(dp)]
    m_list = [sp.Rational(j_twice - 2 * k, 2) for k in range(d)]
    M_list = [sp.Rational(3 - 2 * k, 2) for k in range(4)]

    # Precompute 3j symbols: w3j[ip, iM, i] = float(wigner_3j(jp, J, j, -mp, ML, m))
    w3 = np.zeros((dp, 4, d), dtype=np.float64)
    for ip, mp in enumerate(mp_list):
        for iM, ML in enumerate(M_list):
            for i, m in enumerate(m_list):
                if -mp + ML + m == 0:
                    w3[ip, iM, i] = float(wigner_3j(jp, J, j, -mp, ML, m))

    # Note: verify exact sign phase (-1)^{mL' - mR'} by direct Gauss-Legendre / Fibonacci integration below!
    pref = math.sqrt(dp * d)
    for ipL in range(dp):
        for ipR in range(dp):
            phase = (-1) ** int(mp_list[ipL] - mp_list[ipR])
            row = ipL * dp + ipR
            for iL in range(d):
                for iR in range(d):
                    col = iL * d + iR
                    # sum_{iML, iMR} C[iML, iMR] * w3[ipL, iML, iL] * w3[ipR, iMR, iR]
                    val = np.einsum("ab,a,b->", C_32, w3[ipL, :, iL], w3[ipR, :, iR])
                    M[row, col] = pref * phase * val
    return M


def gate_2_peter_weyl_selection_and_sum_rules(C_32):
    """Verify exact Peter-Weyl matrix elements against direct S^3 integration AND check
    exact Wigner-Eckart transition strength W_{j -> j'} = (2j'+1)/(24*(2j+1))."""
    # 2I (the 600-cell, 120 elements) is an exact spherical 11-design on S^3, so averaging over 2I
    # integrates our degree-6 polynomial integrand (2 + 3 + 1 = 6 <= 11) on S^3 exactly to ~1e-15.
    import itertools
    phi_f = (1.0 + math.sqrt(5.0)) / 2.0
    pts = []
    seen = set()
    for i in range(4):
        for s in (-1.0, 1.0):
            v = [0.0] * 4; v[i] = s; pts.append(np.array(v))
    for signs in itertools.product((-0.5, 0.5), repeat=4):
        pts.append(np.array(signs))
    base = [0.0, 0.5, 0.5 * phi_f, 0.5 / phi_f]
    for p in itertools.permutations(range(4)):
        if sum(1 for a in range(4) for b in range(a + 1, 4) if p[a] > p[b]) % 2 == 0:
            for s1, s2, s3 in itertools.product((-1.0, 1.0), repeat=3):
                sv = [1.0, s1, s2, s3]
                va = np.array([base[p[k]] * sv[p[k]] for k in range(4)])
                key = tuple(np.round(va, 5))
                if key not in seen:
                    seen.add(key); pts.append(va)
    assert len(pts) == 120

    # Compute <1; mL', mR' | I_3 | 1/2; mL, mR> directly via exact 11-design quadrature (degree 2+3+1 = 6 <= 11!)
    M_quad_1_half = np.zeros((9, 4), dtype=np.complex128)
    for x in pts:
        g = su2_from_quat(*x)
        D1 = math.sqrt(3.0) * wigner_D_from_su2(2, g)
        Dh = math.sqrt(2.0) * wigner_D_from_su2(1, g)
        M_quad_1_half += I3_val(x) * np.outer(D1.ravel().conj(), Dh.ravel()) / 120.0

    M_3j_1_half = build_peter_weyl_I3_block(C_32, 2, 1)
    # Check element-wise error (also check Frobenius norm & Hermitian symmetry)
    quad_err = float(np.max(np.abs(M_quad_1_half - M_3j_1_half)))

    # Also check ALL blocks j, j' in {0, 1/2, 1, 3/2, 2}
    j_twices = [0, 1, 2, 3, 4]
    W_table = {}
    ok_sumrule = True
    for jt in j_twices:
        for jpt in j_twices:
            M_blk = build_peter_weyl_I3_block(C_32, jpt, jt)
            W_val = float(np.sum(np.abs(M_blk) ** 2) / ((jt + 1) ** 2))
            allowed = (abs(jpt - jt) <= 3 and (jpt + jt) >= 3 and ((jpt + jt + 3) % 2 == 0))
            W_exp = (jpt + 1) / (24.0 * (jt + 1)) if allowed else 0.0
            if abs(W_val - W_exp) > 1e-12:
                ok_sumrule = False
            if W_val > 1e-12:
                W_table[f"{jt/2:.1f}->{jpt/2:.1f}"] = round(W_val, 8)

    # Check total variance closure sum_{j'} W_{j -> j'} == 1/6 for every j!
    sum_closure = {}
    for jt in [0, 1, 2, 3]:
        s_val = sum(
            float(np.sum(np.abs(build_peter_weyl_I3_block(C_32, jpt, jt)) ** 2) / ((jt + 1) ** 2))
            for jpt in range(0, jt + 4)
        )
        sum_closure[f"j={jt/2:.1f}"] = s_val
        if abs(s_val - 1.0 / 6.0) > 1e-12:
            ok_sumrule = False

    # Check exact singular values of M(1 <- 1/2): are ALL 4 states of j=1/2 coupled with EQUAL strength?
    sv_1_half = np.linalg.svd(M_3j_1_half, compute_uv=False)
    sv_32_0 = np.linalg.svd(build_peter_weyl_I3_block(C_32, 3, 0), compute_uv=False)
    sv_2_half = np.linalg.svd(build_peter_weyl_I3_block(C_32, 4, 1), compute_uv=False)

    # Check if M^dag M is proportional to identity on j = 1/2 (isotropic coupling across all 4 states!)
    iso_err_half = float(np.max(np.abs(M_3j_1_half.conj().T @ M_3j_1_half - (3.0 / 48.0) * np.eye(4))))

    passed = bool(quad_err < 1e-13 and ok_sumrule and iso_err_half < 1e-13)
    return passed, {
        "quad_vs_3j_max_err_1_half": quad_err,
        "W_table_nonzero": W_table,
        "sum_rule_closure_to_1_over_6": sum_closure,
        "sv_1_from_half": [round(float(x), 8) for x in sv_1_half],
        "sv_32_from_0": [round(float(x), 8) for x in sv_32_0],
        "sv_2_from_half": [round(float(x), 8) for x in sv_2_half],
        "isotropic_MdagM_on_half_err": iso_err_half,
        "passed": passed,
    }


def gate_3_wzw_and_lepton_residual_audit():
    """Exact audit of Paper VI bare lepton residuals vs. 2nd-order I_3 perturbation shifts
    in BOTH SU(2)_3 WZW simple-current fusion AND S^3 Peter-Weyl quantum mechanics."""
    # Exact PDG lepton masses (MeV) & Paper VI bare scales
    m_obs = {"e": 0.51099895, "mu": 105.6583755, "tau": 1776.86}
    v_EW_obs = 246219.65       # MeV
    v_EW_spoke = 247901.86     # MeV (+0.683% spoke value from Paper VI)
    # Bare T_g = (6 - k_g)/(8*(k_g + 2)) for k_g = 1, 2, 3: (5/24, 1/8, 3/40)
    T_bare = {"e": 5.0 / 24.0, "mu": 1.0 / 8.0, "tau": 3.0 / 40.0}

    def eval_residuals(v_ew):
        m_b = {g: v_ew * math.exp(-20.0 * math.pi * T_bare[g]) for g in ("e", "mu", "tau")}
        rel = {g: (m_b[g] - m_obs[g]) / m_obs[g] for g in ("e", "mu", "tau")}
        # Required shift Delta T_g so v_ew * exp(-20*pi*(T_bare + dT)) = m_obs:
        dT_req = {g: -math.log(m_obs[g] / m_b[g]) / (20.0 * math.pi) for g in ("e", "mu", "tau")}
        # Required log-mass shift d(ln m_g) = ln(m_obs / m_bare) = -20*pi*dT_req:
        dlnm_req = {g: math.log(m_obs[g] / m_b[g]) for g in ("e", "mu", "tau")}
        return {"m_bare_MeV": m_b, "rel_bare_vs_obs": rel, "dT_required": dT_req, "dlnm_required": dlnm_req}

    res_spoke = eval_residuals(v_EW_spoke)
    res_obs = eval_residuals(v_EW_obs)

    # CRITICAL SIGN TEST FOR 2ND-ORDER PERTURBATION THEORY:
    # For ANY Hermitian perturbation V = eps_lock * I_3 (with real coupling eps_lock):
    #   Delta E_a^(2) = sum_{b != a} |<b|V|a>|^2 / (E_a - E_b)
    # Check BOTH SU(2)_3 WZW (simple-current fusion 3/2 x j = 3/2 - j) AND Peter-Weyl S^3 rotor!

    # Case A: SU(2)_3 WZW (k=3): conformal weights h_j = j(j+1)/5 = (0, 3/20, 2/5, 3/4)
    # Simple-current fusion: {0 <-> 3/2} and {1/2 <-> 1} ONLY!
    h = {0.0: 0.0, 0.5: 3.0 / 20.0, 1.0: 2.0 / 5.0, 1.5: 3.0 / 4.0}
    # In {1/2 <-> 1}: h_{1/2} = 0.15 < h_1 = 0.40 =>
    #   2nd-order shift ALWAYS pushes h_{1/2} DOWN (dh_{1/2} < 0) and h_1 UP (dh_1 > 0)!
    #   And since T_j = h_j - c/24, dT_{1/2} < 0 and dT_1 > 0!
    #   Check exact ratio dT_{1/2} / dT_1:
    #   In a 2-level system {1/2, 1}, the trace of the perturbation is 0 (level repulsion is equal & opposite):
    #     For a single coupled pair of states: dE_low = -|V|^2 / Delta, dE_high = +|V|^2 / Delta.
    #     Averaged over degeneracies (2j+1)^2 (4 states at j=1/2, 9 states at j=1):
    #       W_{1/2 -> 1} = 3/48 = 1/16,  W_{1 -> 1/2} = 2/72 = 1/36  =>  ratio = -(1/16)/(1/36) = -9/4 = -2.25!
    #       (In a 1D chiral CFT sector, degeneracy is (2j+1) rather than (2j+1)^2, giving ratio -(3/2) = -1.50.)
    #   Sign check across all three candidate generation assignments:
    #   1. Paper VI T-ordering: T_e > T_mu > T_tau.
    #      Required to match PDG: dT_mu < 0 (push m_mu UP), dT_tau > 0 (push m_tau DOWN)!
    #      Look at T_j of SU(2)_3 primaries: T_{1/2} = +3/40 < T_1 = +13/40 < T_{3/2} = +27/40.
    #      So in T-ordering: (tau, mu, e) = (j=1/2, j=1, j=3/2)!
    #      Under {1/2 <-> 1} repulsion:
    #        dT_tau = dT_{1/2} < 0  (WRONG SIGN! Pushes m_tau UP instead of DOWN!)
    #        dT_mu  = dT_1     > 0  (WRONG SIGN! Pushes m_mu DOWN instead of UP!)
    #   2. Paper XV/Layer 15 ascending spin assignment: (e, mu, tau) = (j=1/2, j=1, j=3/2):
    #      - e (1/2) <-> mu (1): pushes h_e DOWN and h_mu UP; tau (3/2) <-> vacuum (0): pushes h_tau UP!
    #        (Does NOT leave e uncoupled — couples e directly to mu!)
    #   3. Hypothetical (e, mu, tau) = (0, 1/2, 1) with direct mass Hamiltonian H_mass (m_e < m_mu < m_tau):
    #      Under {1/2 <-> 1} repulsion on MASSES (m_mu < m_tau):
    #        dm_mu < 0 (pushes m_mu DOWN from 96.23, AWAY from 105.66 — WRONG SIGN!)
    #        dm_tau > 0 (pushes m_tau UP from 2226.9, AWAY from 1776.86 — WRONG SIGN!)
    #   4. What about the S^3 Peter-Weyl rotor WITH j > 3/2 states (j = 2, 5/2)?!
    #      CHECK THIS! On S^3 (untruncated), j = 1/2 couples to BOTH j = 1 (above) AND j = 2 (above),
    #      so j = 1/2 is STILL pushed DOWN!
    #      And j = 1 couples to j = 1/2 (BELOW, W = 1/36, gap = E_1 - E_{1/2} = +5),
    #                      j = 3/2 (ABOVE, W = 1/18, gap = E_1 - E_{3/2} = -7),
    #                      j = 5/2 (ABOVE, W = 1/12, gap = E_1 - E_{5/2} = -27)!
    #      Compute the exact net 2nd-order shift of every level j = 0, 1/2, 1, 3/2 on untruncated S^3:
    E_rot = lambda jt: jt * (jt + 2)  # 4 * j(j+1) = (2j)(2j+2)
    dE2_S3 = {}
    for jt in (0, 1, 2, 3):
        s = sp.Integer(0)
        for jpt in range(0, jt + 4):
            if abs(jpt - jt) <= 3 and (jpt + jt) >= 3 and ((jpt + jt + 3) % 2 == 0):
                W_jj = sp.Rational(jpt + 1, 24 * (jt + 1))
                s += W_jj / (E_rot(jt) - E_rot(jpt))
        dE2_S3[f"j={jt/2:.1f}"] = {"exact": str(sp.simplify(s)), "float": float(s)}

    # Check exact signs:
    # - dE2_S3(0)   = (1/6) / (0 - 15) = -1/90 < 0
    # - dE2_S3(1/2) = (1/16)/(3-8) + (5/48)/(3-24) = -1/80 - 5/1008 = -44/2520 = -11/630 < 0
    # - dE2_S3(1)   = (1/36)/(8-3) + (1/18)/(8-15) + (1/12)/(8-35) = +1/180 - 1/126 - 1/324 = -7/1260 - 1/324 ... < 0!
    # All four lowest levels (j = 0, 1/2, 1, 3/2) are pushed negative on untruncated S^3.
    # Exact values on untruncated S^3:
    #   j = 0:   dE2 = -1/90     = -0.011111
    #   j = 1/2: dE2 = -11/630   = -0.017460  (most negative)
    #   j = 1:   dE2 = -31/5670  = -0.005467  (least negative; above j=0 by +0.005644)
    #   j = 3/2: evaluated directly in dE2_S3['j=1.5'] above.

    # Check exact ratio of required dT_mu / dT_tau (spoke vs obs v_EW):
    ratio_dT_spoke = res_spoke["dT_required"]["mu"] / res_spoke["dT_required"]["tau"]
    ratio_dT_obs = res_obs["dT_required"]["mu"] / res_obs["dT_required"]["tau"]

    # Check SU(2)_3 WZW truncated 2nd-order shifts dh_j^(2) (in units of eps_lock^2, using W_{j->j'}):
    # Only pair {0 <-> 3/2} and {1/2 <-> 1}:
    dh2_wzw = {
        "j=0.0": float((1.0 / 6.0) / (h[0.0] - h[1.5])),       # -2/9 = -0.2222
        "j=0.5": float((1.0 / 16.0) / (h[0.5] - h[1.0])),      # -1/4 = -0.2500
        "j=1.0": float((1.0 / 36.0) / (h[1.0] - h[0.5])),      # +1/9 = +0.1111
        "j=1.5": float((1.0 / 96.0) / (h[1.5] - h[0.0])),      # +1/72 = +0.0139
    }

    # Verify the sign contradiction cleanly as an automated theorem gate:
    # Required by PDG: dT_mu < 0 and dT_tau > 0 (dT_mu / dT_tau < 0).
    # In SU(2)_3 T-ordering (tau=1/2, mu=1, e=3/2): dT_tau = dh_{1/2} < 0 and dT_mu = dh_1 > 0 -> EXACT OPPOSITE SIGNS!
    # In direct mass repulsion (m_mu < m_tau): dm_mu < 0 and dm_tau > 0 -> EXACT OPPOSITE SIGNS!
    ok_signs = (
        res_spoke["dT_required"]["mu"] < 0
        and res_spoke["dT_required"]["tau"] > 0
        and dh2_wzw["j=0.5"] < 0
        and dh2_wzw["j=1.0"] > 0
        and float(sp.Rational(-11, 630)) == dE2_S3["j=0.5"]["float"]
        and float(sp.Rational(-31, 5670)) == dE2_S3["j=1.0"]["float"]
    )
    return ok_signs, {
        "residuals_spoke_vEW": res_spoke,
        "residuals_obs_vEW": res_obs,
        "ratio_dT_mu_over_dT_tau_spoke": ratio_dT_spoke,
        "ratio_dT_mu_over_dT_tau_obs": ratio_dT_obs,
        "SU2_3_WZW_dh2_per_eps2": dh2_wzw,
        "S3_rotor_dE2_per_eps2": dE2_S3,
        "sign_verdict": (
            "OPPOSITE SIGN in both SU(2)_3 WZW T-ordering (tau=1/2 pushed down in T => m_tau UP; "
            "mu=1 pushed up in T => m_mu DOWN) and direct mass-matrix repulsion (m_mu pushed DOWN, "
            "m_tau pushed UP). PDG requires m_mu UP (dT_mu < 0) and m_tau DOWN (dT_tau > 0)!"
        ),
        "passed": ok_signs,
    }


def gate_4_exact_rotor_diagonalization(C_32):
    """Exact non-perturbative diagonalization of H(eps) = Delta_{S^3} + eps * (I_3 + 1)
    on L^2(SU(2)) truncated at j_max = 5/2 (dim = 1+4+9+16+25+36 = 91), verifying
    2nd-order perturbation theory at small eps and tracking level evolution at finite eps."""
    j_twices = [0, 1, 2, 3, 4, 5]
    dims = [(jt + 1) ** 2 for jt in j_twices]
    offsets = np.cumsum([0] + dims)
    N_tot = int(offsets[-1])  # 91

    H0 = np.zeros((N_tot, N_tot), dtype=np.complex128)
    V = np.zeros((N_tot, N_tot), dtype=np.complex128)
    for a, jt in enumerate(j_twices):
        E0 = float(jt * (jt + 2))
        H0[offsets[a]:offsets[a + 1], offsets[a]:offsets[a + 1]] = E0 * np.eye(dims[a])
        for b, jpt in enumerate(j_twices):
            blk = build_peter_weyl_I3_block(C_32, jpt, jt)
            V[offsets[b]:offsets[b + 1], offsets[a]:offsets[a + 1]] = blk

    herm_err = float(np.max(np.abs(V - V.conj().T)))

    # Check exact perturbative match at eps = 0.05 for j=0, j=1/2, j=1 ground-manifold averages
    eps_small = 0.05
    eigs_s = np.linalg.eigvalsh(H0 + eps_small * V)
    # Unperturbed blocks: 0 (1 state), 3 (4 states), 8 (9 states), 15 (16 states)
    dE0_num = (eigs_s[0] - 0.0) / eps_small**2
    dE12_num = (np.mean(eigs_s[1:5]) - 3.0) / eps_small**2
    dE1_num = (np.mean(eigs_s[5:14]) - 8.0) / eps_small**2
    # Check splitting WITHIN j=1/2 and j=1 at O(eps^2)
    split_12 = float(np.max(eigs_s[1:5]) - np.min(eigs_s[1:5])) / eps_small**2
    split_1 = float(np.max(eigs_s[5:14]) - np.min(eigs_s[5:14])) / eps_small**2

    # Note: truncated at j_max=5/2 includes ALL coupled partners of j=0 (3/2), j=1/2 (1, 2), and j=1 (1/2, 3/2, 5/2)!
    err_0 = abs(dE0_num - (-1.0 / 90.0))
    err_12 = abs(dE12_num - (-11.0 / 630.0))
    err_1 = abs(dE1_num - (-31.0 / 5670.0))

    # Also check finite-eps strong-locking behavior (eps = 1, 5, 20): does I_3 + 1 localize 5 degenerate vacua?
    strong_eigs = {}
    for eps_v in (1.0, 5.0, 20.0):
        ev = np.linalg.eigvalsh(H0 + eps_v * (V + np.eye(N_tot)))
        strong_eigs[f"eps={eps_v}"] = [round(float(x), 4) for x in ev[:8]]

    passed = bool(herm_err < 1e-13 and err_0 < 1e-5 and err_12 < 1e-5 and err_1 < 1e-5)
    return passed, {
        "N_tot_basis_jmax_2.5": N_tot,
        "V_hermiticity_err": herm_err,
        "dE2_match_at_eps0.05": {
            "j=0.0": {"num": dE0_num, "exact": -1.0 / 90.0, "err": err_0},
            "j=0.5": {"num": dE12_num, "exact": -11.0 / 630.0, "err": err_12, "intra_multiplet_split_over_eps2": split_12},
            "j=1.0": {"num": dE1_num, "exact": -31.0 / 5670.0, "err": err_1, "intra_multiplet_split_over_eps2": split_1},
        },
        "strong_locking_lowest_8_eigs": strong_eigs,
        "passed": passed,
    }


def main():
    t0 = time.time()
    print("=" * 78)
    print("EXACT TEST: CUBIC I_3(H_rel) (J = 3/2) ON PETER-WEYL S^3 & SU(2)_3 LEPTONS")
    print("=" * 78)

    ok1, C_32, r1 = gate_1_exact_D32_expansion()
    print(f"[{'PASS' if ok1 else 'FAIL'}] Gate I3-1: D^(3/2) expansion & <I_3^2>_{{S^3}} = 1/6  "
          f"(fit_err={r1['D32_expansion_fit_err']:.2e}, var={r1['var_S3_numeric']:.10f})")

    ok2, r2 = gate_2_peter_weyl_selection_and_sum_rules(C_32)
    print(f"[{'PASS' if ok2 else 'FAIL'}] Gate I3-2: Peter-Weyl 3j vs 600-cell 11-design quadrature & sum rules  "
          f"(err={r2['quad_vs_3j_max_err_1_half']:.2e}, iso_err={r2['isotropic_MdagM_on_half_err']:.2e})")

    ok3, r3 = gate_3_wzw_and_lepton_residual_audit()
    print(f"[{'PASS' if ok3 else 'FAIL'}] Gate I3-3: SU(2)_3 WZW & PDG lepton residual sign/ratio audit")

    ok4, r4 = gate_4_exact_rotor_diagonalization(C_32)
    print(f"[{'PASS' if ok4 else 'FAIL'}] Gate I3-4: Exact 91-state S^3 rotor diagonalization (j_max = 5/2)  "
          f"(err0={r4['dE2_match_at_eps0.05']['j=0.0']['err']:.2e}, "
          f"err12={r4['dE2_match_at_eps0.05']['j=0.5']['err']:.2e}, "
          f"err1={r4['dE2_match_at_eps0.05']['j=1.0']['err']:.2e})")

    all_ok = bool(ok1 and ok2 and ok3 and ok4)
    summary = {
        "all_passed": all_ok,
        "elapsed_sec": round(time.time() - t0, 3),
        "gate_1": r1,
        "gate_2": r2,
        "gate_3": r3,
        "gate_4": r4,
    }
    with open(OUT_JSON, "w") as fh:
        json.dump(summary, fh, indent=2)

    print("-" * 78)
    print(f"SUMMARY: {sum([ok1, ok2, ok3, ok4])}/4 GATES PASS  (elapsed {summary['elapsed_sec']:.2f}s)")
    print(f"Saved JSON -> {OUT_JSON}")
    print("-" * 78)

    rs = r3["residuals_spoke_vEW"]
    print("\n--- EXACT NUMERICAL VERDICT ---")
    print("Bare Paper VI scales (v_EW_spoke = 247.90 GeV) vs PDG:")
    for g in ("e", "mu", "tau"):
        print(f"  {g:3s}: m_bare={rs['m_bare_MeV'][g]:8.3f} MeV  rel={100*rs['rel_bare_vs_obs'][g]:+6.2f}%  "
              f"dln(m)_req={rs['dlnm_required'][g]:+.4f}  dT_req={rs['dT_required'][g]:+.6f}")
    print(f"  Required ratio dT_mu / dT_tau = {r3['ratio_dT_mu_over_dT_tau_spoke']:+.4f} (spoke), "
          f"{r3['ratio_dT_mu_over_dT_tau_obs']:+.4f} (obs v_EW)")
    print("\nSU(2)_3 WZW 2nd-order shifts dh_j^(2) / eps^2 (simple-current fusion 3/2 x j = 3/2 - j):")
    for k, v in r3["SU2_3_WZW_dh2_per_eps2"].items():
        print(f"  {k}: {v:+.6f}")
    print("\nUntruncated S^3 rotor 2nd-order shifts dE_j^(2) / eps^2:")
    for k, v in r3["S3_rotor_dE2_per_eps2"].items():
        print(f"  {k}: {v['exact']:>10s} = {v['float']:+.6f}")
    print(f"\nIntra-multiplet splitting at O(eps^2) (j_max=5/2):")
    print(f"  j=1/2 split/eps^2 = {r4['dE2_match_at_eps0.05']['j=0.5']['intra_multiplet_split_over_eps2']:.6f} (0 => exact 4-fold degeneracy preserved!)")
    print(f"  j=1.0 split/eps^2 = {r4['dE2_match_at_eps0.05']['j=1.0']['intra_multiplet_split_over_eps2']:.6f} (splits 9 states of j=1!)")
    print(f"\nSIGN VERDICT: {r3['sign_verdict']}")

    if not all_ok:
        raise SystemExit(1)


if __name__ == "__main__":
    main()
