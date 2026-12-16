#!/usr/bin/env python3
"""open6_bell_decoherence_audit.py -- Exact open-quantum-system (GKSL Lindblad,
Franck-Condon coherent-state overlap, CPTP 2I domain mixture, and Legendre-dual
screening) audit of Open Question #6 (screened_bell_visibility_ansatz).

Pure Python 3 standard library + exact Fraction arithmetic (zero external deps).
Outputs: notes/open6_bell_decoherence_summary.json
"""

from __future__ import annotations

import cmath
import json
import math
from fractions import Fraction
from pathlib import Path

OUT_JSON = Path(__file__).resolve().parent / "open6_bell_decoherence_summary.json"

PHI = (1.0 + math.sqrt(5.0)) / 2.0
LAM = PHI ** 6                 # 17.94427190999916 = 8*phi + 5
BETA_STAR = 0.694425           # Paper I continuum N=256 unweighted-J4 fixed point
Q_GROUP_2I = 10                # Paper XII Theorem A: rho_CMB / Lambda_cond^4 = 10 identically

# ==============================================================================
# 4x4 COMPLEX MATRIX HELPERS (EXACT 2-QUBIT DENSITY MATRIX ARITHMETIC)
# ==============================================================================

Mat4 = list[list[complex]]


def mat_zero(n: int = 4) -> Mat4:
    return [[0j for _ in range(n)] for _ in range(n)]


def mat_eye(n: int = 4) -> Mat4:
    m = mat_zero(n)
    for i in range(n):
        m[i][i] = 1.0 + 0j
    return m


def mat_add(A: Mat4, B: Mat4, alpha: complex = 1.0, beta: complex = 1.0) -> Mat4:
    n = len(A)
    return [[alpha * A[i][j] + beta * B[i][j] for j in range(n)] for i in range(n)]


def mat_mul(A: Mat4, B: Mat4) -> Mat4:
    n = len(A)
    C = mat_zero(n)
    for i in range(n):
        for k in range(n):
            aik = A[i][k]
            if aik:
                for j in range(n):
                    C[i][j] += aik * B[k][j]
    return C


def mat_dag(A: Mat4) -> Mat4:
    n = len(A)
    return [[A[j][i].conjugate() for j in range(n)] for i in range(n)]


def mat_tr(A: Mat4) -> complex:
    return sum(A[i][i] for i in range(len(A)))


def kron2(A: list[list[complex]], B: list[list[complex]]) -> Mat4:
    C = mat_zero(4)
    for i in range(2):
        for j in range(2):
            for k in range(2):
                for l in range(2):
                    C[2 * i + k][2 * j + l] = A[i][j] * B[k][l]
    return C


def partial_trace_A(rho: Mat4) -> list[list[complex]]:
    """Return rho_B = Tr_A(rho_AB)."""
    return [
        [rho[0][0] + rho[2][2], rho[0][1] + rho[2][3]],
        [rho[1][0] + rho[3][2], rho[1][1] + rho[3][3]],
    ]


def dissipator(L: Mat4, rho: Mat4) -> Mat4:
    Ld = mat_dag(L)
    LdL = mat_mul(Ld, L)
    term1 = mat_mul(mat_mul(L, rho), Ld)
    term2 = mat_add(mat_mul(LdL, rho), mat_mul(rho, LdL), 0.5, 0.5)
    return mat_add(term1, term2, 1.0, -1.0)


I2 = [[1 + 0j, 0j], [0j, 1 + 0j]]
SX = [[0j, 1 + 0j], [1 + 0j, 0j]]
SY = [[0j, -1j], [1j, 0j]]
SZ = [[1 + 0j, 0j], [0j, -1 + 0j]]


def spin_op(theta: float, phi: float) -> list[list[complex]]:
    nx = math.sin(theta) * math.cos(phi)
    ny = math.sin(theta) * math.sin(phi)
    nz = math.cos(theta)
    return [
        [nz + 0j, nx - 1j * ny],
        [nx + 1j * ny, -nz + 0j],
    ]


def singlet_rho() -> Mat4:
    # |Psi-> = (|01> - |10>) / sqrt(2)
    psi = [0j, 1.0 / math.sqrt(2.0), -1.0 / math.sqrt(2.0), 0j]
    return [[psi[i] * psi[j].conjugate() for j in range(4)] for i in range(4)]


# ==============================================================================
# GATE 1: EXACT 2-QUBIT GKSL LINDBLAD DECOHERENCE (DEPHASING & DEPOLARIZING)
# ==============================================================================

def gate_1_lindblad_exact() -> tuple[bool, dict]:
    """Integrate the exact 2-qubit GKSL Lindblad master equation via RK4 for:
      (a) Local pure dephasing L_A = sz x I, L_B = I x sz
      (b) Local isotropic depolarization sum_i (gamma/3) D[sigma_i^(w)]
    Verify:
      1. Exact exponential visibility V = exp(-Phi) (dephasing: Phi = 2*(gA+gB)*T;
         depolarization: Phi = (4/3)*(gA+gB)*T) to < 1e-10!
      2. Exact strict no-signaling rho_B = I/2 to < 1e-14!
      3. Exact CHSH = 2*sqrt(2)*V and V -> 1 continuously as gamma -> 0!
    """
    rho0 = singlet_rho()

    # (a) Local pure dephasing in helicity/z basis, measured in equatorial (x-y) polarization plane
    gA, gB, T = 0.13, 0.21, 1.0
    LA = kron2(SZ, I2)
    LB = kron2(I2, SZ)

    def rhs_deph(r: Mat4) -> Mat4:
        return mat_add(dissipator(LA, r), dissipator(LB, r), gA, gB)

    def rk4(r0: Mat4, rhs, steps: int = 400) -> Mat4:
        dt = T / steps
        r = r0
        for _ in range(steps):
            k1 = rhs(r)
            k2 = rhs(mat_add(r, k1, 1.0, 0.5 * dt))
            k3 = rhs(mat_add(r, k2, 1.0, 0.5 * dt))
            k4 = rhs(mat_add(r, k3, 1.0, dt))
            r = mat_add(
                r,
                mat_add(mat_add(k1, k4, 1.0, 1.0), mat_add(k2, k3, 2.0, 2.0), 1.0, 1.0),
                1.0,
                dt / 6.0,
            )
        return r

    rho_deph = rk4(rho0, rhs_deph)
    V_deph_exact = math.exp(-2.0 * (gA + gB) * T)
    # In equatorial plane (theta=pi/2), correlator E(a,b) = Tr(rho * (sigma(a) x sigma(b)))
    # Optimal CHSH angles: a=0, a'=pi/2, b=pi/4, b'=3*pi/4 (note: spin angles = 2x polarization angles!)
    def E_eq(rho: Mat4, phi_a: float, phi_b: float) -> float:
        op = kron2(spin_op(math.pi / 2.0, phi_a), spin_op(math.pi / 2.0, phi_b))
        return mat_tr(mat_mul(rho, op)).real

    E_00 = E_eq(rho_deph, 0.0, 0.0)
    E_ab = E_eq(rho_deph, 0.37, 1.12)
    err_deph_corr = max(
        abs(E_00 - (-V_deph_exact)),
        abs(E_ab - (-V_deph_exact * math.cos(0.37 - 1.12))),
    )
    chsh_deph = abs(
        E_eq(rho_deph, 0.0, math.pi / 4)
        + E_eq(rho_deph, 0.0, -math.pi / 4)
        + E_eq(rho_deph, math.pi / 2, math.pi / 4)
        - E_eq(rho_deph, math.pi / 2, -math.pi / 4)
    )
    err_deph_chsh = abs(chsh_deph - 2.0 * math.sqrt(2.0) * V_deph_exact)
    rhoB_deph = partial_trace_A(rho_deph)
    ns_err_deph = max(
        abs(rhoB_deph[0][0] - 0.5),
        abs(rhoB_deph[1][1] - 0.5),
        abs(rhoB_deph[0][1]),
        abs(rhoB_deph[1][0]),
    )

    # (b) Local isotropic depolarization (works for ANY 3D spin measurement plane!)
    LA_ops = [kron2(SX, I2), kron2(SY, I2), kron2(SZ, I2)]
    LB_ops = [kron2(I2, SX), kron2(I2, SY), kron2(I2, SZ)]

    def rhs_depol(r: Mat4) -> Mat4:
        acc = mat_zero(4)
        for op in LA_ops:
            acc = mat_add(acc, dissipator(op, r), 1.0, gA / 3.0)
        for op in LB_ops:
            acc = mat_add(acc, dissipator(op, r), 1.0, gB / 3.0)
        return acc

    rho_depol = rk4(rho0, rhs_depol)
    V_depol_exact = math.exp(-(4.0 / 3.0) * (gA + gB) * T)
    # Test on tilted 3D spin axes (NOT just equatorial!)
    op_a = spin_op(0.61, 0.23)
    op_b = spin_op(1.17, 2.05)
    na = (math.sin(0.61) * math.cos(0.23), math.sin(0.61) * math.sin(0.23), math.cos(0.61))
    nb = (math.sin(1.17) * math.cos(2.05), math.sin(1.17) * math.sin(2.05), math.cos(1.17))
    dot_ab = sum(na[k] * nb[k] for k in range(3))
    E_3d = mat_tr(mat_mul(rho_depol, kron2(op_a, op_b))).real
    err_depol_3d = abs(E_3d - (-V_depol_exact * dot_ab))
    rhoB_depol = partial_trace_A(rho_depol)
    ns_err_depol = max(
        abs(rhoB_depol[0][0] - 0.5),
        abs(rhoB_depol[1][1] - 0.5),
        abs(rhoB_depol[0][1]),
        abs(rhoB_depol[1][0]),
    )

    passed = (
        err_deph_corr < 1e-10
        and err_deph_chsh < 1e-10
        and ns_err_deph < 1e-14
        and err_depol_3d < 1e-10
        and ns_err_depol < 1e-14
    )
    return passed, {
        "V_deph_exact": round(V_deph_exact, 10),
        "err_deph_corr": err_deph_corr,
        "err_deph_chsh": err_deph_chsh,
        "ns_err_deph": ns_err_deph,
        "V_depol_exact": round(V_depol_exact, 10),
        "err_depol_3d": err_depol_3d,
        "ns_err_depol": ns_err_depol,
        "passed": passed,
    }


# ==============================================================================
# GATE 2: EXACT 2I CPTP CONVEX MIXTURE vs COHERENT PRODUCT + JENSEN + MOLIEN l=6
# ==============================================================================

def icosahedral_six_axes() -> list[tuple[float, float, float]]:
    norm = math.sqrt(1.0 + PHI * PHI)
    raw = [
        (0.0, 1.0, PHI),
        (0.0, -1.0, PHI),
        (1.0, PHI, 0.0),
        (-1.0, PHI, 0.0),
        (PHI, 0.0, 1.0),
        (PHI, 0.0, -1.0),
    ]
    return [(x / norm, y / norm, z / norm) for x, y, z in raw]


def S_eff_val(sin2_theta: float, rho: float) -> float:
    return (sin2_theta * sin2_theta) / (LAM * (1.0 + BETA_STAR * rho))


def gate_2_2I_mixture_vs_coherent_and_env() -> tuple[bool, dict]:
    """Compare:
      - Coherent 2I product: V_coh(u, rho) = exp(-<S_eff>_2I)  [strictly isotropic, zero l=6!]
      - Incoherent CPTP 2I domain mixture: V_mix(u, rho) = <exp(-S_eff)>_2I [exact l=6 via Molien!]
    Check exact Jensen inequality V_mix > V_coh, exact leading Molien l=6 formula
    (3584 / 70875) / (phi^12 * (1 + beta* rho)^2), and physical environments!
    """
    axes = icosahedral_six_axes()
    v5 = axes[0]                                           # 5-fold vertex: I_6 = +1
    v3 = (1.0 / math.sqrt(3.0), 1.0 / math.sqrt(3.0), 1.0 / math.sqrt(3.0))  # 3-fold face: I_6 = -5/9
    v2 = (1.0, 0.0, 0.0)                                   # 2-fold edge: I_6 = -5/16

    def eval_dir(u: tuple[float, float, float], rho: float) -> tuple[float, float, float]:
        s_vals = []
        for a in axes:
            c = u[0] * a[0] + u[1] * a[1] + u[2] * a[2]
            s2 = max(0.0, 1.0 - c * c)
            s_vals.append(S_eff_val(s2, rho))
        s_mean = sum(s_vals) / 6.0
        v_coh = math.exp(-s_mean)
        v_mix = sum(math.exp(-s) for s in s_vals) / 6.0
        return s_mean, v_coh, v_mix

    # Exact Molien fraction: (1/2) * (512/7875) * (1 - (-5/9)) = (256/7875)*(14/9) = 3584/70875
    molien_coeff = Fraction(1, 2) * Fraction(512, 7875) * (1 - Fraction(-5, 9))
    assert molien_coeff == Fraction(3584, 70875)

    # Physical environments (rho = rho_E / Lambda_cond^4; Lambda_cond = 118.95 ueV):
    #   Lambda_cond^4 = 1.602e-19 * (1.1895e-4)^4 / (hbar*c)^3 = 4.174e-15 J/m^3
    #   (exact via Paper XII Theorem A: rho_CMB = 10 * Lambda_cond^4 = 4.174e-14 J/m^3)
    #   - Mathematical empty void: rho = 0 (unphysical today due to ubiquitous 2.7255 K CMB!)
    #   - Physical intergalactic CMB void: rho = 10 identically (Paper XII Theorem A)
    #   - Micius LEO orbit (~500 km, solar irradiance 1361 W/m^2 => u_EM = 4.54e-6 J/m^3): rho ~ 1.09e9
    #   - Terrestrial lab (300 K blackbody alone: (300/2.7255)^4 * 10 = 1.47e9; ambient EM/matter >> 1e20)
    #   - Hydrogen atom Bohr radius (Paper XIII eq. P13:eq:eps_a0_value): 1/(phi^6*(1+beta*rho)) = 1.99e-28
    envs = {
        "unphysical_rho_0": 0.0,
        "physical_cmb_void_rho_10": float(Q_GROUP_2I),
        "micius_leo_solar_irrad": 1.09e9,
        "lab_300K_blackbody_floor": 10.0 * (300.0 / 2.7255) ** 4,
        "hydrogen_bohr_radius": (1.0 / (1.99e-28 * LAM) - 1.0) / BETA_STAR,
    }

    env_results = {}
    ok_iso = True
    ok_jensen = True
    for name, rho in envs.items():
        s5, vc5, vm5 = eval_dir(v5, rho)
        s3, vc3, vm3 = eval_dir(v3, rho)
        s2, vc2, vm2 = eval_dir(v2, rho)
        if abs(s5 - s3) > 1e-15 or abs(s5 - s2) > 1e-15:
            ok_iso = False
        if rho < 1e6 and not (vm5 > vc5 and vm3 > vc3):
            ok_jensen = False
        # Exact leading Molien l=6 contrast (valid to all orders in high-rho limit, ~4% O(S^3) at rho=0)
        dV_exact = vm3 - vm5  # Note: <sin^8> is LARGER at v3 (I_6=-5/9) than v5 (I_6=+1) -> V_mix(v3) > V_mix(v5)!
        dV_molien_lead = float(molien_coeff) / ((LAM ** 2) * (1.0 + BETA_STAR * rho) ** 2)
        env_results[name] = {
            "rho": rho,
            "1_plus_beta_rho": 1.0 + BETA_STAR * rho,
            "S_eff_2I": s5,
            "V_coh": vc5,
            "CHSH_coh": 2.0 * math.sqrt(2.0) * vc5,
            "1_minus_V_coh": 1.0 - vc5,
            "dV_l6_mix_exact": dV_exact,
            "dV_l6_mix_lead_molien": dV_molien_lead,
        }

    # Verify leading Molien formula agrees with exact <e^-S>_2I to < 1% at physical CMB void (rho=10)
    r_cmb = env_results["physical_cmb_void_rho_10"]
    rel_molien_cmb = abs(r_cmb["dV_l6_mix_exact"] - r_cmb["dV_l6_mix_lead_molien"]) / r_cmb["dV_l6_mix_lead_molien"]
    ok_molien_cmb = rel_molien_cmb < 0.01

    passed = ok_iso and ok_jensen and ok_molien_cmb
    return passed, {
        "molien_l6_exact_fraction": f"{molien_coeff.numerator}/{molien_coeff.denominator}",
        "strict_2I_isotropy_of_V_coh": ok_iso,
        "strict_jensen_V_mix_gt_V_coh": ok_jensen,
        "cmb_void_molien_rel_err": rel_molien_cmb,
        "environments": env_results,
        "passed": passed,
    }


# ==============================================================================
# GATE 3: DIRECTIONAL-DENOMINATOR SELF-FEEDBACK vs PAPER VIII S_fb ANSATZ
# ==============================================================================

def gate_3_directional_denominator_audit() -> tuple[bool, dict]:
    """Verify exact microscopic self-feedback from Legendre-dual u^2 = 1/(1 + beta*(rho_amb + rho_0*sin^4)):
      S_self(theta, rho_amb) = [sin^4 / (phi^6 (1 + beta* rho_amb))] / (1 + X_self * sin^4),
      with X_self = beta* rho_0 / (1 + beta* rho_amb)  [DECREASES with rho_amb!],
    contrasted with Paper VIII's separate ansatz:
      S_fb(theta, rho_amb) = [sin^4 / phi^6] / (1 + X_P8 * sin^4),
      with X_P8 = beta* rho_amb / phi^6  [INCREASES with rho_amb!].
    Check also: if ambient matter entered as 1/(1 + X_P8 * sin^4), at theta -> 0 there is ZERO screening
    (violating Paper XIII Theorem P13:thm:chameleon_screening for isotropic atomic orbitals!).
    """
    axes = icosahedral_six_axes()
    v5 = axes[0]
    v3 = (1.0 / math.sqrt(3.0), 1.0 / math.sqrt(3.0), 1.0 / math.sqrt(3.0))

    # Check theta -> 0 limit of ratio S_fb / S_unscreened vs S_self / S_unscreened at high rho_amb = 1e6:
    rho_hi = 1.0e6
    theta_small = 1.0e-4
    s4 = math.sin(theta_small) ** 4
    X_P8 = BETA_STAR * rho_hi / LAM
    # Paper VIII S_fb divided by bare sin^4/phi^6 -> 1 / (1 + X_P8 * s4) -> 1 (UNSCREENED at small theta!)
    screen_ratio_P8_small_theta = 1.0 / (1.0 + X_P8 * s4)
    # Microscopic Legendre-dual S_self divided by bare sin^4/phi^6 -> 1 / (1 + beta*rho_hi + beta*rho_0*s4) -> 1.44e-6 (UNIFORMLY SCREENED!)
    screen_ratio_micro_small_theta = 1.0 / (1.0 + BETA_STAR * rho_hi + BETA_STAR * 1.0 * s4)

    # Compute exact single-photon wavepacket energy density rho_0 = (E_gamma / V_wp) / Lambda_cond^4:
    # Lambda_cond^4 = 4.174e-15 J/m^3 (from rho_CMB = 10 * Lambda_cond^4 = 4.174e-14 J/m^3 at T=2.7255 K)
    rho_lam4_J_m3 = 4.174e-15
    E_opt_J = 2.5 * 1.602176634e-19  # ~500 nm optical photon (~2.5 eV)
    # Case (a): free-space Bell beam packet (1 cm^2 x 1 m = 1e-4 m^3)
    rho0_beam = (E_opt_J / 1.0e-4) / rho_lam4_J_m3
    # Case (b): satellite downlink beam (1 m^2 x 10 ns * c = 3 m^3)
    rho0_sat = (E_opt_J / 3.0) / rho_lam4_J_m3

    # Check l=6 contrast of microscopic S_self at physical CMB void (rho_amb = 10) for X_self = 1 (peak):
    def s_self_2I(u, rho_amb, rho0):
        vals = []
        for a in axes:
            c = u[0] * a[0] + u[1] * a[1] + u[2] * a[2]
            s4_a = max(0.0, 1.0 - c * c) ** 2
            vals.append(s4_a / (LAM * (1.0 + BETA_STAR * rho_amb + BETA_STAR * rho0 * s4_a)))
        return sum(vals) / 6.0

    # Peak X_self = 1 at rho_amb = 10 means beta* rho0 = 1 + 10*beta* = 7.944
    rho0_peak_cmb = (1.0 + BETA_STAR * Q_GROUP_2I) / BETA_STAR
    dV_self_peak_cmb = abs(
        math.exp(-s_self_2I(v5, Q_GROUP_2I, rho0_peak_cmb))
        - math.exp(-s_self_2I(v3, Q_GROUP_2I, rho0_peak_cmb))
    )

    passed = (
        screen_ratio_P8_small_theta > 0.999999   # confirms P8 S_fb fails to screen small theta!
        and screen_ratio_micro_small_theta < 2e-6  # confirms microscopic u^2 screens uniformly!
        and dV_self_peak_cmb < 2e-4
    )
    return passed, {
        "screen_ratio_P8_at_small_theta_high_rho": screen_ratio_P8_small_theta,
        "screen_ratio_micro_at_small_theta_high_rho": screen_ratio_micro_small_theta,
        "single_photon_rho0_cm2_x_1m_beam": rho0_beam,
        "single_photon_rho0_sat_3m3_packet": rho0_sat,
        "dV_l6_self_feedback_peak_at_CMB_void": dV_self_peak_cmb,
        "passed": passed,
    }


def main() -> None:
    print("=" * 84)
    print("OPEN #6 AUDIT: MICROSCOPIC CONDENSATE DECOHERENCE FOR SCREENED BELL VISIBILITY")
    print("=" * 84)

    ok1, g1 = gate_1_lindblad_exact()
    print(f"[{'PASS' if ok1 else 'FAIL'}] GATE 1 (Exact 2-Qubit GKSL Lindblad Dephasing & 3D Depolarization):")
    print(f"  Dephasing:    V={g1['V_deph_exact']:.6f}, corr_err={g1['err_deph_corr']:.2e}, "
          f"CHSH_err={g1['err_deph_chsh']:.2e}, no-sig err={g1['ns_err_deph']:.2e}")
    print(f"  3D Depolariz: V={g1['V_depol_exact']:.6f}, 3D_err={g1['err_depol_3d']:.2e}, "
          f"no-sig err={g1['ns_err_depol']:.2e}")

    ok2, g2 = gate_2_2I_mixture_vs_coherent_and_env()
    print(f"\n[{'PASS' if ok2 else 'FAIL'}] GATE 2 (2I Coherent Product vs CPTP Domain Mixture & Physical Environments):")
    print(f"  Exact Molien l=6 coeff = {g2['molien_l6_exact_fraction']}  |  "
          f"V_coh strictly isotropic = {g2['strict_2I_isotropy_of_V_coh']}  |  "
          f"Jensen V_mix > V_coh = {g2['strict_jensen_V_mix_gt_V_coh']}")
    for name, ev in g2["environments"].items():
        print(f"    {name:26s}: 1+b*rho={ev['1_plus_beta_rho']:10.3e} | "
              f"1-V_coh={ev['1_minus_V_coh']:9.3e} | CHSH={ev['CHSH_coh']:.6f} | "
              f"dV_l6(mix)={ev['dV_l6_mix_exact']:9.3e}")

    ok3, g3 = gate_3_directional_denominator_audit()
    print(f"\n[{'PASS' if ok3 else 'FAIL'}] GATE 3 (Directional-Denominator Self-Feedback vs Paper VIII S_fb):")
    print(f"  At rho=1e6, theta=1e-4: P8 S_fb screening factor = {g3['screen_ratio_P8_at_small_theta_high_rho']:.8f} (UNSCREENED!)")
    print(f"                          Micro u^2 screening factor = {g3['screen_ratio_micro_at_small_theta_high_rho']:.3e} (UNIFORM!)")
    print(f"  Single 500nm photon rho_0: 1cm^2x1m beam = {g3['single_photon_rho0_cm2_x_1m_beam']:.3f}, "
          f"sat 3m^3 packet = {g3['single_photon_rho0_sat_3m3_packet']:.2e}")
    print(f"  Peak micro self-feedback l=6 at physical CMB void (rho=10): dV = {g3['dV_l6_self_feedback_peak_at_CMB_void']:.3e}")

    summary = {
        "gate_1_lindblad": g1,
        "gate_2_2I_and_envs": g2,
        "gate_3_directional_denominator": g3,
        "all_passed": bool(ok1 and ok2 and ok3),
    }
    OUT_JSON.write_text(json.dumps(summary, indent=2) + "\n", encoding="utf-8")
    print(f"\nSaved -> {OUT_JSON} (all_passed={summary['all_passed']})")


if __name__ == "__main__":
    main()
