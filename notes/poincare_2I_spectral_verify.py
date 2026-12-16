"""Exact twisted spectral geometry on the Poincare homology sphere 2I\\S^3_R (R = 1).

Computes, in exact closed form over Q(sqrt(5)), for all 9 irreducible representations
of the binary icosahedral group 2I (order 120):
  - Conformal scalar Laplacian (Delta_0 + 1) lowest modes and zeta-regularised Casimir energy;
  - Maxwell / Beltrami curl (*d = +-(k+2)) left vs right spectra, eta_EM(0), and Casimir energy;
  - Dirac operator (unique spin structure on 2I\\S^3) +/- spectra, eta_D(0), APS rho-invariant,
    and Weyl/Dirac Casimir energy;
  - Regular-representation sum-rule checks against exact S^3 values (+1/240, +11/120, +17/960, 0);
  - Holonomy eigenvalues and 1D twisted Casimir energies on the 3 exceptional Seifert fibers
    of orders (2, 3, 5).

Method: for every g in 2I \\ {+-1}, chi_{V_k}(g) = sin((k+1)theta)/sin(theta) is strictly
60-periodic in k (lcm(2,4,6,10) = 60). Splitting k = 60n + r reduces every spectral zeta
and eta function to a finite sum of Hurwitz zeta values zeta_H(-m, u) = -B_{m+1}(u)/(m+1),
yielding exact algebraic values in Q(sqrt(5)) with zero truncation error.
"""

import sympy as sp

phi = (1 + sp.sqrt(5)) / 2
psi = (1 - sp.sqrt(5)) / 2  # = -1/phi

# 9 conjugacy classes of 2I (order 120) in SU(2):
#   0: +1           (size  1, theta = 0)
#   1: -1           (size  1, theta = pi)
#   2: order 4      (size 30, theta = pi/2)      [lifts of 15 C2 rotations; exceptional fiber m=2]
#   3: order 6      (size 20, theta = pi/3)      [lifts of 20 C3 rotations, tr=+1; fiber m=3]
#   4: order 3      (size 20, theta = 2*pi/3)    [lifts of 20 C3 rotations, tr=-1]
#   5: order 10 (+) (size 12, theta = pi/5)      [lifts of 12 C5^{1,4}, tr=+phi; fiber m=5]
#   6: order 5  (-) (size 12, theta = 4*pi/5)    [lifts of 12 C5^{1,4}, tr=-phi]
#   7: order 10 (+) (size 12, theta = 2*pi/5)    [lifts of 12 C5^{2,3}, tr=+1/phi]
#   8: order 5  (-) (size 12, theta = 3*pi/5)    [lifts of 12 C5^{2,3}, tr=-1/phi]
SIZES = [1, 1, 30, 20, 20, 12, 12, 12, 12]
THETAS = [
    sp.Integer(0),
    sp.pi,
    sp.pi / 2,
    sp.pi / 3,
    2 * sp.pi / 3,
    sp.pi / 5,
    4 * sp.pi / 5,
    2 * sp.pi / 5,
    3 * sp.pi / 5,
]
assert sum(SIZES) == 120


def chi_Vk(k, th):
    if th == 0:
        return sp.Integer(k + 1)
    if th == sp.pi:
        return sp.Integer(((-1) ** k) * (k + 1))
    return sp.simplify(sp.sin((k + 1) * th) / sp.sin(th))


# Exact character table of 2I (all 9 characters are real-valued):
IRREPS = {
    "1  (bos)":  [sp.Integer(1)] * 9,
    "3  (bos)":  [sp.Integer(3), sp.Integer(3), sp.Integer(-1), sp.Integer(0), sp.Integer(0), phi, phi, psi, psi],
    "3p (bos)":  [sp.Integer(3), sp.Integer(3), sp.Integer(-1), sp.Integer(0), sp.Integer(0), psi, psi, phi, phi],
    "4  (bos)":  [sp.Integer(4), sp.Integer(4), sp.Integer(0), sp.Integer(1), sp.Integer(1), sp.Integer(-1), sp.Integer(-1), sp.Integer(-1), sp.Integer(-1)],
    "5  (bos)":  [sp.Integer(5), sp.Integer(5), sp.Integer(1), sp.Integer(-1), sp.Integer(-1), sp.Integer(0), sp.Integer(0), sp.Integer(0), sp.Integer(0)],
    "2  (spin)": [sp.Integer(2), sp.Integer(-2), sp.Integer(0), sp.Integer(1), sp.Integer(-1), phi, -phi, -psi, psi],
    "2p (spin)": [sp.Integer(2), sp.Integer(-2), sp.Integer(0), sp.Integer(1), sp.Integer(-1), psi, -psi, -phi, phi],
    "4p (spin)": [sp.Integer(4), sp.Integer(-4), sp.Integer(0), sp.Integer(-1), sp.Integer(1), sp.Integer(1), sp.Integer(-1), sp.Integer(-1), sp.Integer(1)],
    "6  (spin)": [sp.Integer(6), sp.Integer(-6), sp.Integer(0), sp.Integer(0), sp.Integer(0), sp.Integer(-1), sp.Integer(1), sp.Integer(1), sp.Integer(-1)],
}


def verify_character_table():
    names = list(IRREPS.keys())
    for i, n1 in enumerate(names):
        for j, n2 in enumerate(names):
            ip = sp.simplify(sum(SIZES[c] * IRREPS[n1][c] * IRREPS[n2][c] for c in range(9)) / 120)
            assert ip == (1 if i == j else 0), f"Orthogonality fail: {n1}, {n2} -> {ip}"
    assert sum(IRREPS[n][0] ** 2 for n in names) == 120
    # Verify SU(2) restrictions V_1 == 2, V_2 == 3, V_3 == 4p, V_4 == 5, V_5 == 6
    for k_su2, label in [(1, "2  (spin)"), (2, "3  (bos)"), (3, "4p (spin)"), (4, "5  (bos)"), (5, "6  (spin)")]:
        for c in range(9):
            assert sp.simplify(chi_Vk(k_su2, THETAS[c]) - IRREPS[label][c]) == 0
    print("[PASS] 9x9 character table of 2I verified (orthogonality + sum d^2 = 120 + V_k restrictions).")


def zeta_H_neg(m, u):
    return sp.simplify(-sp.bernoulli(m + 1, u) / (m + 1))


CHI_NON_PM = [[chi_Vk(r, THETAS[c]) for c in range(2, 9)] for r in range(65)]


def m_rho(ch, k):
    val = sum(SIZES[c] * ch[c] * chi_Vk(k, THETAS[c]) for c in range(9)) / 120
    return int(sp.simplify(val))


def eval_series_exact(ch, a_mult, b_mult, k0, shift, s_val):
    """Exact analytic continuation of sum_{k>=0} (a_mult*k + b_mult) m_rho(k+k0) (k+shift)^{-s}."""
    d_rho = ch[0]
    sigma = ch[1] / d_rho
    tot = sp.Integer(0)
    for r in range(60):
        u = sp.Rational(r + shift, 60)
        pm_fac = d_rho * (1 + sigma * ((-1) ** (r + k0)))
        A_r = pm_fac * sp.Rational(1, 2)
        B_r = pm_fac * sp.Rational(k0 + 1 - shift, 120)
        c_per = sum(SIZES[c] * ch[c] * CHI_NON_PM[r + k0][c - 2] for c in range(2, 9)) / 120
        B_r = B_r + c_per
        P1 = 60 * a_mult
        P0 = b_mult - a_mult * shift
        C2 = P1 * A_r
        C1 = P1 * B_r + P0 * A_r
        C0 = P0 * B_r
        if s_val == 0:
            term = C2 * zeta_H_neg(2, u) + C1 * zeta_H_neg(1, u) + C0 * zeta_H_neg(0, u)
        elif s_val == -1:
            term = 60 * (C2 * zeta_H_neg(3, u) + C1 * zeta_H_neg(2, u) + C0 * zeta_H_neg(1, u))
        else:
            raise ValueError(s_val)
        tot += term
    return sp.simplify(tot)


def main():
    verify_character_table()

    # Check Molien series for trivial rep:
    q = sp.Symbol("q")
    H_triv = sp.series((1 + q**30) / ((1 - q**12) * (1 - q**20)), q, 0, 61).removeO()
    assert all(m_rho(IRREPS["1  (bos)"], k) == int(H_triv.coeff(q, k)) for k in range(61))
    print("[PASS] Molien series (1+q^30)/((1-q^12)(1-q^20)) matches m_1(k) for k=0..60.\n")

    hdr = (
        f"{'Irrep':10s} | {'min|D| (+,-)':>13s} | {'minEM (L,R)':>13s} | "
        f"{'eta_D(0)':>18s} | {'eta_EM(0)':>18s} | "
        f"{'E_scal':>11s} | {'E_EM':>11s} | {'E_Weyl':>11s}"
    )
    print(hdr)
    print("-" * len(hdr))

    sums = {k: sp.Integer(0) for k in ("scal", "em", "emL", "emR", "weyl", "weylP", "weylM", "etaD", "etaEM")}
    res = {}

    for name, ch in IRREPS.items():
        d = ch[0]
        # Lowest Dirac eigenvalue
        min_D = None
        for k in range(30):
            mp = (k + 2) * m_rho(ch, k)
            mm = (k + 1) * m_rho(ch, k + 1)
            if mp > 0 or mm > 0:
                min_D = (k + sp.Rational(3, 2), mp, mm)
                break
        # Lowest EM (Beltrami) eigenvalue
        min_EM = None
        for k in range(30):
            mL = (k + 3) * m_rho(ch, k)
            mR = (k + 1) * m_rho(ch, k + 2)
            if mL > 0 or mR > 0:
                min_EM = (k + 2, mL, mR)
                break

        E_scal = sp.simplify(sp.Rational(1, 2) * eval_series_exact(ch, 1, 1, 0, 1, -1))
        E_emL = sp.simplify(sp.Rational(1, 2) * eval_series_exact(ch, 1, 3, 0, 2, -1))
        E_emR = sp.simplify(sp.Rational(1, 2) * eval_series_exact(ch, 1, 1, 2, 2, -1))
        E_em = sp.simplify(E_emL + E_emR)
        eta_EM = sp.simplify(eval_series_exact(ch, 1, 1, 2, 2, 0) - eval_series_exact(ch, 1, 3, 0, 2, 0))

        E_weylP = sp.simplify(-sp.Rational(1, 2) * eval_series_exact(ch, 1, 2, 0, sp.Rational(3, 2), -1))
        E_weylM = sp.simplify(-sp.Rational(1, 2) * eval_series_exact(ch, 1, 1, 1, sp.Rational(3, 2), -1))
        E_weyl = sp.simplify(E_weylP + E_weylM)
        eta_D = sp.simplify(
            eval_series_exact(ch, 1, 2, 0, sp.Rational(3, 2), 0)
            - eval_series_exact(ch, 1, 1, 1, sp.Rational(3, 2), 0)
        )

        sums["scal"] += d * E_scal
        sums["em"] += d * E_em
        sums["emL"] += d * E_emL
        sums["emR"] += d * E_emR
        sums["weyl"] += d * E_weyl
        sums["weylP"] += d * E_weylP
        sums["weylM"] += d * E_weylM
        sums["etaD"] += d * eta_D
        sums["etaEM"] += d * eta_EM

        res[name] = {
            "d": d, "min_D": min_D, "min_EM": min_EM,
            "eta_D": eta_D, "eta_EM": eta_EM,
            "E_scal": E_scal, "E_em": E_em, "E_emL": E_emL, "E_emR": E_emR,
            "E_weyl": E_weyl, "E_weylP": E_weylP, "E_weylM": E_weylM,
        }
        sD = f"{float(min_D[0]):4.1f}({min_D[1]:2d},{min_D[2]:2d})"
        sEM = f"{int(min_EM[0]):2d}  ({min_EM[1]:2d},{min_EM[2]:2d})"
        print(
            f"{name:10s} | {sD:>13s} | {sEM:>13s} | "
            f"{str(eta_D):>18s} | {str(eta_EM):>18s} | "
            f"{float(E_scal):+11.6f} | {float(E_em):+11.6f} | {float(E_weyl):+11.6f}"
        )

    print("-" * len(hdr))
    assert sp.simplify(sums["scal"] - sp.Rational(1, 240)) == 0
    assert sp.simplify(sums["em"] - sp.Rational(11, 120)) == 0
    assert sp.simplify(sums["weyl"] - sp.Rational(17, 960)) == 0
    assert sp.simplify(sums["etaD"]) == 0
    assert sp.simplify(sums["etaEM"]) == 0
    print("[PASS] Regular-representation sum rules EXACT:")
    print(f"  sum d E_scal = {sp.simplify(sums['scal'])} (S^3 = 1/240)")
    print(f"  sum d E_EM   = {sp.simplify(sums['em'])} (S^3 = 11/120; L={sp.simplify(sums['emL'])}, R={sp.simplify(sums['emR'])})")
    print(f"  sum d E_Weyl = {sp.simplify(sums['weyl'])} (S^3 = 17/960; +={sp.simplify(sums['weylP'])}, -={sp.simplify(sums['weylM'])})")
    print(f"  sum d eta_D  = {sp.simplify(sums['etaD'])}, sum d eta_EM = {sp.simplify(sums['etaEM'])}")

    print("\n=== EXACT SYMBOLIC VALUES IN Q(sqrt(5)) ===")
    eta_D_1 = res["1  (bos)"]["eta_D"]
    eta_EM_1 = res["1  (bos)"]["eta_EM"]
    for name, r in res.items():
        d = r["d"]
        rho_D = sp.simplify(r["eta_D"] - d * eta_D_1)
        rho_EM = sp.simplify(r["eta_EM"] - d * eta_EM_1)
        print(f"\n[{name}] (dim={d})")
        print(f"  eta_D(0)  = {r['eta_D']}  (~ {float(r['eta_D']):+.8f}) | APS rho_D  = {rho_D} (~ {float(rho_D):+.8f})")
        print(f"  eta_EM(0) = {r['eta_EM']}  (~ {float(r['eta_EM']):+.8f}) | APS rho_EM = {rho_EM} (~ {float(rho_EM):+.8f})")
        print(f"  E_scal    = {r['E_scal']}  (~ {float(r['E_scal']):+.8f})")
        print(f"  E_EM      = {r['E_em']}  (~ {float(r['E_em']):+.8f}) [L={float(r['E_emL']):+.6f}, R={float(r['E_emR']):+.6f}]")
        print(f"  E_Weyl    = {r['E_weyl']}  (~ {float(r['E_weyl']):+.8f}) [+={float(r['E_weylP']):+.6f}, -={float(r['E_weylM']):+.6f}]")
        # Check exact chiral split (L-R) and (+ - -) Casimir energies!
        dEM = sp.simplify(r["E_emL"] - r["E_emR"])
        dW = sp.simplify(r["E_weylP"] - r["E_weylM"])
        print(f"  Chiral Casimir split: E_EM(L)-E_EM(R) = {dEM} (~ {float(dEM):+.6f}) | E_Weyl(+)-E_Weyl(-) = {dW} (~ {float(dW):+.6f})")

    # Check APS Chern-Simons formula for flat SU(2) connections rho in {2, 2p}:
    # Recall Atiyah-Patodi-Singer: rho_D(rho) = eta_D(rho) - 2*eta_D(1) = -2*CS(rho) (mod 2) or similar!
    print("\n=== CHERN-SIMONS / APS CHECK FOR FLAT SU(2) CONNECTIONS (2, 2p) ===")
    for name in ("2  (spin)", "2p (spin)", "4p (spin)", "6  (spin)"):
        r = res[name]
        rho_D = sp.simplify(r["eta_D"] - r["d"] * eta_D_1)
        rho_EM = sp.simplify(r["eta_EM"] - r["d"] * eta_EM_1)
        print(f"  {name}: rho_D = {rho_D} (mod 2: {sp.simplify(rho_D) % 2 if rho_D.is_rational else float(rho_D)%2}), rho_EM = {rho_EM}")

    # Check low-lying spectra (first 5 non-zero modes) of the 4 spinorial irreps!
    print("\n=== FIRST 5 DIRAC & MAXWELL MODES OF THE 4 SPINORIAL IRREPS ===")
    for name in ("2  (spin)", "2p (spin)", "4p (spin)", "6  (spin)"):
        ch = IRREPS[name]
        d_modes = []
        em_modes = []
        for k in range(30):
            mp = (k + 2) * m_rho(ch, k)
            mm = (k + 1) * m_rho(ch, k + 1)
            if mp > 0:
                d_modes.append(f"+{k+1.5:.1f}({mp})")
            if mm > 0:
                d_modes.append(f"-{k+1.5:.1f}({mm})")
            mL = (k + 3) * m_rho(ch, k)
            mR = (k + 1) * m_rho(ch, k + 2)
            if mL > 0:
                em_modes.append(f"L{k+2}({mL})")
            if mR > 0:
                em_modes.append(f"R{k+2}({mR})")
        print(f"  {name} Dirac  : {', '.join(d_modes[:8])}")
        print(f"  {name} Maxwell: {', '.join(em_modes[:8])}")

    # Check 3 exceptional Seifert fibers of orders (2, 3, 5):
    # Regular fiber has length L = pi*R. Exceptional fiber of order m in {2,3,5} has length L_m = pi*R/m.
    # For a 1D massless field on S^1 of length L with holonomy phase e^{2 pi i alpha} (0 <= alpha < 1),
    # the zeta-regularised 1D Casimir energy is:
    #   E_1D(boson, alpha; L) = (2 pi / L) * (1/2) * [zeta_H(-1, alpha) + zeta_H(-1, 1-alpha)]
    #                         = -(2 pi / L) * (1/2) * [B_2(alpha) + B_2(1-alpha)] / 2
    #                         = -(pi / L) * B_2(alpha) = -(pi / L) * (alpha^2 - alpha + 1/6)
    #   (at alpha=0: -pi/(6L), the exact 1D periodic boson Casimir energy; at alpha=1/2: +pi/(12L), exact antiperiodic!)
    # For a 1D Weyl/Dirac fermion, flip the overall sign.
    print("\n=== EXCEPTIONAL SEIFERT FIBERS (m = 2, 3, 5): EXACT HOLONOMY PHASES & 1D CASIMIR ===")
    # Generators of exceptional fibers in 2I:
    #   m=2: class 2 (order 4, theta = pi/2),  L_2 = pi/2
    #   m=3: class 3 (order 6, theta = pi/3),  L_3 = pi/3
    #   m=5: class 5 (order 10, theta = pi/5), L_5 = pi/5  (or class 7, theta = 2*pi/5)
    # For rep rho = V_j restricted to 2I (2=V_1, 3=V_2, 4p=V_3, 5=V_4, 6=V_5), eigenvalues of g(theta)
    # are e^{i (j - 2n) theta}; evaluate for the trivial (1) and fundamental (2) representations below.
    # Remember: along exceptional fiber of order m, traversing ONCE applies g_m (order 2m in 2I, g_m^m = -1).
    # In the trivial rep (1), g_m -> 1 (alpha = 0); in fundamental 2 (V_1), eigenvalues of g_m are e^{+- i pi/m} -> alpha = 1/(2m) and 1 - 1/(2m)!
    for m, name_f, L_m in [(2, "m=2 (C2, ord 4)", sp.pi / 2), (3, "m=3 (C3, ord 6)", sp.pi / 3), (5, "m=5 (C5, ord 10)", sp.pi / 5)]:
        # Fundamental 2: phases alpha = +- 1/(2m) mod 1
        a_fund = sp.Rational(1, 2 * m)
        # 1D boson Casimir per component: -(pi / L_m) * B_2(a)
        E_bos_triv = sp.simplify(-(sp.pi / L_m) * sp.bernoulli(2, 0))
        E_bos_fund = sp.simplify(-2 * (sp.pi / L_m) * sp.bernoulli(2, a_fund))
        E_ferm_triv = -E_bos_triv
        E_ferm_fund = -E_bos_fund
        # Lowest KK mode on fiber: omega_min = (2 pi / L_m) * alpha (or 2 pi / L_m for alpha=0)
        om_triv = sp.simplify(2 * sp.pi / L_m)
        om_fund = sp.simplify((2 * sp.pi / L_m) * a_fund)
        print(f"  {name_f}: L = {L_m}, alpha(2) = +-1/{2*m}, om_min(1)={om_triv}, om_min(2)={om_fund}")
        print(f"      E_1D(bos,1)={E_bos_triv} ({float(E_bos_triv):+.4f}), E_1D(bos,2)={E_bos_fund} ({float(E_bos_fund):+.4f}), E_1D(ferm,2)={E_ferm_fund} ({float(E_ferm_fund):+.4f})")


if __name__ == "__main__":
    main()
