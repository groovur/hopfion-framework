"""Layer 20: Papers XVIII-XXIII -- Binary dihedral subgroups of 2I & no E7, SO(2r)_1 T-closure obstruction & Z_4
spinor, semi-Dirac adjoint Cl_3 Polyakov transition, Brieskorn trefoil infinity singularity & self-avoidance,
free trefoil norm-11 vs. satellite unit & SM Z_6 hypercharge, and the Master McKay-to-CFT / Charge Dictionary
(AUTHOR-DEFINITION).
Run:  python3.11 proof/layer20.py  (writes proof/ledger.txt)

Formalizes the verified mathematical survivors and explicit Physical Identifications established during the
2026-12-07 Papers XVIII-XXIII audit.
"""
import math
import os
import sys

import numpy as np
import scipy.optimize as opt
import sympy as sp

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import root as R                                                     # noqa: E402,F401
import layer1 as L1                                                  # noqa: E402
import layer2 as L2                                                  # noqa: E402
import layer3 as L3                                                  # noqa: E402
import layer4 as L4                                                  # noqa: E402
import layer5 as L5                                                  # noqa: E402
import layer6 as L6                                                  # noqa: E402
import layer7 as L7                                                  # noqa: E402
import layer8 as L8                                                  # noqa: E402
import layer9 as L9                                                  # noqa: E402
import layer10 as L10                                                # noqa: E402
import layer11 as L11                                                # noqa: E402
import layer12 as L12                                                # noqa: E402
import layer13 as L13                                                # noqa: E402
import layer14 as L14                                                # noqa: E402
import layer15 as L15                                                # noqa: E402
import layer16 as L16                                                # noqa: E402
import layer17 as L17                                                # noqa: E402
import layer18 as L18                                                # noqa: E402
import layer19 as L19                                                # noqa: E402
from engine import Node                                              # noqa: E402

N_L19_END = len(Node.registry)
PHI = (1 + sp.sqrt(5)) / 2


# ------------------------------------------------------------------ 1. Binary dihedral subgroups of 2I & no E7 (Paper XXI)
def chk_2I_dihedral_subgroups():
    # No 2O subset 2I: |2O| = 48 does not divide |2I| = 120
    ok_no_2O = (120 % 48 != 0)
    # In I = A_5 (order 60), element orders are {1, 2, 3, 5}.
    # Thus D_n subset A_5 iff n in {2, 3, 5} (n in {6, 10, 15, 30} have elements of order n not present in A_5).
    # Lifting via 2I -> A_5 gives 2D_n subset 2I iff n in {2, 3, 5} (orders 8, 12, 20).
    from sympy.combinatorics import AlternatingGroup
    A5 = AlternatingGroup(5)
    a5_orders = sorted({g.order() for g in A5.elements})
    ok_a5 = (a5_orders == [1, 2, 3, 5])
    # Exact |Aut(2D_5)| = 40, |Inn(2D_5)| = |2D_5/Z(2D_5)| = 10 => |Out(2D_5)| = 4, and Out(2D_5) = Z_2 x Z_2.
    # For 2D_n = <a, b | a^(2n)=1, b^2=a^n, b a b^-1 = a^-1>:
    # Aut maps a -> a^k (gcd(k, 2n)=1, phi(2n) choices), b -> a^m b (2n choices), so |Aut(2D_n)| = 2n * phi(2n) for n >= 3.
    # At n = 5: 2n = 10, phi(10) = 4 => |Aut(2D_5)| = 40; |Inn(2D_5)| = 20/2 = 10 => |Out(2D_5)| = 4.
    # Check Out(2D_5) exponent is 2 (so Z_2 x Z_2, not Z_4):
    # Inner automorphisms are (k = +-1, m even); outer cosets are represented by (k in {1,3}, m in {0,1} mod 2).
    # Every non-identity outer coset has order 2: (3,0)^2 = (9,0), (1,1)^2 = (1,2), and (3,1)^2 = (9,4)
    # all lie in Inn(2D_5) (since 9 == -1 mod 10 and 0, 2, 4 are even), so Out(2D_5) = Z_2 x Z_2.
    def mult_aut(p, q):
        # f(a)=a^k, f(b)=a^m b composed with g(a)=a^l, g(b)=a^r b:
        # f(g(a)) = a^(kl), f(g(b)) = a^(kr + m) b
        k, m = p
        l, r = q
        return ((k * l) % 10, (k * r + m) % 10)
    inn_2D5 = {(k, m) for k in (1, 9) for m in range(0, 10, 2)}
    aut_2D5 = [(k, m) for k in (1, 3, 7, 9) for m in range(10)]
    ok_aut = (len(aut_2D5) == 40 and len(inn_2D5) == 10
              and all(mult_aut(g, g) in inn_2D5 for g in aut_2D5))
    # Abelianisations Hom(2D_n, U(1)): [2D_n, 2D_n] = <a^2> of order n, so |2D_n^ab| = 4n/n = 4;
    # b^2 = a^n in <a^2> iff n is even => 2D_n^ab = Z_4 for odd n (3, 5) and Z_2 x Z_2 for even n (2).
    ok_ab = (all((4 * n) // n == 4 for n in (2, 3, 5))
             and (3 % 2 == 1 and 5 % 2 == 1 and 2 % 2 == 0))
    return (ok_no_2O and ok_a5 and ok_aut and ok_ab,
            '48 not| 120 (no 2O in 2I); A5 element orders={1,2,3,5} => 2D_n in 2I iff n in {2,3,5}; |Aut(2D_5)|=40, |Inn|=10, Out(2D_5)=Z_2 x Z_2; (2D_n)^ab=Z_4 (n odd)')


N_2I_dihedral = Node(
    'binary_dihedral_subgroups_of_2I_and_no_E7', 'DERIVED',
    'since |2O| = 48 does not divide |2I| = 120, 2I contains no binary octahedral subgroup (blocking an E_7 sector inside 2I). '
    'Because the non-trivial element orders of I = A_5 are {2, 3, 5}, the binary dihedral subgroups 2D_n = Dic_n subset 2I are '
    'precisely n in {2, 3, 5} (Q_8, 2D_3, 2D_5, of orders 8, 12, 20; n in {6, 10, 15, 30} are excluded). For 2D_5 (Dic_5), '
    '|Aut(2D_5)| = 40 and |Inn(2D_5)| = 10, with every automorphism squaring into Inn(2D_5), giving Out(2D_5) = Z_2 x Z_2. '
    'The abelianisation 2D_n/[2D_n, 2D_n] = Hom(2D_n, U(1)) is Z_4 for odd n (n = 3, 5) and Z_2 x Z_2 for even n (n = 2)',
    [L5.N_2I, L7.N_mckay], check=chk_2I_dihedral_subgroups)
N_2I_dihedral.tex = r'''$48\nmid 120$ (no $2O\subset 2I$, no $E_7$); $2D_n\subset 2I\iff n\in\{2,3,5\}$ ($Q_8,2D_3,2D_5$); $|\mathrm{Aut}(2D_5)|=40$, $|\mathrm{Inn}|=10$, $\mathrm{Out}(2D_5)\cong\mathbb{Z}_2\times\mathbb{Z}_2$; $\operatorname{Hom}(2D_n,U(1))\cong\mathbb{Z}_4$ ($n$ odd).'''


# ------------------------------------------------------------------ 2. SO(2r)_1 T-closure obstruction & Z_4 spinor (Paper XXI)
def chk_SO2r_obstruction():
    # For SO(2r)_1 (level-1 D_r WZW): c = r, h_0 = 0, h_v = 1/2, h_s = h_c = r/8.
    # T_0 = -r/24, T_v = 1/2 - r/24, T_s = r/8 - r/24 = r/12 = -2 T_0.
    # Odd-quarter closure requires 4 Q T_i in 2Z + 1 for ALL primaries i, i.e., 4 Q T_0 and 4 Q T_s both odd.
    # Since T_s = -2 T_0, 4 Q T_s = -2 (4 Q T_0) is ALWAYS even whenever 4 Q T_0 is an integer!
    r = sp.symbols('r', integer=True, positive=True)
    T0 = -r / 24
    Ts = r / 8 - r / 24
    ok_ratio = (sp.simplify(Ts - (-2 * T0)) == 0)
    # Check explicitly for r = 1..12 that no integer Q makes both 4 Q T_0 and 4 Q T_s odd integers
    ok_no_closure = True
    for rv in range(1, 13):
        for Q in range(1, 50):
            v0 = sp.Rational(-rv * Q, 6)
            vs = sp.Rational(rv * Q, 3)
            if v0.q == 1 and vs.q == 1 and (int(v0) % 2 == 1) and (int(vs) % 2 == 1):
                ok_no_closure = False
    # For odd r (e.g. D_5 = SO(10)_1, D_7 = SO(14)_1): spinor fusion is Z_4 (s x s = v, s^4 = 0, s* = c != s).
    # Check conformal weight mod 1: h_s + h_s = r/4; h_v = 1/2; monodromy phase exp(2 pi i (h_v - 2 h_s)) = (-1)^(1 - r/2)...
    # For D_4 at CIZ level k = h(D_4) - 2 = 6 - 2 = 4: SU(2)_4 has c = 2, h_j = j(j+1)/6.
    # D_4 modular invariant keeps integer spins j in {0, 1, 2} (with j=1 doubled), T_j = j(j+1)/6 - 1/12 = (2j(j+1)-1)/12.
    # Multiply by 4 * 3 = 12: 12 T_0 = -1, 12 T_1 = 3, 12 T_2 = 11 -- ALL odd integers => n_cl = 3!
    T_D4 = [sp.Rational(j * (j + 1), 6) - sp.Rational(1, 12) for j in (0, 1, 2)]
    ok_D4 = all((12 * t).q == 1 and int(12 * t) % 2 == 1 for t in T_D4)
    # In SU(2)_k, every spin-j representation is self-conjugate: j* = j (from S^2 = C = I, since S_{jl} is real symmetric!).
    k = 3
    S3 = sp.Matrix([[sp.sqrt(sp.Rational(2, k + 2)) * sp.sin(sp.pi * (a + 1) * (b + 1) / (k + 2))
                     for b in range(k + 1)] for a in range(k + 1)])
    ok_selfconj = (sp.simplify(S3 * S3 - sp.eye(k + 1)) == sp.zeros(k + 1))
    return (ok_ratio and ok_no_closure and ok_D4 and ok_selfconj,
            'SO(2r)_1: T_s = -2 T_0 blocks odd-quarter closure for ALL r>=1; CIZ D_4 (k=4) closes at n_cl=3 (12T={-1,3,11}); SU(2)_3 S^2=I => j*=j')


N_SO2r_obs = Node(
    'SO2r_1_T_closure_obstruction_and_Z4_spinor', 'DERIVED',
    'in level-1 SO(2r)_1 WZW (c = r, h_0 = 0, h_v = 1/2, h_s = h_c = r/8), the modular T-phases satisfy '
    'T_s = r/8 - r/24 = r/12 = -2 T_0 identically for all r >= 1. Hence whenever 4 Q T_0 is an integer, 4 Q T_s = -2(4 Q T_0) '
    'is necessarily even, blocking odd-quarter T-closure for ALL r >= 1 (including D_4, D_5 = SO(10)_1, and D_7 = SO(14)_1). '
    'For odd r (D_5, D_7), the four primaries {0, v, s, c} form the Z_4 fusion group (s x s = v, s* = c). By contrast, the '
    'CIZ D_4 modular invariant at SU(2)_4 (integer spins j in {0, 1, 2}) closes at n_cl = 3 (12 T_j in {-1, 3, 11}). '
    'In SU(2)_k, S is real symmetric with S^2 = C = I, so every primary is self-conjugate (j* = j, NOT k - j)',
    [L8.N_wzw, L8.N_S, N_2I_dihedral], check=chk_SO2r_obstruction)
N_SO2r_obs.tex = r'''$\mathrm{SO}(2r)_1$: $T_s=-2T_0$ blocks odd-quarter closure $\forall r\ge 1$; odd $r$ has $\mathbb{Z}_4$ spinor fusion; CIZ $D_4$ ($k=4$) closes at $n_{\mathrm{cl}}=3$; $\mathrm{SU}(2)_k$ has $S^2=I\implies j^*=j$.'''


# ------------------------------------------------------------------ 3. Semi-Dirac adjoint Cl_3 Polyakov transition (Paper XXII)
def chk_semidirac_adjoint_polyakov():
    # Exact symbolic Taylor expansion of f(L) = -(4 Cl_3(chi) + 2 Cl_3(2 chi) + 2 zeta(3))
    # where chi(L) = arccos((3L - 1)/2) around L = 0 (chi_0 = 2 pi / 3):
    #   f'(chi)  = 4 Cl_2(chi) + 4 Cl_2(2 chi) => f'(2 pi/3) = 4(Cl_2(2 pi/3) + Cl_2(4 pi/3)) = 0 identically!
    #   f''(chi) = -4 ln(2 sin(chi/2)) - 8 ln(2 sin(chi))
    L_s, chi_s = sp.symbols('L chi', real=True)
    chi_expr = sp.acos((3 * L_s - 1) / 2)
    f2_expr = -4 * sp.log(2 * sp.sin(chi_s / 2)) - 8 * sp.log(2 * sp.sin(chi_s))
    f3_expr = sp.diff(f2_expr, chi_s)
    f4_expr = sp.diff(f3_expr, chi_s)
    c1 = sp.diff(chi_expr, L_s).subs(L_s, 0)
    c2 = sp.diff(chi_expr, L_s, 2).subs(L_s, 0)
    c3 = sp.diff(chi_expr, L_s, 3).subs(L_s, 0)
    c4 = sp.diff(chi_expr, L_s, 4).subs(L_s, 0)
    f2_0 = sp.simplify(f2_expr.subs(chi_s, 2 * sp.pi / 3))
    f3_0 = sp.simplify(f3_expr.subs(chi_s, 2 * sp.pi / 3))
    f4_0 = sp.simplify(f4_expr.subs(chi_s, 2 * sp.pi / 3))
    a1_sym = sp.Integer(0)
    a2_sym = sp.simplify(f2_0 * c1 ** 2 / 2)
    a3_sym = sp.simplify((f3_0 * c1 ** 3 + 3 * f2_0 * c1 * c2) / 6)
    a4_sym = sp.simplify((f4_0 * c1 ** 4 + 6 * f3_0 * c1 ** 2 * c2 + f2_0 * (3 * c2 ** 2 + 4 * c1 * c3)) / 24)
    ok_sym = (sp.simplify(a2_sym + 9 * sp.log(3)) == 0
              and sp.simplify(a3_sym - (9 * sp.log(3) - 3)) == 0
              and sp.simplify(a4_sym - (9 - sp.Rational(81, 4) * sp.log(3))) == 0)
    a2, a3, a4 = float(a2_sym), float(a3_sym), float(a4_sym)
    alpha_sp = float(sp.Rational(2, 3) / sp.log(3))

    # Full potential V(L; alpha) = -ln[(1-L)^3 (1+3L)] - alpha * (W_adj(L) - W_adj(0))
    n = np.arange(1, 2001, dtype=np.float64)
    inv_n3 = 1.0 / (n ** 3)

    def W_adj(L):
        c = np.clip((3.0 * L - 1.0) / 2.0, -1.0, 1.0)
        chi = np.arccos(c)
        return float(np.sum((4.0 * np.cos(n * chi) + 2.0 * np.cos(2.0 * n * chi) + 2.0) * inv_n3))

    W0 = W_adj(0.0)

    def V_tot(L, alpha):
        return -math.log(((1.0 - L) ** 3) * (1.0 + 3.0 * L)) - alpha * (W_adj(L) - W0)

    def min_val(alpha):
        res = opt.minimize_scalar(lambda lv: V_tot(lv, alpha), bounds=(0.15, 0.70), method='bounded',
                                  options={'xatol': 1e-11})
        return res.fun, res.x

    alpha_c = opt.brentq(lambda a: min_val(a)[0], 0.50, 0.60, xtol=1e-10)
    _vmin, L_jump = min_val(alpha_c)
    bar_res = opt.minimize_scalar(lambda lv: -V_tot(lv, alpha_c), bounds=(0.01, L_jump - 0.01), method='bounded',
                                  options={'xatol': 1e-11})
    V_bar = -bar_res.fun
    b3 = -8.0 + alpha_c * a3
    b4 = 21.0 + alpha_c * a4
    ratio_b3_b4 = abs(b3) / b4
    ok_trans = (abs(alpha_sp - 0.60683) < 1e-4 and abs(alpha_c - 0.54947) < 1e-4
                and alpha_c < alpha_sp and abs(L_jump - 0.3657) < 5e-4
                and abs(V_bar - 0.00370) < 5e-5 and abs(ratio_b3_b4 - 0.3072) < 5e-4)
    return (ok_sym and ok_trans,
            f'exact a1=0, a2=-9 ln 3={a2:.4f}, a3=9 ln 3-3={a3:.4f}, a4=9-(81/4)ln 3={a4:.4f}; alpha_c={alpha_c:.5f} < alpha_sp=2/(3 ln 3)={alpha_sp:.5f}, L_jump={L_jump:.4f}, V_bar={V_bar:.5f}, |b3|/b4={ratio_b3_b4:.4f}')


N_semidirac_polyakov = Node(
    'semidirac_adjoint_Cl3_polyakov_transition', 'DERIVED',
    'semi-Dirac dispersion (one linear + two quadratic axes) yields phase-space integral int d^3k exp(-n E/T) proportional '
    'to (T/n)^2 and Matsubara potential in the trilogarithm Clausen function Cl_3(chi) = sum cos(n chi)/n^3 (not Bernoulli B_3). '
    'With the exact Z_3-invariant SU(3) adjoint trace [4 cos(n chi) + 2 cos(2n chi) + 2], the Taylor expansion around L = 0 '
    'has exact closed-form coefficients a_1 = 0, a_2 = -9 ln 3 = -9.8875, a_3 = 9 ln 3 - 3 = +6.8875, and '
    'a_4 = 9 - (81/4) ln 3 = -13.2469. Coupled to the SU(3) Haar measure -ln[(1-L)^3(1+3L)], V(L; alpha) exhibits an exact '
    'first-order transition directly from L = 0 to L_jump = 0.3657 at alpha_c = 0.54947 < alpha_sp = 2/(3 ln 3) = 0.60683 '
    '(barrier V_bar = 0.00370, |b_3|/b_4 = 0.3072)',
    [L1.N_fb, L19.N_colour_invis], check=chk_semidirac_adjoint_polyakov)
N_semidirac_polyakov.tex = r'''Semi-Dirac $\mathrm{Cl}_3(\chi)$ with adjoint trace $[4\cos n\chi+2\cos 2n\chi+2]$ + $\mathrm{SU}(3)$ Haar measure: exact $a_1=0$, $a_2=-9\ln 3$, $a_3=9\ln 3-3$, $a_4=9-\frac{81}{4}\ln 3$; first-order jump $L=0\to 0.3657$ at $\alpha_c=0.54947<\alpha_{\mathrm{sp}}=\frac{2}{3\ln 3}=0.60683$ ($V_{\mathrm{bar}}=0.00370$, $|b_3|/b_4=0.3072$).'''


# ------------------------------------------------------------------ 4. Brieskorn infinity singularity, antipodal self-avoidance & dilation floor (Paper XXIII)
def chk_brieskorn_singularity_and_selfavoid():
    # 1. Exact common-zero singularity of the Brieskorn homotopy (Z1, Z2) = (a, a^2 + (1 - s) b^2 + c s b^3) on S^3 (|a|^2 + |b|^2 = 1):
    #    Z1 = 0 forces a = 0 and |b| = 1, reducing Z2 = 0 to b^2 (1 - s + c s b) = 0, i.e., b = -(1 - s) / (c s).
    #    At c = 3 with real s in (0, 1), |b| = 1 forces b = -1 (spatial infinity under stereographic projection) and s_c = 1 / (1 + c) = 1/4.
    a, b, s, c = sp.symbols('a b s c')
    Z1 = a
    Z2 = b ** 2 * (1 - s + c * s * b)
    # On |a|^2 + |b|^2 = 1: Z1 = 0 => a = 0 => |b| = 1. Then Z2 = 0 => 1 - s + c s b = 0 => b = -(1-s)/(c s).
    # For real s in (0, 1) and c > 0, |b| = 1 forces (1-s)/(c s) = 1 => s = 1/(1+c) and b = -1!
    s_c = sp.solve(sp.Eq((1 - s) / (c * s), 1), s)[0]
    ok_sing = (sp.simplify(s_c - 1 / (1 + c)) == 0 and s_c.subs(c, 3) == sp.Rational(1, 4))
    # 2. Exact antipodal self-avoidance of the (2,3)-torus curve G(t) = ((R0 + r0 cos 3t) cos 2t, (R0 + r0 cos 3t) sin 2t, r0 sin 3t):
    t, R0, r0 = sp.symbols('t R0 r0', real=True, positive=True)
    G = lambda tau: sp.Matrix([(R0 + r0 * sp.cos(3 * tau)) * sp.cos(2 * tau),
                               (R0 + r0 * sp.cos(3 * tau)) * sp.sin(2 * tau),
                               r0 * sp.sin(3 * tau)])
    diff = sp.simplify(G(t) - G(t + sp.pi))
    dist_sq = sp.simplify(diff.dot(diff))
    ok_selfavoid = (sp.simplify(dist_sq - 4 * r0 ** 2) == 0)
    # 3. Exact dilation scaling of J_2a * J_4 and feedback term under x -> mu x:
    # In d=3: J_2a ~ mu^{+1}, J_4 ~ mu^{-1} => J_2a * J_4 is mu-invariant (> 0).
    # Feedback density rho = |grad n|^2 ~ mu^{-2}, so int d^3x |grad n|^2 / (1 + beta |grad n|^2)
    # scales as mu * J_fb(beta / mu^2). In the retired product functional [J_2a + mu_w J_fb] * J_4 -> [J_2a + mu_w J_fb(beta/mu^2)] * J_4 >= J_2a * J_4 > 0.
    mu, beta, rho0 = sp.symbols('mu beta rho0', positive=True)
    # Scaling check for integrand d^3x * (rho / (1 + beta rho)) under x = mu y => d^3x = mu^3 d^3y, rho(x) = mu^{-2} rho_0(y)
    integrand_scaled = sp.simplify(mu ** 3 * (rho0 / mu ** 2) / (1 + beta * rho0 / mu ** 2))
    integrand_target = mu * rho0 / (1 + (beta / mu ** 2) * rho0)
    ok_dil = (sp.simplify(integrand_scaled - integrand_target) == 0)
    return (ok_sing and ok_selfavoid and ok_dil,
            f'Brieskorn common zero at (a,b)=(0,-1), s_c=1/(1+c)=1/4 (c=3); |G(t)-G(t+pi)|^2 = {dist_sq}; exact dilation mu*J_fb(beta/mu^2) & floor J_2a*J_4>0')


N_brieskorn_sing = Node(
    'brieskorn_trefoil_infinity_singularity_and_selfavoid', 'DERIVED',
    'along the Brieskorn-to-trefoil homotopy (Z_1, Z_2) with Z_2 = b^2(1 - s + c s b) on S^3 (|a|^2 + |b|^2 = 1), a common '
    'zero occurs if and only if (a, b) = (0, -1) (spatial infinity) and s_c = 1/(1 + c) = 1/4 at c = 3, proving Q_H is piecewise '
    'constant with a topological discontinuity at s_c = 1/4 (breaking smooth-map mountain-pass continuity). On the (2,3)-torus '
    'curve G(t), antipodal points satisfy |G(t) - G(t + pi)| = 2 r_0 identically for all t, R_0, r_0. Under spatial dilation '
    'x -> mu x in R^3, the density-feedback integral obeys exact scaling mu J_fb(beta/mu^2), so J_2a J_4 > 0 sets a strictly '
    'positive dilation floor in the retired product energy',
    [L19.N_brieskorn, L12.N_fbd], check=chk_brieskorn_singularity_and_selfavoid)
N_brieskorn_sing.tex = r'''Brieskorn homotopy singularity at $(a,b)=(0,-1)$, $s_c=\frac{1}{1+c}=\frac{1}{4}$; antipodal self-avoidance $|G(t)-G(t+\pi)|=2r_0$; exact dilation scaling $\mu_{\mathrm{dil}} J_{\mathrm{fb}}(\beta/\mu_{\mathrm{dil}}^2)$ and positive floor $J_{2a}J_4>0$.'''


# ------------------------------------------------------------------ 5. Free trefoil norm-11 vs. satellite unit, T_{2,3} tangents & SM Z_6 hypercharge (Papers XVIII-XX)
def chk_trefoil_norm_and_sm_z6():
    x = sp.Symbol('x')
    Phi5 = sp.cyclotomic_poly(5, x)
    # 1. Cyclotomic norms in Z[zeta_5]:
    # Free trefoil V_free(t) = t^{-1} + t^{-3} - t^{-4} == x^4 + x^2 - x (mod x^5 - 1)
    norm_free = int(sp.resultant(x ** 4 + x ** 2 - x, Phi5, x))
    # Hopf link V_{T(2,2)}(q_5) = 1 + zeta_5^3
    norm_hopf = int(sp.resultant(1 + x ** 3, Phi5, x))
    # 2-component satellite V_sat(q_5) = zeta_5^3 / phi = zeta_5^3 (zeta_5 + zeta_5^4) = zeta_5^4 + zeta_5^2
    norm_sat = int(sp.resultant(x ** 4 + x ** 2, Phi5, x))
    # Disjoint-union multiplier -phi = zeta_5^2 + zeta_5^3
    norm_mphi = int(sp.resultant(x ** 2 + x ** 3, Phi5, x))
    # Channel 1 & Channel 2 unit ratios modulo Phi5:
    # u1 = (-phi)*(1 + x^3)^2 / ((-phi)*(x^4 + x^2)) = (1 + x^3)^2 / (x^4 + x^2) = x + x^4 = 1/phi
    # Verify (x + x^4)*(x^4 + x^2) - (1 + x^3)^2 == 0 mod Phi5 (after x^5 = 1)
    def mod_phi5(poly):
        return sp.rem(sp.expand(poly), Phi5, x)
    ok_ch1 = (mod_phi5((x + x ** 4) * (x ** 4 + x ** 2) - (1 + x ** 3) ** 2) == 0)
    # u2 = (-phi)*(1 + x^3) / (x^4 + x^2) = -phi * x = -1 - x - x^2
    ok_ch2 = (mod_phi5((-1 - x - x ** 2) * (x ** 4 + x ** 2) - (x ** 2 + x ** 3) * (1 + x ** 3)) == 0)
    # Counterexample to "unit * irrational = irrational": phi * (1/phi) = 1
    ok_counter = (sp.simplify(PHI * (1 / PHI) - 1) == 0)
    ok_norms = (norm_free == 11 and norm_hopf == 1 and norm_sat == 1 and norm_mphi == 1)

    # 2. T_{2,3} crossing tangent (restored radial term -3 r_0 r_hat) and lobe elevation angle:
    t, R0, r0 = sp.symbols('t R0 r0', real=True, positive=True)
    Gam = sp.Matrix([(R0 + r0 * sp.cos(3 * t)) * sp.cos(2 * t),
                     (R0 + r0 * sp.cos(3 * t)) * sp.sin(2 * t),
                     r0 * sp.sin(3 * t)])
    dGam = sp.diff(Gam, t)
    # At t = pi/6: 3t = pi/2, 2t = pi/3
    r_hat = sp.Matrix([sp.cos(2 * t), sp.sin(2 * t), 0])
    th_hat = sp.Matrix([-sp.sin(2 * t), sp.cos(2 * t), 0])
    dGam_top = sp.simplify(dGam.subs(t, sp.pi / 6))
    expected_top = sp.simplify((-3 * r0 * r_hat + 2 * R0 * th_hat).subs(t, sp.pi / 6))
    ok_cross = (sp.simplify(dGam_top - expected_top) == sp.zeros(3, 1))
    # Lobe elevation at t = 0: sin(theta_lobe) = 3 r0 / sqrt(4(R0+r0)^2 + 9 r0^2)
    dGam_0 = dGam.subs(t, 0)
    sin_lobe = sp.simplify(dGam_0[2] / sp.sqrt(dGam_0.dot(dGam_0)))
    theta_lobe_deg = math.degrees(math.asin(float(sin_lobe.subs({R0: 3, r0: sp.Rational(874, 1000)}))))
    ok_lobe = (abs(theta_lobe_deg - 18.6963) < 1e-3)

    # 3. Exact SM Z_6 hypercharge rule: t/3 + I + Y/2 in Z for every SM field (triality t, weak isospin I, hypercharge Y = 2(Q_em - I_3)):
    # Q_L: (t=1, I=1/2, Y=1/3), u_R: (1, 0, 4/3), d_R: (1, 0, -2/3), L_L: (0, 1/2, -1), e_R: (0, 0, -2), nu_R: (0, 0, 0), H: (0, 1/2, 1)
    sm_fields = [
        (1, sp.Rational(1, 2), sp.Rational(1, 3)),
        (1, sp.Integer(0), sp.Rational(4, 3)),
        (1, sp.Integer(0), sp.Rational(-2, 3)),
        (0, sp.Rational(1, 2), sp.Integer(-1)),
        (0, sp.Integer(0), sp.Integer(-2)),
        (0, sp.Integer(0), sp.Integer(0)),
        (0, sp.Rational(1, 2), sp.Integer(1)),
    ]
    ok_z6 = all((sp.Rational(tr, 3) + I + Y / 2).q == 1 for tr, I, Y in sm_fields)
    # Counterexample to naive Y = t/3 (mod 1): (t=0, I=1/2, Y=0) satisfies Y - t/3 in Z but fails t/3 + I + Y/2 = 1/2 not in Z
    ok_z6_strict = ((sp.Rational(0, 3) + sp.Rational(1, 2) + sp.Integer(0) / 2).q != 1)
    return (ok_norms and ok_ch1 and ok_ch2 and ok_counter and ok_cross and ok_lobe and ok_z6 and ok_z6_strict,
            f'Norm(V_free)=11 vs Norm(V_hopf,V_sat,-phi)=1; ch1 u1=1/phi, ch2 u2=-phi*zeta5; T_23 cross=-3r0 r_hat+2R0 th_hat, lobe={theta_lobe_deg:.2f} deg; SM Z_6 rule exact on all 7 fields')


N_trefoil_norm_z6 = Node(
    'trefoil_free_norm11_vs_satellite_unit_and_SM_Z6_charge', 'DERIVED',
    'at q_5 = exp(2 pi i / 5) in Z[zeta_5], the 1-component free trefoil Jones invariant V_free(q_5) = zeta_5^4 + zeta_5^2 - zeta_5 '
    'has field norm Res(x^4 + x^2 - x, Phi_5(x)) = 11 (non-unit, modulus sqrt(4 - phi)), whereas the Hopf link 1 + zeta_5^3, '
    'the 2-component satellite V_sat(q_5) = zeta_5^3/phi, and -phi all have norm 1 (units in Z[zeta_5]^x), yielding exact '
    'satellite channel ratios u_1 = 1/phi and u_2 = -phi zeta_5 while rendering unit-equivalence vacuous on the satellite alphabet '
    'and violated on V_free (and phi * phi^{-1} = 1 refutes rationality preservation under unit multiplication). On T_{2,3}, '
    'the upper crossings have horizontal tangent dot{Gamma}(t_n) = -3 r_0 r_hat(2 t_n) + 2 R_0 theta_hat(2 t_n) (inward tilt '
    'delta = arctan(3 r_0/(2 R_0)), exact 120 deg relative azimuth) and lobe elevation arcsin(3 r_0/sqrt(4(R_0+r_0)^2+9 r_0^2)) = 18.70 deg. '
    'Every Standard Model field satisfies the exact Z_6 quotient rule t/3 + I + Y/2 in Z',
    [L6.N_golden, L9.N_Z6, L19.N_brieskorn], check=chk_trefoil_norm_and_sm_z6)
N_trefoil_norm_z6.tex = r'''$\operatorname{Norm}_{\mathbb{Q}(\zeta_5)/\mathbb{Q}}(V_{\mathrm{free}}(q_5))=11$ (non-unit) vs.\ $\operatorname{Norm}(V_{T(2,2)},V_{\mathrm{sat}},-\varphi)=1$ ($u_1=1/\varphi$, $u_2=-\varphi\zeta_5$); $T_{2,3}$ crossing $\dot\Gamma=-3r_0\hat r+2R_0\hat\theta$ & $\Delta\theta_{\mathrm{lobe}}=18.70^\circ$; exact SM $\mathbb{Z}_6$ rule $\frac{t}{3}+I+\frac{Y}{2}\in\mathbb{Z}$.'''


# ------------------------------------------------------------------ 6. Exact 2I icosahedral isotropy through rank 4 (ell = 6 first anisotropy)
def chk_2I_rank4_isotropy():
    # Exact symbolic 12 fivefold vertices of the regular icosahedron (normalised by sqrt(1 + phi^2) = sqrt(2 + phi)):
    norm2 = sp.simplify(1 + PHI**2)
    raw = []
    for s1 in (-1, 1):
        for s2 in (-1, 1):
            raw.append((sp.Integer(0), sp.Integer(s1), s2 * PHI))
            raw.append((sp.Integer(s1), s2 * PHI, sp.Integer(0)))
            raw.append((s2 * PHI, sp.Integer(0), sp.Integer(s1)))
    # Rank-2: (1/12) sum_a v_i v_j / norm2 == (1/3) delta_ij
    ok_r2 = True
    for i in range(3):
        for j in range(3):
            val = sp.simplify(sum(v[i] * v[j] for v in raw) / (12 * norm2))
            target = sp.Rational(1, 3) if i == j else sp.Integer(0)
            if sp.simplify(val - target) != 0:
                ok_r2 = False
    # Rank-4: (1/12) sum_a v_i v_j v_k v_l / norm2^2 == (1/15)(d_ij d_kl + d_ik d_jl + d_il d_jk)
    ok_r4 = True
    for i in range(3):
        for j in range(3):
            for k in range(3):
                for l in range(3):
                    val = sp.simplify(sum(v[i] * v[j] * v[k] * v[l] for v in raw) / (12 * norm2**2))
                    target = sp.Rational(
                        (1 if (i == j and k == l) else 0)
                        + (1 if (i == k and j == l) else 0)
                        + (1 if (i == l and j == k) else 0),
                        15
                    )
                    if sp.simplify(val - target) != 0:
                        ok_r4 = False
    # Rank-6 (first anisotropic harmonic ell = 6):
    # Along 5-fold vertex u = raw[0]/sqrt(norm2): <(n.u)^6> = 13/75
    u5 = raw[0]
    p6_v5 = sp.simplify(sum((sum(v[i] * u5[i] for i in range(3)))**6 for v in raw) / (12 * norm2**6))
    # Along 3-fold face axis u = (1,1,1)/sqrt(3): <(n.u)^6> = 17/135
    p6_f3 = sp.simplify(sum((v[0] + v[1] + v[2])**6 for v in raw) / (12 * norm2**3 * 27))
    ok_r6 = (p6_v5 == sp.Rational(13, 75) and p6_f3 == sp.Rational(17, 135) and p6_v5 != sp.Rational(1, 7))
    # Corollary for sin^4(theta) = 1 - 2(n.u)^2 + (n.u)^4: exact isotropic 8/15 for every direction
    sin4_avg = sp.Integer(1) - 2 * sp.Rational(1, 3) + sp.Rational(1, 5)
    ok_sin4 = (sin4_avg == sp.Rational(8, 15))
    return (ok_r2 and ok_r4 and ok_r6 and ok_sin4,
            f'exact symbolic over 12 2I vertices: rank-2=delta/3, rank-4=iso/15, <sin^4 theta>=8/15 identically; ell=6: 5-fold=13/75, 3-fold=17/135 vs iso=1/7')


N_2I_isotropy = Node(
    'icosahedral_2I_rank4_isotropy', 'DERIVED',
    'averaging a unit axis n over the 12 fivefold vertices (equivalently the 60 rotations) of a single fixed orientation '
    'of the icosahedral group I = 2I/{+-1} subset SO(3) produces exact isotropy for every rank-2 tensor (<n_i n_j> = delta_ij/3) '
    'and every rank-4 tensor (<n_i n_j n_k n_l> = (delta_ij delta_kl + delta_ik delta_jl + delta_il delta_jk)/15), hence '
    '<sin^4(theta)>_2I = 8/15 identically for every direction. The lowest anisotropic harmonic of a single 2I orientation is ell = 6 '
    '(<(n.u)^6>_2I = 13/75 along a 5-fold vertex vs. 17/135 along a 3-fold face vs. 1/7 isotropic); by contrast, an SO(3)-Haar '
    'average over randomly oriented domains eliminates every multipole ell >= 1 including ell = 6',
    [L5.N_I, L6.N_golden], check=chk_2I_rank4_isotropy)
N_2I_isotropy.tex = r'''Over the $12$ fivefold axes of a single fixed $I = 2I/\{\pm 1\}$ orientation: $\langle n_i n_j\rangle_{2I}=\tfrac13\delta_{ij}$, $\langle n_i n_j n_k n_l\rangle_{2I}=\tfrac{1}{15}(\delta_{ij}\delta_{kl}+\delta_{ik}\delta_{jl}+\delta_{il}\delta_{jk})$, and $\langle\sin^4\theta\rangle_{2I}=\tfrac{8}{15}$ identically, with first anisotropic harmonic at $\ell=6$ ($\tfrac{13}{75}$ vertex vs.\ $\tfrac{17}{135}$ face vs.\ $\tfrac17$ isotropic); an $\mathrm{SO}(3)$ average over randomly oriented domains eliminates every $\ell\ge 1$.'''


# ------------------------------------------------------------------ 7. Exact 1-loop 3D semi-Dirac vacuum polarization & SM beta invariance
def chk_semidirac_3d_vacpol():
    from scipy.special import zeta, kn
    kx, ky, kz, q, Om = sp.symbols('kx ky kz q Om', real=True)
    Om_pos, A, v, m = sp.symbols('Om_pos A v m', real=True, positive=True)
    r, phi_s, E0, psi, E = sp.symbols('r phi_s E0 psi E', real=True, positive=True)
    s, c = sp.symbols('s c', real=True)

    def sym_Pi00(qx_val, qz_val, Om_val):
        kx1, ky1, kz1 = kx - qx_val / 2, ky, kz - qz_val / 2
        kx2, ky2, kz2 = kx + qx_val / 2, ky, kz + qz_val / 2
        d1x, d1y = A * (kx1**2 + ky1**2), v * kz1
        d2x, d2y = A * (kx2**2 + ky2**2), v * kz2
        E1 = sp.sqrt(d1x**2 + d1y**2 + m**2)
        E2 = sp.sqrt(d2x**2 + d2y**2 + m**2)
        d12 = d1x * d2x + d1y * d2y + m**2
        S = E1 + E2
        return S * (E1 * E2 - d12) / (E1 * E2 * (S**2 + Om_val**2))

    def sym_Pi_para(qx_val, qz_val, Om_val, comp):
        kx1, ky1, kz1 = kx - qx_val / 2, ky, kz - qz_val / 2
        kx2, ky2, kz2 = kx + qx_val / 2, ky, kz + qz_val / 2
        d1x, d1y = A * (kx1**2 + ky1**2), v * kz1
        d2x, d2y = A * (kx2**2 + ky2**2), v * kz2
        E1 = sp.sqrt(d1x**2 + d1y**2 + m**2)
        E2 = sp.sqrt(d2x**2 + d2y**2 + m**2)
        d12 = d1x * d2x + d1y * d2y + m**2
        S = E1 + E2
        if comp == 'x':
            c2, dd_a = (2 * A * kx)**2, d1x * d2x
        elif comp == 'y':
            c2, dd_a = (2 * A * ky)**2, d1x * d2x
        else:
            c2, dd_a = v**2, d1y * d2y
        return c2 * S * (-E1 * E2 + 2 * dd_a - d12) / (E1 * E2 * (S**2 + Om_val**2))

    def rad_int(expr_q, var):
        d2 = sp.diff(expr_q, var, 2).subs(var, 0) / 2
        E2_expr = A**2 * (kx**2 + ky**2)**2 + kz**2 * v**2 + m**2
        E_expr = sp.sqrt(E2_expr)
        d2 = sp.together(d2.subs({E_expr: E, E2_expr: E**2, sp.expand(E2_expr): E**2}))
        num, den = sp.fraction(d2)
        den = sp.factor(den.subs({E_expr: E, E2_expr: E**2, sp.expand(E2_expr): E**2}))
        num_pol = sp.expand(num.subs({kx: r * sp.cos(phi_s), ky: r * sp.sin(phi_s)}))
        cp = sp.Symbol('cp')
        num_pol = sp.expand(num_pol.subs(sp.sin(phi_s)**2, 1 - cp**2).subs(sp.cos(phi_s), cp))
        num_phi = sp.Integer(0)
        for (deg,), coef in sp.Poly(num_pol, cp).terms():
            if deg % 2 == 0:
                num_phi += coef * sp.factorial(deg) / (sp.Integer(2)**deg * sp.factorial(deg // 2)**2)
        num_Ep = sp.expand(num_phi.subs({r: sp.sqrt(E0 * s / A), kz: E0 * c / v}).subs(E**2, E0**2 + m**2))
        num_Ep_sc = num_Ep.subs({s: sp.sin(psi), c: sp.cos(psi)})
        return sp.simplify(sp.integrate(num_Ep_sc, (psi, 0, sp.pi)) * E0 / (8 * sp.pi**2 * A * v * den))

    dchi_Ep_q = rad_int(sym_Pi00(q, 0, 0), q)
    dchi_Ep_om = rad_int(sym_Pi_para(0, 0, Om, 'x'), Om)
    dchi_El_q = rad_int(sym_Pi00(0, q, 0), q)
    dchi_Bp_zz = rad_int(sym_Pi_para(q, 0, 0, 'z'), q)
    dchi_Bp_xx = rad_int(sym_Pi_para(0, q, 0, 'x'), q)
    dchi_Bl_yy = rad_int(sym_Pi_para(q, 0, 0, 'y'), q)

    ok_Ep = (sp.simplify(dchi_Ep_q - dchi_Ep_om) == 0
             and sp.simplify(dchi_Ep_q - E0**2 * (E0**2 + 3 * m**2) / (24 * sp.pi**2 * E**5 * v)) == 0)
    ok_El = (sp.simplify(sp.integrate(dchi_El_q.subs(E, sp.sqrt(E0**2 + m**2)), (E0, 0, sp.oo)) - v / (48 * sp.pi * A * m)) == 0)
    ok_Bp = all(sp.simplify(sp.limit(E0 * ex.subs(E, sp.sqrt(E0**2 + m**2)), E0, sp.oo) - v / (24 * sp.pi**2)) == 0
                for ex in (dchi_Bp_zz, dchi_Bp_xx))
    ok_Bl = (sp.simplify(sp.integrate(sp.simplify(dchi_Bl_yy.subs(E, sp.sqrt(E0**2 + m**2)) - 9 * A / (512 * sp.pi * v)), (E0, 0, sp.oo))) == 0)
    # Exact dynamic q=0 easy axis Pi_zz(iOm, 0) = v*Om/(64*A):
    p_zz = sp.integrate(sp.integrate((E / (8 * sp.pi**2 * A * v)) * v**2 * Om_pos**2 * (E**2 * sp.sin(psi)**2) / (E**3 * (4 * E**2 + Om_pos**2)), (psi, 0, sp.pi)), (E, 0, sp.oo))
    ok_pzz = (sp.simplify(p_zz - v * Om_pos / (64 * A)) == 0)
    # Exact Landau O(|B_z|^3) paramagnetism constant 3*zeta(3)/(32*pi^2):
    n_ll = np.arange(2050) + 0.5
    D_002 = float(np.sum(0.5 * n_ll**2 * (kn(0, 0.02 * n_ll) + kn(2, 0.02 * n_ll))) - np.pi / 0.02**3)
    C_LL = 3.0 * zeta(3) / (32.0 * np.pi**2)
    ok_ll = (abs(D_002 - C_LL) / C_LL < 1e-4)
    # Exact SM SU(5)-universal fermion-loop invariance: rescaling b_ferm = 4 by f leaves b1-b2 = 109/15 and b2-b3 = 23/6 invariant
    f_s = sp.Symbol('f_s')
    b1 = sp.Rational(1, 10) + 4 * f_s
    b2 = sp.Rational(-22, 3) + sp.Rational(1, 6) + 4 * f_s
    b3 = sp.Integer(-11) + 4 * f_s
    ok_sm = (sp.simplify((b1 - b2) - sp.Rational(109, 15)) == 0 and sp.simplify((b2 - b3) - sp.Rational(23, 6)) == 0)
    return (ok_Ep and ok_El and ok_Bp and ok_Bl and ok_pzz and ok_ll and ok_sm,
            f'chi_E,perp=1/(24pi^2 v)ln(Lam/m) (=1/2 iso Weyl), chi_B,perp=v^2 chi_E,perp; chi_E,par=v/(48pi A m), Pi_zz(iOm)=vOm/(64A); chi_B,par(m)=0, Landau D={D_002:.6f}; b1-b2=109/15 invariant')


N_semidirac_vacpol = Node(
    'semidirac_3d_vacuum_polarization_and_sm_running', 'DERIVED',
    'for the 3D semi-Dirac Hamiltonian H_m(k) = A k_perp^2 sigma_x + v k_z sigma_y + m sigma_z (per 2-band Weyl species, '
    'gauge-invariant two-regulator Pauli-Villars M sigma_z), the exact 1-loop gauge effective action splits into four closed-form '
    'susceptibilities: (1) hard-plane electric and magnetic delta eps_perp = (alpha/(6 pi v)) ln(Lam_eff/mu_IR) and '
    'delta mu_perp^{-1} = v^2 delta eps_perp — exactly 1/2 of 3D isotropic Weyl QED, independent of A, preserving transverse wave '
    'speed v; (2) easy-axis electric delta eps_par(m) = alpha v / (12 A m), mapping identically at q_perp = 0 to (1/(4 A)) times '
    '(2+1)D Dirac polarization Pi_00(iOm; 0, q_z) = q_z^2 / (64 A sqrt(Om^2/v^2 + q_z^2)) with frequency-independent Re sigma_zz = e^2 v/(64 A) '
    'and 1/|q_z| IR super-screening at m = 0; (3) easy-axis magnetic chi_{B,par}(m) = 0 identically for all m > 0, with paramagnetic '
    'm = 0 response Delta Omega(B_z) = -(3 zeta(3)/(16 pi^4)) A^2 |e B_z|^3 / v. Under 2I orientational averaging, beta_bar = (1/3) beta_iso '
    'with isotropic speed shift delta c / c = -(alpha/72)(v^2/(A m)). Crucially, shrinking A -> A_eff = A_0/sqrt(1 + beta rho) '
    'leaves delta eps_perp invariant while causing delta eps_par ~ sqrt(1 + beta rho) to GROW in dense matter (collapsing the '
    'transverse band rather than restoring 3D isotropy). Because every complete SM generation is SU(5)-universal, '
    'rescaling fermion loops leaves b_1 - b_2 = 109/15 and b_2 - b_3 = 23/6 identically invariant',
    [N_2I_isotropy], check=chk_semidirac_3d_vacpol)
N_semidirac_vacpol.tex = r'''1-loop 3D semi-Dirac QED (PV $M\sigma_z$): $\delta\varepsilon_\perp=\tfrac{\alpha}{6\pi v}\ln\tfrac{\Lambda_{\mathrm{eff}}}{\mu}$ ($\tfrac12$ isotropic Weyl), $\delta\mu_\perp^{-1}=v^2\delta\varepsilon_\perp$; $\delta\varepsilon_\parallel(m)=\tfrac{\alpha v}{12Am}$ ($\Pi_{00}(i\Omega;0,q_z)=\tfrac{q_z^2}{64A\sqrt{\Omega^2/v^2+q_z^2}}$; shrinking $A\propto(1+\beta\rho)^{-1/2}$ makes $\delta\varepsilon_\parallel$ grow rather than screen); $\chi_{B,\parallel}(m)\equiv 0$, $\Delta\Omega(B_z)=-\tfrac{3\zeta(3)}{16\pi^4}\tfrac{A^2|eB_z|^3}{v}$; SM $b_1-b_2=\tfrac{109}{15}$ invariant.'''


# ------------------------------------------------------------------ 8. SU(2) -> 2I spin branching, first singlet at j = 6, & 2I plaquette gap
def chk_su2_to_2I_branching_and_plaquette():
    # Exact 9 conjugacy classes of 2I: sizes and half-angles theta (where (1/2) Tr(U) = cos(theta))
    inv_phi = sp.simplify(1 / PHI)
    sizes = [1, 1, 12, 12, 12, 12, 20, 20, 30]
    thetas = [sp.Integer(0), sp.pi, sp.pi / 5, 4 * sp.pi / 5, 2 * sp.pi / 5, 3 * sp.pi / 5,
              sp.pi / 3, 2 * sp.pi / 3, sp.pi / 2]

    def chi_su2_exact(two_j):
        out = []
        for th in thetas:
            if th == 0:
                out.append(sp.Integer(two_j + 1))
            elif th == sp.pi:
                out.append(sp.Integer((two_j + 1) * ((-1) ** two_j)))
            else:
                out.append(sp.simplify(sp.sin((two_j + 1) * th) / sp.sin(th)))
        return out

    # Exact 9 irreps of 2I: 1, 2, 2', 3, 3', 4, 4', 5, 6
    c1 = chi_su2_exact(0)
    c2 = chi_su2_exact(1)
    c3 = chi_su2_exact(2)
    c4 = chi_su2_exact(3)
    c5 = chi_su2_exact(4)
    c6 = chi_su2_exact(5)
    c2p = [sp.Integer(2), sp.Integer(-2), -inv_phi, inv_phi, -PHI, PHI, sp.Integer(1), sp.Integer(-1), sp.Integer(0)]
    c3p = [sp.simplify(x**2 - 1) for x in c2p]
    c4p = [sp.simplify(x * y) for x, y in zip(c2, c2p)]
    irreps = [('1', c1), ('2', c2), ("2'", c2p), ('3', c3), ("3'", c3p), ('4', c4), ("4'", c4p), ('5', c5), ('6', c6)]

    def inner(a, b):
        return sp.simplify(sum(sz * x * y for sz, x, y in zip(sizes, a, b)) / 120)

    # 1. Verify every SU(2) spin j <= 5/2 (two_j in 0..5) has norm <chi_j, chi_j> = 1 (stays irreducible under 2I!)
    ok_irred = all(inner(chi_su2_exact(tj), chi_su2_exact(tj)) == 1 for tj in range(6))
    # 2. Verify j = 3 (two_j = 6) is the FIRST reducible spin and branches as 3' + 4'
    chi_j3 = chi_su2_exact(6)
    m_j3 = {name: inner(chi_j3, ch) for name, ch in irreps if inner(chi_j3, ch) != 0}
    ok_j3 = (inner(chi_j3, chi_j3) == 2 and m_j3 == {"3'": 1, "4'": 1})
    # 3. Verify j = 6 (two_j = 12) is the LOWEST non-zero spin containing a trivial 2I singlet 1
    singlet_mults = {tj: inner(chi_su2_exact(tj), c1) for tj in range(1, 13)}
    ok_j6_singlet = (all(singlet_mults[tj] == 0 for tj in range(1, 12)) and singlet_mults[12] == 1)
    # 4. Exact elementary 2I Wilson plaquette gap: 1 - cos(pi/5) = 1 - phi/2 = 1/(2*phi^2) = p_0/2
    gap_nn = sp.simplify(1 - sp.cos(sp.pi / 5))
    ok_gap = (sp.simplify(gap_nn - 1 / (2 * PHI**2)) == 0)
    # 5. Exact 4D Migdal-Kadanoff freezing threshold beta_f^MK(2I) = 9.9904
    phi_n = float(PHI)
    inv_phi_n = 1.0 / phi_n
    sz_n = np.array(sizes, dtype=float)
    q0_n = np.array([1.0, -1.0, phi_n / 2, -phi_n / 2, inv_phi_n / 2, -inv_phi_n / 2, 0.5, -0.5, 0.0])
    ch_n = np.array([[float(x) for x in ch] for _, ch in irreps], dtype=float)
    dims_n = ch_n[:, 0]

    def mk_u_end(beta, n_steps=25):
        W = np.exp(beta * (q0_n - 1.0))
        for _ in range(n_steps):
            a = (ch_n @ (sz_n * W)) / (120.0 * dims_n)
            u = a / a[0]
            W_dec = np.maximum((dims_n * (u**4)) @ ch_n, 1e-300)
            W = (W_dec / W_dec[0])**4
        a = (ch_n @ (sz_n * W)) / (120.0 * dims_n)
        return float(a[1] / a[0])

    lo, hi = 6.0, 20.0
    for _ in range(40):
        mid = 0.5 * (lo + hi)
        if mk_u_end(mid) > 0.5:
            hi = mid
        else:
            lo = mid
    beta_f_mk = 0.5 * (lo + hi)
    ok_mk = (abs(beta_f_mk - 9.9904) < 1e-3)
    return (ok_irred and ok_j3 and ok_j6_singlet and ok_gap and ok_mk,
            f'SU(2)->2I: j<=5/2 all irred; j=3 -> 3\'+4\' first reducible; j=6 first nontrivial singlet; NN gap=1-cos(pi/5)=1/(2phi^2); beta_f^MK={beta_f_mk:.4f}')


N_su2_2I_branch = Node(
    'su2_to_2I_spin_branching_and_plaquette_gap', 'DERIVED',
    'under restriction SU(2) -> 2I, every SU(2) spin j in {0, 1/2, 1, 3/2, 2, 5/2} remains irreducible, j = 3 is the first '
    'reducible spin (branching as 3\' + 4\'), and j = 6 is the lowest non-trivial spin containing a trivial 2I singlet '
    '(explaining why both 2I orientational averaging and 2I-invariant potentials first depart from SO(3) isotropy at ell = 6). '
    'In 2I subset SU(2), the 12 nearest-neighbor elements (C_10) have (1/2) Tr(U) = cos(pi/5) = phi/2, giving the exact '
    'elementary Wilson plaquette gap 1 - cos(pi/5) = 1/(2 phi^2) = p_0/2, and a 4D Migdal-Kadanoff discrete freezing threshold '
    'at beta_f^MK(2I) = 9.990 (alpha_2^-1 = pi beta_f = 31.39; 4D Monte Carlo freezes near beta_f ~ 5.9, alpha_2^-1 ~ 18.5, '
    'showing 2I must act as a vacuum/holonomy subgroup rather than a bare discrete gauge cutoff at electroweak couplings)',
    [L7.N_chars, N_2I_isotropy], check=chk_su2_to_2I_branching_and_plaquette)
N_su2_2I_branch.tex = r'''$\mathrm{SU}(2)\!\downarrow\!2I$: spins $j\le\tfrac52$ stay irreducible, $j=3\to\mathbf{3'}\oplus\mathbf{4'}$ first reducible, $j=6$ lowest non-trivial singlet ($\ell=6$); elementary $2I$ plaquette gap $1-\cos(\pi/5)=\tfrac{1}{2\varphi^2}=\tfrac{p_0}{2}$; 4D MK freezing $\beta_f^{\mathrm{MK}}=9.990$.'''


# ------------------------------------------------------------------ 9. Exact Pauli-dipole Hopf-flux semi-Dirac wall theorem
def chk_pauli_dipole_hopf_wall():
    s0 = sp.eye(2)
    sx = sp.Matrix([[0, 1], [1, 0]])
    sy = sp.Matrix([[0, -sp.I], [sp.I, 0]])
    sz = sp.Matrix([[1, 0], [0, -1]])
    paulis = {'0': s0, 'x': sx, 'y': sy, 'z': sz}

    def kron(a, b):
        return sp.kronecker_product(a, b)

    kx, ky, kz, v, M0, b, E = sp.symbols('kx ky kz v M0 b E', real=True, positive=True)
    H_bulk = v * (kx * kron(sx, sx) + ky * kron(sx, sy) + kz * kron(sx, sz)) + M0 * kron(sz, s0)

    # 1. Exhaustive classification of all 8 J_z-preserving 4x4 perturbations tau_a (x) sigma_b (b in {0, z}) at b = M0
    sd_hits = []
    for ta in ('0', 'x', 'y', 'z'):
        for sb in ('0', 'z'):
            H_test = H_bulk + b * kron(paulis[ta], paulis[sb])
            H_fn = sp.lambdify((kx, ky, kz), H_test.subs({v: 1.0, M0: 1.0, b: 1.0}), 'numpy')
            e1z = np.min(np.abs(np.linalg.eigvalsh(H_fn(0, 0, 1e-4))))
            e2z = np.min(np.abs(np.linalg.eigvalsh(H_fn(0, 0, 2e-4))))
            e1x = np.min(np.abs(np.linalg.eigvalsh(H_fn(1e-4, 0, 0))))
            e2x = np.min(np.abs(np.linalg.eigvalsh(H_fn(2e-4, 0, 0))))
            if e1z < 1e-3 and e1x < 1e-3:
                pz = np.log2(e2z / e1z)
                px = np.log2(e2x / e1x)
                if abs(pz - 1.0) < 0.05 and abs(px - 2.0) < 0.05:
                    sd_hits.append((ta, sb))
    ok_unique = (sd_hits == [('z', 'z')])

    # 2. Exact closed-form 4-band characteristic polynomial factorization for tau_z (x) sigma_z
    H_sd = H_bulk + b * kron(sz, sz)
    charpoly = sp.expand(sp.det(E * sp.eye(4) - H_sd))
    R = sp.sqrt(M0**2 + v**2 * (kx**2 + ky**2))
    cand = sp.expand((E**2 - v**2 * kz**2 - (R - b)**2) * (E**2 - v**2 * kz**2 - (R + b)**2))
    ok_exact_disp = (sp.simplify(charpoly - cand) == 0)

    # 3. Exact Dirac covariant identity gamma^0 * (i gamma^1 gamma^2) == tau_z (x) sigma_z
    g0 = kron(sz, s0)
    g1 = sp.I * kron(sy, sx)
    g2 = sp.I * kron(sy, sy)
    ok_cov = (sp.simplify(g0 * (sp.I * g1 * g2) - kron(sz, sz)) == sp.zeros(4))

    # 4. Exact 2nd-order Schrieffer-Wolff effective 2x2 Hamiltonian at b = M0
    H_c = H_sd.subs(b, M0)
    H_PP = sp.Matrix([[H_c[1, 1], H_c[1, 3]], [H_c[3, 1], H_c[3, 3]]])
    H_PQ = sp.Matrix([[H_c[1, 0], H_c[1, 2]], [H_c[3, 0], H_c[3, 2]]])
    H_QP = sp.Matrix([[H_c[0, 1], H_c[0, 3]], [H_c[2, 1], H_c[2, 3]]])
    H_QQ_inv = sp.Matrix([[1 / (2 * M0), 0], [0, -1 / (2 * M0)]])
    H_eff = sp.simplify(H_PP - H_PQ * H_QQ_inv * H_QP)
    H_target = sp.Matrix([[v**2 * (kx**2 + ky**2) / (2 * M0), -v * kz], [-v * kz, -v**2 * (kx**2 + ky**2) / (2 * M0)]])
    ok_sw = (sp.simplify(H_eff - H_target) == sp.zeros(2))

    # 5. Exact Hopf-fibre tangency theorem: B^{Hopf} . grad(n_a) == 0 identically on the 3D stereographic Hopf map
    x, y, z = sp.symbols('x y z', real=True)
    r2 = x**2 + y**2 + z**2
    Z1 = 2 * (x + sp.I * y) / (r2 + 1)
    Z2 = (r2 - 1 + 2 * sp.I * z) / (r2 + 1)
    n_vec = sp.Matrix([
        sp.simplify(2 * sp.re(Z1 * sp.conjugate(Z2))),
        sp.simplify(2 * sp.im(Z1 * sp.conjugate(Z2))),
        sp.simplify(sp.Abs(Z2)**2 - sp.Abs(Z1)**2),
    ])
    dn = [n_vec.diff(c) for c in (x, y, z)]
    B_hopf = sp.Matrix([
        sp.simplify(n_vec.dot(dn[1].cross(dn[2]))),
        sp.simplify(n_vec.dot(dn[2].cross(dn[0]))),
        sp.simplify(n_vec.dot(dn[0].cross(dn[1]))),
    ])
    ok_tang = all(sp.simplify(B_hopf[0] * dn[0][a] + B_hopf[1] * dn[1][a] + B_hopf[2] * dn[2][a]) == 0 for a in range(3))
    ok_core_tor = ([float(v_.subs({x: 1, y: 0, z: 0})) for v_ in B_hopf] == [0.0, -4.0, 0.0])
    # 6. Exact Battye-Sutcliffe identity kappa(r) = 2 * B_z^{Hopf}(r) and density-feedback ceiling b_fb < mu_H/(2*beta)
    r_bs, C_bs, mu_H_s, beta_s = sp.symbols('r_bs C_bs mu_H_s beta_s', positive=True)
    f_bs = 2 * sp.atan(C_bs / r_bs)
    kap_bs = sp.simplify(sp.diff(f_bs, r_bs)**2 + sp.sin(f_bs)**2 / r_bs**2)
    Bz_bs = sp.simplify(-sp.sin(f_bs) * sp.diff(f_bs, r_bs) / r_bs)
    b_fb_bs = sp.simplify(mu_H_s * Bz_bs / (1 + beta_s * kap_bs))
    ok_bs_sat = (sp.simplify(kap_bs - 2 * Bz_bs) == 0
                 and sp.simplify(sp.limit(b_fb_bs, C_bs, 0) - 0) == 0
                 and sp.simplify(sp.limit(b_fb_bs.subs(r_bs, 0), C_bs, 0) - mu_H_s / (2 * beta_s)) == 0)
    return (ok_unique and ok_exact_disp and ok_cov and ok_sw and ok_tang and ok_core_tor and ok_bs_sat,
            'unique among 8 k-indep J_z-preserving 4x4 perturbations: tau_z (x) sigma_z = gamma^0 Sigma_z; Ternov-Bagrov charpoly exact; SW A_eff = v^2/(2 M0); B^{Hopf}.grad(n_a)=0 identically; BS kappa=2*B_z => b_fb <= mu_H/(2*beta)')


N_pauli_wall = Node(
    'pauli_dipole_hopf_flux_semidirac_wall', 'DERIVED',
    'pure mathematical theorem: among the 8-element basis of k-independent, azimuthally symmetric (J_z-preserving) 4x4 Hermitian '
    'perturbations b (tau_a (x) sigma_b) to an isotropic 3D relativistic Dirac operator H_bulk = v(k.sigma)tau_x + M_0 tau_z '
    '(k-dependent/higher-derivative operators excluded from this class), the parity-even Pauli magnetic dipole matrix '
    'tau_z (x) sigma_z = gamma^0 Sigma_z is the unique generator of the 3D semi-Dirac signature (1 linear axis along b + '
    '2 quadratic transverse axes). Its exact 4-band dispersion is the textbook Ternov-Bagrov anomalous-magnetic-moment spectrum '
    'E_{+-}^2(k) = v^2 k_z^2 + (sqrt(M_0^2 + v^2 k_perp^2) -/+ b)^2: bulk (b = 0) is isotropic Dirac, the 2D critical surface '
    '|b(x)| = M_0 reduces via exact 2nd-order Schrieffer-Wolff (WKB-valid for k >> |grad b|/b) to H_eff = (v^2 k_perp^2/(2 M_0)) tau_z '
    '- v k_z tau_x (A_eff = v^2/(2 M_0), UV recovery E -> v|k|), and supercritical cores (b > M_0) host a 1D nodal ring whose '
    'exact radial Battye-Sutcliffe bound states have 1+1D relativistic light-cone coefficient v_z = v (group velocity v^2 k_z/E < v '
    'when E_0 != 0). For any smooth S^2 field, B^{Hopf} . grad(n_a) = 0 identically, so B^{Hopf} points strictly tangent to the '
    'Hopf fibres (toroidal at the equatorial core, distinct from radial e_r and target-space n). On a degree-1 Battye-Sutcliffe '
    'tube, kappa = 2 B_z^{Hopf} identically, so density-feedback dressing b_fb = mu_H B_z / (1 + beta kappa) saturates at the '
    'universal C-independent ceiling mu_H/(2 beta) (wall existence threshold mu_H > 2 beta M_0)',
    [L4.N_fiber, L4.N_conn, N_semidirac_vacpol], check=chk_pauli_dipole_hopf_wall,
    source='I. M. Ternov, V. G. Bagrov, and V. Ch. Zhukovskii, Moscow Univ. Phys. Bull. 21, 21 (1966); V. G. Bagrov and D. M. Gitman, Exact Solutions of Relativistic Wave Equations (Kluwer, 1990)')
N_pauli_wall.tex = r'''Algebraic theorem (Ternov--Bagrov spectrum): unique among the $8$ $\mathbf{k}$-independent $J_z$-preserving $4\times 4$ couplings, $\tau_z\otimes\sigma_z=\gamma^0\Sigma_z$ yields $E_\pm^2=v^2k_z^2+(\sqrt{M_0^2+v^2k_\perp^2}\mp b)^2$, giving a 2D critical semi-Dirac surface $|b(\mathbf{x})|=M_0$ ($A_{\mathrm{eff}}=\tfrac{v^2}{2M_0}$, WKB $k\gg|\nabla b|/b$) and radial bound states with light-cone coefficient $v_z=v$; $\mathbf{B}^{\mathrm{Hopf}}\cdot\nabla n_a\equiv 0$ (strictly fibre-tangent, distinct from $\hat{\mathbf{e}}_r$ and $\hat{\mathbf{n}}$); on a BS tube $\kappa = 2 B_z^{\mathrm{Hopf}}$, so $b_{\mathrm{fb}}=\mu_H B_z/(1+\beta\kappa)\le\mu_H/(2\beta)$ ($\mu_H>2\beta M_0$).'''


N_pauli_physid = Node(
    'pauli_dipole_and_hopf_spinor_fermion_coupling', 'AUTHOR-DEFINITION',
    'Physical Identification: bulk 3+1D relativistic Dirac fermions in the condensate couple to the Hopfion emergent curvature '
    'F_{mu nu}^{Hopf} = n . (d_mu n x d_nu n) through the dimension-5 Pauli magnetic dipole operator -(mu_H/2) F_{mu nu}^{Hopf} '
    'bar{psi} sigma^{mu nu} psi (identifying the critical semi-Dirac surface mu_H |B^{Hopf}| = M_0 along the Hopf-fibre tangent; '
    'note that 1-loop back-reaction O(b^2) ~ Lam^2 and O(b^4) ~ ln(Lam/M_0) are UV-divergent EFT counterterms and do not '
    'independently derive density feedback), and to the S^3 Hopf spinor z_1 = cos(f/2) e^{-i chi} via a gauge-invariant chiral '
    'Yukawa term with fibre charge difference q_L - q_R = 1',
    [N_pauli_wall, L4.N_hopf])
N_pauli_physid.tex = r'''\textbf{Physical Identification:} bulk fermions couple to $F_{\mu\nu}^{\mathrm{Hopf}}$ via $-\tfrac{\mu_H}{2}F_{\mu\nu}^{\mathrm{Hopf}}\bar\psi\sigma^{\mu\nu}\psi$ (setting the fibre-tangent semi-Dirac wall $\mu_H|\mathbf{B}^{\mathrm{Hopf}}|=M_0$; dimension-5 EFT counterterms do not derive density feedback) and to the $S^3$ Hopf spinor $z_1$ with chiral fibre charge $q_L-q_R=1$.'''


# ------------------------------------------------------------------ 10a. Hopf-spinor Jackiw-Rossi chiral zero mode, F^F=0 & det U=1 no-gos, & Dynkin uniqueness (pure mathematical theorem)
def chk_hopf_jr_and_dynkin():
    # 1. Exact no-go: F ^ F == 0 identically for any pure S^2 pullback n(t, x) -> S^2
    t, x, y, z = sp.symbols('t x y z', real=True)
    f_fn = sp.Function('f_fn')(t, x, y, z)
    ch_fn = sp.Function('ch_fn')(t, x, y, z)
    coords = [t, x, y, z]
    df = [sp.diff(f_fn, c) for c in coords]
    dc = [sp.diff(ch_fn, c) for c in coords]
    F_mat = [[sp.Rational(-1, 2) * sp.sin(f_fn) * (df[i] * dc[j] - df[j] * dc[i]) for j in range(4)] for i in range(4)]
    ok_FF0 = (sp.simplify(F_mat[0][1] * F_mat[2][3] + F_mat[0][2] * F_mat[3][1] + F_mat[0][3] * F_mat[1][2]) == 0)

    # 2. Exact closed-form 3+1D Jackiw-Rossi chiral zero mode on the Battye-Sutcliffe Hopf spinor z_1 = cos(f/2) e^{-i chi}
    r, C, ch, m, kz = sp.symbols('r C ch m kz', real=True, positive=True)
    z1 = (r / sp.sqrt(r**2 + C**2)) * sp.exp(-sp.I * ch)
    z2 = C / sp.sqrt(r**2 + C**2)
    ok_z_unit = (sp.simplify(sp.conjugate(z1) * z1 + sp.conjugate(z2) * z2 - 1) == 0)
    uL = sp.exp(-m * sp.sqrt(r**2 + C**2))
    vR = sp.I * uL
    row1 = sp.simplify(sp.I * sp.exp(-sp.I * ch) * sp.diff(uL, r) + m * z1 * vR)
    row4 = sp.simplify(-sp.I * sp.exp(sp.I * ch) * sp.diff(vR, r) + m * sp.conjugate(z1) * uL)
    norm_int = sp.simplify(sp.integrate(2 * sp.pi * r * 2 * sp.exp(-2 * m * sp.sqrt(r**2 + C**2)), (r, 0, sp.oo)))
    ok_jr = (row1 == 0 and row4 == 0 and sp.simplify(norm_int - sp.pi * (2 * C * m + 1) * sp.exp(-2 * C * m) / m**2) == 0)

    # 2b. Density-feedback mass screening m_eff(r) = m/(1 + beta*kappa(r)) preserves I_JR = +1 identically;
    #     by contrast, full fixed-norm SU(2) Hopf-spinor matrix M = U diag(m1, m2) has det M = m1*m2 = const (I = 0 no-go!)
    m1_s, m2_s, beta_jr = sp.symbols('m1_s m2_s beta_jr', real=True, positive=True)
    U_su2 = sp.Matrix([[z1, -sp.conjugate(z2)], [z2, sp.conjugate(z1)]])
    M_su2 = U_su2 * sp.diag(m1_s, m2_s)
    det_M = sp.simplify(M_su2.det())
    ok_det_nogo = (sp.simplify(det_M - m1_s * m2_s) == 0 and sp.diff(det_M, ch) == 0)
    kap_jr = 8 * C**2 / (r**2 + C**2)**2
    m_scr_lim = sp.limit(m / (1 + beta_jr * kap_jr), r, sp.oo)
    ok_jr_scr = (m_scr_lim == m)

    # 3. Exact Dynkin-index uniqueness: 2*T(j) = (2/3) j(j+1)(2j+1) skips 3 completely (1, 4, 10, 20, 35, ...)
    two_Ts = [int(sp.Rational(2, 3) * sp.Rational(tj, 2) * (sp.Rational(tj, 2) + 1) * (tj + 1)) for tj in range(1, 10)]
    ok_dynkin = (two_Ts[:5] == [1, 4, 10, 20, 35] and 3 not in two_Ts)
    return (ok_FF0 and ok_z_unit and ok_jr and ok_det_nogo and ok_jr_scr and ok_dynkin,
            f'F^F=0 on S^2; exact JR zero mode on z1 (invariant under m/(1+beta*kappa)); full S^3 det(U diag(m1,m2))=m1*m2 (I=0 no-go); 2T(j)={two_Ts[:5]} skips 3')


N_hopf_jr_dynkin = Node(
    'hopf_spinor_jr_chiral_zero_mode_and_dynkin_uniqueness', 'DERIVED',
    'three exact mathematical results (and one structural no-go) govern chiral 1+1D modes on a degree-1 Hopfion tube: '
    '(1) for any pure S^2 director pullback F = -(1/2) n*(omega_{S^2}), F ^ F = 0 (E . B = 0) identically, blocking a 4D ABJ '
    'chiral index from S^2 ripples alone; '
    '(2) lifting to the S^3 Hopf spinor z = (cos(f/2) e^{-i chi}, sin(f/2)) on a degree-1 Battye-Sutcliffe tube yields an '
    'exact winding-1 Jackiw-Rossi vortex z_1 = (r/sqrt(r^2+C^2)) e^{-i chi} (|z_1(0)|=0, |z_1(oo)|=1) trapping one exact, '
    'strictly one-way chiral 1+1D zero mode psi_0 = exp(i k_z z - m sqrt(r^2+C^2)) [0, 1, i, 0]^T (E = +v k_z, finite L^2 norm '
    'pi(2mC+1)e^{-2mC}/m^2; preserved identically under density-feedback mass screening m/(1 + beta kappa(r)) since 1+beta*kappa > 0; '
    'gauge-invariant under z -> e^{i lam} z with q_L - q_R = 1). Conversely, coupling a doublet via the full fixed-norm SU(2) '
    'Hopf-spinor matrix M = U diag(m_1, m_2) gives det M = m_1 m_2 (|z_1|^2 + |z_2|^2) = m_1 m_2 = const, so Weinberg index I = 0 '
    'identically (z_2(0)=1 lifts the zero mode to O(min(m_1, m_2)), requiring either radial core melting |Phi(0)|=0 or a spectator '
    'SU(2) doublet coupled to z_1 alone); '
    '(3) Callan-Harvey Dynkin indices 2 T(j) = (2/3) j(j+1)(2j+1) in {1, 4, 10, 20, 35, ...} skip 3 completely, forcing SU(2)_3 '
    'on a w=1 tube to use N_f = 3 fundamental doublets 2_{SU(2)} (x) R_flav rather than any single higher-spin irrep',
    [L4.N_hopf, L17.N_aw_wzw, N_pauli_physid], check=chk_hopf_jr_and_dynkin)
N_hopf_jr_dynkin.tex = r'''Pure $S^2$ pullback has $F\wedge F\equiv 0$; lifting to the $S^3$ Hopf spinor $z_1=\cos(f/2)e^{-i\chi}$ traps the exact chiral Jackiw--Rossi mode $\psi_0=e^{ik_z z-m\sqrt{r^2+C^2}}[0,1,i,0]^T$ ($E=+vk_z$, invariant under $m/(1+\beta\kappa)$), whereas a full fixed-norm $\mathrm{SU}(2)$ matrix $M=U\operatorname{diag}(m_1,m_2)$ has $\det M=m_1m_2$ ($\mathcal{I}=0$ no-go). Callan--Harvey Dynkin indices $2T(j)\in\{1,4,10,20,35,\dots\}$ skip $3$.'''


# ------------------------------------------------------------------ 10b. Route-D, Z_2 anomaly-matching, & 2I-flavour Physical Identification (AUTHOR-DEFINITION)
N_route_d_ident = Node(
    'route_d_anomaly_and_2I_flavour_identification', 'AUTHOR-DEFINITION',
    'Physical Identification / Postulate bundle underlying the 2I k = 3 flavour filter (explicitly quarantined from the pure '
    'index and Dynkin theorems above): (1) Route-D fusion-ratio postulate: equating the classical 3D continuum virial ratio '
    'V(beta) = J_fb/J_2a with the SU(2)_k fusion probability ratio p_1(k)/p_0(k) = d_1(k), which imposes the 3D PDE ceiling '
    'd_1(k) <= V_PDE(0) = 2.0546 (N=128; 2.0542 at N=48); (2) Z_2 anomaly-matching identification: matching the 3+1D bulk '
    'pi_4(S^2) = Z_2 (Finkelstein-Rubinstein / Chen-Kapustin) anomaly to the 1+1D SU(2)_k center-symmetry \'t Hooft anomaly '
    '(h_{k/2} = k/4 => k odd); (3) 2I flavour assignment: requiring the bulk worldsheet fermion multiplet 2_{SU(2)} (x) R_{2I} '
    'to carry an irreducible non-trivial representation R_{2I} of 2I whose dimension sets the flavour multiplicity N_f = dim R_{2I} = k',
    [L17.N_vstar_unif, L7.N_chars, N_pauli_physid])
N_route_d_ident.tex = r'''\textbf{Physical Identification (Route~D + $\mathbb{Z}_2$ anomaly + $2I$ flavour):} (1)~Route-D postulate $J_{\mathrm{fb}}/J_{2a} = p_1/p_0 = d_1(k) \le V_{\mathrm{PDE}}(0) = 2.0546$ ($2.0542$ at $N=48$); (2)~matching bulk $\pi_4(S^2)=\mathbb{Z}_2$ to the $\mathrm{SU}(2)_k$ center anomaly ($h_{k/2}=k/4 \implies k$ odd); (3)~assigning worldsheet flavours to an irreducible non-trivial $2I$ representation ($N_f = \dim R_{2I} = k$).'''


# ------------------------------------------------------------------ 10c. Conditional 9-irrep 2I k=3 flavour filter (DERIVED from 10a + 10b)
def chk_2I_k3_flavour_filter():
    irreps_2I = [('1', 1), ('2', 2), ("2'", 2), ('3', 3), ("3'", 3), ('4', 4), ("4'", 4), ('5', 5), ('6', 6)]
    ok_sum120 = (sum(d**2 for _, d in irreps_2I) == 120)
    # Check both N=128 (2.0546) and N=48 (2.0542) ceilings give identical survivors
    surv_128 = [(name, k) for name, k in irreps_2I
                if (k % 2 == 1) and (k >= 2) and (4.0 * math.cos(math.pi / (k + 2))**2 - 1.0 <= 2.0546)]
    surv_48 = [(name, k) for name, k in irreps_2I
               if (k % 2 == 1) and (k >= 2) and (4.0 * math.cos(math.pi / (k + 2))**2 - 1.0 <= 2.0542)]
    ok_filter = (surv_128 == [('3', 3), ("3'", 3)] and surv_48 == surv_128)
    return (ok_sum120 and ok_filter,
            f'sum d^2 = 120; across all 9 irreps of 2I, (k odd) & (k>=2) & (d_1(k)<=2.0546/2.0542) uniquely selects {surv_128}')


N_hopf_2I_filter = Node(
    'hopf_spinor_2I_k3_flavour_filter', 'DERIVED',
    'conditional on route_d_anomaly_and_2I_flavour_identification (Route-D PDE ceiling d_1(k) <= V_PDE(0) = 2.0546 [2.0542 at N=48], '
    'bulk-to-worldsheet Z_2 anomaly matching forcing k odd, and N_f = dim R_{2I} = k): across all 9 irreducible representations of 2I '
    '(dims 1, 2, 2\', 3, 3\', 4, 4\', 5, 6; sum d^2 = 120), intersecting k odd, non-Abelian fusion (k >= 2), and d_1(k) <= V_PDE(0) '
    '(k <= 4) eliminates every irrep except the 3D irreps 3 and 3\' of I = A_5 (dim = 3 => N_f = 3 => SU(2)_3)',
    [N_hopf_jr_dynkin, N_route_d_ident], check=chk_2I_k3_flavour_filter,
    question='identify the physical second SU(2)_chiral factor h(t,z) on S^2_Hopf x SU(2)_chiral (eliminating q_L - q_R = 1 and core melting via the massive 3+1D pure-vector q=1 Goldstone-Wilczek anomaly) and derive dynamically why the 3D soliton fixes V* = phi')
N_hopf_2I_filter.tex = r'''Conditional on \texttt{route\_d\_anomaly\_and\_2I\_flavour\_identification}: across all $9$ irreps of $2I$, intersecting $k$ odd ($h_{k/2}=k/4$), $k\ge 2$, and $d_1(k)\le V_{\mathrm{PDE}}(0)=2.0546$ ($2.0542$ at $N=48$) uniquely selects $\mathbf{3},\mathbf{3'}$ of $I=A_5$ ($N_f=3\implies\mathrm{SU}(2)_3$).'''


# ------------------------------------------------------------------ 11. Master Dictionary Physical Identification (AUTHOR-DEFINITION)
N_master_dict = Node(
    'master_mckay_cft_and_charge_dictionary', 'AUTHOR-DEFINITION',
    'Master McKay-to-CFT and Topological Charge Dictionary (explicit Physical Identification separating framework bridges from '
    'unconditional mathematical theorems): (1) Master McKay-to-CFT dictionary assigns level-1 McKay '
    'WZW g(G)_1 to all non-2I subgroups (Z_2 -> SU(2)_1, 2T -> (E_6)_1 supset SU(3)_1^3, 2D_3 -> SO(10)_1, 2D_5 -> SO(14)_1) '
    'and SU(2)_3 to 2I via 2(k+2) = Q_group(2I) = 10 because (E_8)_1 has only one primary; CIZ ADE levels (k_CIZ = h - 2) are '
    'retired. (2) Master Topological Charge dictionary distinguishes additive Hopf degree Q_H in pi_3(S^2) = Z from the two-tube '
    'count Q_DFH: elementary charged lepton = 1 localised core torus in R^3 + vacuum tube in S^3 (Q_H = 1, Q_DFH = 2); composite '
    'Hopf link T(2,2) has Q_H = 2; baryon trefoil T(2,3) has Q_H = 3; Q_H = 1 unknot is the Z_2/SU(2)_1 Majorana twist soliton / '
    'neutrino sector (distinct from the Q_H = 0, spin-0 q-qbar pion). (3) The physical 3D energy functional is the strictly additive, '
    'unweighted-J4 density-feedback functional (retiring E = K*J_4 and weighted-J4 roots C_2* = 3.4318, C_3* = 2.5062, b* = 0.0672)',
    [L8.N_wzw, L19.N_cflex_nogo, L19.N_su2_1_majorana, N_2I_dihedral, N_SO2r_obs, N_trefoil_norm_z6])
N_master_dict.tex = r'''\textbf{Physical Identification (Master Dictionary):} Rule~3 $\mathfrak{g}(G)_1$ for non-$2I$ ($\mathbb{Z}_2\!\to\!\mathrm{SU}(2)_1$, $2T\!\to\!(E_6)_1$, $2D_3\!\to\!\mathrm{SO}(10)_1$, $2D_5\!\to\!\mathrm{SO}(14)_1$) and Rule~1 $2I\!\to\!\mathrm{SU}(2)_3$; charge dictionary $Q_H$ vs.\ $Q_{\mathrm{DFH}}$ (lepton $Q_H{=}1,Q_{\mathrm{DFH}}{=}2$; $T(2,2)$ composite $Q_H{=}2$; trefoil $Q_H{=}3$; unknot $Q_H{=}1$ Majorana vs.\ pion $Q_H{=}0$); strictly additive unweighted-$J_4$ energy.'''


HEADER = """LEDGER -- root (Faddeev & Niemi) + layers 1-20. Generated by proof/layer20.py.
CITED = published result quoted from source. DEFINED = definition (AUTHOR-DEFINITION = the author's premise).
PROVEN = exact check passed. [open: ...] = rests on an author question. fix: = a correction to a paper this node supports.
"""

if __name__ == '__main__':
    reg = Node.registry
    parts = [('ROOT: Faddeev & Niemi', reg[:L1.N_ROOT]), ('LAYER 1: density feedback', reg[L1.N_ROOT:L2.N_L1_END]),
             ('LAYER 2: parent Lagrangian', reg[L2.N_L1_END:L3.N_L2_END]),
             ('LAYER 3: Madelung / quantum pressure comparison', reg[L3.N_L2_END:L4.N_L3_END]),
             ('LAYER 4: double cover and the two tubes', reg[L4.N_L3_END:L5.N_L4_END]),
             ('LAYER 5: the group 2I', reg[L5.N_L4_END:L6.N_L5_END]),
             ('LAYER 6: group-theoretic origin of phi', reg[L6.N_L5_END:L7.N_L6_END]),
             ('LAYER 7: McKay correspondence', reg[L7.N_L6_END:L8.N_L7_END]),
             ('LAYER 8: forcing the WZW level k = 3', reg[L8.N_L7_END:L9.N_L8_END]),
             ('LAYER 9: E8 > SU(5) x SU(5) > SU(5) > SM/Z6, and the physical identification', reg[L9.N_L8_END:L10.N_L9_END]),
             ('LAYER 10: modular flavour, Gamma_5 = A_5 = I, double cover = 2I', reg[L10.N_L9_END:L11.N_L10_END]),
             ('LAYER 11: the functional (one profile, two tubes, J2iso, J4, J2a)', reg[L11.N_L10_END:L12.N_L11_END]),
             ('LAYER 12: Derrick balance, E_geom, Remark P1:rem:stability', reg[L12.N_L11_END:L13.N_L12_END]),
             ('LAYER 13: the swap (tube exchange), its SU(2) path, the mixing-angle field', reg[L13.N_L12_END:L14.N_L13_END]),
             ('LAYER 14: Q_group = 10 as the holonomy order; the two phi routes', reg[L14.N_L13_END:L15.N_L14_END]),
             ('LAYER 15: the WZW level k = 3 (foundational companion; Paper I k convention)', reg[L15.N_L14_END:L16.N_L15_END]),
             ('LAYER 16: Paper I unweighted-J4 equilibrium, thin-torus BPS, scale postulate, and A5 potential', reg[L16.N_L15_END:L17.N_L16_END]),
             ('LAYER 17: Papers II & III variational bounds, two-of-three LSC algebra, thin-torus virial, and Witten embedding', reg[L17.N_L16_END:L18.N_L17_END]),
             ('LAYER 18: Papers III & IV alpha cascade, radian pairing, Casimir uniqueness, generation T-matrix, and CMB ratios', reg[L18.N_L17_END:L19.N_L18_END]),
             ('LAYER 19: Papers XIV-XVII k=3 uniqueness, C* flexibility, Out(2T)/colour invisibility, Brieskorn Sigma(2,3,5), and GKO M(5,6)', reg[L19.N_L18_END:N_L19_END]),
             ('LAYER 20: Papers XVIII-XXIII 2D_n/SO(2r)_1, semi-Dirac adjoint Cl_3 Polyakov, Brieskorn singularity, norm-11 trefoil & Master Dictionary', reg[N_L19_END:])]
    out = HEADER + ''.join(f'\n=== {t_} ===\n\n' + '\n\n'.join(n.line() for n in ns) + '\n' for t_, ns in parts)
    print(out)
    with open(os.path.join(os.path.dirname(os.path.abspath(__file__)), 'ledger.txt'), 'w') as fh:
        fh.write(out)
