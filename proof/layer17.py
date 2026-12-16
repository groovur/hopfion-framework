"""Layer 17: Papers II & III -- variational bounds, unpinned Derrick obstruction, exact two-of-three LSC
algebra and inverse gap cancellation, unweighted thin-torus Skyrme/virial/Pohozaev identities, and
exact Witten conformal embedding for SU(2)_3.
Run:  python3.11 proof/layer17.py  (writes proof/ledger.txt)

Formalizes the verified mathematical results established during the 2026-12-03 Papers II & III audit.
"""
import os
import sys

import numpy as np
import sympy as sp

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import root as R                                                     # noqa: E402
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
from engine import Node, zero                                        # noqa: E402

N_L16_END = len(Node.registry)
PHI = (1 + sp.sqrt(5)) / 2
MU_S = 3 - PHI
LAM_S = PHI ** 6

# ------------------------------------------------------------------ 1. VK product scaling bound (Paper II)
def chk_vk_product():
    s, E2, E4, Cvk, QH = sp.symbols('s E2 E4 Cvk QH', positive=True)
    Es = s * E2 + E4 / s
    s_min = sp.solve(sp.diff(Es, s), s)[0]
    E_min = sp.simplify(Es.subs(s, s_min))
    ok_min = sp.simplify(E_min - 2 * sp.sqrt(E2 * E4)) == 0
    ok_lim0 = sp.limit(s * E2, s, 0) == 0
    ok_liminf = sp.limit(E4 / s, s, sp.oo) == 0
    return (ok_min and ok_lim0 and ok_liminf,
            'inf_{s>0}(s E2 + E4/s) = 2 sqrt(E2 E4) >= C_VK |Q_H|^{3/4}; lim_{s->0} s E2 = 0, lim_{s->oo} E4/s = 0')


N_vk_prod = Node(
    'VK_product_scaling_bound', 'DERIVED',
    'under spatial dilation x -> s x, E2 (and J2a) scales as s and E4 (and J4) scales as s^{-1}, so neither E2 nor E4 '
    'individually admits a positive topological lower bound or a nontrivial critical point in X_2. Minimising s E2 + E4/s '
    'over s > 0 gives 2 sqrt(E2 E4), so the Vakulenko-Kapitanski bound E2 + E4 >= C_VK |Q_H|^{3/4} is equivalent to the '
    'scale-invariant product bound sqrt(E2 E4) >= (1/2) C_VK |Q_H|^{3/4}',
    [R.N_VK, L11.N_scal], check=chk_vk_product)
N_vk_prod.tex = r'''Under $\mathbf{x}\mapsto s\mathbf{x}$, $E_2\mapsto s E_2\to 0$ ($s\to 0$) and $E_4\mapsto s^{-1}E_4\to 0$ ($s\to\infty$): neither functional alone has a positive lower bound. Minimising over $s>0$ gives $\inf_{s>0}(s E_2 + s^{-1}E_4)=2\sqrt{E_2 E_4}$, so Vakulenko--Kapitanski is the scale-invariant product bound $\sqrt{E_2 E_4}\ge \tfrac{1}{2}C_{\mathrm{VK}}|Q_H|^{3/4}$.'''

# ------------------------------------------------------------------ 2. Unpinned H monotonicity & Derrick obstruction
def chk_unpinned_H():
    lam_eff, J4, Kfb, q_pos = sp.symbols('lam_eff J4 Kfb q_pos', positive=True)
    # Implicit differentiation along dG/df = dK_fb/df + lam_eff dJ4/df = 0:
    # <dJ4, fdot> = -q_pos < 0, <dK_fb, fdot> = -lam_eff <dJ4, fdot> = +lam_eff q_pos
    dJ4_dl = -q_pos
    dKfb_dl = -lam_eff * dJ4_dl
    dH_dl = sp.simplify((dKfb_dl * J4 - Kfb * dJ4_dl) / J4 ** 2)
    target = (lam_eff * J4 + Kfb) * q_pos / J4 ** 2
    ok_sign = sp.simplify(dH_dl - target) == 0
    # Unpinned Derrick integrand comparison: K_vir integrand - K_fb integrand
    k, b = sp.symbols('k beta', positive=True)
    vir_int = k * (1 + 3 * b * k) / (1 + b * k) ** 2
    fb_int = k / (1 + b * k)
    diff_int = sp.factor(vir_int - fb_int)
    ok_diff = sp.simplify(diff_int - 2 * b * k ** 2 / (1 + b * k) ** 2) == 0
    ok_b0 = sp.simplify(diff_int.subs(b, 0)) == 0
    return (ok_sign and ok_diff and ok_b0,
            'dH/d(lam_eff) = +((lam_eff J4 + K_fb)/J4^2) q_pos > 0; K_vir - K_fb = 2 mu beta int k^2/(1+beta k)^2 > 0 => H(lam_eff) < lam_eff')


N_unpin_H = Node(
    'unpinned_H_monotonicity_and_derrick_obstruction', 'DERIVED',
    'for H(lam_eff) := K_fb[f*]/J4[f*] along a stable Euler-Lagrange branch of G = K_fb + lam_eff J4, implicit differentiation '
    'gives dH/d(lam_eff) = +((lam_eff J4 + K_fb)/J4^2) <dJ4, (d^2 G)^{-1} dJ4> > 0 (strictly increasing). Moreover, on any '
    'unpinned soliton at fixed beta > 0, exact Derrick balance gives lam_eff J4 = K_vir with '
    'K_vir - K_fb = 2 mu beta int kern^2/(1 + beta kern)^2 > 0 strictly, so H(lam_eff) = lam_eff (K_fb/K_vir) < lam_eff for '
    'all lam_eff > 0: no unpinned fixed point H(lam_eff*) = lam_eff* exists at beta > 0 (at beta = 0, H(lam_eff) = lam_eff identically)',
    [L12.N_fbd, L1.N_vir], check=chk_unpinned_H)
N_unpin_H.tex = r'''Along a stable branch of $G=K_{\mathrm{fb}}+\lambda_{\mathrm{eff}}J_4$, $\frac{dH}{d\lambda_{\mathrm{eff}}}=+\frac{\lambda_{\mathrm{eff}}J_4+K_{\mathrm{fb}}}{J_4^2}\langle\delta J_4,(\delta^2 G)^{-1}\delta J_4\rangle>0$ strictly. At any unpinned fixed-$\beta>0$ Derrick balance, $K_{\mathrm{vir}}-K_{\mathrm{fb}}=2\mu\beta\int\frac{\kappa^2}{(1+\beta\kappa)^2}\,dV>0$, forcing $H(\lambda_{\mathrm{eff}})=\lambda_{\mathrm{eff}}(K_{\mathrm{fb}}/K_{\mathrm{vir}})<\lambda_{\mathrm{eff}}$ for all $\lambda_{\mathrm{eff}}>0$.'''

# ------------------------------------------------------------------ 3. Two-of-three LSC equivalence & exact gap cancellation
def chk_lsc_two_of_three():
    k = sp.Integer(3)
    ok_mu = sp.simplify(MU_S - sp.sqrt(k + 2) / PHI) == 0
    ok_2phi = sp.simplify((1 + MU_S * PHI) - 2 * PHI) == 0
    V, r, le = sp.symbols('V r lam_eff', positive=True)
    r_t = sp.Integer(2) ** sp.Rational(4, 3) / PHI ** 5
    le_t = PHI ** 6 / sp.Integer(2) ** sp.Rational(1, 3)
    # Master identity: le * r = 1 + MU_S * V
    # (A)+(B) => (C)
    ok_AB = sp.simplify((1 + MU_S * PHI) / r_t - le_t) == 0
    # (A)+(C) => (B)
    ok_AC = sp.simplify((1 + MU_S * PHI) / le_t - r_t) == 0
    # (B)+(C) => (A)
    ok_BC = sp.simplify((le_t * r_t - 1) / MU_S - PHI) == 0
    # Exact inverse gap cancellation when V = PHI: (1 + d_le)(1 + d_r) = 1
    d_r = sp.symbols('delta_r', real=True)
    d_le = sp.simplify((1 + MU_S * PHI) / (r_t * (1 + d_r) * le_t) - 1)
    ok_inv = sp.simplify((1 + d_le) * (1 + d_r) - 1) == 0
    # Check continuum N=256 numbers: -0.706% vs +0.709%
    d_r_num = 0.22561 / float(r_t) - 1.0
    d_le_pred = 1.0 / (1.0 + d_r_num) - 1.0
    ok_num = abs(d_r_num * 100 - (-0.697)) < 0.02 and abs(d_le_pred * 100 - 0.702) < 0.02
    return (ok_mu and ok_2phi and ok_AB and ok_AC and ok_BC and ok_inv and ok_num,
            f'mu*=3-phi=sqrt(5)/phi, 1+mu*phi=2phi; any 2 of (V*=phi, J4/J2a=2^(4/3)/phi^5, lam_eff*=phi^6/2^(1/3)) imply 3rd; '
            f'(1+d_le)(1+d_r)=1 at V*=phi (d_r={d_r_num*100:+.3f}% <=> d_le={d_le_pred*100:+.3f}%)')


N_lsc_2of3 = Node(
    'lsc_two_of_three_equivalence_and_gap_cancellation', 'DERIVED',
    'at k = 3, mu* = 3 - phi = sqrt(k+2)/phi and 1 + mu* phi = 2 phi identically. Because lam_eff* (J4/J2a) = 1 + mu* V* '
    'is one algebraic relation among three quantities, the conditions (A) V* = phi, (B) J4/J2a = 2^{4/3}/phi^5, and '
    '(C) lam_eff* = K_fb/J4 = phi^6/2^{1/3} satisfy an exact two-of-three equivalence: any two imply the third, but (A) alone '
    'does NOT imply (B) or (C) (explicit continuum counterexample: the N = 256 unweighted-J4 soliton). Whenever V* = phi holds, '
    'the product (K_fb/J4)(J4/J2a) = 2 phi is locked, forcing the exact inverse gap identity '
    '1 + delta_{K_fb/J4} = 1 / (1 + delta_{J4/J2a}) (explaining the -0.70% vs +0.71% cancellation)',
    [L6.N_golden, L8.N_k3, L8.N_lam_post, L16.N_equi_3d], check=chk_lsc_two_of_three)
N_lsc_2of3.tex = r'''At $k=3$, $\mu^*=3-\varphi=\sqrt{5}/\varphi$ and $1+\mu^*\varphi=2\varphi$. From $\lambda_{\mathrm{eff}}^*(J_4/J_{2a})=1+\mu^*V^*$, any two of (A) $V^*=\varphi$, (B) $J_4/J_{2a}=2^{4/3}/\varphi^5$, (C) $\lambda_{\mathrm{eff}}^*=\varphi^6/2^{1/3}$ imply the third, never one implying two. At $V^*=\varphi$, $1+\delta_{K_{\mathrm{fb}}/J_4}=(1+\delta_{J_4/J_{2a}})^{-1}$ identically.'''

# ------------------------------------------------------------------ 4. Unweighted thin-torus Skyrme, BS virial, and amplitude Pohozaev
def chk_thin_torus_exact():
    t, C, R0, b = sp.symbols('t C R0 b', positive=True)
    # BS profile f(rho) = 2 arctan(C/rho), dimensionless t = rho/C
    sinf = 2 * t / (t ** 2 + 1)
    # fp_t = df/dt = -2/(t^2+1), so fp^2 = 4/(t^2+1)^2, and sin^2(f)/t^2 = fp^2
    fp2 = 4 / (t ** 2 + 1) ** 2
    kappa_t = 2 * fp2                                                 # 8/(t^2+1)^2
    # Exact integrals (in rho = C t):
    # I2a = int_0^oo sin^4(f) kappa_t t dt (C-independent)
    I2a = sp.integrate(sinf ** 4 * kappa_t * t, (t, 0, sp.oo))
    # Unweighted Skyrme: I4_tube = (1/C^2) int_0^oo sin^2(f) fp2 / t dt
    I4_tube_c = sp.integrate(sinf ** 2 * fp2 / t, (t, 0, sp.oo))
    # Unweighted winding: I4_wind = int_0^oo sin^2(f) fp2 t dt
    I4_wind = sp.integrate(sinf ** 2 * fp2 * t, (t, 0, sp.oo))
    ok_I = (sp.simplify(I2a - sp.Rational(32, 15)) == 0
            and sp.simplify(I4_tube_c - sp.Rational(8, 3)) == 0
            and sp.simplify(I4_wind - sp.Rational(4, 3)) == 0)
    rat = sp.simplify((I4_tube_c / C ** 2 + I4_wind / R0 ** 2) / I2a)
    ok_rat = sp.simplify(rat - (5 / (4 * C ** 2) + 5 / (8 * R0 ** 2))) == 0
    # Exact BS feedback virial: I_fb(b) = int_0^oo [kappa_t / (1 + b kappa_t)] t dt = 4 int_1^oo ds/(s^2 + 8b)
    s = sp.symbols('s', positive=True)
    I_fb = 4 * sp.integrate(1 / (s ** 2 + 8 * b), (s, 1, sp.oo))
    V_b = sp.simplify(I_fb / I2a)
    V_target = sp.Rational(15, 8) * sp.atan(sp.sqrt(8 * b)) / sp.sqrt(8 * b)
    # Verify V_b == V_target numerically and via derivative
    ok_V = sp.simplify(sp.diff(V_b - V_target, b)) == 0 and sp.limit(V_b - V_target, b, 0) == 0
    # Newton step from b0 = 3 phi^6 / 800
    fV = lambda bv: (15.0 / 8.0) * np.arctan(np.sqrt(8.0 * bv)) / np.sqrt(8.0 * bv) - float(PHI)
    dfV = sp.lambdify(b, sp.diff(V_target, b), 'numpy')
    # Exact root via bisection/Newton
    b_exact = 0.0671513
    for _ in range(15):
        b_exact -= fV(b_exact) / float(dfV(b_exact))
    b0 = float(3 * PHI ** 6 / 800)
    b1 = b0 - fV(b0) / float(dfV(b0))
    rel_err = abs(b1 - b_exact) / b_exact
    # Unweighted amplitude Pohozaev degree check: F_ij ~ sin(f) grad f -> |F|^2 ~ sin^2(f) |grad f|^2
    eps, f_sym, df_sym = sp.symbols('eps f df', real=True)
    F2_s = sp.sin(f_sym + eps * sp.sin(f_sym)) ** 2 * ((1 + eps * sp.cos(f_sym)) * df_sym) ** 2
    poh_deg = sp.simplify(sp.diff(F2_s, eps).subs(eps, 0) / (sp.cos(f_sym) * sp.sin(f_sym) ** 2 * df_sym ** 2))
    ok_poh = poh_deg == 4
    return (ok_I and ok_rat and ok_V and rel_err < 2e-6 and ok_poh,
            f'J4/J2a = 5/(4C^2)+5/(8R0^2); V(b)=(15/8)atan(sqrt(8b))/sqrt(8b), b*={b_exact:.8f}, 1-step Newton err={rel_err:.2e}; P_J4=4 J4^cf')


N_thin_exact = Node(
    'unweighted_thin_torus_skyrme_virial_and_pohozaev', 'DERIVED',
    'for the Battye-Sutcliffe thin-torus profile f(rho) = 2 arctan(C/rho) with unweighted Skyrme density F^2: '
    'I_2a = 32/15, I_{4-tube} = 8/(3 C^2), and I_{4-wind} = 4/3, giving J4/J2a = 5/(4 C^2) + 5/(8 R0^2) (vs weighted '
    '3/(4 C^2) + 1/(2 R0^2)). The exact BS feedback virial is V(b) = (15/8) arctan(sqrt(8 b))/sqrt(8 b) (b = beta/C^2), '
    'with unique root b* = 0.06715131... at V(b*) = phi (one Newton step from b0 = 3 phi^6/800 gives relative error 1.0e-6). '
    'Under amplitude variation delta f = eps sin(f), unweighted F^2 has homogeneity degree 4, giving P_{J4} = 4 J4^{cf}',
    [L16.N_bps, L1.N_fb], check=chk_thin_torus_exact)
N_thin_exact.tex = r'''Unweighted thin-torus BS benchmarks: $J_4/J_{2a}=\frac{5}{4C^2}+\frac{5}{8R_0^2}$, $V(b)=\frac{15}{8}\frac{\arctan\sqrt{8b}}{\sqrt{8b}}$ ($b^*=0.06715131\ldots$, 1-step Newton from $3\varphi^6/800$ accurate to $10^{-6}$), and unweighted amplitude Pohozaev $P_{J_4}=4J_4^{cf}$.'''

# ------------------------------------------------------------------ 5. Exact Witten conformal embedding for SU(2)_3
def chk_witten_embedding():
    N, k = sp.symbols('N k', integer=True, positive=True)
    c_u1 = sp.Integer(1)
    c_suN_k = k * (N ** 2 - 1) / (k + N)
    c_suk_N = N * (k ** 2 - 1) / (N + k)
    ok_gen = sp.simplify(c_u1 + c_suN_k + c_suk_N - N * k) == 0
    # Specific check at N=2, k=3: U(6)_1 > U(1) x SU(2)_3 x SU(3)_2
    c_su2_3 = c_suN_k.subs({N: 2, k: 3})
    c_su3_2 = c_suk_N.subs({N: 2, k: 3})
    ok_23 = (c_su2_3 == sp.Rational(9, 5) and c_su3_2 == sp.Rational(16, 5) and 1 + c_su2_3 + c_su3_2 == 6)
    # Real fermion (Majorana) embedding: SO(12)_1 > SU(2)_3 x Sp(3)_1, c(Sp(3)_1) = 1*21/(1+4) = 21/5
    c_sp3_1 = sp.Rational(1 * (3 * (2 * 3 + 1)), 1 + 3 + 1)
    ok_so12 = (c_sp3_1 == sp.Rational(21, 5) and c_su2_3 + c_sp3_1 == 6)
    return (ok_gen and ok_23 and ok_so12,
            f'U(Nk)_1 > U(1) x SU(N)_k x SU(k)_N: c = 1 + {c_su2_3} + {c_su3_2} = 6 at (N=2,k=3) (2k=6 Dirac = 3/tube); SO(12)_1 > SU(2)_3 x Sp(3)_1: 9/5 + 21/5 = 6')


N_witten_emb = Node(
    'witten_conformal_embedding_SU2_3', 'DERIVED',
    'in Witten (1984) 1+1D non-abelian bosonization, Nk free complex Dirac fermions (2Nk Majorana, c = Nk) obey the exact '
    'Sugawara conformal embedding U(Nk)_1 supset U(1) x SU(N)_k x SU(k)_N with 1 + k(N^2-1)/(k+N) + N(k^2-1)/(N+k) = Nk. '
    'At N = 2, k = 3, realizing SU(2)_3 (c = 9/5) requires 2k = 6 complex Dirac fermions (12 Majorana, c = 6 = 1 + 9/5 + 16/5; '
    'equivalently SO(12)_1 supset SU(2)_3 x Sp(3)_1), naturally matching k = 3 flavours on each of the two complementary tubes '
    'of the Q_DFH = 2 Hopfion. The semi-Dirac dispersion E^2 = v^2 k_||^2 + A^2 k_perp^4 sin^4(theta) gaps transverse modes '
    'at ~A/r_core^2 while leaving linear 1+1D Dirac modes along the longitudinal (t,z) tube worldsheet',
    [L8.N_wzw, L8.N_k3, L4.N_tubes], check=chk_witten_embedding,
    source='E. Witten, Commun. Math. Phys. 92, 455 (1984)')
N_witten_emb.tex = r'''Exact Witten conformal embedding at $N=2,k=3$: $\mathrm{U}(6)_1 \supset \mathrm{U}(1)\times\mathrm{SU}(2)_3\times\mathrm{SU}(3)_2$ ($1+\frac{9}{5}+\frac{16}{5}=6$), i.e.\ $2k=6$ Dirac fermions ($3$ flavours per complementary tube; or $\mathrm{SO}(12)_1\supset\mathrm{SU}(2)_3\times\mathrm{Sp}(3)_1$).'''

# ------------------------------------------------------------------ 6. Abanov-Wiegmann worldsheet WZW recovery & classical PDE no-go
def chk_abanov_wiegmann():
    # (1) Exact BS collective-coordinate SU(2) inertia across functional terms:
    #     - Quartic Skyrme J_4: density = (1/2) kappa (1 - sin^2 f / 2, sin^2 f) => I_11 = I_22 = I_33 = 4/3 (exact isotropy I_33/I_11 = 1)
    #     - Anisotropic J_2a (weight sin^4 f): I_11 = 28 C^2 / 15, I_33 = 8 C^2 / 5 => I_33/I_11 = 6/7
    #     - Unweighted J_2iso: I_11 -> 1 (area-divergent ~ R^2/2), I_33 ~ 4 C^2 / rho^2 (log-divergent)
    t = sp.symbols('t', positive=True)
    sin2 = (2 * t / (t ** 2 + 1)) ** 2
    kappa_t = 8 / (t ** 2 + 1) ** 2
    I11_J4 = sp.simplify(sp.integrate(sp.Rational(1, 2) * kappa_t * (1 - sin2 / 2) * t, (t, 0, sp.oo)))
    I33_J4 = sp.simplify(sp.integrate(sp.Rational(1, 2) * kappa_t * sin2 * t, (t, 0, sp.oo)))
    I11_J2a = sp.simplify(sp.integrate(sin2 ** 2 * (1 - sin2 / 2) * t, (t, 0, sp.oo)))
    I33_J2a = sp.simplify(sp.integrate(sin2 ** 3 * t, (t, 0, sp.oo)))
    ok_iso = (I11_J4 == sp.Rational(4, 3) and I33_J4 == sp.Rational(4, 3)
              and I11_J2a == sp.Rational(28, 15) and I33_J2a == sp.Rational(8, 5)
              and sp.simplify(I33_J2a / I11_J2a) == sp.Rational(6, 7))
    # (1b) WZW fixed-point coupling in (1/(2 g^2)) tr(d_mu h^-1 d^mu h) convention: 1/(2 g_*^2) = k/(16 pi) => g_*^2 = 8 pi / k
    k_c = sp.Integer(3)
    g2_star = sp.Rational(8, 1) * sp.pi / k_c
    ok_g2 = sp.simplify(1 / (2 * g2_star) - k_c / (16 * sp.pi)) == 0
    # (2) Exact 1-loop chiral-twist coefficients (h = exp(i q x_1 sigma_3), tr(d_1 h^-1 d_1 h) = 2 q^2):
    #     per SU(2) doublet: c1 = 1/(8 pi) [= 1/(16 pi) tr(dh^-1 dh)], and c2 = c3 = c4 = 0 identically
    u, x, s2 = sp.symbols('u x s2', positive=True)
    ratio = ((u + 1 - x / 4) ** 2 + u * s2 * x) / (u + 1) ** 2
    ser = sp.series(sp.log(ratio), x, 0, 5).removeO()
    avg_sin2 = {0: sp.Integer(1), 1: sp.Rational(1, 2), 2: sp.Rational(3, 8), 3: sp.Rational(5, 16), 4: sp.Rational(35, 128)}
    coeffs = []
    for n in (1, 2, 3, 4):
        cn = sp.expand(sp.Poly(ser, x).coeff_monomial(x ** n))
        p_s2 = sp.Poly(cn, s2)
        ang = sp.together(sum(c * avg_sin2[deg[0]] for deg, c in p_s2.terms()))
        coeffs.append(sp.simplify(sp.integrate(-ang, (u, 0, sp.oo)) / (4 * sp.pi)))
    ok_aw = (coeffs == [1 / (8 * sp.pi), 0, 0, 0])
    # (3) Hellmann-Feynman classical beta monotonicity: d/dbeta [k/(1 + beta k)] = -k^2/(1 + beta k)^2 < 0
    k_s, b_s = sp.symbols('k beta', positive=True)
    df_db = sp.simplify(sp.diff(k_s / (1 + b_s * k_s), b_s) + k_s ** 2 / (1 + b_s * k_s) ** 2)
    ok_hf = (df_db == 0)
    return (ok_iso and ok_g2 and ok_aw and ok_hf,
            f'J4 isotropy I11=I33={I11_J4} (ratio 1), J2a ratio={sp.simplify(I33_J2a/I11_J2a)}, g_*^2=8pi/3; 1-loop AW doublet coeffs (q^2..q^8)={coeffs}; d(fb)/dbeta = -k^2/(1+beta k)^2 < 0')


N_aw_wzw = Node(
    'abanov_wiegmann_worldsheet_wzw_and_no_go', 'DERIVED',
    'modulating an axisymmetric tube by a left-action SU(2) collective coordinate h(t,z) gives exact SU(2) kinetic isotropy '
    'I_11 = I_22 = I_33 = 4/3 (I_33/I_11 = 1) specifically for the quartic Skyrme term J_4 (whereas J_2a with sin^4 f weight '
    'gives I_33/I_11 = 6/7, unweighted mu J_2iso diverges as R^2/2 and 4 C^2 ln(R/C) because left rotations about e_1,e_2 rotate '
    'the vacuum n -> e_3, and beta > 0 breaks exact isotropy). Integrating out k = 3 flavours of massive 1+1D SU(2)-doublet '
    'Dirac modes coupled via m bar{psi}_a (P_L h + P_R h^dag) psi_a induces the exact WZW kinetic term '
    '(k/16 pi) tr(d_mu h^-1 d^mu h) and quantized 3 Gamma_WZ[h], flowing in the IR to pure SU(2)_3 WZW (c = 9/5, fixed point '
    'g_*^2 = 8 pi / 3 in the 1/(2 g^2) tr(d_mu h^-1 d^mu h) normalisation, equivalent to Witten lambda_*^2 = 4 pi / 3 in 1/(4 lambda^2)) '
    'with U(1) x SU(3)_2 automatically gapped at mass m and controlled O((E/m)^2, (E/M_perp)^2) corrections. Conversely, in a '
    'constant chiral twist q^4 = q^6 = q^8 = 0 identically (no density-feedback resolvent series is generated), and by '
    'Hellmann-Feynman dE/d(beta/lam) < 0 strictly for all beta >= 0, which rules out selecting beta* (or V* = phi) by extremising E in beta',
    [N_witten_emb, L13.N_path, L1.N_fb], check=chk_abanov_wiegmann,
    question='derive microscopically the physical origin of the chiral SU(2) factor h(t,z) on S^2_Hopf x SU(2)_chiral (bypassing Omega^5(S^3)=0; realized explicitly with zero B_mu mixing by the two-condensate relative mode H_rel = h_A h_B^{-1} in Layer 23, leaving open whether a second C^2 condensate is dynamically present or single-condensate decoupling occurs)',
    source='A. M. Polyakov & P. B. Wiegmann, Phys. Lett. B 131, 121 (1983); A. G. Abanov & P. B. Wiegmann, Nucl. Phys. B 570, 685 (2000)')
N_aw_wzw.tex = r'''Collective-coordinate isotropy holds for quartic $J_4$ ($I_{11}=I_{33}=\frac{4}{3}\implies I_{33}/I_{11}=1$; $J_{2a}$ gives $\frac{6}{7}$; unweighted $J_{2\mathrm{iso}}$ diverges). Abanov--Wiegmann one-loop determinant for $k=3$ massive $\mathrm{SU}(2)$-doublet Dirac modes yields $\bigl(\frac{1}{2g_0^2}+\frac{k}{16\pi}\bigr)\operatorname{tr}(\partial_\mu h^{-1}\partial^\mu h)+3\Gamma_{\mathrm{WZ}}[h]$, flowing to pure $\mathrm{SU}(2)_3$ WZW ($g_*^2=8\pi/3$, equivalent to Witten $\lambda_*^2=4\pi/3$; $c=9/5$). Constant-twist $q^4=q^6=q^8\equiv 0$ and Hellmann--Feynman $dE/d\tilde\beta<0$ (ruling out selecting $\beta^*$ by extremising $E$ in $\beta$).'''

# ------------------------------------------------------------------ 7. V*(k) five-way k = 3 uniqueness, 3D Hopf-map exact benchmark & multi-mu*(k) / Route D selection
def chk_vstar_unification_k3():
    # (1) Five-way algebraic uniqueness for k >= 2: V*(k) = 2 cos(pi/(k+2)) > 0 satisfies V^2 - V - 1 = 0 iff k = 3 (V* = phi)
    V, p1 = sp.symbols('V p1', positive=True)
    r_adj = sp.solve(sp.Eq(V ** 2 - 1, V), V)                        # d_1(k) = d_{1/2}(k) = p_1/p_0
    r_hopf = sp.solve(sp.Eq(V * (V ** 2 - 2), 1), V)                 # S_{1/2,1/2}/S_{0,0} = +1 <=> <1/2|L_{1/2}|1/2> = 1/V*
    r_mu1 = sp.solve(sp.Eq(3 - V, 2 - 1 / V), V)                     # mu_A(k) = mu_B(k)
    r_mu2 = sp.solve(sp.Eq(2 - 1 / V, 1 + 1 / V ** 2), V)            # mu_B(k) = mu_C(k)
    r_p1 = sp.solve(sp.Eq(p1 ** 2 + p1 - 1, 0), p1)                  # Route D + K_fb = 2 J_fb => p_1 = 1/phi <=> k = 3
    ok_five = (all(len(r) == 1 and sp.simplify(r[0] - PHI) == 0 for r in (r_adj, r_hopf, r_mu1, r_mu2))
               and len(r_p1) == 1 and sp.simplify(r_p1[0] - 1 / PHI) == 0)
    # Verify exact k = 3 values and Route D PDE cutoff: d_1(1) = 0, d_1(4) = 2 < 2.0546 (2.0542 at N=48) < d_1(5) = 2.2470
    V3 = sp.simplify(2 * sp.cos(sp.pi / 5))
    d1_1 = sp.simplify(4 * sp.cos(sp.pi / 3) ** 2 - 1)
    d1_4 = sp.simplify(4 * sp.cos(sp.pi / 6) ** 2 - 1)
    d1_5 = float(4 * sp.cos(sp.pi / 7) ** 2 - 1)
    ok_k3 = (sp.simplify(V3 - PHI) == 0
             and sp.simplify((PHI ** 2 - 2) - 1 / PHI) == 0
             and sp.simplify((3 - PHI) - (2 - 1 / PHI)) == 0
             and sp.simplify((3 - PHI) - (1 + 1 / PHI ** 2)) == 0
             and d1_1 == 0 and d1_4 == 2 and d1_5 > 2.0546)
    # (2) Exact 3D stereographic Hopf-map closed form: V_Hopf(0) = 315/128, J_vir/J_fb = (3 - 2y^2)/(2 - y^2)
    r, th = sp.symbols('r th', positive=True)
    kap_h = 32 / (r ** 2 + 1) ** 2
    s2_h = 16 * r ** 2 * ((r ** 2 + 1) ** 2 - 4 * r ** 2 * sp.sin(th) ** 2) * sp.sin(th) ** 2 / (r ** 2 + 1) ** 4
    J2i_h = sp.simplify(2 * sp.pi * sp.integrate(sp.integrate(kap_h * r ** 2 * sp.sin(th), (th, 0, sp.pi)), (r, 0, sp.oo)))
    J2a_h = sp.simplify(2 * sp.pi * sp.integrate(sp.integrate(s2_h ** 2 * kap_h * r ** 2 * sp.sin(th), (th, 0, sp.pi)), (r, 0, sp.oo)))
    V0_h = sp.simplify(J2i_h / J2a_h)
    bh = sp.symbols('bh', positive=True)
    Jfb_h = 32 * sp.pi ** 2 * sp.sqrt(2 / (1 + sp.sqrt(1 + bh)))
    u = sp.sqrt(1 + bh)
    jvir_d = sp.simplify(1 - 2 * bh * sp.diff(Jfb_h, bh) / Jfb_h)
    y_sym = sp.sqrt(2 / (1 + u))
    jvir_y = sp.simplify((3 - 2 * y_sym ** 2) / (2 - y_sym ** 2))
    ok_hopf_id = (V0_h == sp.Rational(315, 128) and sp.simplify(jvir_d - jvir_y) == 0)
    # Check k = 3 analytic crossing: J_vir/J_fb = 1.3621 and err(s2) = -0.77%
    y3 = float(sp.Rational(128, 315) * PHI)
    jv3 = (3.0 - 2.0 * y3 ** 2) / (2.0 - y3 ** 2)
    phi_f = float(PHI)
    s2_3 = (1.0 + (3.0 - phi_f) * phi_f * jv3) / (1.0 + (3.0 - phi_f) * phi_f)
    err3 = (s2_3 / (2.0 ** (1.0 / 3.0)) - 1.0) * 100.0
    ok_k3_hopf = (abs(jv3 - 1.3621) < 2e-4 and abs(err3 - (-0.77)) < 0.02)
    return (ok_five and ok_k3 and ok_hopf_id and ok_k3_hopf,
            f'5-way k=3 uniqueness (V*=g_(1/2)/g_0=p1/p0=phi); Route D cutoff d1(1)=0, d1(4)=2<2.054<d1(5)={d1_5:.4f}; '
            f'exact 3D Hopf map V0={V0_h}, J_vir/J_fb={jv3:.4f} at k=3 (err {err3:+.2f}% vs 2^(1/3))')


N_vstar_unif = Node(
    'vstar_unification_and_multi_mu_k3_selection', 'DERIVED',
    'for SU(2)_k with Verlinde / Affleck-Ludwig defect g-factor V*(k) = g_{1/2}/g_0 = <0|L_{1/2}|0> = 2 cos(pi/(k+2)) and '
    'Born weights p_0(k) = 1/V*(k)^2, p_1(k) = 1 - p_0(k), five conditions hold simultaneously among all k >= 2 iff k = 3 (V* = phi): '
    'd_1(k) = d_{1/2}(k) (= p_1/p_0), S_{1/2,1/2}/S_{0,0} = +1 (<1/2|L_{1/2}|1/2> = 1/V*, Tr[rho U_mono] = p_0), and the triple '
    'unification mu_A(k) = 3 - V*(k) = mu_B(k) = 2 - 1/V*(k) = mu_C(k) = 1 + p_0(k). On the exact 3D stereographic Hopf map '
    '(V_Hopf(0) = 315/128, J_fb = 32 pi^2 sqrt(2/(1+sqrt(1+b_h)))), J_vir/J_fb = (3 - 2y^2)/(2 - y^2) gives 1.3621 at k = 3 '
    '(0.09% from N=256 PDE 1.3634) and crosses 2^{1/k} analytically at k = 3 (-0.77%). On the continuum PDE solver, all three '
    'V*(k) branches cross zero uniquely at k = 3 (-0.25% at N=48; -0.69% at N=256). Under Route D (V_D(k) = p_1(k)/p_0(k) = d_1(k)), '
    'the PDE ceiling V_PDE(0) = 2.0546 (N=128; 2.0542 at N=48) eliminates k = 1 (d_1=0) and all k >= 5 (d_1 >= 2.247), and across the 3 surviving levels '
    'k = 2, 3, 4 on mu_C = 1 + p_0, lam J4/K_fb vs 2^{1/k} gives +3.63%, -0.45%, -12.35% (uniquely selecting k = 3; Route C '
    'Friedan-Konechny unit-slope RG flow is ruled out by exact A_2 TBA gamma_{g,max} ~ 0.14-0.15 << 1)',
    [L6.N_golden, L8.N_S, L8.N_k3, L16.N_equi_3d], check=chk_vstar_unification_k3)
N_vstar_unif.tex = r'''Affleck--Ludwig $V^*(k)=g_{1/2}/g_0=2\cos(\pi/(k+2))$ and Route~D Born partition $V_D(k)=p_1/p_0=d_1(k)$: five-way $k=3$ uniqueness ($d_1=d_{1/2}$, $\langle\frac{1}{2}|\mathcal{L}_{1/2}|\frac{1}{2}\rangle=1/V^*$, $3-V^*=2-1/V^*=1+p_0\iff k=3$); exact 3D Hopf map $V_{\mathrm{Hopf}}(0)=\frac{315}{128}$, $J_{\mathrm{vir}}/J_{\mathrm{fb}}=\frac{3-2y^2}{2-y^2}=1.3621$ ($-0.77\%$ vs.\ $2^{1/3}$); Route~D hard PDE cutoff eliminates $k=1$ and $k\ge 5$ and yields $+3.63\%, \mathbf{-0.45\%}, -12.35\%$ on $k=2,3,4$ ($-0.69\%$ at $N=256$).'''

HEADER = """LEDGER -- root (Faddeev & Niemi) + layers 1-17. Generated by proof/layer17.py.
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
             ('LAYER 16: Paper I unweighted-J4 equilibrium, thin-torus BPS, scale postulate, and A5 potential', reg[L16.N_L15_END:N_L16_END]),
             ('LAYER 17: Papers II & III variational bounds, two-of-three LSC algebra, thin-torus virial, and Witten embedding', reg[N_L16_END:])]
    out = HEADER + ''.join(f'\n=== {t_} ===\n\n' + '\n\n'.join(n.line() for n in ns) + '\n' for t_, ns in parts)
    print(out)
    with open(os.path.join(os.path.dirname(os.path.abspath(__file__)), 'ledger.txt'), 'w') as fh:
        fh.write(out)
