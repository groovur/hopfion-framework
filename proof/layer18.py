"""Layer 18: Papers III & IV -- fine-structure constant cascade, anyonic interferometry, explicit k-factor
radian/golden-angle pairing, Casimir k = 3 uniqueness, generation T-matrix ordering, Lucas identity, and
CMB hub/spoke mass ratios.
Run:  python3.11 proof/layer18.py  (writes proof/ledger.txt)

Formalizes the verified mathematical results established during the 2026-12-03 Papers III & IV audit.
"""
import os
import sys

import numpy as np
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
from engine import Node, zero                                        # noqa: E402

N_L17_END = len(Node.registry)
PHI = (1 + sp.sqrt(5)) / 2

# ------------------------------------------------------------------ 1. Alpha cascade, Delta_1, and anyonic interferometry (Paper III)
def chk_alpha_cascade():
    # sin^2(pi/5) = (5 - sqrt(5))/8 = sqrt(5)/(4 phi) -> sin^4(pi/5) = 5/(16 phi^2)
    sin2_pi5 = sp.simplify(sp.sin(sp.pi / 5) ** 2)
    a_geo = sp.simplify(PHI ** 6 / sin2_pi5 ** 2)
    ok_geo = sp.simplify(a_geo - sp.Rational(16, 5) * PHI ** 8) == 0
    theta_G = 360 / PHI ** 2
    delta1 = sp.simplify(a_geo - theta_G)
    ok_d1 = sp.simplify(delta1 - (2136 * PHI - 3392) / 5) == 0
    # Anyonic interferometry: SU(2)_3 monodromy of j=1/2 around j=1/2
    # p_0 = 1/d_{1/2}^2 = 1/phi^2, p_1 = 1 - 1/phi^2 = 1/phi; phases e^{2pi i(h_c - 2 h_{1/2})}:
    # c=0: 2*0 - 2*(3/20) = -3/10 -> e^{-6pi i/10}; c=1: 2/5 - 3/10 = +1/10 -> e^{+2pi i/10}
    # In the S-matrix form: Tr[rho U_mono] = S_{1/2,1/2}/(d_{1/2} S_{0,1/2}) = -1/phi^2 (|Tr| = 1/phi^2)
    S_00 = sp.sqrt(sp.Rational(2, 5)) * sp.sin(sp.pi / 5)
    S_0h = sp.sqrt(sp.Rational(2, 5)) * sp.sin(2 * sp.pi / 5)
    S_hh = sp.sqrt(sp.Rational(2, 5)) * sp.sin(4 * sp.pi / 5)
    # From S_{j1, j2} = sqrt(2/(k+2)) sin(pi (2j1+1)(2j2+1)/(k+2)), j1=j2=1/2 gives (2j+1)^2 = 4 and sin(4pi/5) = sin(pi/5).
    d_h = sp.simplify(S_0h / S_00)
    tr_mono = sp.simplify(S_hh / (d_h * S_0h))
    ok_mono = sp.simplify(tr_mono - 1 / PHI ** 2) == 0
    ok_360 = sp.simplify(3 * 120 * tr_mono - theta_G) == 0
    # Leading non-abelian step residual vs CODATA 2022
    lo = float(theta_G - 3 / (2 * sp.pi))
    meas = 137.035999177
    diff = lo - meas
    ok_lo = abs(diff - (-0.005700)) < 1e-5
    return (ok_geo and ok_d1 and ok_mono and ok_360 and ok_lo,
            f'a_geo^-1 = 16 phi^8/5 = {float(a_geo):.4f}, theta_G = 360/phi^2 = {float(theta_G):.6f}, '
            f'Delta_1 = (2136 phi - 3392)/5 = {float(delta1):.4f}, Tr[rho U_mono] = 1/phi^2; '
            f'LO 360/phi^2 - 3/(2pi) = {lo:.6f} ({diff:+.6f}, {diff/meas*100:+.5f}%)')


N_cascade = Node(
    'alpha_cascade_delta1_and_anyonic_monodromy', 'DERIVED',
    'exact algebraic cascade: alpha_geo^{-1} = phi^6 / sin^4(pi/5) = 16 phi^8 / 5 = 150.3318... (with phi^6 = lambda from '
    'lambda_geometric_scale_postulate), golden angle theta_G = 360 / phi^2 = 137.507764..., and exact difference '
    'Delta_1 = (2136 phi - 3392)/5 = 12.8240... In SU(2)_3, the exact anyonic interferometry observable is '
    'Tr[rho U_mono] = S_{1/2,1/2}/(d_{1/2} S_{0,1/2}) = 1/phi^2, so k |2I| Tr[rho U_mono] = 360/phi^2 = theta_G (orbifold '
    'unit 1/360 = 1/(k|2I|)). Subtracting the leading non-abelian step k/(2 pi) at k = 3 gives 137.030299..., undershooting '
    'CODATA 2022 by -0.005700 (-4.16e-5)',
    [L6.N_golden, L8.N_S, L5.N_2I, L8.N_k3, L8.N_lam_post], check=chk_alpha_cascade,
    question='explain the orbifold normalisation 360 = k |2I| in theta_G = k |2I| Tr[rho U_mono] (note that alpha_geo^{-1} = 16 phi^8/5 = 1/S(pi/5), and hence Delta_1 = alpha_geo^{-1} - theta_G, never enters the four-term alpha^{-1} formula)')
N_cascade.tex = r'''$\alpha_{\mathrm{geo}}^{-1}=\varphi^6/\sin^4(\pi/5)=\frac{16\varphi^8}{5}$ ($\varphi^6=\lambda$ from layer 8), $\theta_G=360/\varphi^2=k|2I|\operatorname{Tr}[\rho\,U_{\mathrm{mono}}]$ with $\operatorname{Tr}[\rho\,U_{\mathrm{mono}}]=1/\varphi^2$, and $\Delta_1=(2136\varphi-3392)/5=12.8240\ldots$. Leading step: $360/\varphi^2-3/(2\pi)=137.030299\ldots$ ($-4.16\times10^{-5}$ vs.\ CODATA 2022).'''

# ------------------------------------------------------------------ 2. Explicit k-factor radian / golden-angle pairing
def chk_radian_pairing():
    k = sp.symbols('k', positive=True)
    g = 2 * sp.pi / PHI ** 2                                          # golden angle in radians: 2 pi = phi^2 g
    alpha_inv_k = 360 / PHI ** 2 - k / (2 * sp.pi) + (1 / (3 * k * PHI ** 6)) * (1 - 1 / (4 * sp.pi))
    lhs = sp.pi / 180 * alpha_inv_k
    rhs = g * (1 + 1 / (1080 * k * PHI ** 4)) - (k / 360) * (1 + 1 / (6 * k ** 2 * PHI ** 6))
    ok_pair = sp.simplify(lhs - rhs) == 0
    # Verify k = 3 leading even term is -k/360 = -1/|2I| = -1/120
    ok_120 = sp.Rational(3, 360) == sp.Rational(1, 120)
    # Also verify radian form of Delta_1: (pi/180) Delta_1 = g (2 phi^10 / 225 - 1)
    d1_rad = sp.pi / 180 * (sp.Rational(16, 5) * PHI ** 8 - 360 / PHI ** 2)
    d1_rhs = g * (2 * PHI ** 10 / 225 - 1)
    ok_d1_rad = sp.simplify(d1_rad - d1_rhs) == 0
    return (ok_pair and ok_120 and ok_d1_rad,
            '2pi = phi^2 g => (pi/180) alpha^-1(k) = g(1 + 1/(1080 k phi^4)) - (k/360)(1 + 1/(6 k^2 phi^6)); -k/360 = -1/120 at k=3')


N_rad_pair = Node(
    'alpha_four_term_radian_pairing', 'DERIVED',
    'using 2 pi = phi^2 g (where g = 2 pi / phi^2 = 2.399963... rad is the golden angle in radians), converting the explicit '
    'k-factor four-term formula alpha^{-1}(k) = 360/phi^2 - k/(2 pi) + [1/(3 k phi^6)](1 - 1/(4 pi)) to radians splits it '
    'identically into two conjugate pairs with zero factors of pi in the even terms: '
    '(pi/180) alpha^{-1}(k) = g (1 + 1/(1080 k phi^4)) - (k/360)(1 + 1/(6 k^2 phi^6)). '
    'At k = 3 the leading even term is -k/360 = -1/|2I| = -1/120, and (pi/180) Delta_1 = g (2 phi^10/225 - 1)',
    [L15.N_alpha, N_cascade], check=chk_radian_pairing)
N_rad_pair.tex = r'''With $2\pi=\varphi^2 g$ ($g=2\pi/\varphi^2$ rad):
\[\frac{\pi}{180}\alpha^{-1}(k)=g\!\left(1+\frac{1}{1080\,k\varphi^4}\right)-\frac{k}{360}\!\left(1+\frac{1}{6\,k^2\varphi^6}\right),\]
splitting $\alpha^{-1}(k)$ into odd ($g$-proportional) and even (rational, $\pi$-free) pairs; at $k=3$, $-k/360=-1/|2I|=-1/120$.'''

# ------------------------------------------------------------------ 3. Casimir uniqueness selects k = 3
def chk_casimir_k3():
    k = sp.symbols('k', positive=True)
    h_half = sp.Rational(3, 4) / (k + 2)
    c_over_24 = (3 * k / (k + 2)) / 24
    T_half = sp.simplify(h_half - c_over_24)
    ok_T = sp.simplify(T_half - (6 - k) / (8 * (k + 2))) == 0
    sols = sp.solve(sp.Eq(T_half, c_over_24), k)
    ok_sol = sols == [3]
    T3 = T_half.subs(k, 3)
    ok_vals = (T3 == sp.Rational(3, 40) and h_half.subs(k, 3) == sp.Rational(3, 20)
               and sp.simplify(-T3 / 10 - sp.Rational(-3, 400)) == 0)
    return (ok_T and ok_sol and ok_vals,
            'T_{1/2}^{(k)} = h_{1/2}^{(k)} - c_k/24 = (6-k)/[8(k+2)] = c_k/24 <=> k = 3 uniquely (T_{1/2} = 3/40, -T_{1/2}/10 = -3/400)')


N_casimir = Node(
    'casimir_uniqueness_selects_k3', 'DERIVED',
    'in SU(2)_k WZW (Knizhnik-Zamolodchikov 1984), h_{1/2}^{(k)} = 3/[4(k+2)] and c_k/24 = k/[8(k+2)], giving '
    'T_{1/2}^{(k)} = h_{1/2}^{(k)} - c_k/24 = (6 - k)/[8(k+2)]. The Casimir balance T_{1/2}^{(k)} = c_k/24 holds if and only '
    'if k = 3 uniquely, at which h_{1/2} = 3/20 = c/12, T_{1/2} = c/24 = 3/40, and the spoke shift is -T_{1/2}/Q_group = -3/400',
    [L8.N_wzw, L8.N_k3, L15.N_Tg], check=chk_casimir_k3,
    source='V. G. Knizhnik & A. B. Zamolodchikov, Nucl. Phys. B 247, 83 (1984)')
N_casimir.tex = r'''For $\mathrm{SU}(2)_k$: $T_{1/2}^{(k)}=h_{1/2}^{(k)}-c_k/24=\frac{6-k}{8(k+2)}$, so $T_{1/2}^{(k)}=c_k/24\iff k=3$ uniquely ($T_{1/2}=3/40$, $-T_{1/2}/Q_{\mathrm{group}}=-3/400$).'''

# ------------------------------------------------------------------ 4. Generation T-matrix ordering & exact Lucas identity
def chk_gen_and_lucas():
    T = [sp.Rational(6 - kg, 8 * (kg + 2)) for kg in (1, 2, 3)]
    ok_T = (T == [sp.Rational(5, 24), sp.Rational(1, 8), sp.Rational(3, 40)]
            and T[0] > T[1] > T[2]
            and T[0] / T[1] == sp.Rational(5, 3) and T[1] / T[2] == sp.Rational(5, 3))
    # Yukawa ordering y_g = exp(-20 pi T_g): larger T_g => smaller y_g
    exps = [20 * t for t in T]
    ok_y = (exps == [sp.Rational(25, 6), sp.Rational(5, 2), sp.Rational(3, 2)]
            and exps[0] > exps[1] > exps[2])
    # Exact Lucas identity vs Binet Fibonacci identity at n = 20
    L20 = sp.simplify(PHI ** 20 + PHI ** (-20))
    F20_sqrt5 = sp.simplify(PHI ** 20 - PHI ** (-20))
    ok_lucas = (L20 == 15127 and sp.simplify(F20_sqrt5 - sp.sqrt(5) * sp.fibonacci(20)) == 0
                and sp.simplify(PHI ** 20 - F20_sqrt5 - PHI ** (-20)) == 0)
    return (ok_T and ok_y and ok_lucas,
            'T = (5/24, 1/8, 3/40) (ratio 5/3) => y_1 = e^{-25pi/6} < y_2 < y_3 (electron lightest); phi^20 + phi^-20 = L_20 = 15127, sqrt(5) F_20 = phi^20 - phi^-20')


N_gen_lucas = Node(
    'generation_T_matrix_ordering_and_lucas_identity', 'DERIVED',
    'for generation levels k_g = 1, 2, 3, the T-matrix phases T_g = (6 - k_g)/[8(k_g+2)] take values T_1 = 5/24 > T_2 = 1/8 > '
    'T_3 = 3/40 (exact geometric ratio (k+2)/k = 5/3). Consequently y_g = exp(-20 pi T_g) gives y_1 = exp(-25 pi/6) < y_2 < y_3, '
    'so generation g = 1 (the electron) has the smallest Yukawa and is the lightest charged lepton. For the 20-step ladder '
    'factor phi^20, the exact integer identity is the Lucas number phi^20 + phi^{-20} = L_20 = 15127, whereas '
    'sqrt(5) F_20 = phi^20 - phi^{-20} (differing from phi^20 by phi^{-20} = 6.61e-5)',
    [L15.N_Tg, L6.N_golden], check=chk_gen_and_lucas)
N_gen_lucas.tex = r'''$T_1=\frac{5}{24}>T_2=\frac{1}{8}>T_3=\frac{3}{40}$ (ratio $5/3$) gives $y_1=e^{-25\pi/6}<y_2<y_3$ (electron lightest). Exact integer identity: $\varphi^{20}+\varphi^{-20}=L_{20}=15127$, while $\sqrt{5}F_{20}=\varphi^{20}-\varphi^{-20}$.'''

# ------------------------------------------------------------------ 5. CMB hub/spoke mass ratios
def chk_cmb_spoke():
    exp_me = 4 * sp.pi - sp.Rational(3, 400)
    exp_y1 = sp.Rational(25, 6) * sp.pi
    exp_vew = sp.simplify(exp_me + exp_y1)
    ok_exp = sp.simplify(exp_vew - (sp.Rational(49, 6) * sp.pi - sp.Rational(3, 400))) == 0
    # Numerical checks against CODATA / PDG (T_CMB = 2.7255 K, m_e = 0.51099895 MeV, v_EW = 246.21965 GeV)
    kB = 8.617333262e-5                                               # eV / K
    T_eV = 2.7255 * kB
    Lcond_eV = T_eV * (np.pi ** 2 / 150.0) ** 0.25
    phi_f = float(PHI)
    me_pred_eV = Lcond_eV * (phi_f ** 20) * np.exp(float(exp_me))
    vew_pred_GeV = Lcond_eV * (phi_f ** 20) * np.exp(float(exp_vew)) * 1e-9
    me_meas_eV = 0.51099895e6
    vew_meas_GeV = 246.21965
    me_err = (me_pred_eV / me_meas_eV - 1.0) * 100.0
    vew_err = (vew_pred_GeV / vew_meas_GeV - 1.0) * 100.0
    ok_num = abs(me_err - 0.22) < 0.03 and abs(vew_err - 0.68) < 0.03
    return (ok_exp and ok_num,
            f'4pi + 25pi/6 - 3/400 = 49pi/6 - 3/400; m_e/T_CMB = {me_pred_eV/T_eV:.4e} ({me_err:+.2f}% vs meas), '
            f'v_EW = {vew_pred_GeV:.2f} GeV ({vew_err:+.2f}% vs 246.22 GeV)')


N_cmb_spoke = Node(
    'cmb_hub_spoke_mass_ratios', 'DERIVED',
    'combining Lambda_cond = T_CMB (pi^2/150)^{1/4} (layer 16) with the T-matrix-corrected spoke exponent 4 pi - 3/400 and '
    'y_1 = exp(-25 pi/6) gives the exact exponent sum 4 pi + 25 pi/6 - 3/400 = 49 pi/6 - 3/400, yielding dimensionless '
    'single-input ratios m_e / T_CMB = (pi^2/150)^{1/4} phi^20 exp(4 pi - 3/400) = 2.181e9 (+0.22% vs measured) and '
    'v_EW / Lambda_cond = phi^20 exp(49 pi/6 - 3/400) = 2.084e15 (v_EW = 247.90 GeV, +0.68% vs 246.22 GeV) directly from T_CMB',
    [L16.N_tcmb, N_casimir, N_gen_lucas], check=chk_cmb_spoke)
N_cmb_spoke.tex = r'''From $\Lambda_{\mathrm{cond}}=T_{\mathrm{CMB}}(\pi^2/150)^{1/4}$: $m_e/T_{\mathrm{CMB}}=(\pi^2/150)^{1/4}\varphi^{20}e^{4\pi-3/400}$ ($+0.22\%$) and $v_{\mathrm{EW}}/\Lambda_{\mathrm{cond}}=\varphi^{20}e^{49\pi/6-3/400}$ ($+0.68\%$, using $4\pi+25\pi/6=49\pi/6$).'''

# ------------------------------------------------------------------ 6. Spectral closure & Baker transcendence of tower levels
def chk_golden_tower_baker():
    # (1) Two-way spectral-closure uniqueness: W(zeta, p) = 1/(1 - zeta^{-p}) = zeta on zeta > 1, p > 0
    z, p = sp.symbols('z p', positive=True)
    # p = 2 => z^2/(z^2 - 1) = z => z^2 - z - 1 = 0 => unique z > 1 is phi
    sol_z = [s for s in sp.solve(sp.Eq(z ** 2 / (z ** 2 - 1), z), z) if s > 1]
    ok_z = len(sol_z) == 1 and sp.simplify(sol_z[0] - PHI) == 0
    # z = phi => 1/(1 - phi^{-p}) = phi => phi^{-p} = 1 - 1/phi = phi^{-2} => p = 2 uniquely
    ok_p = sp.simplify(1 - 1 / PHI - PHI ** (-2)) == 0 and sp.simplify(1 / (1 - PHI ** (-2)) - PHI) == 0
    # (2) Exact rational coefficients r_g = 49/12 - Q_group * T_g and upward tower levels
    Ts = [sp.Rational(5, 24), sp.Rational(1, 8), sp.Rational(3, 40)]
    rs = [sp.Rational(49, 12) - 10 * t for t in Ts]
    r_ew = sp.Rational(49, 12)
    ok_rs = rs == [sp.Integer(2), sp.Rational(17, 6), sp.Rational(10, 3)]
    # All four r values are nonzero rationals => (-c)*1 + (-i*r)*(i*pi) + (-s)*ln(phi) = 0 contradicts Baker's Theorem (1975 Thm 2.1)
    # since alpha_1 = -1 (log = i*pi) and alpha_2 = phi (log = ln(phi)) have Q-linearly independent logarithms (pure imag vs real)
    ok_baker_hyp = all(r != 0 for r in rs + [r_ew]) and sp.simplify(PHI ** 2 - PHI - 1) == 0
    ln_phi = float(sp.log(PHI))
    ns = [10.0 + (float(r) * np.pi - 3.0 / 800.0) / ln_phi for r in rs]
    n_ew = 10.0 + (float(r_ew) * np.pi - 3.0 / 800.0) / ln_phi
    ok_order = (0.0 < ns[0] < ns[1] < ns[2] < n_ew
                and abs(ns[0] - 23.0492) < 1e-3 and abs(ns[1] - 28.4896) < 1e-3
                and abs(ns[2] - 31.7539) < 1e-3 and abs(n_ew - 36.6503) < 1e-3)
    # (3) Exact 3-step tower gap between Lambda_UV = M_Pl / phi^6 and M_Pl: (phi^2)^3 = phi^6
    ok_gap_exact = sp.simplify((PHI ** 2) ** 3 - PHI ** 6) == 0
    kB = 8.617333262e-5
    Lcond_GeV = 2.7255 * kB * (np.pi ** 2 / 150.0) ** 0.25 * 1e-9
    MPl_GeV = 1.22089e19
    n_mpl = np.log(MPl_GeV / Lcond_GeV) / (2.0 * ln_phi)
    n_uv = np.log((MPl_GeV / float(PHI ** 6)) / Lcond_GeV) / (2.0 * ln_phi)
    ok_uv = (ok_gap_exact and abs((n_mpl - n_uv) - 3.0) < 1e-12
             and abs(n_uv - 73.5866) < 1e-3 and abs(n_mpl - 76.5866) < 1e-3)
    return (ok_z and ok_p and ok_rs and ok_baker_hyp and ok_order and ok_uv,
            f'W(z,p)=z <=> (z=phi <=> p=2); r=(2,17/6,10/3,49/12) => n=(23.049,28.490,31.754,36.650) transcendental by Baker; '
            f'n_UV={n_uv:.3f}, n(M_Pl)={n_mpl:.3f} (gap=3 exact)')


N_tower_baker = Node(
    'golden_tower_spectral_closure_and_baker_transcendence', 'DERIVED',
    'for a geometric tower m_n = m_0 zeta^{-p n} (zeta > 1, p > 0), the spectral-closure condition sum_{n=0}^infty zeta^{-p n} = '
    '1/(1 - zeta^{-p}) = zeta establishes the exact two-way equivalence p = 2 <=> zeta = phi (with sum_{n=0}^infty phi^{-2n} = phi). '
    'On the upward tower M_n = Lambda_cond phi^{2n}, the spoke ratio and lepton Yukawa exponents y_g = exp(-2 pi Q_group T_g) '
    '(Q_group = 10) place the charged leptons and electroweak scale in monotonic order at n(r, 3/800) = 10 + (r pi - 3/800)/ln(phi) '
    'with nonzero rationals r_e = 2 (n_e = 23.049), r_mu = 17/6 (n_mu = 28.490), r_tau = 10/3 (n_tau = 31.754), and r_EW = 49/12 '
    '(n_EW = 36.650). Because alpha_1 = -1 (log = i pi) and alpha_2 = phi (log = ln phi) are nonzero algebraic numbers with '
    'Q-linearly independent logarithms, Baker theorem (1966, 1967; 1975 Thm. 2.1) implies {1, i pi, ln phi} are linearly independent '
    'over Q-bar, proving n_e, n_mu, n_tau, n_EW are all transcendental (hence irrational and non-integer) inclusive of the -3/800 '
    'shift. At the UV end, Lambda_UV = M_Pl / phi^6 separates n_UV = 73.587 and n(M_Pl) = 76.587 by an exact 3-step gap',
    [L6.N_golden, L8.N_lam_post, N_gen_lucas, N_cmb_spoke], check=chk_golden_tower_baker,
    source='A. Baker, Transcendental Number Theory, Cambridge Univ. Press (1975), Theorem 2.1 (Mathematika 13, 204 (1966); 14, 102 (1967))')
N_tower_baker.tex = r'''Spectral closure $\sum_{n=0}^{\infty}\zeta^{-pn}=\zeta$ ($\zeta>1,p>0$) holds $\iff (\zeta=\varphi \Leftrightarrow p=2)$. On $M_n=\Lambda_{\mathrm{cond}}\varphi^{2n}$, $n(r,\frac{3}{800})=10+(r\pi-\frac{3}{800})/\ln\varphi$ with $r\in\{2,\frac{17}{6},\frac{10}{3},\frac{49}{12}\}$ gives $n_e=23.049<n_\mu=28.490<n_\tau=31.754<n_{\mathrm{EW}}=36.650$, all transcendental by Baker's theorem applied to $\{1,i\pi,\ln\varphi\}$; $\Lambda_{\mathrm{UV}}=M_{\mathrm{Pl}}/\varphi^6$ gives $n(M_{\mathrm{Pl}})-n_{\mathrm{UV}}=3$ exact ($73.587\to 76.587$).'''

HEADER = """LEDGER -- root (Faddeev & Niemi) + layers 1-18. Generated by proof/layer18.py.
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
             ('LAYER 17: Papers II & III variational bounds, two-of-three LSC algebra, thin-torus virial, and Witten embedding', reg[L17.N_L16_END:N_L17_END]),
             ('LAYER 18: Papers III & IV alpha cascade, radian pairing, Casimir uniqueness, generation T-matrix, and CMB ratios', reg[N_L17_END:])]
    out = HEADER + ''.join(f'\n=== {t_} ===\n\n' + '\n\n'.join(n.line() for n in ns) + '\n' for t_, ns in parts)
    print(out)
    with open(os.path.join(os.path.dirname(os.path.abspath(__file__)), 'ledger.txt'), 'w') as fh:
        fh.write(out)
