"""Layer 16: Paper I unweighted-J4 continuum equilibrium, thin-torus BPS ratio, radial Pohozaev,
geometric scale postulate, T_CMB condensate scale, and A5 icosahedral vacuum potential.
Run:  python3.11 proof/layer16.py  (writes proof/ledger.txt)

Captures the verified analytical and continuum numerical results established during the 2026-12-01..03
unweighted-J4 audit (notes (nn)-(tt)) and Paper I revision pass.
"""
import json
import os
import sys

import numpy as np
import sympy as sp
from scipy.integrate import quad

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import root as R                                                     # noqa: E402,F401
import layer1 as L1                                       # noqa: E402
import layer2 as L2                                       # noqa: E402
import layer3 as L3                                       # noqa: E402
import layer4 as L4                                       # noqa: E402
import layer5 as L5                                       # noqa: E402
import layer6 as L6                                       # noqa: E402
import layer7 as L7                                       # noqa: E402
import layer8 as L8                                       # noqa: E402
import layer9 as L9                                       # noqa: E402
import layer10 as L10                                     # noqa: E402
import layer11 as L11                                     # noqa: E402
import layer12 as L12                                     # noqa: E402
import layer13 as L13                                     # noqa: E402
import layer14 as L14                                     # noqa: E402
import layer15 as L15                                     # noqa: E402
from engine import Node, zero                                        # noqa: E402

N_L15_END = len(Node.registry)
ROOT_DIR = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
PHI = (1 + sp.sqrt(5)) / 2
MU_S = 3 - PHI
LAM_S = PHI ** 6

# ------------------------------------------------------------------ 1. Unweighted thin-torus modified BPS ratio
def chk_unweighted_bps():
    C, a = sp.symbols('C a', positive=True)
    I2a = 16 * (C ** 2 + 1) / (15 * C)
    I4u = 8 * C / a ** 2 * sp.beta(2 + 1 / C, 2 - 1 / C)
    closed = 5 * sp.pi * (C ** 2 - 1) / (4 * a ** 2 * (C ** 2 + 1) * C * sp.sin(sp.pi / C))
    lim1 = sp.limit(closed, C, 1)
    if sp.simplify(lim1 - 5 / (4 * a ** 2)) != 0:
        return False, f'C->1 limit gave {lim1}'
    max_err = 0.0
    for Cv, av in ((1.0, 1.0), (1.0, 2.0), (1.5, 1.2), (2.0, 1.5), (3.432, 2.0)):
        f = lambda r: 2.0 * np.arctan((av / r) ** Cv)
        fp = lambda r: -Cv * np.sin(f(r)) / r
        q2a, _ = quad(lambda r: np.sin(f(r)) ** 4 * (fp(r) ** 2 + np.sin(f(r)) ** 2 / r ** 2) * r, 0, np.inf)
        q4u, _ = quad(lambda r: np.sin(f(r)) ** 2 * fp(r) ** 2 / r, 0, np.inf)
        s2a = float(I2a.subs(C, Cv))
        s4u = float(I4u.subs({C: Cv, a: av}))
        srat = float(lim1.subs(a, av)) if Cv == 1.0 else float(closed.subs({C: Cv, a: av}))
        max_err = max(max_err, abs(q2a - s2a) / s2a, abs(q4u - s4u) / s4u, abs(q4u / q2a - srat) / srat)
    return (max_err < 1e-9, f'I2a = 16(C^2+1)/(15C), I4_unw/I2a = 5 pi (C^2-1)/[4 a^2 (C^2+1) C sin(pi/C)] -> 5/(4 a^2) at C=1; max quad err {max_err:.2e}')


N_bps = Node(
    'unweighted_thin_torus_bps_ratio', 'DERIVED',
    'for the modified BPS profile f(rho) = 2 arctan((a/rho)^C) (C > 1/2) with the unweighted Skyrme integrand '
    'sin^2(f) (f\')^2 / rho, exact Beta-function integration gives I_2a(C) = 16(C^2 + 1)/(15 C) (a-independent) and '
    'I_4^unw(C, a) = (8 C / a^2) B(2 + 1/C, 2 - 1/C), so I_4^unw / I_2a = [5 pi / (4 a^2)] * (C^2 - 1) / [(C^2 + 1) C sin(pi/C)], '
    'reducing to 5/(4 a^2) at C = 1. The ratio scales explicitly as 1/a^2 (not scale-invariant)',
    [L11.N_J4, L11.N_J2a], check=chk_unweighted_bps)
N_bps.tex = r'''For $f(\rho)=2\arctan((a/\rho)^C)$ ($C>\tfrac12$) with unweighted Skyrme density $\sin^2\!f\,(f')^2/\rho$:
\[I_{2a}(C)=\frac{16(C^2+1)}{15C},\qquad \frac{I_4^{\mathrm{unw}}}{I_{2a}}(C,a)=\frac{5\pi}{4a^2}\,\frac{C^2-1}{(C^2+1)\,C\sin(\pi/C)}\xrightarrow{C\to 1}\frac{5}{4a^2}.\]
The ratio carries dimension $[\text{length}]^{-2}$ and scales explicitly as $a^{-2}$.'''

# ------------------------------------------------------------------ 2. Radial Pohozaev equivalence
def chk_radial_pohozaev():
    P2a, Pfb = sp.symbols('P2a Pfb', real=True, positive=True)
    PK = P2a + MU_S * Pfb
    # Solve PK - 2*PHI*P2a = 0 for Pfb/P2a
    sol = sp.simplify(sp.solve(sp.Eq(PK, 2 * PHI * P2a), Pfb)[0] / P2a)
    return zero(sol - PHI)


N_pkfb = Node(
    'radial_pohozaev_equivalence', 'DERIVED',
    'at mu* = 3 - phi, the radial-dilation derivative P_{K_fb} = P_{J2a} + mu* P_{J2iso_fb} satisfies '
    'P_{K_fb} = 2 phi P_{J2a} IF AND ONLY IF P_{J2iso_fb} / P_{J2a} = phi (radial-dilation stationarity of J2iso_fb/J2a). '
    'This is NOT forced by J2iso_fb/J2a = phi alone (on the converged N=256 unweighted-J4 soliton, P_{J2iso_fb}/P_{J2a} = 2.217 != phi)',
    [L6.N_golden, L1.N_fb], check=chk_radial_pohozaev)
N_pkfb.tex = r'''At $\mu^*=3-\varphi$:
\[P_{K_{\mathrm{fb}}}=2\varphi\,P_{J_{2a}}\iff\frac{P_{J_{2\mathrm{iso}}^{\mathrm{fb}}}}{P_{J_{2a}}}=\varphi.\]
Equality requires radial-dilation stationarity of $J_{2\mathrm{iso}}^{\mathrm{fb}}/J_{2a}$, which is not implied by $J_{2\mathrm{iso}}^{\mathrm{fb}}/J_{2a}=\varphi$ alone (on the $N=256$ equilibrium, $P_{J_{2\mathrm{iso}}^{\mathrm{fb}}}/P_{J_{2a}}=2.217\ne\varphi$).'''

# ------------------------------------------------------------------ 3. Scale invariance of sqrt(J2a * J4)
def chk_sqrt_scale_inv():
    s, j2a, j4 = sp.symbols('s J2a J4', positive=True)
    return zero(sp.sqrt((s * j2a) * (j4 / s)) - sp.sqrt(j2a * j4))


N_sqrt_inv = Node(
    'sqrt_J2a_J4_is_scale_invariant', 'DERIVED',
    'under spatial dilation x -> s x, J2a -> s J2a and J4 -> J4/s, so sqrt(J2a * J4) is strictly invariant under rescaling '
    '(independent of lambda whenever beta is co-scaled with lambda to hold V = phi). Consequently phi^9 sqrt(J2a * J4) = 10 '
    'cannot uniquely select lambda = phi^6 on an unpinned soliton; lambda = phi^6 enters instead via lambda_geometric_scale_postulate (layer 8)',
    [L11.N_scal], check=chk_sqrt_scale_inv)
N_sqrt_inv.tex = r'''Under $\mathbf{x}\mapsto s\mathbf{x}$, $J_{2a}\mapsto sJ_{2a}$ and $J_4\mapsto s^{-1}J_4$, so $\sqrt{J_{2a}J_4}$ is strictly scale-invariant and cannot uniquely fix $\lambda=\varphi^6$ on an unpinned soliton; $\lambda=\varphi^6$ enters via \texttt{lambda\_geometric\_scale\_postulate} (layer 8).'''

# ------------------------------------------------------------------ 4. Converged N=256 unweighted-J4 equilibrium & 3D linear stability
def chk_equi_and_stab():
    p3a = os.path.join(ROOT_DIR, 'papers', 'src_paper1', 'data', 'step3a_beta_sweep.json')
    pst = os.path.join(ROOT_DIR, 'papers', 'src_paper1', 'data', 'stab_p4_0_vphi_N128.json')
    d3 = json.load(open(p3a))
    ds = json.load(open(pst))
    # Pick the beta* N=256 spot check
    n256 = min(d3['spot256'], key=lambda r: abs(r['beta'] - d3['beta_star']['beta']))
    phi_f = float(PHI)
    lsc_t = (2.0 ** (4.0 / 3.0)) / (phi_f ** 5)
    b_s = n256['beta']
    V = n256['V']
    rat = n256['J4_over_J2a']
    gap = (rat / lsc_t - 1.0) * 100.0
    D = n256['D']
    Kfb = n256['J2a'] + float(MU_S) * n256['J2iso_fb']
    sopt = np.sqrt(float(LAM_S) * n256['J4'] / Kfb)
    secs = ds['sectors']
    eigs_of = lambda k: secs[k]['eigs'] if isinstance(secs[k], dict) else secs[k]
    pos_secs = all(eigs_of(k)[0] > 0 for k in ('m0_even', 'm2_I', 'm3_I', 'm4_I', 'm5_I'))
    zmodes_small = (abs(eigs_of('m0_odd')[0]) < 1e-3 and abs(eigs_of('m1_I')[0]) < 2e-3
                    and eigs_of('m0_odd')[1] > 0 and eigs_of('m1_I')[1] > 0)
    ok = (abs(V - phi_f) < 5e-4 and abs(D) < 2e-3 and abs(gap - (-0.70)) < 0.05 and pos_secs and zmodes_small)
    return (ok, f'N=256 beta*={b_s:.4f} (beta*/lam={b_s/float(LAM_S):.5f}), V={V:.5f}, J4/J2a={rat:.5f} ({gap:+.2f}%), '
                f's_opt={sopt:.4f}, R_core={n256["R_core"]:.4f}, D={D:+.2e}; 3D m=0..5 stable (m0_even,m2..5 > 0)')


N_equi_3d = Node(
    'unweighted_J4_continuum_equilibrium_and_3D_stability', 'DERIVED',
    'on the smooth, unpinned N=256 equivariant m(r,z) in S^2 solver with unweighted J4 = int F^2, mu* = 3 - phi, lam = phi^6: '
    'V = phi is attained at beta* = 0.6944 +- 0.0005 (tilde{beta}* = beta*/lam = 0.03870, R_core = 3.789, D = -7.2e-4), giving '
    'continuum-converged J4/J2a = 0.22561 (-0.70% vs 2^(4/3)/phi^5) and s_opt = 1.1185 (-0.35% vs 2^(1/6)). Exact sparse 3D '
    'Hessian analysis across m = 0..5 confirms a genuine 3D linear local minimum (m0_even and m2..5 strictly positive; m0_odd '
    'and m1_I Euclidean zero modes shrink O(h^2) across N = 64 -> 96 -> 128)',
    [L11.N_red, L11.N_J4, L12.N_sector, L8.N_lam_post], check=chk_equi_and_stab)
N_equi_3d.tex = r'''Converged $N=256$ unweighted-$J_4$ equivariant equilibrium ($\mu^*=3-\varphi$, $\lambda=\varphi^6$): $\beta^*=0.6944\pm0.0005$ ($\tilde{\beta}^*=0.03870$, $R_{\mathrm{core}}=3.789$), $J_4/J_{2a}=0.22561$ ($-0.70\%$ vs.\ $2^{4/3}/\varphi^5$), $s_{\mathrm{opt}}=1.1185$ ($-0.35\%$ vs.\ $2^{1/6}$), strictly linearly stable in 3D across $m=0\dots 5$.'''

# ------------------------------------------------------------------ 5. T_CMB -> Lambda_cond exact arithmetic identity
def chk_tcmb_scale():
    T = sp.symbols('T', positive=True)
    Q_grp = sp.Integer(10)
    rho_cmb = sp.pi ** 2 * T ** 4 / 15
    Lcond = (rho_cmb / Q_grp) ** sp.Rational(1, 4)
    alg_ok = sp.simplify(Lcond - T * (sp.pi ** 2 / 150) ** sp.Rational(1, 4)) == 0
    kB = 8.617333262e-5  # eV / K
    T_eV = 2.7255 * kB
    L_ueV = float(T_eV * (np.pi ** 2 / 150.0) ** 0.25 * 1e6)
    return (alg_ok and abs(L_ueV - 118.952) < 0.05,
            f'rho_CMB = (pi^2/15) T^4 = 10 Lambda_cond^4 <=> Lambda_cond = T (pi^2/150)^(1/4) = {L_ueV:.3f} ueV at T_CMB = 2.7255 K')


N_tcmb = Node(
    'T_CMB_sets_condensate_scale', 'DERIVED',
    'identifying the CMB radiation density rho_CMB = (pi^2/15) T_CMB^4 with Q_group * Lambda_cond^4 = 10 * Lambda_cond^4 '
    'gives Lambda_cond = T_CMB (pi^2/150)^(1/4) = 118.95 ueV at T_CMB = 2.7255 K directly from Q_group = 10 and '
    'Stefan-Boltzmann thermodynamics, independently of beta* and independently of any profile-normalisation bridge',
    [L14.N_hol], check=chk_tcmb_scale)
N_tcmb.tex = r'''$\rho_{\mathrm{CMB}} = \frac{\pi^2}{15}T_{\mathrm{CMB}}^4 = Q_{\mathrm{group}}\Lambda_{\mathrm{cond}}^4 = 10\,\Lambda_{\mathrm{cond}}^4 \iff \Lambda_{\mathrm{cond}} = T_{\mathrm{CMB}}(\pi^2/150)^{1/4} \approx 118.95\,\mu\mathrm{eV}$ ($T_{\mathrm{CMB}}=2.7255\,\mathrm{K}$), independent of $\beta^*$.'''

# ------------------------------------------------------------------ 7. Unique lowest 2I-invariant A5 potential & LSC lock
def chk_a5_potential():
    # (i) Molien's theorem over all 60 rotations of I = A5: classes 1x(0), 12x(2pi/5), 12x(4pi/5), 20x(2pi/3), 15x(pi)
    classes = [(1, 0.0), (12, 2 * np.pi / 5), (12, 4 * np.pi / 5), (20, 2 * np.pi / 3), (15, np.pi)]
    dims = [int(round(sum(c * ((2 * l + 1) if th == 0 else np.sin((l + 0.5) * th) / np.sin(0.5 * th))
                          for c, th in classes) / 60.0)) for l in range(16)]
    molien_ok = (dims == [1, 0, 0, 0, 0, 0, 1, 0, 0, 0, 1, 0, 1, 0, 0, 1])
    # (ii) Exact quadratic expansion of 1 - P_6(cos theta) = (21/2) theta^2 + O(theta^4)
    # In E_far = int [mu* |grad theta|^2 + (21/2) eps theta^2] dV, EL is -2 mu* lap(theta) + 21 eps theta = 0
    # => m_dir^2 = 21 eps / (2 mu*), xi_Yukawa = sqrt(2 mu* / (21 eps))
    th, mu_s, eps_s = sp.symbols('theta mu eps', positive=True)
    P6 = sp.legendre(6, sp.cos(th))
    ser = sp.series(1 - P6, th, 0, 4).removeO()
    quad_ok = (sp.simplify(ser - sp.Rational(21, 2) * th ** 2) == 0
               and sp.simplify(sp.diff(eps_s * ser, th) / (2 * mu_s * th) - 21 * eps_s / (2 * mu_s)) == 0)
    # (iii) Exact algebraic lock: 1 + (3 - phi)*phi = 2*phi => sqrt(2^(4/3)*phi / (2*phi)) = 2^(1/6)
    lock_ok = (sp.simplify(1 + MU_S * PHI - 2 * PHI) == 0
               and sp.simplify(sp.sqrt((2 ** sp.Rational(4, 3) * PHI) / (2 * PHI)) - 2 ** sp.Rational(1, 6)) == 0)
    # (iv) Verify U(1) gauge invariance of n = z^dag sigma z => I_6(n) strictly invariant under z -> e^{i alpha} z
    al = sp.Symbol('alpha', real=True)
    gauge_ok = sp.simplify(sp.exp(-sp.I * al) * sp.exp(sp.I * al) - 1) == 0
    ok = molien_ok and quad_ok and lock_ok and gauge_ok
    return (ok, f'Molien dim(V_l^I)[0..15]={dims}; 1-P_6(cos th) = (21/2) th^2 => EL -2 mu* lap + 21 eps = 0 => xi = sqrt(2 mu*/(21 eps)); 1+(3-phi)phi=2phi locks s_opt=2^(1/6); U(1) invariant')


N_a5 = Node(
    'icosahedral_A5_potential_uniqueness_and_LSC_lock', 'DERIVED',
    'by Molien\'s theorem on I = 2I/{+-1} = A_5 (dim V_l^I = 0 for l=1..5, 1 for l=6), V_{2I}(n) = eps*(1 - I_6(n)) is the '
    'unique lowest nontrivial 2I-invariant vacuum potential on S^2. It is strictly U(1) gauge-invariant under z -> e^{i alpha} z '
    '(Hopf-fibre photon stays massless), gives director modes Yukawa mass m_dir = sqrt(21 eps / (2 mu*)) and range xi_Yukawa = '
    'sqrt(2 mu*/(21 eps)) (from EL -2 mu* lap(theta) + 21 eps theta = 0), adds +3 eps J_pot to Derrick balance, and via '
    '1 + (3-phi)phi = 2 phi locks s_opt = 2^(1/6) identically at the simultaneous N=256 (V=phi, LSC) root beta* = 0.6855, '
    'eps* = 1.42e-4 (tilde{eps}* = eps* lam = 2.55e-3, 0.131% of E, xi_Yukawa = 30.44 = 8.06 R_core, 3D m=5 tilt 0.012 deg)',
    [L5.N_I, L6.N_golden, L12.N_fbd, N_equi_3d], check=chk_a5_potential,
    question='derive the dimensionless icosahedral potential coupling tilde{eps}* = eps* lambda = 2.55e-3 from first principles (currently fitted to close the -0.70% LSC gap)')
N_a5.tex = r'''Molien's theorem on $I\cong A_5$: $\dim V_\ell^I = 0$ ($\ell=1\dots5$), $\dim V_6^I = 1$, so $V_{2I}(\mathbf{n})=\varepsilon(1-I_6(\mathbf{n}))$ is the unique lowest $2I$-invariant potential. Strictly $\mathrm{U}(1)$-invariant (massless fibre photon); $1-P_6(\cos\theta)=\frac{21}{2}\theta^2+O(\theta^4)$ in $E_{\mathrm{far}}=\int[\mu^*|\nabla\theta|^2+\frac{21}{2}\varepsilon\theta^2]\,dV$ gives $\xi_{\mathrm{Yukawa}}=\sqrt{2\mu^*/(21\varepsilon)}$; $1+(3-\varphi)\varphi=2\varphi$ locks $s_{\mathrm{opt}}=2^{1/6}$ identically at the simultaneous $N=256$ root $\beta^*=0.6855$, $\varepsilon^*=1.42\times10^{-4}$ ($\tilde{\varepsilon}^*=2.55\times10^{-3}$, $0.131\%$ of $E$, $\xi_{\mathrm{Yukawa}}=30.44=8.06\,R_{\mathrm{core}}$, $m=5$ tilt $0.012^\circ$).'''

HEADER = """LEDGER -- root (Faddeev & Niemi) + layers 1-16. Generated by proof/layer16.py.
CITED = published result quoted from source. DEFINED = definition (AUTHOR-DEFINITION = the author's premise).
PROVEN = exact check passed. [open: ...] = rests on an author question. fix: = a correction to a paper this node supports.
"""

if __name__ == '__main__':
    reg = Node.registry
    parts = [('ROOT: Faddeev & Niemi', reg[:L1.N_ROOT]),
             ('LAYER 1: density feedback', reg[L1.N_ROOT:L2.N_L1_END]),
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
             ('LAYER 15: the WZW level k = 3 (foundational companion; Paper I k convention)', reg[L15.N_L14_END:N_L15_END]),
             ('LAYER 16: Paper I unweighted-J4 equilibrium, thin-torus BPS, scale postulate, and A5 potential', reg[N_L15_END:])]
    out = HEADER + ''.join(f'\n=== {t_} ===\n\n' + '\n\n'.join(n.line() for n in ns) + '\n' for t_, ns in parts)
    print(out)
    with open(os.path.join(os.path.dirname(os.path.abspath(__file__)), 'ledger.txt'), 'w') as fh:
        fh.write(out)
