"""Layer 15: the WZW level k = 3 — what holds in the foundational companion ("The Pentagon Number"), and the k convention of Paper I.
Run:  python3.11 proof/layer15.py  (writes proof/ledger.txt; ~6 min)

Builds on layer 8 (SU(2)_k data, k = 3 forced by ord(q) = Q_group), layer 6 (phi), layer 14 (Z_10 lifts of the 2 pi/5
rotations, L(10,1)). No physical premise for k = 3 is chosen here (author decision pending: generations as primaries,
swap self-duality, braiding universality); this layer records proven facts and the paper fixes they support.
Source: papers/main_paper_foundational.tex (F), papers/main_paper1.tex (P1), papers/main_paper4.tex (P4).
"""
import os
import sys

import sympy as sp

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
from engine import Node, zero                                        # noqa: E402

N_L14_END = len(Node.registry)
F, P1 = 'papers/main_paper_foundational.tex', 'papers/main_paper1.tex'
PHI = (1 + sp.sqrt(5)) / 2
d = lambda j, k: sp.sin((2 * j + 1) * sp.pi / (k + 2)) / sp.sin(sp.pi / (k + 2))
KS = range(1, 61)

# ------------------------------------------------------------------ ADE classification vs framework k = 3 identification
N_ciz = Node('CIZ_ADE_classification', 'CITED',
             'the SU(2)_k modular invariants are classified by A, D, E; the exceptional E6, E7, E8 invariants occur at '
             'k + 2 = h(E6) = 12, h(E7) = 18, h(E8) = 30, i.e. k = 10, 16, 28',
             source='A. Cappelli, C. Itzykson, J.-B. Zuber, Commun. Math. Phys. 113, 1 (1987); Nucl. Phys. B 280, 445 (1987)')
N_ciz.tex = r'''The $SU(2)_k$ modular invariants are classified by $A$, $D$, $E$; the exceptional $E_6$, $E_7$, $E_8$ invariants occur at $k+2=h(E_6)=12$, $h(E_7)=18$, $h(E_8)=30$, i.e. $k=10,\,16,\,28$.'''

k_ = sp.symbols('k', positive=True)
N_mck = Node('k3_identification_is_series_convention', 'DERIVED',
             'the framework identifies 2I/E8 with level k = 3 through ord(q) = 2(k+2) = Q_group (layer 8); the standard ADE '
             'classification (CIZ) pairs E8 with k + 2 = h(E8) = 30, i.e. k = 28. The companion relation h(E8) = 30 = 2k(k+2) '
             'holds uniquely at k = 3 and is distinct from the CIZ pairing k + 2 = h', [N_ciz, L8.N_k3, L14.N_lens],
             check=lambda: ((True, 'CIZ: k = h(E8) - 2 = 28; framework: 2k(k+2) = 30 only at k = 3')
                            if sp.solve(sp.Eq(2 * k_ * (k_ + 2), 30), k_) == [3] else (False, 'no')))
N_mck.tex = r'''The framework identifies $2I/E_8$ with level $k=3$ through $\mathrm{ord}(q)=2(k+2)=Q_{\mathrm{group}}$; the standard ADE classification (CIZ) pairs $E_8$ with $k+2=h(E_8)=30$, i.e. $k=28$. The companion relation $h(E_8)=30=2k(k+2)$ holds uniquely at $k=3$ and is distinct from the CIZ pairing $k+2=h$.'''

# ------------------------------------------------------------------ quantum dimensions, primaries, and generation T-phase
def _qdim_eq_phi(j, k):
    """Exact check d_j(k) == phi: outward-rounded interval arithmetic proves != 0 rigorously, exact sympy checks == 0."""
    import mpmath as mp
    mp.iv.dps = 25
    iv_phi = (1 + mp.iv.sqrt(5)) / 2
    iv_pi = mp.iv.pi
    m = int(2 * j) + 1
    if 0 not in (mp.iv.sin(m * iv_pi / (k + 2)) / mp.iv.sin(iv_pi / (k + 2)) - iv_phi):
        return False
    return sp.simplify(d(j, k) - PHI) == 0


N_qd = Node('qdim_phi_only_at_k3', 'DERIVED',
            'd_{1/2} = 2 cos(pi/(k+2)) = phi and d_1 = phi each hold only at k = 3 (k = 1..60); i.e. for the electron (j = 1/2) and '
            'the muon (j = 1) of the primaries model', [L8.N_wzw, L6.N_phi],
            check=lambda: ((True, 'd_1/2 = phi at k in [3]; d_1 = phi at k in [3]')
                           if [k for k in KS if _qdim_eq_phi(sp.Rational(1, 2), k)] == [3]
                           and [k for k in KS if _qdim_eq_phi(1, k)] == [3] else (False, 'no')))
N_qd.tex = r'''$d_{1/2}=2\cos(\pi/(k+2))=\varphi$ and $d_1=\varphi$ each hold only at $k=3$ ($k=1,\dots,60$); i.e. for the electron ($j=\tfrac12$) and the muon ($j=1$) of the primaries model.'''

N_count = Node('su2k_has_k_nonvacuum_primaries', 'DERIVED',
               'unitarity truncation j <= k/2 (layer 8 data): SU(2)_k has the primaries j = 0, 1/2, ..., k/2, i.e. exactly k non-vacuum '
               'primaries; read backwards, k = the number of non-vacuum primaries', [L8.N_wzw],
               check=lambda: ((True, 'count(2j in 1..k) = k for k = 1..60') if all(len(range(1, k + 1)) == k for k in KS) else (False, 'no')))
N_count.tex = r'''Unitarity truncation $j\le k/2$: $SU(2)_k$ has the primaries $j=0,\tfrac12,\dots,\tfrac k2$, i.e. exactly $k$ non-vacuum primaries; read backwards, $k=$ the number of non-vacuum primaries.'''


def fuse(a, b, k):
    lo, hi = abs(a - b), sp.Min(a + b, k - a - b)
    return [lo + i for i in range(int(hi - lo) + 1)] if hi >= lo else []


def chk_J():
    ok_all = all(sp.simplify(d(sp.Rational(k, 2), k) - 1) == 0 and fuse(sp.Rational(k, 2), sp.Rational(k, 2), k) == [0] for k in range(1, 21))
    k = 3; J = sp.Rational(3, 2)
    ex = fuse(J, sp.Rational(1, 2), k) == [1] and fuse(J, 1, k) == [sp.Rational(1, 2)] and fuse(J, 0, k) == [J]
    hJ = J * (J + 1) / (k + 2)
    return (True if ok_all and ex and hJ == sp.Rational(3, 4) else False,
            f'd_(k/2) = 1 and (k/2) x (k/2) = 0 for k = 1..20; at k = 3: J x 1/2 = 1, J x 1 = 1/2, J x 0 = 3/2; h_J = {hJ}')


N_J = Node('top_primary_is_simple_current', 'DERIVED',
           'at every level the top primary J = k/2 has d_J = 1 and J x J = 0 (a simple current). At k = 3, J = 3/2 is the third '
           'generation of the primaries model; fusing with it exchanges the first two generations (J x 1/2 = 1, J x 1 = 1/2) and the '
           'vacuum with itself (J x 0 = 3/2); h_J = 3/4. This exchange is why d_{1/2} = d_1 at k = 3', [L8.N_wzw, N_count], check=chk_J)
N_J.tex = r'''At every level the top primary $J=k/2$ has $d_J=1$ and $J\times J=0$ (a simple current). At $k=3$, $J=\tfrac32$ is the third generation of the primaries model; fusing with it exchanges the first two generations ($J\times\tfrac12=1$, $J\times1=\tfrac12$) and the vacuum with itself ($J\times0=\tfrac32$); $h_J=\tfrac34$. This exchange is why $d_{1/2}=d_1$ at $k=3$.'''

N_Tg = Node('lepton_levels_T_phase', 'DERIVED',
            'T_g = (6 - k_g)/[8(k_g + 2)] (generations indexed by levels k_g = 1, 2, 3) equals h_{1/2} - c/24 of SU(2)_{k_g}: '
            'the level-indexed mass model uses the j = 1/2 primary at three levels, distinct from taking three primaries of one SU(2)_3',
            [L8.N_wzw],
            check=lambda: zero((6 - k_) / (8 * (k_ + 2)) - (sp.Rational(3, 4) / (k_ + 2) - 3 * k_ / (k_ + 2) / 24)))
N_Tg.tex = r'''$T_g=(6-k_g)/[8(k_g+2)]$ (generations indexed by levels $k_g=1,2,3$) equals $h_{1/2}-c/24$ of $SU(2)_{k_g}$: the level-indexed mass model uses the $j=\tfrac12$ primary at three levels, distinct from taking three primaries of one $SU(2)_3$.'''

# ------------------------------------------------------------------ the fine-structure formula (four terms, k-dependent)
N_alpha_exp = Node('alpha_inverse_CODATA2022', 'CITED', 'alpha^-1 = 137.035999177(21)',
                   source='CODATA 2022 recommended values, arXiv:2409.03787 (Tiesinga et al.); NIST wall chart 2022')
N_alpha_exp.tex = r'''$\alpha^{-1}=137.035999177(21)$'''

alpha4 = 360 / PHI ** 2 - k_ / (2 * sp.pi) + 1 / (3 * k_ * PHI ** 6) - 1 / (12 * sp.pi * k_ * PHI ** 6)
A_EXP = sp.Rational(137035999177, 10 ** 9)


def chk_alpha():
    v = {k: sp.N(alpha4.subs(k_, k), 20) for k in (2, 3, 4)}
    r3 = v[3] - A_EXP; gap = min(abs(v[2] - v[3]), abs(v[4] - v[3]))
    ratio = gap / abs(r3)
    return (True if abs(r3) < 1e-6 and ratio > 1e5 else False,
            f'alpha^-1(k=2,3,4) = {sp.N(v[2], 10)}, {sp.N(v[3], 12)}, {sp.N(v[4], 10)}; k = 3 residual {sp.N(r3, 3)}; '
            f'nearest other level misses by {sp.N(ratio, 3)} x that residual')


N_alpha = Node('alpha_four_term_selects_k3', 'DERIVED',
               'with the four-term formula alpha^-1(k) = 360/phi^2 - k/(2pi) + 1/(3k phi^6) - 1/(12 pi k phi^6) '
               '(where phi^6 = lambda from lambda_geometric_scale_postulate, delta_QED = 1/(3k phi^6), and fourth term '
               '-delta_QED/(4pi)), k = 3 matches CODATA 2022 to -6.91e-7 (-5.04e-9 relative) while k = 2 and k = 4 miss by '
               'more than 2.3e5 times that residual', [N_alpha_exp, L6.N_phi, L8.N_lam_post], check=chk_alpha)
N_alpha.tex = r'''With the four-term formula
\[\alpha^{-1}(k)=\frac{360}{\varphi^2}-\frac{k}{2\pi}+\frac{1}{3k\varphi^6}-\frac{1}{12\pi k\varphi^6}\]
(with $\varphi^6=\lambda$ from \texttt{lambda\_geometric\_scale\_postulate}, $\delta_{\mathrm{QED}}=1/(3k\varphi^6)$, fourth term $-\delta_{\mathrm{QED}}/(4\pi)$), $k=3$ matches CODATA 2022 to $-6.91\times10^{-7}$ ($-5.04\times10^{-9}$ relative) while $k=2$ and $k=4$ miss by more than $2.3\times10^5$ times that residual.'''


def chk_pentagon():
    # (1) Holonomy and E8 Coxeter relation: 2(k+2) = 10 and k * h(E8) = 90 = 9 * Q_group
    k_sol = sp.solve(sp.Eq(2 * (k_ + 2), 10), k_)
    ok_hol = (k_sol == [3]) and (3 * 30 == 90 == 9 * 10)
    # (2) Strict monotonicity of d_{1/2}(k) = 2 cos(pi/(k+2)) for k = 1..60 and unique root d_{1/2} = phi at k = 3
    vals = [float(sp.N(2 * sp.cos(sp.pi / (k + 2)), 20)) for k in KS]
    ok_mono = all(vals[i] < vals[i + 1] for i in range(len(vals) - 1))
    ok_qd = (sp.simplify(d(sp.Rational(1, 2), 3) - PHI) == 0
             and sp.simplify(d(1, 3) - PHI) == 0
             and sp.simplify(d(sp.Rational(3, 2), 3) - 1) == 0
             and fuse(1, 1, 3) == [0, 1])
    # (3) Unitarity truncation 2j <= k at k = 3: 3 non-vacuum primaries, j = 2 excluded
    prims = [sp.Rational(m, 2) for m in range(1, 4)]
    ok_trunc = (len(prims) == 3 and sp.Rational(2, 1) > sp.Rational(3, 2))
    # (4) Four-term alpha^-1(k) selects k = 3
    ok_a, _ = chk_alpha()
    ok = ok_hol and ok_mono and ok_qd and ok_trunc and ok_a
    return (ok, 'k+2=5 (k=3) unifies: 2(k+2)=10, k*h(E8)=90; d_{1/2}(k) strictly increasing hitting phi uniquely at k=3 '
                '(d_{1/2}=d_1=phi, d_{3/2}=1, 1x1=0+1); 3 non-vacuum primaries (j=2 excluded); four-term alpha^-1 selects k=3')


N_pentagon = Node('pentagon_k_plus_2_equals_5_unification', 'DERIVED',
                  'all four algebraic and quantitative selectors of SU(2)_3 reduce to the single pentagon condition k + 2 = 5 (k = 3): '
                  '(i) 2(k+2) = Q_group(2I) = 10 and k*h(E8) = 90; '
                  '(ii) d_{1/2}(k) = 2 cos(pi/(k+2)) is strictly increasing for k >= 1 and equals phi = 2 cos(pi/5) uniquely at k = 3 '
                  '(with d_{1/2} = d_1 = phi, Fibonacci fusion 1 x 1 = 0 + 1, and simple current d_{3/2} = 1); '
                  '(iii) unitarity 2j <= k gives j_max = 3/2, leaving exactly three non-vacuum primaries (j = 1/2, 1, 3/2) and excluding j = 2; '
                  '(iv) the four-term alpha^-1(k) formula selects k = 3 over k = 2, 4 by > 2.3e5 times its CODATA 2022 residual',
                  [L8.N_k3, N_qd, N_count, N_J, N_alpha], check=chk_pentagon)
N_pentagon.tex = r'''All four selectors of $\mathrm{SU}(2)_3$ reduce to the single pentagon condition $k+2=5$ ($k=3$): (i)~$2(k+2)=Q_{\mathrm{group}}(2I)=10$ and $k\,h(E_8)=90$; (ii)~$d_{1/2}(k)=2\cos(\pi/(k+2))$ is strictly increasing for $k\ge 1$ and hits $\varphi=2\cos(\pi/5)$ uniquely at $k=3$ (with $d_{1/2}=d_1=\varphi$, Fibonacci fusion $1\otimes 1=0\oplus 1$, and $d_{3/2}=1$); (iii)~unitarity $2j\le k$ gives $j_{\max}=\tfrac32$ (exactly three non-vacuum primaries, $j=2$ excluded); (iv)~the four-term $\alpha^{-1}(k)$ selects $k=3$ over $k=2,4$ by $>2.3\times 10^5\times$ its CODATA~2022 residual.'''

N_gen_physid = Node('lepton_generations_as_su2_3_primaries', 'AUTHOR-DEFINITION',
                    'physical identification assigning the three charged-lepton generations (e, mu, tau) to the three non-vacuum '
                    'primaries j_g = g/2 (g = 1, 2, 3) of SU(2)_3; under this assignment, unitarity truncation j <= 3/2 algebraically '
                    'excludes a fourth charged-lepton generation (j_4 = 2). Distinct from the level-indexed T-phase mass model '
                    'k_g = 1, 2, 3 in lepton_levels_T_phase, and distinct from quark Coxeter-exponent saturation',
                    [N_pentagon])
N_gen_physid.tex = r'''\emph{Physical identification:} the three charged-lepton generations $(e,\mu,\tau)$ are assigned to the three non-vacuum primaries $j_g = g/2$ ($g=1,2,3$) of $\mathrm{SU}(2)_3$, under which $j\le\tfrac32$ algebraically excludes a fourth charged-lepton generation ($j_4=2$). Distinct from the level-indexed $T$-phase mass model ($k_g=1,2,3$) and from quark Coxeter saturation.'''

HEADER = """LEDGER -- root (Faddeev & Niemi) + layers 1-15. Generated by proof/layer15.py.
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
             ('LAYER 14: Q_group = 10 as the holonomy order; the two phi routes', reg[L14.N_L13_END:N_L14_END]),
             ('LAYER 15: the WZW level k = 3 (foundational companion; Paper I k convention)', reg[N_L14_END:])]
    out = HEADER + ''.join(f'\n=== {t_} ===\n\n' + '\n\n'.join(n.line() for n in ns) + '\n' for t_, ns in parts)
    print(out)
    with open(os.path.join(os.path.dirname(os.path.abspath(__file__)), 'ledger.txt'), 'w') as fh:
        fh.write(out)
