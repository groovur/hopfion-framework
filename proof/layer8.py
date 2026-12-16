"""Layer 8: forcing the WZW level, k = 3.  Run:  python3.11 proof/layer8.py  (writes proof/ledger.txt)

Builds on layers 5-6. Source: Paper I, "Forcing the WZW level" (thm k3, l.605-617) and "phi from the quantum group"
(thm dimq, l.619-637). The SU(2)_k WZW data are standard (Paper I cites Verlinde 1988; source text to be refound).
"""
import itertools
import os
import sys

import sympy as sp

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import root as R                                                     # noqa: E402
import layer1 as L1                                       # noqa: E402
import layer2 as L2                                       # noqa: E402
import layer3 as L3                                       # noqa: E402
import layer4 as L4                                       # noqa: E402
import layer5 as L5                                       # noqa: E402
import layer6 as L6                                       # noqa: E402
import layer7 as L7                                       # noqa: E402
from engine import Node, zero                                        # noqa: E402

N_L7_END = len(Node.registry)
P1 = 'papers/main_paper1.tex'

# ------------------------------------------------------------------ cited: SU(2)_k WZW data
N_wzw = Node('SU2_k_WZW_data', 'CITED',
             'SU(2)_k WZW model: primaries j = 0, 1/2, ..., k/2; conformal weights h_j = j(j+1)/(k+2); central charge c = 3k/(k+2); '
             'modular S-matrix S_jj\' = sqrt(2/(k+2)) sin(pi (2j+1)(2j\'+1)/(k+2)); quantum dimensions d_j = S_0j/S_00; fusion '
             'coefficients by the Verlinde formula N_ab^c = sum_m S_am S_bm S_cm / S_0m; quantum-group parameter q = e^{i pi/(k+2)}',
             source='V. G. Knizhnik & A. B. Zamolodchikov, Nucl. Phys. B 247, 83 (1984); E. Verlinde, Nucl. Phys. B 300, 360 (1988)')
N_wzw.tex = r'''$SU(2)_k$ WZW model: primaries $j=0,\tfrac12,\dots,\tfrac k2$; conformal weights $h_j=j(j+1)/(k+2)$; central charge $c=3k/(k+2)$; modular $S$-matrix
\[S_{jj'}=\sqrt{\tfrac{2}{k+2}}\,\sin\frac{\pi(2j+1)(2j'+1)}{k+2};\]
quantum dimensions $d_j=S_{0j}/S_{00}$; fusion coefficients by the Verlinde formula $N_{ab}^{\ c}=\sum_m S_{am}S_{bm}S_{cm}/S_{0m}$; quantum-group parameter $q=e^{i\pi/(k+2)}$.'''

# ------------------------------------------------------------------ the forcing identification (author)
N_force = Node('forcing_identification', 'AUTHOR-DEFINITION',
               'the order of the WZW quantum-group parameter, ord(q) = 2(k+2), equals Q_group = 10, the maximal element order of 2I',
               [N_wzw, L5.N_Qg])
N_force.tex = r'''The order of the WZW quantum-group parameter, $\mathrm{ord}(q)=2(k+2)$, equals $Q_{group}=10$, the maximal element order of $2I$.'''
k = sp.symbols('k', integer=True, nonnegative=True)
orders_of_form = sorted(o for o in L5.orders if o % 2 == 0 and o // 2 - 2 >= 0)
N_k3 = Node('level_k3', 'DERIVED',
            '2(k+2) = 10 has the unique solution k = 3. (Among the element orders of 2I, those of the form 2(k+2) are 4, 6, 10, i.e. '
            'k = 0, 1, 3: it is the identification with the MAXIMAL order Q_group that selects k = 3.)',
            [N_force, L5.N_orders],
            check=lambda: ((True, f'solutions {sp.solve(sp.Eq(2 * (k + 2), 10), k)}; element orders of form 2(k+2): '
                            f'{[(o, o // 2 - 2) for o in orders_of_form]}')
                           if sp.solve(sp.Eq(2 * (k + 2), 10), k) == [3] and orders_of_form == [4, 6, 10] else (False, 'no')))
N_k3.tex = r'''$2(k+2)=10$ has the unique solution $k=3$. (Among the element orders of $2I$, those of the form $2(k+2)$ are $4,6,10$, i.e. $k=0,1,3$: it is the identification with the MAXIMAL order $Q_{group}$ that selects $k=3$.)'''
qq = sp.exp(sp.I * sp.pi / 5)
N_q = Node('q_matches_2I_trace', 'DERIVED',
           'at k = 3, q = e^{i pi/5} is a primitive 10th root of unity and q + 1/q = 2cos(pi/5) = phi: the trace of the order-10 '
           'elements of 2I (layer 6)', [N_k3, L6.N_phi],
           check=lambda: ((True, 'q^10 = 1, q^5 = -1, q^2 != 1 (so ord q = 10); q + 1/q - phi = 0')
                          if sp.simplify(qq ** 10 - 1) == 0 and sp.simplify(qq ** 5 + 1) == 0 and sp.simplify(qq ** 2 - 1) != 0
                          and sp.simplify(sp.expand_complex(qq + 1 / qq) - (1 + sp.sqrt(5)) / 2) == 0 else (None, 'not shown')))
N_q.tex = r'''At $k=3$, $q=e^{i\pi/5}$ is a primitive 10th root of unity and $q+1/q=2\cos(\pi/5)=\varphi$: the trace of the order-10 elements of $2I$.'''

# ------------------------------------------------------------------ SU(2)_3 modular data, exactly
K = 3
js = [sp.Rational(n, 2) for n in range(K + 1)]                       # 0, 1/2, 1, 3/2
S = sp.Matrix(K + 1, K + 1, lambda a, b: sp.sqrt(sp.Rational(2, K + 2)) * sp.sin(sp.pi * (2 * js[a] + 1) * (2 * js[b] + 1) / (K + 2)))
S = S.applyfunc(lambda e_: sp.nsimplify(sp.radsimp(sp.expand_trig(sp.together(e_.rewrite(sp.sqrt))))))
dq = [sp.simplify(S[0, b] / S[0, 0]) for b in range(K + 1)]
h = [j * (j + 1) / (K + 2) for j in js]


def chk_S():
    orth = all(sp.simplify((S * S.T)[a, b] - (1 if a == b else 0)) == 0 for a in range(K + 1) for b in range(K + 1))
    symm = all(sp.simplify(S[a, b] - S[b, a]) == 0 for a in range(K + 1) for b in range(K + 1))
    d_ok = [sp.simplify(d_ - v) == 0 for d_, v in zip(dq, (1, (1 + sp.sqrt(5)) / 2, (1 + sp.sqrt(5)) / 2, 1))]
    ratio = sp.simplify(sp.sin(2 * sp.pi / 5) / sp.sin(sp.pi / 5) - (1 + sp.sqrt(5)) / 2) == 0
    return (True if orth and symm and all(d_ok) and ratio else None,
            f'S real symmetric orthogonal: {orth and symm}; quantum dimensions d_0, d_1/2, d_1, d_3/2 = {dq}; '
            f'sin(2pi/5)/sin(pi/5) = phi: {ratio}')


N_S = Node('SU2_3_modular_S', 'DERIVED',
           'SU(2)_3: S is real, symmetric and orthogonal; quantum dimensions (d_0, d_1/2, d_1, d_3/2) = (1, phi, phi, 1); '
           'dim_q(1/2) = S_0,1/2 / S_00 = sin(2pi/5)/sin(pi/5) = phi', [N_wzw, N_k3, L6.N_golden],
           check=chk_S)
N_S.tex = r'''$SU(2)_3$: $S$ is real, symmetric and orthogonal; quantum dimensions $(d_0,d_{1/2},d_1,d_{3/2})=(1,\varphi,\varphi,1)$; $\dim_q(\tfrac12)=S_{0,1/2}/S_{00}=\sin(2\pi/5)/\sin(\pi/5)=\varphi$.'''


def fusion(a, b, c):
    return sp.nsimplify(sp.simplify(sum(S[a, m] * S[b, m] * S[c, m] / S[0, m] for m in range(K + 1))))


def chk_fusion():
    Nf = {(a, b, c): fusion(a, b, c) for a, b, c in itertools.product(range(K + 1), repeat=3)}
    ints = all(v.is_integer and v >= 0 for v in Nf.values())
    half = [Nf[(1, 1, c)] for c in range(K + 1)]
    one = [Nf[(2, 2, c)] for c in range(K + 1)]
    gold = sp.simplify(dq[2] ** 2 - (1 + dq[2])) == 0
    return (True if ints and half == [1, 0, 1, 0] and one == [1, 0, 1, 0] and gold else None,
            f'all 64 Verlinde coefficients are non-negative integers: {ints}; 1/2 x 1/2 -> {half} (= j0 + j1); '
            f'1 x 1 -> {one} (= j0 + j1, the Fibonacci rule tau x tau = 1 + tau); d_1^2 = 1 + d_1: {gold}')


N_fus = Node('SU2_3_fusion', 'DERIVED',
             'Verlinde fusion at k = 3, primaries labelled by spin j: phi_1/2 x phi_1/2 = phi_0 + phi_1 and phi_1 x phi_1 = phi_0 + '
             'phi_1; the j = 1 primary phi_1 is the Fibonacci anyon tau (whose vacuum phi_0 is written 1 in Fibonacci notation): '
             'tau x tau = 1 + tau, with d_tau = d_1 = phi solving phi^2 = 1 + phi (layer 6)', [N_S], check=chk_fusion)
N_fus.tex = r'''Verlinde fusion at $k=3$, primaries labelled by spin $j$: $\phi_{1/2}\times\phi_{1/2}=\phi_0+\phi_1$ and $\phi_1\times\phi_1=\phi_0+\phi_1$; the $j=1$ primary $\phi_1$ is the Fibonacci anyon $\tau$ (whose vacuum $\phi_0$ is written $\mathbb 1$ in Fibonacci notation): $\tau\times\tau=\mathbb 1+\tau$, with $d_\tau=d_1=\varphi$ solving $\varphi^2=1+\varphi$.'''
N_h = Node('SU2_3_weights', 'DERIVED',
           'conformal weights h_j = j(j+1)/5 at k = 3: (0, 3/20, 2/5, 3/4); central charge c = 9/5',
           [N_wzw, N_k3], check=lambda: ((True, f'h = {h}, c = {sp.Rational(3 * K, K + 2)}')
                                         if h == [0, sp.Rational(3, 20), sp.Rational(2, 5), sp.Rational(3, 4)]
                                         and sp.Rational(3 * K, K + 2) == sp.Rational(9, 5) else (False, f'h = {h}')))
N_h.tex = r'''Conformal weights $h_j=j(j+1)/5$ at $k=3$: $(0,\ \tfrac{3}{20},\ \tfrac25,\ \tfrac34)$; central charge $c=9/5$.'''

# ------------------------------------------------------------------ geometric scale postulate l_4 = phi^3 -> lambda = phi^6
N_lam_post = Node(
    'lambda_geometric_scale_postulate', 'AUTHOR-DEFINITION',
    'each spatial dimension of a 3D flux tube carries the SU(2)_3 quantum dimension dim_q(1/2; k=3) = phi, giving '
    'length scale l_4 = phi^3 and Skyrme coupling lambda = l_4^2 = phi^6 (carrying dimension [length]^2, setting the '
    'common phi^6 scale factor across the framework)',
    [N_S],
    question='derive tilde{beta}* = beta*/lambda = 0.03870 (equivalently the Route D / Affleck-Ludwig matching V(tilde{beta}*) = p_1/p_0 = g_{1/2}/g_0 = phi) from the 3D microscopic action')
N_lam_post.tex = r'''Geometric scale postulate: each spatial dimension of a 3D flux tube carries $\dim_q(\tfrac12;\,k=3)=\varphi$, giving $\ell_4=\varphi^3$ and $\lambda=\ell_4^2=\varphi^6\approx 17.944$ (dimension $[\text{length}]^2$), setting the common $\varphi^6$ scale factor across the framework.'''

_phi8 = (1 + sp.sqrt(5)) / 2
N_parent_lam = Node(
    'parent_coupling_is_lambda', 'DERIVED',
    'setting the parent-Lagrangian scale constant c = lambda = phi^6 from the geometric scale postulate fixes '
    'L_kin = |grad rho|^2 / [phi^6 (1 + beta |grad rho|^2)] with Born-Infeld ceiling 1/(phi^6 beta)',
    [L2.N_parent, N_lam_post],
    check=lambda: zero(_phi8 ** 6 - (8 * _phi8 + 5)))
N_parent_lam.tex = r'''Setting $c=\lambda=\varphi^6=8\varphi+5$ in the parent Lagrangian (layer 2) fixes $L_{\mathrm{kin}}=\dfrac{|\nabla\rho|^2}{\varphi^6(1+\beta|\nabla\rho|^2)}$ with Born–Infeld ceiling $1/(\varphi^6\beta)$.'''

HEADER = """LEDGER -- root (Faddeev & Niemi) + layers 1-8. Generated by proof/layer8.py.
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
             ('LAYER 7: McKay correspondence', reg[L7.N_L6_END:N_L7_END]),
             ('LAYER 8: forcing the WZW level k = 3', reg[N_L7_END:])]
    out = HEADER + ''.join(f'\n=== {t_} ===\n\n' + '\n\n'.join(n.line() for n in ns) + '\n' for t_, ns in parts)
    print(out)
    with open(os.path.join(os.path.dirname(os.path.abspath(__file__)), 'ledger.txt'), 'w') as fh:
        fh.write(out)
