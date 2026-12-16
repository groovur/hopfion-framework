"""Layer 6: the group-theoretic origin of phi.  Run:  python3.11 proof/layer6.py  (writes proof/ledger.txt)

Builds on layer 5 (2I, exact in Q(sqrt5)). phi = (1 + sqrt5)/2 is not put in by hand: it is the trace of the order-10
elements of 2I. The Galois automorphism sqrt5 -> -sqrt5 of Q(sqrt5) sends phi -> -1/phi and swaps the paired classes.
"""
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
from engine import Node                                              # noqa: E402
from q5 import Q5, PHI                                               # noqa: E402

N_L5_END = len(Node.registry)
G, order, classes = L5.G, L5.order, L5.classes
inv_phi = PHI - Q5(1)

# ------------------------------------------------------------------ phi as a trace of 2I
tr10 = {2 * q_[0] for q_ in G if order(q_) == 10}
tr5 = {2 * q_[0] for q_ in G if order(q_) == 5}
cos_ok = all(sp.simplify(e_) == 0 for e_ in (2 * sp.cos(sp.pi / 5) - (1 + sp.sqrt(5)) / 2,
                                            2 * sp.cos(3 * sp.pi / 5) - (1 - sp.sqrt(5)) / 2,
                                            2 * sp.cos(2 * sp.pi / 5) - (sp.sqrt(5) - 1) / 2,
                                            2 * sp.cos(4 * sp.pi / 5) + (1 + sp.sqrt(5)) / 2))
N_phi = Node('phi_in_2I', 'DERIVED',
             'traces 2 Re q: the 24 elements of order 10 have 2cos(pi/5) = phi and 2cos(3pi/5) = -1/phi; the 24 of order 5 have '
             '2cos(2pi/5) = 1/phi and 2cos(4pi/5) = -phi; phi = (1 + sqrt5)/2 enters 2I as the trace of its order-10 elements '
             '(order Q_group)', [L5.N_orders, L5.N_classes, L5.N_Qg],
             check=lambda: ((True, f'order 10: {sorted(tr10, key=lambda v: v.float())}; order 5: {sorted(tr5, key=lambda v: v.float())}')
                            if tr10 == {PHI, -inv_phi} and tr5 == {inv_phi, -PHI} and cos_ok
                            else (False, f'order 10: {tr10}; order 5: {tr5}; cos identities {cos_ok}')))
N_phi.tex = r'''Traces $2\,\mathrm{Re}\,q$: the 24 elements of order 10 have $2\cos(\pi/5)=\varphi$ and $2\cos(3\pi/5)=-1/\varphi$; the 24 of order 5 have $2\cos(2\pi/5)=1/\varphi$ and $2\cos(4\pi/5)=-\varphi$; $\varphi=(1+\sqrt5)/2$ enters $2I$ as the trace of its order-10 elements (order $Q_{group}$).'''
# ------------------------------------------------------------------ the order-10 elements as rotations: the double cover halves 2pi/5
_I3 = tuple(tuple(Q5(1) if i_ == j_ else Q5(0) for j_ in range(3)) for i_ in range(3))


def chk_rot10():
    el10 = [q_ for q_ in G if order(q_) == 10]
    trs = []
    for q_ in el10:
        R_ = L5.rotation(q_)
        tr = R_[0][0] + R_[1][1] + R_[2][2]
        if tr != (2 * q_[0]) * (2 * q_[0]) - Q5(1):                   # tr R = 1 + 2cos(alpha) = 4cos^2(alpha/2) - 1
            return (False, f'trace relation fails for {q_}')
        axis = (q_[1], q_[2], q_[3])
        if tuple(sum((R_[i_][k_] * axis[k_] for k_ in range(3)), Q5(0)) for i_ in range(3)) != axis:
            return (False, f'axis Im q not fixed for {q_}')
        P_ = _I3
        for _ in range(5):
            P_ = L5.rmul(P_, R_)
        if P_ != _I3 or R_ == _I3:
            return (False, f'rotation of {q_} is not of order 5')
        trs.append(tr)
    n_phi, n_m = sum(1 for t_ in trs if t_ == PHI), sum(1 for t_ in trs if t_ == -inv_phi)
    cos_rot = (sp.simplify(1 + 2 * sp.cos(2 * sp.pi / 5) - (1 + sp.sqrt(5)) / 2) == 0
               and sp.simplify(1 + 2 * sp.cos(4 * sp.pi / 5) + (sp.sqrt(5) - 1) / 2) == 0)
    ok = len(el10) == 24 and n_phi == 12 and n_m == 12 and cos_rot
    return (True if ok else False,
            f'24 order-10 elements; each rotation fixes the axis Im q and has order 5; trace of the rotation = (2 Re q)^2 - 1: '
            f'{n_phi} with tr = phi = 1 + 2cos(2pi/5) (2 Re q = phi, half-angle pi/5), {n_m} with tr = -1/phi = 1 + 2cos(4pi/5) '
            f'(2 Re q = -1/phi, half-angle 3pi/5)')


N_rot10 = Node('order10_elements_rotate_by_2pi_over_5', 'DERIVED',
               'an order-10 element q of 2I rotates R^3 (through the double cover) about the axis Im q, which is a 5-fold axis of the '
               'icosahedron (the rotation has order 5). The 12 with 2 Re q = phi have eigenvalues e^{+-i pi/5} (half-angle pi/5) and '
               'rotate by 2pi/5; the other 12 (2 Re q = -1/phi, half-angle 3pi/5) rotate by 4pi/5. The lift halves the angle: '
               'e^{i pi/5} is the eigenvalue of the lift, e^{2 pi i/5} = (e^{i pi/5})^2 the rotation phase',
               [N_phi, L4.N_cover, L5.N_orders, L5.N_I], check=chk_rot10)
N_rot10.tex = r"""An order-10 element $q$ of $2I$ rotates $\mathbb R^3$ (through the double cover) about the axis $\mathrm{Im}\,q$, a 5-fold axis of the icosahedron (the rotation has order 5). The 12 with $2\,\mathrm{Re}\,q=\varphi$ have eigenvalues $e^{\pm i\pi/5}$ (half-angle $\pi/5$) and rotate by $2\pi/5$; the other 12 ($2\,\mathrm{Re}\,q=-1/\varphi$, half-angle $3\pi/5$) rotate by $4\pi/5$. The lift halves the angle: $e^{i\pi/5}$ is the eigenvalue of the lift, $e^{2\pi i/5}=(e^{i\pi/5})^2$ the rotation phase."""

N_golden = Node('golden_equation', 'DERIVED',
                'phi^2 = phi + 1; the two roots of x^2 = x + 1 are phi and -1/phi, both traces of order-10 elements',
                [N_phi], check=lambda: ((True, 'phi^2 - phi - 1 = 0 and (-1/phi)^2 + 1/phi - 1 = 0 exactly')
                                        if PHI * PHI == PHI + 1 and inv_phi * inv_phi == Q5(1) - inv_phi else (False, 'no')))
N_golden.tex = r'''$\varphi^2=\varphi+1$; the two roots of $x^2=x+1$ are $\varphi$ and $-1/\varphi$, both traces of order-10 elements.'''

# ------------------------------------------------------------------ the Galois automorphism
gal = lambda v: Q5(v.a, -v.b)
cls_tr = [(2 * next(iter(c))[0], len(c), order(next(iter(c)))) for c in classes]


def chk_galois():
    hom = all(gal(x_ * y_) == gal(x_) * gal(y_) and gal(x_ + y_) == gal(x_) + gal(y_)
              for x_ in (PHI, inv_phi, Q5(1, 1), Q5(3, -2)) for y_ in (PHI, Q5(2, 1), Q5(-1, 3)))
    sends = gal(PHI) == -inv_phi and gal(inv_phi) == -PHI
    pairs = all(any(t2 == gal(t1) and n2 == n1 and o2 == o1 for t2, n2, o2 in cls_tr) for t1, n1, o1 in cls_tr)
    return (True if hom and sends and pairs else False,
            f'sigma(phi) = {gal(PHI)}, sigma(1/phi) = {gal(inv_phi)}; every class trace maps to the trace of a class of the same '
            f'size and order: {pairs}')


N_galois = Node('galois_pairs', 'DERIVED',
                'sigma: sqrt5 -> -sqrt5 is a field automorphism of Q(sqrt5) with sigma(phi) = -1/phi and sigma(1/phi) = -phi; it maps '
                'the trace of every class of 2I to the trace of a class of the same size and element order, swapping the two '
                'order-10 classes and the two order-5 classes', [N_phi, N_golden], check=chk_galois)
N_galois.tex = r'''$\sigma:\sqrt5\to-\sqrt5$ is a field automorphism of $\mathbb Q(\sqrt5)$ with $\sigma(\varphi)=-1/\varphi$ and $\sigma(1/\varphi)=-\varphi$; it maps the trace of every class of $2I$ to the trace of a class of the same size and element order, swapping the two order-10 classes and the two order-5 classes.'''

HEADER = """LEDGER -- root (Faddeev & Niemi) + layers 1-6. Generated by proof/layer6.py.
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
             ('LAYER 5: the group 2I', reg[L5.N_L4_END:N_L5_END]),
             ('LAYER 6: group-theoretic origin of phi', reg[N_L5_END:])]
    out = HEADER + ''.join(f'\n=== {t_} ===\n\n' + '\n\n'.join(n.line() for n in ns) + '\n' for t_, ns in parts)
    print(out)
    with open(os.path.join(os.path.dirname(os.path.abspath(__file__)), 'ledger.txt'), 'w') as fh:
        fh.write(out)
