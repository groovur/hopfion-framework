"""Layer 9: the chain E8 > (SU(5) x SU(5))/Z5 > SU(5) > (SU(3) x SU(2) x U(1))/Z6, and its physical identification.
Run:  python3.11 proof/layer9.py  (writes proof/ledger.txt)

Builds on layer 7 (McKay graph = affine E8). The E8 root system is built exactly (240 roots, rational coordinates).
Deleting the node of mark 5 from the extended diagram gives A4 x A4; the 248 is branched by computing every root's
SU(5) x SU(5) Dynkin labels; the centre Z5 x Z5 acting trivially is computed. The last step is the Z6 quotient of the
Standard Model gauge group inside SU(5). The physical identification is the author's premise, on top of the mathematics.
"""
import itertools
import os
import sys
from collections import Counter, deque
from fractions import Fraction as F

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
import layer8 as L8                                       # noqa: E402
from engine import Node                                              # noqa: E402

N_L8_END = len(Node.registry)
P1 = 'papers/main_paper1.tex'

# ------------------------------------------------------------------ E8 roots, exactly
h = F(1, 2)
roots = []
for i, j in itertools.combinations(range(8), 2):
    for si, sj in itertools.product((1, -1), repeat=2):
        v = [F(0)] * 8; v[i] = F(si); v[j] = F(sj); roots.append(tuple(v))
for sg in itertools.product((h, -h), repeat=8):
    if sum(1 for x in sg if x < 0) % 2 == 0:
        roots.append(tuple(sg))
e = lambda i: tuple(F(1) if k == i else F(0) for k in range(8))
add = lambda a, b: tuple(x + y for x, y in zip(a, b))
sub = lambda a, b: tuple(x - y for x, y in zip(a, b))
dot = lambda a, b: sum(x * y for x, y in zip(a, b))
neg = lambda a: tuple(-x for x in a)
a1 = (h, -h, -h, -h, -h, -h, -h, h)
simple = [a1, add(e(0), e(1)), sub(e(1), e(0)), sub(e(2), e(1)), sub(e(3), e(2)), sub(e(4), e(3)), sub(e(5), e(4)), sub(e(6), e(5))]
theta = add(e(6), e(7))
a0 = neg(theta)
ext = [a0] + simple                                                   # extended (affine) simple roots a0 .. a8
cartan = lambda x, y: int(2 * dot(x, y) / dot(y, y))


def chk_roots():
    rs = set(roots)
    half_int = all((2 * x).denominator == 1 for r in roots for x in r)
    r2 = [tuple(int(2 * x) for x in r) for r in roots]
    closed = all(neg(r) in rs for r in roots) and half_int and all(sum(x * x for x in v) == 8 for v in r2)
    integral = half_int and all(sum(x * y for x, y in zip(u, v)) % 4 == 0 for u in r2 for v in r2)
    simple_ok = all(r in rs for r in simple) and theta in rs
    return (True if len(roots) == 240 and closed and integral and simple_ok else False,
            f'{len(roots)} roots, all of norm^2 2, closed under negation, integral inner products: {closed and integral}')


N_E8 = Node('E8_root_system', 'DEFINITION',
            'E8 roots: +-e_i +- e_j (112) and (1/2)(+-1, ..., +-1) with an even number of minus signs (128); simple roots a1..a8 '
            '(Bourbaki), highest root theta = e7 + e8, a0 = -theta', check=chk_roots, source='standard (citation to be found)')
N_E8.tex = r'''$E_8$ roots: $\pm e_i\pm e_j$ (112) and $\tfrac12(\pm1,\dots,\pm1)$ with an even number of minus signs (128); simple roots $\alpha_1,\dots,\alpha_8$ (Bourbaki), highest root $\theta=e_7+e_8$, $\alpha_0=-\theta$.'''
Mth = sp.Matrix([[sp.Rational(x.numerator, x.denominator) for x in r] for r in simple]).T
marks = [1] + list(Mth.solve(sp.Matrix([sp.Rational(x.numerator, x.denominator) for x in theta])))
C = [[cartan(x, y) for y in ext] for x in ext]
names = ['a0'] + [f'a{i}' for i in range(1, 9)]


def arms_with_marks(adj, lab):
    deg = [sum(1 for v in range(9) if adj[u][v]) for u in range(9)]
    b = next(u for u in range(9) if deg[u] == 3)
    out = []
    for s in [v for v in range(9) if adj[b][v]]:
        seq, prev, cur = [lab[s]], b, s
        while deg[cur] == 2:
            nxt = next(v for v in range(9) if adj[cur][v] and v != prev)
            prev, cur = cur, nxt; seq.append(lab[cur])
        out.append(seq)
    return lab[b], sorted(out, key=len)


def chk_same_diagram():
    adj_r = [[C[a][b] == -1 for b in range(9)] for a in range(9)]
    mck = L7.adj
    adj_m = [[mck[a][b] == L7.Q5(1) for b in range(9)] for a in range(9)]
    dims_m = [int(d_.a) for d_ in L7.dims]
    br, ar = arms_with_marks(adj_r, [int(m) for m in marks])
    bm, am = arms_with_marks(adj_m, dims_m)
    return (True if (br, ar) == (bm, am) else False,
            f'root diagram: branch mark {br}, arms (marks) {ar}; McKay graph: branch dim {bm}, arms (dims) {am}')


N_same = Node('extended_E8_equals_mckay', 'DERIVED',
              'the extended E8 Dynkin diagram from the roots, labelled by the marks of theta (1; 2, 3, 4, 6, 5, 4, 3, 2), is the '
              'McKay graph of 2I labelled by the dimensions of its irreducibles (layer 7): same tree, same labels',
              [N_E8, L7.N_mckay], check=chk_same_diagram)
N_same.tex = r'''The extended $E_8$ Dynkin diagram from the roots, labelled by the marks of $\theta$ $(1;\,2,3,4,6,5,4,3,2)$, is the McKay graph of $2I$ labelled by the dimensions of its irreducibles: same tree, same labels.'''
A_blk = [simple[0], simple[2], simple[3], simple[1]]                  # a1 - a3 - a4 - a2
B_blk = [simple[5], simple[6], simple[7], a0]                         # a6 - a7 - a8 - a0
A4 = [[2, -1, 0, 0], [-1, 2, -1, 0], [0, -1, 2, -1], [0, 0, -1, 2]]


def chk_A4A4():
    m5 = [i for i, m in enumerate(marks) if m == 5]
    rest = [i for i in range(9) if i != m5[0]]
    seen, comps = set(), []
    for s in rest:
        if s in seen:
            continue
        comp, dq = [], deque([s]); seen.add(s)
        while dq:
            u = dq.popleft(); comp.append(u)
            for v in rest:
                if C[u][v] == -1 and v not in seen:
                    seen.add(v); dq.append(v)
        comps.append(sorted(names[c] for c in comp))
    cart_ok = [[cartan(x, y) for y in A_blk] for x in A_blk] == A4 and [[cartan(x, y) for y in B_blk] for x in B_blk] == A4
    orth = all(dot(x, y) == 0 for x in A_blk for y in B_blk)
    return (True if len(m5) == 1 and len(comps) == 2 and all(len(c) == 4 for c in comps) and cart_ok and orth else False,
            f'node of mark 5: {names[m5[0]]}; remaining components {comps}; both have the A4 Cartan matrix and are mutually orthogonal')


N_A4A4 = Node('E8_contains_A4xA4', 'DERIVED',
              'deleting the node of mark 5 (a5) from the extended E8 diagram leaves two orthogonal A4 chains, a1-a3-a4-a2 and '
              'a6-a7-a8-a0: su(5) + su(5) is a subalgebra of e8 of maximal rank (4 + 4 = 8)', [N_same], check=chk_A4A4)
N_A4A4.tex = r'''Deleting the node of mark 5 ($\alpha_5$) from the extended $E_8$ diagram leaves two orthogonal $A_4$ chains, $\alpha_1$–$\alpha_3$–$\alpha_4$–$\alpha_2$ and $\alpha_6$–$\alpha_7$–$\alpha_8$–$\alpha_0$: $\mathfrak{su}(5)\oplus\mathfrak{su}(5)$ is a subalgebra of $\mathfrak e_8$ of maximal rank ($4+4=8$).'''
N_BdS = Node('borel_de_siebenthal', 'CITED',
             'Borel-de Siebenthal: deleting from the extended Dynkin diagram a node whose mark is prime gives a MAXIMAL subalgebra of '
             'maximal rank', source='standard (Borel & de Siebenthal 1949; citation to be found)')
N_BdS.tex = r'''Borel–de Siebenthal: deleting from the extended Dynkin diagram a node whose mark is prime gives a MAXIMAL subalgebra of maximal rank.'''
nality = lambda r, blk: sum((i + 1) * cartan(r, b) for i, b in enumerate(blk)) % 5
cnt = Counter((nality(r, A_blk), nality(r, B_blk)) for r in roots)
REP = {0: '24/1', 1: '5', 2: '10', 3: '10bar', 4: '5bar'}


def chk_branch():
    ok = cnt == Counter({(0, 0): 40, (1, 2): 50, (2, 4): 50, (3, 1): 50, (4, 3): 50})
    pieces = [f'({REP[p]}, {REP[q]})' for (p, q) in sorted(cnt) if (p, q) != (0, 0)]
    return (True if ok else False,
            f'(N-ality_A, N-ality_B) over the 240 roots: {dict(sorted(cnt.items()))}; with the 8 Cartan generators, (0,0) holds '
            f'48 = (24,1) + (1,24); the four 50s are {pieces}; total 48 + 4 x 50 = 248')


N_branch = Node('E8_248_branching', 'DERIVED',
                '248 = (24,1) + (1,24) + (5,10) + (10,5bar) + (10bar,5) + (5bar,10bar) in this labelling (conjugating the second '
                'factor gives the equivalent form (5,10bar) + (10,5) + (10bar,5bar) + (5bar,10)), from the SU(5) x SU(5) N-ality of '
                'every E8 root', [N_A4A4, N_BdS], check=chk_branch,
                source='published: arXiv:1503.02683 eq. at yukE8v3.tex l.1562 gives the same set (conjugate-second-factor form); arXiv:1202.1757 l.786 prints (10bar,5bar) where self-conjugacy requires (5bar,10bar) [proof/sources/crosscheck_layer8.txt]')
N_branch.tex = r'''\[\mathbf{248}=(\mathbf{24},\mathbf1)+(\mathbf1,\mathbf{24})+(\mathbf5,\mathbf{10})+(\mathbf{10},\bar{\mathbf5})+(\overline{\mathbf{10}},\mathbf5)+(\bar{\mathbf5},\overline{\mathbf{10}})\]
in this labelling (conjugating the second factor gives the equivalent form $(\mathbf5,\overline{\mathbf{10}})+(\mathbf{10},\mathbf5)+(\overline{\mathbf{10}},\bar{\mathbf5})+(\bar{\mathbf5},\mathbf{10})$), from the $SU(5)\times SU(5)$ $N$-ality of every $E_8$ root.'''
kernel = [(x, y) for x in range(5) for y in range(5) if all((x * p + y * q) % 5 == 0 for (p, q) in cnt)]
N_mu5 = Node('E8_group_quotient_Z5', 'DERIVED',
             'the centre Z5 x Z5 of SU(5) x SU(5) acts on the 248 with kernel {(w^a, w^(2a))} = Z5 (a diagonal twisted by w -> w^2 on '
             'one factor, NOT the literal diagonal (w^a, w^a)): at group level (SU(5) x SU(5))/Z5 sits in E8', [N_branch], source='published: Yokota, arXiv:0902.0431 Thm 5.12.5, (E8)^z5 = (SU(5) x SU(5))/Z5 with Z5 = {(E,E), (zeta E, zeta^2 E), ...} [proof/sources/crosscheck_layer8.txt]',
             check=lambda: ((True, f'kernel {kernel}') if kernel == [(0, 0), (1, 2), (2, 4), (3, 1), (4, 3)] else (False, f'kernel {kernel}')))
N_mu5.tex = r'''The centre $\mathbb Z_5\times\mathbb Z_5$ of $SU(5)\times SU(5)$ acts on the $\mathbf{248}$ with kernel $\{(\omega^a,\omega^{2a})\}=\mathbb Z_5$ (a diagonal twisted by $\omega\to\omega^2$ on one factor, NOT the literal diagonal $(\omega^a,\omega^a)$): at group level $(SU(5)\times SU(5))/\mathbb Z_5$ sits in $E_8$.'''

# ------------------------------------------------------------------ SU(5) > Standard Model, and the Z6
N_GG = Node('georgi_glashow', 'CITED',
            'SU(5) contains SU(3) x SU(2) x U(1) with hypercharge Y = diag(-1/3, -1/3, -1/3, 1/2, 1/2); the fermions of one generation '
            'are 5bar + 10', source='H. Georgi and S. L. Glashow, Unity of all elementary-particle forces, Phys. Rev. Lett. 32, 438 (1974)')
N_GG.tex = r'''$SU(5)$ contains $SU(3)\times SU(2)\times U(1)$ with hypercharge $Y=\mathrm{diag}(-\tfrac13,-\tfrac13,-\tfrac13,\tfrac12,\tfrac12)$; the fermions of one generation are $\bar{\mathbf5}+\mathbf{10}$.'''
th = sp.symbols('theta', real=True)


def chk_Z6():
    # (g3, g2, e^{i th}) -> diag(e^{2i th} g3, e^{-3i th} g2) in S(U(3) x U(2)); kernel: g3 = e^{-2i th} 1, g2 = e^{3i th} 1
    det3 = sp.exp(-6 * sp.I * th)                      # det(e^{-2i th} 1_3) must be 1
    det2 = sp.exp(6 * sp.I * th)                       # det(e^{3i th} 1_2) must be 1
    sols = [sp.Rational(m, 6) * 2 * sp.pi for m in range(6)]
    in_ker = all(sp.simplify(det3.subs(th, s_) - 1) == 0 and sp.simplify(det2.subs(th, s_) - 1) == 0 for s_ in sols)
    gen = sp.pi / 3
    order_ = next(n for n in range(1, 13) if sp.simplify(sp.exp(sp.I * n * gen) - 1) == 0
                  and sp.simplify(sp.exp(-2 * sp.I * n * gen) - 1) == 0 and sp.simplify(sp.exp(3 * sp.I * n * gen) - 1) == 0)
    image_det = sp.simplify((sp.exp(2 * sp.I * th)) ** 3 * (sp.exp(-3 * sp.I * th)) ** 2)
    return (True if in_ker and order_ == 6 and image_det == 1 else False,
            f'det of the image = {image_det}; kernel = {{theta = 2 pi m/6}}, generated by theta = pi/3 of order {order_}')


N_Z6 = Node('SM_gauge_group_Z6', 'DERIVED',
            'the map (g3, g2, e^{i theta}) -> diag(e^{2i theta} g3, e^{-3i theta} g2) lands in SU(5) (determinant 1) with kernel Z6: '
            'the Standard Model subgroup of SU(5) is S(U(3) x U(2)) = (SU(3) x SU(2) x U(1))/Z6 -- the Z6 centre structure '
            '(fractional charge as a triality quotient)', [N_GG, N_A4A4], check=chk_Z6,
            source='published: Baez and Huerta, arXiv:0904.1556, G_SM/Z6 = S(U(2) x U(3)) in SU(5) [proof/sources/crosscheck_layer8.txt]')
N_Z6.tex = r'''The map $(g_3,g_2,e^{i\theta})\mapsto\mathrm{diag}(e^{2i\theta}g_3,\ e^{-3i\theta}g_2)$ lands in $SU(5)$ (determinant 1) with kernel $\mathbb Z_6$: the Standard Model subgroup of $SU(5)$ is $S(U(3)\times U(2))=(SU(3)\times SU(2)\times U(1))/\mathbb Z_6$ — the $\mathbb Z_6$ centre structure (fractional charge as a triality quotient).'''

# ------------------------------------------------------------------ the physical identification (author)
N_phys = Node('chain_is_physical', 'AUTHOR-DEFINITION',
              'if the Hopfion is physical (observed), carries the density-feedback structure, and has the 2I attributes above, then the '
              'group theory it conforms to is physical too: the chain E8 > (SU(5) x SU(5))/Z5 > SU(5) > (SU(3) x SU(2) x U(1))/Z6 is '
              'the gauge structure of matter', [N_mu5, N_Z6, L1.N_fb, L4.N_second, L8.N_k3])
N_phys.tex = r'''If the Hopfion is physical (observed), carries the density-feedback structure, and has the $2I$ attributes above, then the group theory it conforms to is physical too: the chain
\[E_8\supset(SU(5)\times SU(5))/\mathbb Z_5\supset SU(5)\supset(SU(3)\times SU(2)\times U(1))/\mathbb Z_6\]
is the gauge structure of matter.'''

HEADER = """LEDGER -- root (Faddeev & Niemi) + layers 1-9. Generated by proof/layer9.py.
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
             ('LAYER 8: forcing the WZW level k = 3', reg[L8.N_L7_END:N_L8_END]),
             ('LAYER 9: E8 > SU(5) x SU(5) > SU(5) > SM/Z6, and the physical identification', reg[N_L8_END:])]
    out = HEADER + ''.join(f'\n=== {t_} ===\n\n' + '\n\n'.join(n.line() for n in ns) + '\n' for t_, ns in parts)
    print(out)
    with open(os.path.join(os.path.dirname(os.path.abspath(__file__)), 'ledger.txt'), 'w') as fh:
        fh.write(out)
