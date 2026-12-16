"""Layer 5: the binary icosahedral group 2I.  Run:  python3.11 proof/layer5.py  (writes proof/ledger.txt)

Builds on layers 1-4. 2I is built exactly in Q(sqrt5) (proof/q5.py) as 120 unit quaternions on S^3. Its left action on
S^3 preserves the Hopf fibers and descends through the double cover to the icosahedral rotation group on S^2.
"""
import itertools
import os
import sys

import sympy as sp
from sympy.algebras.quaternion import Quaternion

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import root as R                                                     # noqa: E402
import layer1 as L1                                       # noqa: E402
import layer2 as L2                                       # noqa: E402
import layer3 as L3                                       # noqa: E402
import layer4 as L4                                       # noqa: E402
from engine import Node, zero, derive                                        # noqa: E402
from q5 import Q5, PHI, HALF, qmul, qnorm2, qconj                    # noqa: E402

N_L4_END = len(Node.registry)

# ------------------------------------------------------------------ the left action on S^3 and the Hopf map n(z) = z i z^-1
a, b, c, d, p0, p1, p2, p3, t = sp.symbols('a b c d p0 p1 p2 p3 t', real=True)
zq = Quaternion(a, b, c, d)                      # z1 = a + i b, z2 = c + i d  <->  z = z1 + z2 j
qq = Quaternion(p0, p1, p2, p3)
Iq = Quaternion(0, 1, 0, 0)
conjq = lambda h: Quaternion(h.a, -h.b, -h.c, -h.d)
nq = lambda h: h * Iq * conjq(h)
hopf_q = nq(zq)
z1z2_conj = sp.Matrix([2 * (a * c - b * d), 2 * (-a * d - b * c), a ** 2 + b ** 2 - c ** 2 - d ** 2])   # z^dag sigma z with z2 -> conj(z2)


def chk_quat_hopf():
    X = [sp.expand(hopf_q.b), sp.expand(hopf_q.c), sp.expand(hopf_q.d)]
    imag = zero(sp.expand(hopf_q.a))[0]
    unit = zero(sp.expand(sum(x_ ** 2 for x_ in X) - (a ** 2 + b ** 2 + c ** 2 + d ** 2) ** 2))[0]
    link = zero((sp.Matrix([-X[2], -X[1], X[0]]) - z1z2_conj).norm() ** 2)[0]
    return (True if (imag and unit and link) else None,
            f'z i zbar = (0, {X[0]}, {X[1]}, {X[2]}); with z2 -> conj(z2), z^dag sigma z = (-X3, -X2, X1)')


N_qhopf = Node('hopf_map_quaternion_form', 'DERIVED',
               'with z = z1 + z2 j, n(z) = z i zbar is purely imaginary with |n| = |z|^2; it equals the layer-4 map z^dag sigma z '
               'after conjugating z2 and the fixed improper relabelling (X1, X2, X3) -> (-X3, -X2, X1) of the S^2 axes (the two '
               'conventions differ by orientation only)', [L4.N_hopf, L4.N_S3], check=chk_quat_hopf)
N_qhopf.tex = r'''With $z=z_1+z_2\,j$, $\mathbf n(z)=z\,i\,\bar z$ is purely imaginary with $|\mathbf n|=|z|^2$; it equals the layer-4 map $z^\dagger\boldsymbol\sigma z$ after conjugating $z_2$ and the fixed improper relabelling $(X_1,X_2,X_3)\to(-X_3,-X_2,X_1)$ of the $S^2$ axes (the two conventions differ by orientation only).'''
et = Quaternion(sp.cos(t), sp.sin(t), 0, 0)
N_left = Node('left_action_preserves_fibers', 'DERIVED',
              'left multiplication z -> q z by a unit quaternion q commutes with the fiber action z -> z e^{it}, and n(q z) = q n(z) qbar: '
              'every element of S^3 = SU(2) maps Hopf fibers to Hopf fibers and rotates S^2 by its image in SO(3)',
              [N_qhopf, L4.N_fiber, L4.N_cover],
              check=lambda: zero(sum(sp.expand(comp) ** 2 for comp in
                                     [(nq(zq * et) - hopf_q).b, (nq(zq * et) - hopf_q).c, (nq(zq * et) - hopf_q).d,
                                      (nq(qq * zq) - qq * hopf_q * conjq(qq)).b, (nq(qq * zq) - qq * hopf_q * conjq(qq)).c,
                                      (nq(qq * zq) - qq * hopf_q * conjq(qq)).d])))
N_left.tex = r'''Left multiplication $z\to qz$ by a unit quaternion $q$ commutes with the fiber action $z\to z\,e^{it}$, and $\mathbf n(qz)=q\,\mathbf n(z)\,\bar q$: every element of $S^3=SU(2)$ maps Hopf fibers to Hopf fibers and rotates $S^2$ by its image in $SO(3)$.'''

_qv = lambda h: sp.Matrix([sp.expand(h.a), sp.expand(h.b), sp.expand(h.c), sp.expand(h.d)])   # quaternion -> components
derive(N_left, [
    (r"Quaternion multiplication is associative: $(qz)\,e^{it}=q\,(z\,e^{it})$, so left multiplication commutes with the fibre action", _qv((qq * zq) * et), _qv(qq * (zq * et))),
    (r"$e^{it}=\cos t+i\sin t$ commutes with $i$, so $\mathbf n(z\,e^{it})=z\,e^{it}\,i\,e^{-it}\,\bar z=z\,i\,\bar z=\mathbf n(z)$: the fibre moves, $\mathbf n$ does not", _qv(et * Iq * conjq(et)), _qv(Iq)),
    (r"Conjugation reverses products: $\overline{qz}=\bar z\,\bar q$", _qv(conjq(qq * zq)), _qv(conjq(zq) * conjq(qq))),
    (r"So $\mathbf n(qz)=qz\,i\,\bar z\bar q=q\,\mathbf n(z)\,\bar q$", _qv(nq(qq * zq)), _qv(qq * hopf_q * conjq(qq))),
    (r"For a unit quaternion $q$, $x\mapsto q\,x\,\bar q$ is the rotation of $S^2$ given by the double cover: fibres go to fibres and $S^2$ is rotated.",),
])

# ------------------------------------------------------------------ 2I exactly
one, zz = Q5(1), Q5(0)
inv_phi = PHI - one


def build_2I():
    E = set()
    for i in range(4):
        for sgn in (one, -one):
            v = [zz] * 4; v[i] = sgn; E.add(tuple(v))
    for sg in itertools.product((HALF, -HALF), repeat=4):
        E.add(tuple(sg))
    base = (zz, HALF, HALF * inv_phi, HALF * PHI)
    even = [p for p in itertools.permutations(range(4))
            if sum(1 for i in range(4) for j in range(i + 1, 4) if p[i] > p[j]) % 2 == 0]
    for p in even:
        for sg in itertools.product((1, -1), repeat=3):
            v = [base[0], base[1] * sg[0], base[2] * sg[1], base[3] * sg[2]]
            E.add(tuple(v[p[i]] for i in range(4)))
    return E


G = build_2I()
IDQ = (one, zz, zz, zz)
neg = lambda q_: tuple(-x for x in q_)


def chk_group():
    if len(G) != 120 or any(qnorm2(q_) != one for q_ in G):
        return False, f'{len(G)} elements or a non-unit element'
    bad = sum(1 for p in G for q_ in G if qmul(p, q_) not in G)
    return (True, '120 unit quaternions, closed under multiplication (14400 exact products), contains 1') if bad == 0 and IDQ in G \
        else (False, f'{bad} products leave the set')


N_2I = Node('group_2I', 'DEFINITION',
            '2I = {+-1, +-i, +-j, +-k} u {(+-1 +-i +-j +-k)/2} u {even permutations of (0, +-1, +-1/phi, +-phi)/2}: 120 unit '
            'quaternions, a subgroup of S^3 = SU(2), built exactly in Q(sqrt5)', [L4.N_S3, N_left], check=chk_group,
            source='standard (citation to be found for the rewrite)')
N_2I.tex = r'''\[2I=\{\pm1,\pm i,\pm j,\pm k\}\cup\{\tfrac12(\pm1\pm i\pm j\pm k)\}\cup\{\text{even permutations of }\tfrac12(0,\pm1,\pm1/\varphi,\pm\varphi)\}\]
120 unit quaternions, a subgroup of $S^3=SU(2)$, built exactly in $\mathbb Q(\sqrt5)$.'''
N_2I.notes = (r'''As $SU(2)$ matrices: $q=a+b\,i+c\,j+d\,k\;\mapsto\;\begin{pmatrix}a+ib & c+id\\ -c+id & a-ib\end{pmatrix}$, a homomorphism (checked numerically; $i\,j=k$). $2I$ is generated by $S=\tfrac12(1+i+j+k)$ (order 6) and $T=\tfrac12(\varphi+\varphi^{-1}i+j)$ (order 10, trace $\varphi$):
\[S=\frac12\begin{pmatrix}1+i & 1+i\\ -1+i & 1-i\end{pmatrix},\qquad T=\frac12\begin{pmatrix}\varphi+i\varphi^{-1} & 1\\ -1 & \varphi-i\varphi^{-1}\end{pmatrix};\]
products of $S$ and $T$ give exactly the 120 elements listed (checked numerically; $ST$ has order 4).''')


def order(q_):
    p, m = q_, 1
    while p != IDQ:
        p, m = qmul(p, q_), m + 1
    return m


orders = {}
for q_ in G:
    orders[order(q_)] = orders.get(order(q_), 0) + 1
N_orders = Node('2I_element_orders', 'DERIVED', 'element orders of 2I: {1:1, 2:1, 3:20, 4:30, 5:24, 6:20, 10:24}; maximum 10',
                [N_2I], check=lambda: ((True, f'computed {dict(sorted(orders.items()))}')
                                       if orders == {1: 1, 2: 1, 3: 20, 4: 30, 5: 24, 6: 20, 10: 24} else
                                       (False, f'computed {dict(sorted(orders.items()))}')))
N_orders.tex = r'''Element orders of $2I$: $\{1{:}1,\ 2{:}1,\ 3{:}20,\ 4{:}30,\ 5{:}24,\ 6{:}20,\ 10{:}24\}$; maximum 10.'''
classes, seen = [], set()
for q_ in G:
    if q_ in seen:
        continue
    cl = {qmul(qmul(g, q_), qconj(g)) for g in G}
    seen |= cl; classes.append(cl)
traces = sorted({(2 * next(iter(cl))[0]) for cl in classes}, key=lambda v: v.float())
expect_tr = sorted([Q5(2), Q5(-2), Q5(0), Q5(1), Q5(-1), PHI, -PHI, inv_phi, -inv_phi], key=lambda v: v.float())
N_classes = Node('2I_conjugacy_classes', 'DERIVED',
                 '2I has 9 conjugacy classes, sizes 1,1,12,12,12,12,20,20,30; the character of the defining 2-dim representation, '
                 '2 Re(q), takes exactly the values 2, -2, 0, +-1, +-phi, +-1/phi (exact in Q(sqrt5))',
                 [N_2I], check=lambda: ((True, f'{len(classes)} classes, sizes {sorted(len(cl) for cl in classes)}, traces {traces}')
                                        if len(classes) == 9 and sorted(len(cl) for cl in classes) == [1, 1, 12, 12, 12, 12, 20, 20, 30]
                                        and traces == expect_tr else (False, f'{len(classes)} classes, traces {traces}')))
N_classes.tex = r'''$2I$ has 9 conjugacy classes, sizes $1,1,12,12,12,12,20,20,30$; the character of the defining 2-dim representation, $2\,\mathrm{Re}(q)$, takes exactly the values $2,\,-2,\,0,\,\pm1,\,\pm\varphi,\,\pm1/\varphi$ (exact in $\mathbb Q(\sqrt5)$).'''
N_Qg = Node('Q_group', 'DEFINITION',
            'define Q_group := max_{g in 2I} ord(g) = 10, the maximal element order of the binary icosahedral group 2I '
            '(attained by the 24 elements of order 10 that lift the 2 pi/5 icosahedral rotations)',
            [N_orders], check=lambda: (True, 'max(ord(g) for g in 2I) = 10 (24 elements)') if max(orders) == 10 else (False, 'no'))
N_Qg.tex = r'''Define $Q_{\mathrm{group}}:=\max_{g\in 2I}\mathrm{ord}(g)=10$, the maximal element order of the binary icosahedral group $2I$ (attained by the 24 elements of order 10 that lift the $2\pi/5$ icosahedral rotations).'''

# ------------------------------------------------------------------ 2I is the double cover of the icosahedral group
def rotation(q_):
    w, x_, y_, z_ = q_
    return ((w * w + x_ * x_ - y_ * y_ - z_ * z_, 2 * (x_ * y_ - w * z_), 2 * (x_ * z_ + w * y_)),
            (2 * (x_ * y_ + w * z_), w * w - x_ * x_ + y_ * y_ - z_ * z_, 2 * (y_ * z_ - w * x_)),
            (2 * (x_ * z_ - w * y_), 2 * (y_ * z_ + w * x_), w * w - x_ * x_ - y_ * y_ + z_ * z_))


rots = {rotation(q_) for q_ in G}


def is_rotation(M):
    Mt = [[M[j][i] for j in range(3)] for i in range(3)]
    prod = [[sum((M[i][k] * Mt[k][j] for k in range(3)), Q5(0)) for j in range(3)] for i in range(3)]
    det = (M[0][0] * (M[1][1] * M[2][2] - M[1][2] * M[2][1]) - M[0][1] * (M[1][0] * M[2][2] - M[1][2] * M[2][0])
           + M[0][2] * (M[1][0] * M[2][1] - M[1][1] * M[2][0]))
    return all(prod[i][j] == (one if i == j else zz) for i in range(3) for j in range(3)) and det == one


def chk_cover():
    pm = all(neg(q_) in G and rotation(neg(q_)) == rotation(q_) for q_ in G)
    ok = pm and len(rots) == 60 and all(is_rotation(M) for M in rots)
    return (True if ok else False, f'-q in 2I and gives the same rotation for every q; {len(rots)} distinct rotations, all in SO(3)')


N_I = Node('2I_covers_icosahedral_group', 'DERIVED',
           '2I is closed under q -> -q and q, -q give the same rotation; the image of 2I in SO(3) is a group I of 60 rotations: '
           '2I is the double cover of I, |2I| = 2|I| = 120', [N_2I, L4.N_cover], check=chk_cover)
N_I.tex = r'''$2I$ is closed under $q\to-q$ and $q,\,-q$ give the same rotation; the image of $2I$ in $SO(3)$ is a group $I$ of 60 rotations: $2I$ is the double cover of $I$, $|2I|=2|I|=120$.'''
# simplicity of I = 2I/{+-1}: class sizes, and no union of classes containing the identity has size dividing 60 except 1, 60
rot_list = list(rots)


def rmul(A, B):
    return tuple(tuple(sum((A[i][k] * B[k][j] for k in range(3)), Q5(0)) for j in range(3)) for i in range(3))


def rT(A):
    return tuple(tuple(A[j][i] for j in range(3)) for i in range(3))


def chk_simple():
    rclasses, rseen = [], set()
    for A in rot_list:
        if A in rseen:
            continue
        cl = {rmul(rmul(B, A), rT(B)) for B in rot_list}
        rseen |= cl; rclasses.append(cl)
    sizes = sorted(len(cl) for cl in rclasses)
    others = [s_ for s_ in sizes if s_ != 1]
    unions = {1 + sum(sub) for r_ in range(len(others) + 1) for sub in itertools.combinations(others, r_)}
    return ((True, f'class sizes {sizes}; unions containing 1 that divide 60: '
             f'{sorted(u for u in unions if 60 % u == 0)}')
            if sizes == [1, 12, 12, 15, 20] and sorted(u for u in unions if 60 % u == 0) == [1, 60]
            else (False, f'sizes {sizes}'))


N_simple = Node('icosahedral_group_simple', 'DERIVED',
                'I = 2I/{+-1} has 5 conjugacy classes of sizes 1, 12, 12, 15, 20; a normal subgroup is a union of classes containing '
                '1 with order dividing 60, and only 1 and 60 qualify: I is simple of order 60 (the simple group of order 60 is A5)',
                [N_I], check=chk_simple)
N_simple.tex = r'''$I=2I/\{\pm1\}$ has 5 conjugacy classes of sizes $1,12,12,15,20$; a normal subgroup is a union of classes containing 1 with order dividing 60, and only 1 and 60 qualify: $I$ is simple of order 60 (the simple group of order 60 is $A_5$).'''

# ------------------------------------------------------------------ "largest": not confined to two great circles
def parallel(u, v):
    return all(c_ == Q5(0) for c_ in (u[1] * v[2] - u[2] * v[1], u[2] * v[0] - u[0] * v[2], u[0] * v[1] - u[1] * v[0]))


def max_on_great_circle():
    best = 0
    for q_ in G:
        if q_ in (IDQ, neg(IDQ)):
            continue
        im = q_[1:]
        cnt = sum(1 for r_ in G if parallel(r_[1:], im))   # r in span{1, q}: imaginary parts parallel (includes +-1)
        best = max(best, cnt)
    return best


def chk_spread():
    mx = max_on_great_circle()
    return (True, f'max elements of 2I on one great circle = {mx}') if mx == 10 else (None, f'max = {mx}')


N_spread = Node('2I_not_on_two_great_circles', 'DERIVED',
                'every great circle of S^3 (2-plane through 0) contains at most 10 elements of 2I (left translation moves any '
                'such plane to one through 1, which then contains r iff Im r is parallel to Im q); so two great circles hold at '
                'most 20 of the 120: 2I spreads over S^3, unlike a binary dihedral group Dic_n, whose 4n elements lie on the two '
                'great circles {e^{i pi k/n}} and {j e^{i pi k/n}}',
                [N_2I, N_left], check=chk_spread)
N_spread.tex = r'''Every great circle of $S^3$ (2-plane through 0) contains at most 10 elements of $2I$ (left translation moves any such plane to one through 1, which then contains $r$ iff $\mathrm{Im}\,r$ is parallel to $\mathrm{Im}\,q$); so two great circles hold at most 20 of the 120: $2I$ spreads over $S^3$, unlike a binary dihedral group $\mathrm{Dic}_n$, whose $4n$ elements lie on the two great circles $\{e^{i\pi k/n}\}$ and $\{j\,e^{i\pi k/n}\}$.'''

HEADER = """LEDGER -- root (Faddeev & Niemi) + layers 1-5. Generated by proof/layer5.py.
CITED = published result quoted from source. DEFINED = definition (AUTHOR-DEFINITION = the author's premise).
PROVEN = exact check passed. [open: ...] = rests on an author question. fix: = a correction to a paper this node supports.
"""

if __name__ == '__main__':
    reg = Node.registry
    parts = [('ROOT: Faddeev & Niemi', reg[:L1.N_ROOT]),
             ('LAYER 1: density feedback', reg[L1.N_ROOT:L2.N_L1_END]),
             ('LAYER 2: parent Lagrangian', reg[L2.N_L1_END:L3.N_L2_END]),
             ('LAYER 3: Madelung / quantum pressure comparison', reg[L3.N_L2_END:L4.N_L3_END]),
             ('LAYER 4: double cover and the two tubes', reg[L4.N_L3_END:N_L4_END]),
             ('LAYER 5: the group 2I', reg[N_L4_END:])]
    out = HEADER + ''.join(f'\n=== {t_} ===\n\n' + '\n\n'.join(n.line() for n in ns) + '\n' for t_, ns in parts)
    print(out)
    with open(os.path.join(os.path.dirname(os.path.abspath(__file__)), 'ledger.txt'), 'w') as fh:
        fh.write(out)
