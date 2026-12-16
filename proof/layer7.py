"""Layer 7: the McKay correspondence for 2I.  Run:  python3.11 proof/layer7.py  (writes proof/ledger.txt)

Builds on layer 5 (2I, exact) and layer 6 (phi). The 9 irreducible characters of 2I are constructed exactly in Q(sqrt5): the symmetric
powers Sym^k of the defining 2-dim representation (k = 0..5), the Galois conjugates (sqrt5 -> -sqrt5) 2', 3' of Sym^1,
Sym^2, and 4' = 2 (x) 2' (Sym^3 has a rational character, so its conjugate is itself).
The McKay graph (tensor with the defining representation) is computed and checked against the affine E8 diagram.
The chain E8 > SU(5) > SM of Paper I's theorem is NOT in this layer.
"""
import os
import sys
from collections import deque

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import root as R                                                     # noqa: E402
import layer1 as L1                                       # noqa: E402
import layer2 as L2                                       # noqa: E402
import layer3 as L3                                       # noqa: E402
import layer4 as L4                                       # noqa: E402
import layer5 as L5                                       # noqa: E402
import layer6 as L6                                       # noqa: E402
from engine import Node                                              # noqa: E402
from q5 import Q5                                                    # noqa: E402

N_L6_END = len(Node.registry)
P1 = 'papers/main_paper1.tex'

# ------------------------------------------------------------------ the character table
classes = L5.classes
sizes = [len(c) for c in classes]
tr = [2 * next(iter(c))[0] for c in classes]                         # character of the defining rep on each class
gal = lambda v: Q5(v.a, -v.b)                                        # sqrt5 -> -sqrt5
sym = [[Q5(1)] * len(classes), list(tr)]
for k in range(1, 5):                                                # chi_{k+1} = t chi_k - chi_{k-1}  (Chebyshev U_k(t/2))
    sym.append([tr[i] * sym[k][i] - sym[k - 1][i] for i in range(len(classes))])
conj2 = [gal(v) for v in sym[1]]
chars = sym + [conj2, [gal(v) for v in sym[2]], [sym[1][i] * conj2[i] for i in range(len(classes))]]
names = ['1', '2', '3', '4', '5', '6', "2'", "3'", "4'"]
ident_cls = next(i for i, c in enumerate(classes) if L5.IDQ in c)
dims = [ch[ident_cls] for ch in chars]
inner = lambda x_, y_: sum((sizes[i] * x_[i] * y_[i] for i in range(len(classes))), Q5(0)) / 120


def chk_chars():
    gram = [[inner(x_, y_) for y_ in chars] for x_ in chars]
    ortho = all(gram[i][j] == (Q5(1) if i == j else Q5(0)) for i in range(9) for j in range(9))
    sumsq = sum((d_ * d_ for d_ in dims), Q5(0))
    return (True if ortho and sumsq == Q5(120) else False,
            f'dimensions {[str(d_) for d_ in dims]}; <chi_i, chi_j> = delta_ij for all 81 pairs: {ortho}; sum dim^2 = {sumsq}')


N_chars = Node('2I_irreducible_characters', 'DERIVED',
               'the 9 class functions Sym^k (k = 0..5, dims 1..6), the Galois conjugates 2\', 3\' of Sym^1, Sym^2, and 4\' = 2 (x) 2\' '
               'are orthonormal; with 9 classes and sum of dim^2 = 120 = |2I| they are all the irreducible characters of 2I',
               [L5.N_classes, L6.N_phi, L6.N_galois], check=chk_chars)
N_chars.tex = r'''The 9 class functions $\mathrm{Sym}^k$ ($k=0,\dots,5$, dims $1,\dots,6$), the Galois conjugates $2',\,3'$ of $\mathrm{Sym}^1,\ \mathrm{Sym}^2$, and $4'=2\otimes2'$ are orthonormal; with 9 classes and $\sum\dim^2=120=|2I|$ they are all the irreducible characters of $2I$.'''

# ------------------------------------------------------------------ the McKay graph
adj = [[inner([tr[i] * chars[a][i] for i in range(len(classes))], chars[b]) for b in range(9)] for a in range(9)]


def chk_mckay():
    A = [[(1 if adj[a][b] == Q5(1) else (0 if adj[a][b] == Q5(0) else None)) for b in range(9)] for a in range(9)]
    if any(v is None for row in A for v in row):
        return False, 'a multiplicity is not 0 or 1'
    sym_ok = all(A[a][b] == A[b][a] for a in range(9) for b in range(9)) and all(A[a][a] == 0 for a in range(9))
    edges = sum(A[a][b] for a in range(9) for b in range(a + 1, 9))
    seen, dq = {0}, deque([0])
    while dq:
        u = dq.popleft()
        for v in range(9):
            if A[u][v] and v not in seen:
                seen.add(v); dq.append(v)
    deg = [sum(row) for row in A]
    branch = [i for i in range(9) if deg[i] == 3]
    arms = []
    if len(branch) == 1:
        bnode = branch[0]
        for start in [v for v in range(9) if A[bnode][v]]:
            length, prev, cur = 1, bnode, start
            while deg[cur] == 2:
                nxt = next(v for v in range(9) if A[cur][v] and v != prev)
                prev, cur, length = cur, nxt, length + 1
            arms.append(length)
    null = all(2 * dims[a] == sum((dims[b] for b in range(9) if A[a][b]), Q5(0)) for a in range(9))
    ok = sym_ok and edges == 8 and len(seen) == 9 and len(branch) == 1 and sorted(arms) == [1, 2, 5] and null
    edge_list = [f'{names[a]}-{names[b]}' for a in range(9) for b in range(a + 1, 9) if A[a][b]]
    return (True if ok else False,
            f'edges {edge_list}; tree on 9 nodes: {edges == 8 and len(seen) == 9}; branch node {names[branch[0]] if branch else None} '
            f'with arms {sorted(arms)}; 2 d_i = sum of neighbour dims at every node: {null}')


N_mckay = Node('mckay_graph_is_affine_E8', 'DERIVED',
               'tensoring with the defining representation, 2 (x) rho_i = sum_j a_ij rho_j, gives a_ij in {0, 1} forming a tree on the '
               '9 irreducibles with one branch node (dim 6) and arms of lengths 1, 2, 5, and the dimensions satisfy 2 d_i = sum of '
               'neighbours (the affine null vector): the McKay graph of 2I is the affine Dynkin diagram E8^(1)',
               [N_chars], check=chk_mckay, source='J. McKay, Proc. Symp. Pure Math. 37, 183 (1980)')
N_mckay.tex = r'''Tensoring with the defining representation, $2\otimes\rho_i=\sum_j a_{ij}\,\rho_j$, gives $a_{ij}\in\{0,1\}$ forming a tree on the 9 irreducibles with one branch node (dim 6) and arms of lengths $1,2,5$, and the dimensions satisfy $2d_i=\sum$ of neighbours (the affine null vector): the McKay graph of $2I$ is the affine Dynkin diagram $E_8^{(1)}$.'''

HEADER = """LEDGER -- root (Faddeev & Niemi) + layers 1-7. Generated by proof/layer7.py.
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
             ('LAYER 6: group-theoretic origin of phi', reg[L6.N_L5_END:N_L6_END]),
             ('LAYER 7: McKay correspondence', reg[N_L6_END:])]
    out = HEADER + ''.join(f'\n=== {t_} ===\n\n' + '\n\n'.join(n.line() for n in ns) + '\n' for t_, ns in parts)
    print(out)
    with open(os.path.join(os.path.dirname(os.path.abspath(__file__)), 'ledger.txt'), 'w') as fh:
        fh.write(out)
