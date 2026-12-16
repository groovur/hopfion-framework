"""Layer 2: the parent Lagrangian of the density feedback.  Run:  python3.11 proof/layer2.py  (writes proof/ledger.txt)

Builds on root (Faddeev & Niemi) and layer 1 (density feedback). Source: Paper I, paragraph "The parent Lagrangian"
(l.1291-1312). The constant in front of the kinetic density is kept free here; Paper I sets it to phi^6 = lambda, which
needs the 2I layer.
"""
import os
import sys

import sympy as sp

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import root as R                                                     # noqa: E402
import layer1 as L1                                       # noqa: E402
from engine import Node, zero, derive                                        # noqa: E402

N_L1_END = len(Node.registry)
P1 = 'papers/main_paper1.tex'

# ------------------------------------------------------------------ sin^2 in the Hopf-map energy density
x, y, z = sp.symbols('x y z', real=True)
X = (x, y, z)
th = sp.Function('theta')(x, y, z)
vp = sp.Function('varphi')(x, y, z)
n = sp.Matrix([sp.cos(vp) * sp.sin(th), sp.sin(vp) * sp.sin(th), sp.cos(th)])          # FN parametrization (root)
dn2 = sum(n.diff(v).dot(n.diff(v)) for v in X)
grad2 = lambda q: sum(q.diff(v) ** 2 for v in X)
N_sin2 = Node('energy_density_sin2', 'DERIVED',
              'for n = (cos varphi sin theta, sin varphi sin theta, cos theta): (d n)^2 = |grad theta|^2 + sin^2 theta '
              '|grad varphi|^2 -- the factor sin^2 theta of the S^2 metric weights the phase winding in the FN energy density',
              [R.N_param], check=lambda: zero(dn2 - (grad2(th) + sp.sin(th) ** 2 * grad2(vp))))
N_sin2.tex = r'''For $\mathbf n=(\cos\varphi\sin\theta,\ \sin\varphi\sin\theta,\ \cos\theta)$: $(\partial\mathbf n)^2=|\nabla\theta|^2+\sin^2\theta\,|\nabla\varphi|^2$ — the factor $\sin^2\theta$ of the $S^2$ metric weights the phase winding in the FN energy density.'''

# ------------------------------------------------------------------ the parent Lagrangian
k, b, c, g = sp.symbols('k beta c g', positive=True)                 # k = |grad rho|^2 = (d n)^2 pointwise
L_kin = k / (c * (1 + b * k))
N_parent = Node('parent_lagrangian', 'AUTHOR-DEFINITION',
                'a field rho carries the suppression, with static kinetic density '
                'L_kin = |grad rho|^2 / (c (1 + beta |grad rho|^2)), where c > 0 is a scale constant; '
                'under the Hopf-fibration embedding of rho into n the gradient is identified as |grad rho|^2 -> (d n)^2. '
                'rho is a chameleon field (not purely scalar or tensor): kern = (d n)^2 plays the role of the local '
                'field energy density and 1/(1 + beta kern) is the screening factor',
                [L1.N_fb, N_sin2])
N_parent.tex = r'''A field $\rho$ carries the suppression, with static kinetic density
\[L_{\mathrm{kin}}=\frac{|\nabla\rho|^2}{c\,(1+\beta|\nabla\rho|^2)},\]
where $c>0$ is a scale constant; under the Hopf-fibration embedding of $\rho$ into $\mathbf n$ the gradient is identified as $|\nabla\rho|^2\to(\partial\mathbf n)^2$. $\rho$ is a chameleon field (not purely scalar or tensor): $\mathrm{kern}=(\partial\mathbf n)^2$ plays the role of the local field energy density and $1/(1+\beta\,\mathrm{kern})$ is the screening factor.'''
N_repro = Node('parent_gives_feedback', 'DERIVED',
               'with |grad rho|^2 = (d n)^2, L_kin = (1/(c g^2)) x the layer-1 feedback density g^2 (d n)^2/(1 + beta (d n)^2): '
               'the parent Lagrangian reproduces the invention up to the constant 1/(c g^2), with the same beta',
               [N_parent, L1.N_fb], check=lambda: zero(L_kin - (g ** 2 * k / (1 + b * k)) / (c * g ** 2)))
N_repro.tex = r'''With $|\nabla\rho|^2=(\partial\mathbf n)^2$, $L_{\mathrm{kin}}=\dfrac{1}{c\,g^2}\times$ the layer-1 feedback density $g^2(\partial\mathbf n)^2/(1+\beta(\partial\mathbf n)^2)$: the parent Lagrangian reproduces the invention up to the constant $1/(c\,g^2)$, with the same $\beta$.'''
N_bi = Node('parent_born_infeld_bound', 'DERIVED',
            'L_kin is bounded by 1/(c beta) and approaches it as |grad rho|^2 -> infinity (Born-Infeld-type saturation '
            'inherited from layer 1)',
            [N_repro, L1.N_sat], check=lambda: zero((1 / (c * b) - L_kin - 1 / (c * b * (1 + b * k))) ** 2
                                                    + (sp.limit(L_kin, k, sp.oo) - 1 / (c * b)) ** 2))
N_bi.tex = r'''$L_{\mathrm{kin}}$ is bounded by $1/(c\beta)$ and approaches it as $|\nabla\rho|^2\to\infty$ (Born–Infeld-type saturation, a consequence of the feedback form).'''


# ------------------------------------------------------------------ derivations (presentation; every step re-checked by derive())
_nth, _nvp = n.diff(th), n.diff(vp)
derive(N_sin2, [
    (r"Chain rule: $\partial_i\mathbf n=\theta_i\,\partial_\theta\mathbf n+\varphi_i\,\partial_\varphi\mathbf n$, with $|\partial_\theta\mathbf n|^2=1$", _nth.dot(_nth), 1),
    (r"$|\partial_\varphi\mathbf n|^2=\sin^2\theta$", _nvp.dot(_nvp), sp.sin(th) ** 2),
    (r"$\partial_\theta\mathbf n\cdot\partial_\varphi\mathbf n=0$", _nth.dot(_nvp), 0),
    (r"So $(\partial\mathbf n)^2=|\nabla\theta|^2+\sin^2\theta\,|\nabla\varphi|^2$", dn2, grad2(th) + sp.sin(th) ** 2 * grad2(vp)),
])
derive(N_repro, [
    (r"With $|\nabla\rho|^2=\kappa=(\partial\mathbf n)^2$: $\ L_{\mathrm{kin}}=\dfrac{\kappa}{c\,(1+\beta\kappa)}=\dfrac{1}{c\,g^2}\cdot\dfrac{g^2\kappa}{1+\beta\kappa}$", L_kin, (g ** 2 * k / (1 + b * k)) / (c * g ** 2)),
])
derive(N_bi, [
    (r"$\dfrac{1}{c\beta}-L_{\mathrm{kin}}=\dfrac{1}{c}\Big(\dfrac1\beta-\dfrac{\kappa}{1+\beta\kappa}\Big)=\dfrac{1}{c\,\beta\,(1+\beta\kappa)}>0$", 1 / (c * b) - L_kin, 1 / (c * b * (1 + b * k))),
    (r"As $|\nabla\rho|^2\to\infty$, $L_{\mathrm{kin}}\to\dfrac{1}{c\beta}$", sp.limit(L_kin, k, sp.oo), 1 / (c * b)),
])

HEADER = """LEDGER -- root (Faddeev & Niemi) + layers 1-2. Generated by proof/layer2.py.
CITED = published result quoted from source. DEFINED = definition (AUTHOR-DEFINITION = the author's premise).
PROVEN = exact check passed. [open: ...] = rests on an author question. fix: = a correction to a paper this node supports.
"""

if __name__ == '__main__':
    reg = Node.registry
    parts = [('ROOT: Faddeev & Niemi', reg[:L1.N_ROOT]),
             ('LAYER 1: density feedback', reg[L1.N_ROOT:N_L1_END]),
             ('LAYER 2: parent Lagrangian', reg[N_L1_END:])]
    out = HEADER + ''.join(f'\n=== {t_} ===\n\n' + '\n\n'.join(n.line() for n in ns) + '\n' for t_, ns in parts)
    print(out)
    with open(os.path.join(os.path.dirname(os.path.abspath(__file__)), 'ledger.txt'), 'w') as fh:
        fh.write(out)
