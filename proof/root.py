"""Root of the derivation graph: Faddeev & Niemi, and nothing else.  Run:  python3.11 proof/root.py  (writes ledger.txt)

Source text: proof/sources/faddeev_niemi_hep-th-9610193.tex = arXiv hep-th/9610193, "Knots and Particles" (the
preprint of Nature 387, 58 (1997), cited by Paper I as "Stable knot-like structures in classical field theory").
Line numbers below refer to that file. Quotes are from the preprint; the journal text may differ in wording.

CITED nodes are the published results. The DERIVED nodes check only that the paper's own equations are consistent
with each other (its eq. (ham2) follows from eq. (ham) with its stated parametrization; its scaling statement follows
from counting derivatives). Nothing from the framework is in this file.
"""
import os
import sys

import sympy as sp

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from engine import Node, zero, ledger, derive                                   # noqa: E402

SRC = 'proof/sources/faddeev_niemi_hep-th-9610193.tex'
REF = ('L. D. Faddeev and A. J. Niemi, Stable knot-like structures in classical field theory, Nature 387, 58 (1997), '
       'doi:10.1038/387058a0; preprint arXiv:hep-th/9610193')

# ------------------------------------------------------------------ cited content
N_map = Node('FN_field_and_hopf_invariant', 'CITED',
             'n(x) is a unit 3-vector, n -> n0 at large distance, so n maps compactified R^3 ~ S^3 -> S^2; these maps fall '
             'into classes pi_3(S^2) = Z labelled by the Hopf invariant Q_H = int F ^ A, with F = (dn ^ dn, n) and its '
             'preimage F* = dA* exact (eq. hopf)', source=f'{REF}; {SRC} l.252-289')
N_map.tex = r'''$\mathbf n(x)$ is a unit 3-vector, $\mathbf n\to\mathbf n_0$ at large distance, so $\mathbf n$ maps compactified $\mathbb R^3\simeq S^3\to S^2$; these maps fall into classes $\pi_3(S^2)=\mathbb Z$ labelled by the Hopf invariant $Q_{H}=\int F\wedge A$, with $F=(d\mathbf n\wedge d\mathbf n,\mathbf n)$ and its preimage $F^*=dA^*$ exact (eq. hopf).'''
N_H = Node('FN_hamiltonian', 'CITED',
           'H = E2 + E4 = int d^3x [ g^2 (d_mu n)^2 + e^2 F^2 ] (eq. ham)', [N_map], source=f'{SRC} l.291-298')
N_H.tex = r'''\[H=E_2+E_4=\int d^3x\,\bigl[\,g^2(\partial_\mu\mathbf n)^2+e^2F^2\,\bigr]\] (eq. ham)'''
N_VK = Node('FN_energy_bound', 'CITED',
            'H >= c |Q_H|^(3/4) (Vakulenko-Kapitanski, Dokl. Akad. Nauk USSR 248 (1979) 810; constant c not given)',
            [N_H], source=f'{SRC} l.305-307, 702-703')
N_VK.tex = r'''$H\ge c\,|Q_{H}|^{3/4}$ (Vakulenko–Kapitanski, Dokl. Akad. Nauk USSR 248 (1979) 810; constant $c$ not given).'''
N_scale = Node('FN_scaling_virial', 'CITED',
               'under x -> rho x, E2 -> rho E2 and E4 -> rho^-1 E4, so finite-energy solutions obey E2 = E4 (eq. virial)',
               [N_H], source=f'{SRC} l.309-324')
N_scale.tex = r'''Under $x\to\rho x$, $E_2\to\rho E_2$ and $E_4\to\rho^{-1}E_4$, so finite-energy solutions obey $E_2=E_4$ (eq. virial).'''
N_param = Node('FN_parametrization', 'CITED',
               'n = (cos varphi sin theta, sin varphi sin theta, cos theta), varphi = -arctan(V/U), theta = 2 arctan sqrt(U^2+V^2); '
               'then H = int 4g^2/(1+U^2+V^2)^2 (dU^2 + dV^2) + 16 e^2/(1+U^2+V^2)^4 (d_mu U d_nu V - d_nu U d_mu V)^2 (eq. ham2)',
               [N_H], source=f'{SRC} l.365-383')
N_param.tex = r'''$\mathbf n=(\cos\varphi\sin\theta,\ \sin\varphi\sin\theta,\ \cos\theta)$, $\varphi=-\arctan(V/U)$, $\theta=2\arctan\sqrt{U^2+V^2}$; then
\[H=\int\frac{4g^2}{(1+U^2+V^2)^2}\,(dU^2+dV^2)+\frac{16\,e^2}{(1+U^2+V^2)^4}\,(\partial_\mu U\,\partial_\nu V-\partial_\nu U\,\partial_\mu V)^2\] (eq. ham2)'''
N_vortex = Node('FN_vortex_structure', 'CITED',
                'vacuum n0 at the north pole (theta ~ 0) outside the vortex, the core at the south pole (theta = pi); on a '
                'cross-sectional plane varphi winds by 2 pi around the core (footnote: more generally 2 pi n, only n = +-1 '
                'considered); vortex <-> antivortex by varphi -> -varphi or by north <-> south pole (Z -> 1/Z), Q_H -> -Q_H',
                [N_param], source=f'{SRC} l.385-447')
N_vortex.tex = r'''Vacuum $\mathbf n_0$ at the north pole ($\theta\approx0$) outside the vortex, the core at the south pole ($\theta=\pi$); on a cross-sectional plane $\varphi$ winds by $2\pi$ around the core (footnote: more generally $2\pi n$, only $n=\pm1$ considered); vortex $\leftrightarrow$ antivortex by $\varphi\to-\varphi$ or by north $\leftrightarrow$ south pole ($Z\to1/Z$), $Q_{H}\to-Q_{H}$.'''
N_unknot = Node('FN_unknot', 'CITED',
                'unknot vortex Q_H = +-1: axisymmetric ansatz varphi = varphi(r, z) + phi, theta = theta(r, z) on the half-plane '
                'r >= 0; solution even in z; numerical Hopf invariant 0.999996; g* ~ 0.24 at e = 1',
                [N_vortex], source=f'{SRC} l.511-551, 719-724')
N_unknot.tex = r'''Unknot vortex $Q_{H}=\pm1$: axisymmetric ansatz $\varphi=\varphi(r,z)+\phi$, $\theta=\theta(r,z)$ on the half-plane $r\ge0$; solution even in $z$; numerical Hopf invariant $0.999996$; $g^*\approx0.24$ at $e=1$.'''
N_trefoil = Node('FN_trefoil', 'CITED',
                 'trefoil vortex Q_H = +-3 on a 21^3 lattice; tentative (lattice too coarse, stated by the authors); g* ~ 1.3',
                 [N_vortex], source=f'{SRC} l.554-595, 747-748')
N_trefoil.tex = r'''Trefoil vortex $Q_{H}=\pm3$ on a $21^3$ lattice; tentative (lattice too coarse, stated by the authors); $g^*\approx1.3$.'''

# ------------------------------------------------------------------ internal consistency of the cited equations
x, y, z, r_ = sp.symbols('x y z rho', positive=True)
X = (x, y, z)
U = sp.Function('U')(x, y, z)
V = sp.Function('V')(x, y, z)
w2 = U ** 2 + V ** 2
# with varphi = -arctan(V/U), theta = 2 arctan sqrt(w2): cos varphi sin theta = 2U/(1+w2), sin varphi sin theta = -2V/(1+w2)
n = sp.Matrix([2 * U / (1 + w2), -2 * V / (1 + w2), (1 - w2) / (1 + w2)])
uu, vv = sp.symbols('u', positive=True), sp.symbols('v', real=True)       # pointwise identity on the U > 0 branch
ww = uu ** 2 + vv ** 2
th = 2 * sp.atan(sp.sqrt(ww))
vp = -sp.atan(vv / uu)
n_param = sp.Matrix([sp.cos(vp) * sp.sin(th), sp.sin(vp) * sp.sin(th), sp.cos(th)])
n_point = sp.Matrix([2 * uu / (1 + ww), -2 * vv / (1 + ww), (1 - ww) / (1 + ww)])


def chk_n():
    return zero((n_param - n_point).norm() ** 2 + (n_point.dot(n_point) - 1) ** 2)


N_rat = Node('FN_parametrization_rational_form', 'DERIVED',
             'the stated parametrization is n = (2U, -2V, 1-U^2-V^2)/(1+U^2+V^2), a unit vector (inverse stereographic map, '
             'valid where U > 0 for the arctan branch)', [N_param], check=chk_n)
N_rat.tex = r'''The stated parametrization is $\mathbf n=(2U,\,-2V,\,1-U^2-V^2)/(1+U^2+V^2)$, a unit vector (inverse stereographic map, valid where $U>0$ for the $\arctan$ branch).'''
E2_dens = sum(n.diff(v).dot(n.diff(v)) for v in X)
dU = [U.diff(v) for v in X]
dV = [V.diff(v) for v in X]
N_E2 = Node('FN_E2_in_UV', 'DERIVED',
            '(d n)^2 = 4 (dU^2 + dV^2)/(1+U^2+V^2)^2: the E2 term of eq. ham2 follows from eq. ham',
            [N_rat], check=lambda: zero(E2_dens - 4 * sum(a ** 2 + b ** 2 for a, b in zip(dU, dV)) / (1 + w2) ** 2))
N_E2.tex = r'''$(\partial\mathbf n)^2=4\,(dU^2+dV^2)/(1+U^2+V^2)^2$: the $E_2$ term of eq. ham2 follows from eq. ham.'''
pairs = [(0, 1), (0, 2), (1, 2)]
Fmn = {p: n.dot(n.diff(X[p[0]]).cross(n.diff(X[p[1]]))) for p in pairs}
J = {p: dU[p[0]] * dV[p[1]] - dU[p[1]] * dV[p[0]] for p in pairs}
N_E4 = Node('FN_E4_in_UV', 'DERIVED',
            'F_mn = (d_m n x d_n n, n) = +-4 (d_m U d_n V - d_n U d_m V)/(1+U^2+V^2)^2, so F^2 carries 16/(1+U^2+V^2)^4: the E4 '
            'term of eq. ham2 follows from eq. ham (same pair counting on both sides)',
            [N_rat], check=lambda: zero(sum((Fmn[p] ** 2 - 16 * J[p] ** 2 / (1 + w2) ** 4) ** 2 for p in pairs)))
N_E4.tex = r'''$F_{mn}=(\partial_m\mathbf n\times\partial_n\mathbf n,\mathbf n)=\pm4\,(\partial_mU\,\partial_nV-\partial_nU\,\partial_mV)/(1+U^2+V^2)^2$, so $F^2$ carries $16/(1+U^2+V^2)^4$: the $E_4$ term of eq. ham2 follows from eq. ham (same pair counting on both sides).'''
s = sp.symbols('s', positive=True)
N_deg = Node('FN_scaling_from_derivative_count', 'DERIVED',
             'derivative count: (d n)^2 has 2 derivatives, F^2 has 4; with d^3x ~ rho^3 and d ~ rho^-1, E2 ~ rho^(3-2) = rho '
             'and E4 ~ rho^(3-4) = rho^-1; E(rho) = rho E2 + E4/rho is stationary at rho = 1 iff E2 = E4',
             [N_scale, N_E2, N_E4],
             check=lambda: zero((s ** 3 * s ** -2 - s) ** 2 + (s ** 3 * s ** -4 - 1 / s) ** 2
                                + (sp.diff(s * sp.Symbol('E2') + sp.Symbol('E4') / s, s).subs(s, 1)
                                   - (sp.Symbol('E2') - sp.Symbol('E4'))) ** 2))
N_deg.tex = r'''Derivative count: $(\partial\mathbf n)^2$ has 2 derivatives, $F^2$ has 4; with $d^3x\sim\rho^3$ and $\partial\sim\rho^{-1}$, $E_2\sim\rho^{3-2}=\rho$ and $E_4\sim\rho^{3-4}=\rho^{-1}$; $E(\rho)=\rho E_2+E_4/\rho$ is stationary at $\rho=1$ iff $E_2=E_4$.'''


# ------------------------------------------------------------------ derivations (presentation; every step re-checked by derive())
_x = X[0]
derive(N_E2, [
    (r"$\mathbf n=\dfrac{(2U,\,-2V,\,1-w)}{1+w}$, $w=U^2+V^2$. Quotient rule, e.g. $\partial_xn_1=\dfrac{2\big[U_x(1+w)-U\,w_x\big]}{(1+w)^2}$, $w_x=2(UU_x+VV_x)$",
     n[0].diff(_x), 2 * (U.diff(_x) * (1 + w2) - U * 2 * (U * U.diff(_x) + V * V.diff(_x))) / (1 + w2) ** 2),
    (r"Collecting the three components: $|\partial_x\mathbf n|^2=\dfrac{4\,(U_x^2+V_x^2)}{(1+w)^2}$", n.diff(_x).dot(n.diff(_x)), 4 * (U.diff(_x) ** 2 + V.diff(_x) ** 2) / (1 + w2) ** 2),
    (r"Summing the three directions: $(\partial\mathbf n)^2=\dfrac{4\,(\partial U^2+\partial V^2)}{(1+U^2+V^2)^2}$, the $E_2$ term of eq. ham2.",),
])
derive(N_E4, [
    (r"$F_{xy}=\mathbf n\cdot(\partial_x\mathbf n\times\partial_y\mathbf n)=-\dfrac{4\,(U_xV_y-U_yV_x)}{(1+U^2+V^2)^2}$ (the sign is the orientation of the map)",
     Fmn[(0, 1)], -4 * J[(0, 1)] / (1 + w2) ** 2),
    (r"The same holds for $(x,z)$ and $(y,z)$, so $F_{mn}^2=\dfrac{16\,(\partial_mU\,\partial_nV-\partial_nU\,\partial_mV)^2}{(1+U^2+V^2)^4}$, the $E_4$ term of eq. ham2.",
     Fmn[(1, 2)] ** 2, 16 * J[(1, 2)] ** 2 / (1 + w2) ** 4),
])
_E2s, _E4s = sp.symbols('E2 E4', positive=True)
derive(N_deg, [
    (r"Substitute $x=\rho x'$: $d^3x=\rho^3d^3x'$ and $\partial=\rho^{-1}\partial'$. $(\partial\mathbf n)^2$ has two derivatives: $E_2\to\rho^{3}\rho^{-2}E_2=\rho E_2$", s ** 3 * s ** -2, s),
    (r"$F^2$ has four: $E_4\to\rho^{3}\rho^{-4}E_4=E_4/\rho$", s ** 3 * s ** -4, 1 / s),
    (r"$\dfrac{d}{d\rho}\Big(\rho E_2+\dfrac{E_4}{\rho}\Big)\Big|_{\rho=1}=E_2-E_4$: stationary iff $E_2=E_4$", sp.diff(s * _E2s + _E4s / s, s).subs(s, 1), _E2s - _E4s),
])

HEADER = """ROOT LEDGER -- Faddeev & Niemi only. Generated by proof/root.py.
CITED = published result, quoted from the source with its location (established; not re-proved here).
PROVEN = exact check that the paper's own equations are mutually consistent.
"""

if __name__ == '__main__':
    out = HEADER + '\n' + ledger() + '\n'
    print(out)
    with open(os.path.join(os.path.dirname(os.path.abspath(__file__)), 'ledger.txt'), 'w') as fh:
        fh.write(out)
