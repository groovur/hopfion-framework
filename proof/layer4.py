"""Layer 4: the double cover and the two tubes.  Run:  python3.11 proof/layer4.py  (writes proof/ledger.txt)

Builds on root (Faddeev & Niemi), layer 1 (density feedback), layer 2 (parent Lagrangian). The Hopf map is written on
S^3 = SU(2) = unit quaternions; the double cover SU(2) -> SO(3) halves angles; every level torus of the Hopf fibration
bounds two linked solid tubes. Author (2026-10-24): the second tube IS the complementary tube.
"""
import os
import sys

import sympy as sp
from sympy.algebras.quaternion import Quaternion

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import root as R                                                     # noqa: E402
import layer1 as L1                                       # noqa: E402
import layer2 as L2                                       # noqa: E402
import layer3 as L3                                       # noqa: E402
from engine import Node, zero, derive                                        # noqa: E402

N_L3_END = len(Node.registry)

# ------------------------------------------------------------------ S^3 and the Hopf map
eta, x1, x2, t, e0, al = sp.symbols('eta xi1 xi2 t eta0 alpha', real=True)
c_, s_ = sp.cos(eta), sp.sin(eta)
u1, v1, u2, v2 = c_ * sp.cos(x1), c_ * sp.sin(x1), s_ * sp.cos(x2), s_ * sp.sin(x2)    # z1 = u1 + i v1, z2 = u2 + i v2
N_S3 = Node('S3_coordinates', 'DEFINITION',
            'S^3 = SU(2) = unit quaternions: z = (z1, z2) = (cos eta e^{i xi1}, sin eta e^{i xi2}), eta in [0, pi/2]',
            check=lambda: zero(u1 ** 2 + v1 ** 2 + u2 ** 2 + v2 ** 2 - 1), source='standard')
N_S3.tex = r'''$S^3=SU(2)=$ unit quaternions: $z=(z_1,z_2)=(\cos\eta\,e^{i\xi_1},\ \sin\eta\,e^{i\xi_2})$, $\eta\in[0,\pi/2]$.'''
hopf = sp.Matrix([2 * (u1 * u2 + v1 * v2), 2 * (u1 * v2 - v1 * u2), u1 ** 2 + v1 ** 2 - u2 ** 2 - v2 ** 2])   # z^dag sigma z
fn_form = sp.Matrix([sp.cos(x2 - x1) * sp.sin(2 * eta), sp.sin(x2 - x1) * sp.sin(2 * eta), sp.cos(2 * eta)])
N_hopf = Node('hopf_map_is_FN_field', 'DERIVED',
              'n = z^dag sigma z = (cos varphi sin theta, sin varphi sin theta, cos theta) with theta = 2 eta, varphi = xi2 - xi1: '
              'the Hopf map gives exactly the FN parametrization, with the S^2 polar angle twice the S^3 angle',
              [N_S3, R.N_param], check=lambda: zero((hopf - fn_form).norm() ** 2))
N_hopf.tex = r'''$\mathbf n=z^\dagger\boldsymbol\sigma z=(\cos\varphi\sin\theta,\ \sin\varphi\sin\theta,\ \cos\theta)$ with $\theta=2\eta$, $\varphi=\xi_2-\xi_1$: the Hopf map gives exactly the FN parametrization, with the $S^2$ polar angle twice the $S^3$ angle.'''
N_fiber = Node('hopf_fibers', 'DERIVED',
               'moving xi1 and xi2 together (the U(1) fiber) leaves n fixed; only the relative phase xi2 - xi1 reaches S^2',
               [N_hopf], check=lambda: zero((fn_form.subs({x1: x1 + t, x2: x2 + t}) - fn_form).norm() ** 2))
N_fiber.tex = r'''Moving $\xi_1$ and $\xi_2$ together (the $U(1)$ fiber) leaves $\mathbf n$ fixed; only the relative phase $\xi_2-\xi_1$ reaches $S^2$.'''

# ------------------------------------------------------------------ the double cover
q = Quaternion(sp.cos(al / 2), 0, 0, sp.sin(al / 2))
rot = q * Quaternion(0, 1, 0, 0) * q.inverse()
N_cover = Node('double_cover', 'DERIVED',
               'SU(2) -> SO(3) is 2-to-1: the unit quaternion cos(alpha/2) + sin(alpha/2) k rotates space by alpha (and -q gives the '
               'same rotation); angles halve going up, as theta = 2 eta does for the Hopf map',
               [N_S3, N_hopf], check=lambda: zero((sp.Matrix([rot.b, rot.c, rot.d]) - sp.Matrix([sp.cos(al), sp.sin(al), 0])).norm() ** 2
                                                  + (sp.Matrix([(-q * Quaternion(0, 1, 0, 0) * (-q).inverse()).b - rot.b])).norm() ** 2))
N_cover.tex = r'''$SU(2)\to SO(3)$ is 2-to-1: the unit quaternion $\cos(\alpha/2)+\sin(\alpha/2)\,k$ rotates space by $\alpha$ (and $-q$ gives the same rotation); angles halve going up, as $\theta=2\eta$ does for the Hopf map.'''

# ------------------------------------------------------------------ the two tubes
emb = sp.Matrix([u1, v1, u2, v2])
Jm = emb.jacobian([eta, x1, x2])
gram = sp.simplify(Jm.T * Jm)
N_vol = Node('S3_volume_element', 'DERIVED',
             'S^3 metric diag(1, cos^2 eta, sin^2 eta); volume element sin eta cos eta',
             [N_S3], check=lambda: zero((gram - sp.diag(1, c_ ** 2, s_ ** 2)).norm() ** 2 + (gram.det() - (s_ * c_) ** 2) ** 2))
N_vol.tex = r'''$S^3$ metric $\mathrm{diag}(1,\cos^2\eta,\sin^2\eta)$; volume element $\sin\eta\cos\eta$.'''
Vin = 4 * sp.pi ** 2 * sp.integrate(s_ * c_, (eta, 0, e0))
Vtot = 4 * sp.pi ** 2 * sp.integrate(s_ * c_, (eta, 0, sp.pi / 2))
N_tubes = Node('inner_outer_tubes', 'DERIVED',
               'the level torus eta = eta0 bounds two solid tubes: inner (eta < eta0, around the fiber z2 = 0), volume fraction '
               'sin^2 eta0, and outer (eta > eta0, around the fiber z1 = 0), volume fraction cos^2 eta0; total volume 2 pi^2',
               [N_vol, N_fiber], check=lambda: zero((Vtot - 2 * sp.pi ** 2) ** 2 + (Vin / Vtot - sp.sin(e0) ** 2) ** 2))
N_tubes.tex = r'''The level torus $\eta=\eta_0$ bounds two solid tubes: inner ($\eta<\eta_0$, around the fiber $z_2=0$), volume fraction $\sin^2\eta_0$, and outer ($\eta>\eta_0$, around the fiber $z_1=0$), volume fraction $\cos^2\eta_0$; total volume $2\pi^2$.'''
stereo = lambda P: sp.Matrix([P[0], P[1], P[2]]) / (1 + P[3])


def chk_link():
    inner_img = sp.simplify(stereo(emb.subs(eta, 0)))
    outer_img = sp.simplify(stereo(emb.subs(eta, sp.pi / 2)))
    wind = sp.integrate(sp.simplify(sp.diff(sp.atan2(inner_img[1], inner_img[0]), x1)), (x1, 0, 2 * sp.pi)) / (2 * sp.pi)
    ok = (zero((inner_img - sp.Matrix([sp.cos(x1), sp.sin(x1), 0])).norm())[0]
          and zero(outer_img[0] ** 2 + outer_img[1] ** 2)[0] and zero(wind - 1)[0])
    return (True if ok else None, f'inner core -> {list(inner_img)}; outer core -> {list(outer_img)}; winding = {wind}')


N_link = Node('tube_cores_link', 'DERIVED',
              'stereographic projection sends the inner core to the unit circle and the outer core onto the z-axis; the circle winds '
              'once around the axis: the two tube cores are linked once', [N_tubes], check=chk_link)
N_link.tex = r'''Stereographic projection sends the inner core to the unit circle and the outer core onto the $z$-axis; the circle winds once around the axis: the two tube cores are linked once.'''
N_interface = Node('tube_interface', 'DERIVED',
                   'the interface torus has area 4 pi^2 sin eta0 cos eta0, largest at eta0 = pi/4 (the Clifford torus, theta = pi/2)',
                   [N_tubes], check=lambda: zero((sp.diff(Vin, e0) - 4 * sp.pi ** 2 * sp.sin(e0) * sp.cos(e0)) ** 2
                                                 + sp.diff(sp.sin(e0) * sp.cos(e0), e0).subs(e0, sp.pi / 4) ** 2))
N_interface.tex = r'''The interface torus has area $4\pi^2\sin\eta_0\cos\eta_0$, largest at $\eta_0=\pi/4$ (the Clifford torus, $\theta=\pi/2$).'''
N_Q = Node('Q_DFH_label', 'AUTHOR-DEFINITION',
           'Q_DFH labels the density-feedback Hopfion; it is distinct from the Faddeev-Niemi Hopf invariant Q_H. '
           'Because the Q_H = 1 Hopf field partitions S^3 into two linked complementary solid tubes (inner and outer), '
           'counting both tubes assigns the label Q_DFH = 2 to Q_H = 1 (and Q_DFH = 0 to the structured vacuum). '
           'Q_DFH is a two-tube sector label, not a different value of the Hopf invariant',
           [R.N_map, N_tubes, N_link])
N_Q.tex = r'''$Q_{DFH}$ labels the density-feedback Hopfion; it is distinct from the Faddeev–Niemi Hopf invariant $Q_H$. Because the $Q_H=1$ Hopf field partitions $S^3$ into two linked complementary solid tubes (inner and outer), counting both tubes assigns the label $Q_{DFH}=2$ to $Q_H=1$ (and $Q_{DFH}=0$ to the structured vacuum). $Q_{DFH}$ is a two-tube sector label, not a different value of the Hopf invariant.'''
N_second = Node('second_tube_is_complementary', 'AUTHOR-DEFINITION',
                'topologically, any Q_H = 1 Hopf map S^3 -> S^2 necessarily partitions S^3 into two linked complementary solid tubes '
                '(a single unlinked ring has Q_H = 0 and collapses to E = 0 by Derrick scaling); the author-defined identification '
                'here is equating the "second tube" of the Q_DFH = 2 label with that complementary outer Heegaard tube bounded by '
                'the same Hopf level torus (distinct from two separate spatial cores or the spatial energy-density profile)',
                [N_tubes, N_link, N_Q])
N_second.tex = r'''Topologically, any $Q_H=1$ Hopf map $S^3\to S^2$ necessarily partitions $S^3$ into two linked complementary solid tubes (a single unlinked ring has $Q_H=0$ and collapses to $E=0$ by Derrick scaling); the author-defined identification here is equating the ``second tube'' of the $Q_{DFH}=2$ label with that complementary outer Heegaard tube bounded by the same Hopf level torus (distinct from two separate spatial cores or the spatial energy-density profile).'''

# ------------------------------------------------------------------ what the double cover does to sin^2 (and sin^4)
fin, fout = sp.sin(eta) ** 2, sp.cos(eta) ** 2
N_sin2 = Node('sin2_is_tube_product', 'DERIVED',
              'pointwise, sin^2 theta = 4 sin^2 eta cos^2 eta = 4 x (inner-tube fraction) x (outer-tube fraction) of the level torus '
              'through that point: the base sin^2 factorises into one factor per tube; maximal on the interface (Clifford) torus',
              [N_tubes, N_link, N_cover, L2.N_sin2], check=lambda: zero(sp.sin(2 * eta) ** 2 - 4 * fin * fout))
N_sin2.tex = r'''Pointwise, $\sin^2\theta=4\sin^2\eta\cos^2\eta=4\times$ (inner-tube fraction) $\times$ (outer-tube fraction) of the level torus through that point: the base $\sin^2$ factorises into one factor per tube; maximal on the interface (Clifford) torus.'''
N_sin4 = Node('sin4_is_tube_product_squared', 'DERIVED',
              'sin^4 theta = 16 (sin^2 eta cos^2 eta)^2 = 16 (inner fraction x outer fraction)^2: the square of the two-tube product',
              [N_sin2], check=lambda: zero(sp.sin(2 * eta) ** 4 - 16 * (fin * fout) ** 2))
N_sin4.tex = r'''$\sin^4\theta=16\,(\sin^2\eta\cos^2\eta)^2=16\,(\text{inner fraction}\times\text{outer fraction})^2$: the square of the two-tube product.'''

# ------------------------------------------------------------------ the parent Lagrangian's numerator in tube variables
x, y, z = sp.symbols('x y z', real=True)
X = (x, y, z)
E = sp.Function('eta')(x, y, z)
A1 = sp.Function('xi1')(x, y, z)
A2 = sp.Function('xi2')(x, y, z)
U1, V1, U2, V2 = sp.cos(E) * sp.cos(A1), sp.cos(E) * sp.sin(A1), sp.sin(E) * sp.cos(A2), sp.sin(E) * sp.sin(A2)
nfield = sp.Matrix([2 * (U1 * U2 + V1 * V2), 2 * (U1 * V2 - V1 * U2), U1 ** 2 + V1 ** 2 - U2 ** 2 - V2 ** 2])
g2 = lambda f_: sum(f_.diff(v) ** 2 for v in X)
dn2 = sum(nfield.diff(v).dot(nfield.diff(v)) for v in X)
N_num = Node('numerator_in_tube_variables', 'DERIVED',
             'the parent Lagrangian numerator (d n)^2 = 4 [ |grad eta|^2 + sin^2 eta cos^2 eta |grad (xi2 - xi1)|^2 ]: the relative '
             'phase of the two tubes, weighted by the product of their squares; the common (fiber) phase does not enter',
             [N_sin2, L2.N_parent, N_fiber],
             check=lambda: zero(sp.expand_trig(dn2 - 4 * (g2(E) + sp.sin(E) ** 2 * sp.cos(E) ** 2 * g2(A2 - A1)))))
N_num.tex = r'''The parent Lagrangian numerator $(\partial\mathbf n)^2=4\bigl[\,|\nabla\eta|^2+\sin^2\eta\cos^2\eta\,|\nabla(\xi_2-\xi_1)|^2\,\bigr]$: the relative phase of the two tubes, weighted by the product of their squares; the common (fiber) phase does not enter.'''
dz2 = sum(g2(c) for c in (U1, V1, U2, V2))
dz2_closed = g2(E) + sp.cos(E) ** 2 * g2(A1) + sp.sin(E) ** 2 * g2(A2)
Aconn = [U1 * V1.diff(v) - V1 * U1.diff(v) + U2 * V2.diff(v) - V2 * U2.diff(v) for v in X]
Aclosed = [sp.cos(E) ** 2 * A1.diff(v) + sp.sin(E) ** 2 * A2.diff(v) for v in X]
N_conn = Node('hopf_connection', 'DERIVED',
              'A = Im(z^dag grad z) = cos^2 eta grad xi1 + sin^2 eta grad xi2, and |dz|^2 = |grad eta|^2 + cos^2 eta |grad xi1|^2 '
              '+ sin^2 eta |grad xi2|^2', [N_S3],
              check=lambda: zero(sum((a - b) ** 2 for a, b in zip(Aconn, Aclosed)) + (dz2 - dz2_closed) ** 2))
N_conn.tex = r'''$A=\mathrm{Im}(z^\dagger\nabla z)=\cos^2\eta\,\nabla\xi_1+\sin^2\eta\,\nabla\xi_2$, and $|dz|^2=|\nabla\eta|^2+\cos^2\eta\,|\nabla\xi_1|^2+\sin^2\eta\,|\nabla\xi_2|^2$.'''
N_horiz = Node('numerator_is_horizontal', 'DERIVED',
               '(d n)^2 = 4 (|dz|^2 - |A|^2): the numerator is the S^3 gradient energy with the fiber (U(1)) part removed',
               [N_num, N_conn],
               check=lambda: zero(sp.expand(dz2_closed - sum(c ** 2 for c in Aclosed)
                                            - (g2(E) + sp.sin(E) ** 2 * sp.cos(E) ** 2 * g2(A2 - A1)))))
N_horiz.tex = r'''$(\partial\mathbf n)^2=4\,(|dz|^2-|A|^2)$: the numerator is the $S^3$ gradient energy with the fiber ($U(1)$) part removed.'''


# ------------------------------------------------------------------ derivations (presentation; every step re-checked by derive())
_z1b_z2 = (u1 - sp.I * v1) * (u2 + sp.I * v2)                         # conj(z1) z2
derive(N_hopf, [
    (r"$\mathbf n=z^\dagger\boldsymbol\sigma z=\big(2\,\mathrm{Re}(\bar z_1z_2),\ 2\,\mathrm{Im}(\bar z_1z_2),\ |z_1|^2-|z_2|^2\big)$",
     hopf, sp.Matrix([2 * sp.re(sp.expand(_z1b_z2)), 2 * sp.im(sp.expand(_z1b_z2)), u1 ** 2 + v1 ** 2 - u2 ** 2 - v2 ** 2])),
    (r"$\bar z_1z_2=\cos\eta\sin\eta\,e^{i(\xi_2-\xi_1)}=\tfrac12\sin2\eta\,e^{i(\xi_2-\xi_1)}$", _z1b_z2, sp.sin(2 * eta) / 2 * sp.exp(sp.I * (x2 - x1))),
    (r"$|z_1|^2-|z_2|^2=\cos^2\eta-\sin^2\eta=\cos2\eta$", u1 ** 2 + v1 ** 2 - u2 ** 2 - v2 ** 2, sp.cos(2 * eta)),
    (r"So $\mathbf n=(\sin2\eta\cos(\xi_2-\xi_1),\ \sin2\eta\sin(\xi_2-\xi_1),\ \cos2\eta)$: the FN form with $\theta=2\eta$, $\varphi=\xi_2-\xi_1$", hopf, fn_form),
])
derive(N_vol, [
    (r"The embedding $(\eta,\xi_1,\xi_2)\mapsto(\cos\eta\cos\xi_1,\cos\eta\sin\xi_1,\sin\eta\cos\xi_2,\sin\eta\sin\xi_2)$ has metric $g=J^{\mathsf T}J=\mathrm{diag}(1,\cos^2\eta,\sin^2\eta)$",
     gram, sp.diag(1, c_ ** 2, s_ ** 2)),
    (r"$\det g=\cos^2\eta\sin^2\eta$, so the volume element is $\sqrt{\det g}=\sin\eta\cos\eta$", gram.det(), (s_ * c_) ** 2),
])
derive(N_tubes, [
    (r"Inner tube volume: $V_{\mathrm{in}}(\eta_0)=\displaystyle\int_0^{2\pi}\!\!\int_0^{2\pi}\!\!\int_0^{\eta_0}\sin\eta\cos\eta\,d\eta\,d\xi_1d\xi_2=4\pi^2\cdot\tfrac12\sin^2\eta_0=2\pi^2\sin^2\eta_0$",
     Vin, 2 * sp.pi ** 2 * sp.sin(e0) ** 2),
    (r"Total: $V_{\mathrm{in}}(\pi/2)=2\pi^2$; so the inner fraction is $\sin^2\eta_0$ and the outer fraction $1-\sin^2\eta_0=\cos^2\eta_0$", Vtot, 2 * sp.pi ** 2),
])
derive(N_interface, [
    (r"The interface area is the rate of change of the enclosed volume: $\dfrac{dV_{\mathrm{in}}}{d\eta_0}=4\pi^2\sin\eta_0\cos\eta_0$", sp.diff(Vin, e0), 4 * sp.pi ** 2 * sp.sin(e0) * sp.cos(e0)),
    (r"$\dfrac{d}{d\eta_0}(\sin\eta_0\cos\eta_0)=\cos2\eta_0$, zero at $\eta_0=\pi/4$ (a maximum): the Clifford torus, $\theta=2\eta_0=\pi/2$", sp.diff(sp.sin(e0) * sp.cos(e0), e0), sp.cos(2 * e0)),
])
derive(N_sin2, [
    (r"$\theta=2\eta$: $\sin\theta=2\sin\eta\cos\eta$", sp.sin(2 * eta), 2 * sp.sin(eta) * sp.cos(eta)),
    (r"$\sin^2\theta=4\sin^2\eta\cos^2\eta=4\,f_{\mathrm{in}}f_{\mathrm{out}}$ with $f_{\mathrm{in}}=\sin^2\eta$, $f_{\mathrm{out}}=\cos^2\eta$ the tube fractions of the level torus through the point", sp.sin(2 * eta) ** 2, 4 * fin * fout),
])
derive(N_num, [
    (r"With $\theta=2\eta$, $\varphi=\xi_2-\xi_1$, the FN density is $(\partial\mathbf n)^2=|\nabla\theta|^2+\sin^2\theta\,|\nabla\varphi|^2$ (the $\sin^2$ of the $S^2$ metric).",),
    (r"$|\nabla\theta|^2=|\nabla(2\eta)|^2=4\,|\nabla\eta|^2$", g2(2 * E), 4 * g2(E)),
    (r"$\sin^2\theta=\sin^2 2\eta=4\sin^2\eta\cos^2\eta$", sp.sin(2 * E) ** 2, 4 * sp.sin(E) ** 2 * sp.cos(E) ** 2),
    (r"So $(\partial\mathbf n)^2=4\big[|\nabla\eta|^2+\sin^2\eta\cos^2\eta\,|\nabla(\xi_2-\xi_1)|^2\big]$", dn2, 4 * (g2(E) + sp.sin(E) ** 2 * sp.cos(E) ** 2 * g2(A2 - A1))),
])
derive(N_conn, [
    (r"$A=\mathrm{Im}(z^\dagger\nabla z)$: for $z_1=\cos\eta\,e^{i\xi_1}$, $\ \mathrm{Im}(\bar z_1\partial z_1)=u_1\partial v_1-v_1\partial u_1=\cos^2\eta\,\partial\xi_1$",
     U1 * V1.diff(x) - V1 * U1.diff(x), sp.cos(E) ** 2 * A1.diff(x)),
    (r"and for $z_2=\sin\eta\,e^{i\xi_2}$: $\ u_2\partial v_2-v_2\partial u_2=\sin^2\eta\,\partial\xi_2$", U2 * V2.diff(x) - V2 * U2.diff(x), sp.sin(E) ** 2 * A2.diff(x)),
    (r"$|\partial z_1|^2=(\partial u_1)^2+(\partial v_1)^2=\sin^2\eta\,(\partial\eta)^2+\cos^2\eta\,(\partial\xi_1)^2$", U1.diff(x) ** 2 + V1.diff(x) ** 2,
     sp.sin(E) ** 2 * E.diff(x) ** 2 + sp.cos(E) ** 2 * A1.diff(x) ** 2),
    (r"$|\partial z_2|^2=\cos^2\eta\,(\partial\eta)^2+\sin^2\eta\,(\partial\xi_2)^2$; summing, $|dz|^2=|\nabla\eta|^2+\cos^2\eta\,|\nabla\xi_1|^2+\sin^2\eta\,|\nabla\xi_2|^2$", dz2, dz2_closed),
])
derive(N_horiz, [
    (r"$|dz|^2-|A|^2=|\nabla\eta|^2+\cos^2\eta\,|\nabla\xi_1|^2+\sin^2\eta\,|\nabla\xi_2|^2-\big|\cos^2\eta\,\nabla\xi_1+\sin^2\eta\,\nabla\xi_2\big|^2$",),
    (r"Using $\cos^2\eta-\cos^4\eta=\sin^2\eta\cos^2\eta$ (and likewise for $\sin^2$): $=|\nabla\eta|^2+\sin^2\eta\cos^2\eta\,\big(|\nabla\xi_1|^2+|\nabla\xi_2|^2-2\nabla\xi_1\!\cdot\!\nabla\xi_2\big)$",
     dz2_closed - sum(c ** 2 for c in Aclosed), g2(E) + sp.sin(E) ** 2 * sp.cos(E) ** 2 * (g2(A1) + g2(A2) - 2 * sum(A1.diff(v) * A2.diff(v) for v in X))),
    (r"$=|\nabla\eta|^2+\sin^2\eta\cos^2\eta\,|\nabla(\xi_2-\xi_1)|^2=\tfrac14(\partial\mathbf n)^2$",
     g2(E) + sp.sin(E) ** 2 * sp.cos(E) ** 2 * (g2(A1) + g2(A2) - 2 * sum(A1.diff(v) * A2.diff(v) for v in X)), dn2 / 4),
])

HEADER = """LEDGER -- root (Faddeev & Niemi) + layers 1-4. Generated by proof/layer4.py.
CITED = published result quoted from source. DEFINED = definition (AUTHOR-DEFINITION = the author's premise).
PROVEN = exact check passed. [open: ...] = rests on an author question. fix: = a correction to a paper this node supports.
"""

if __name__ == '__main__':
    reg = Node.registry
    parts = [('ROOT: Faddeev & Niemi', reg[:L1.N_ROOT]),
             ('LAYER 1: density feedback', reg[L1.N_ROOT:L2.N_L1_END]),
             ('LAYER 2: parent Lagrangian', reg[L2.N_L1_END:L3.N_L2_END]),
             ('LAYER 3: Madelung / quantum pressure comparison', reg[L3.N_L2_END:N_L3_END]),
             ('LAYER 4: double cover and the two tubes', reg[N_L3_END:])]
    out = HEADER + ''.join(f'\n=== {t_} ===\n\n' + '\n\n'.join(n.line() for n in ns) + '\n' for t_, ns in parts)
    print(out)
    with open(os.path.join(os.path.dirname(os.path.abspath(__file__)), 'ledger.txt'), 'w') as fh:
        fh.write(out)
