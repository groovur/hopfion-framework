"""Layer 11: the functional in Paper I's variables -- one profile for both tubes, boundary conditions, J2iso, J4, J2a.
Run:  python3.11 proof/layer11.py  (writes proof/ledger.txt)

Builds on the root (FN), layer 1 (feedback), layer 2 (energy density), layer 4 (complementary tubes, sin^2 = 4 f_in f_out).
Source: Paper I sec. 2.1 (l.151-178), footnote l.323-326, l.979/1279; solver papers/src_paper1/fn_hopfion_solver.py.
Nodes carry `fix` entries: what Paper I says at a line and what the graph says it should say.
"""
import os
import sys

import numpy as np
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
import layer9 as L9                                       # noqa: E402
import layer10 as L10                                     # noqa: E402
from engine import Node, zero, derive                                        # noqa: E402

N_L10_END = len(Node.registry)
P1 = 'papers/main_paper1.tex'
SOLVER = 'papers/src_paper1/fn_hopfion_solver.py'
REPO = os.path.abspath(os.path.join(os.path.dirname(os.path.abspath(__file__)), '..'))

r, z, R0, ph = sp.symbols('r z R0 varphi', positive=True)
ma = sp.symbols('m_a', positive=True, integer=True)
f = sp.Function('f')(r, z)
chi = sp.atan2(z, r - R0)
D0 = (r - R0) ** 2 + z ** 2
fr, fz = sp.diff(f, r), sp.diff(f, z)

# ------------------------------------------------------------------ the exact SO(2)-equivariant reduction (two tubes)
m1_, m2_, m3_ = (sp.Function(nm)(r, z) for nm in ('m_1', 'm_2', 'm_3'))
mv = sp.Matrix([m1_, m2_, m3_])
R3 = sp.Matrix([[sp.cos(ma * ph), -sp.sin(ma * ph), 0], [sp.sin(ma * ph), sp.cos(ma * ph), 0], [0, 0, 1]])
nv_eq = R3 * mv
# Orthonormal frame derivatives: (d_r n, (1/r) d_varphi n, d_z n)
nr_eq = nv_eq.diff(r)
np_eq = nv_eq.diff(ph) / r
nz_eq = nv_eq.diff(z)
g2_eq = sp.trigsimp(nr_eq.dot(nr_eq) + np_eq.dot(np_eq) + nz_eq.dot(nz_eq))
g2_closed = (m1_.diff(r) ** 2 + m2_.diff(r) ** 2 + m3_.diff(r) ** 2
             + m1_.diff(z) ** 2 + m2_.diff(z) ** 2 + m3_.diff(z) ** 2
             + (ma / r) ** 2 * (m1_ ** 2 + m2_ ** 2))
# Note: in F^2 we verify varphi-independence directly (R3 orthogonal preserves dot and cross products)
Frz_eq = nv_eq.dot(nr_eq.cross(nz_eq))
Frp_eq = nv_eq.dot(nr_eq.cross(np_eq))
Fzp_eq = nv_eq.dot(nz_eq.cross(np_eq))
e3_x_m = sp.Matrix([-m2_, m1_, 0])
Frz_cl = mv.dot(mv.diff(r).cross(mv.diff(z)))
Frp_cl = (ma / r) * mv.dot(mv.diff(r).cross(e3_x_m))
Fzp_cl = (ma / r) * mv.dot(mv.diff(z).cross(e3_x_m))

grad_chi2 = sp.diff(chi, r) ** 2 + sp.diff(chi, z) ** 2


def chk_equivariant():
    d_n3 = zero(nv_eq[2] - m3_)[0]
    d_g2 = zero(g2_eq - g2_closed)[0]
    d_F = zero((Frz_eq - Frz_cl) ** 2 + (Frp_eq - Frp_cl) ** 2 + (Fzp_eq - Fzp_cl) ** 2)[0]
    d_chi = zero(grad_chi2 - 1 / D0)[0]
    ok = bool(d_n3 and d_g2 and d_F and d_chi)
    return (True if ok else None,
            f'n3 = m3 ({d_n3}); |dn|^2 varphi-independent ({d_g2}); F_ij varphi-independent ({d_F}); |grad chi|^2 = 1/D0 ({d_chi})')


N_red = Node('equivariant_axisymmetric_reduction', 'DERIVED',
             'exact SO(2)-equivariant reduction: n(r, z, varphi) = R3(m_a varphi) m(r, z) with unit vector m(r, z) in S^2 '
             '(2 scalar functions: polar angle f(r, z) and free poloidal phase chi_field(r, z); m_a = 1 for Q_DFH = 2 / FN Q_H = 1). '
             'Because R3 is orthogonal and fixes e3, n3 = m3, w = 1 - m3^2, |dn|^2, and F^2 are strictly independent of varphi; '
             'one 2D unit-vector field carries both complementary tubes (layer 4) with no fixed core radius R0. The '
             'one-function form Phi = chi_geom + varphi (chi_geom = atan2(z, r - R0)) is a fixed-phase ansatz, not exact '
             '(the stationary free phase deviates from chi_geom by 0.334 rad RMS / 43 deg max)',
             [R.N_unknot, L4.N_tubes, L4.N_link], check=chk_equivariant)
N_red.tex = r'''Exact $SO(2)$-equivariant reduction: $\mathbf n(r,z,\varphi)=R_3(m_a\varphi)\,\mathbf m(r,z)$ with $|\mathbf m(r,z)|=1$ (two scalar functions: polar angle $f(r,z)$ and free poloidal phase $\chi_{\mathrm{field}}(r,z)$; $m_a=1$ for $Q_{DFH}=2$, FN $Q_H=1$). Because $R_3$ is orthogonal and fixes $\mathbf e_3$, $n_3=m_3$, $w=1-m_3^2$, $|\nabla\mathbf n|^2$, and $F^2$ are strictly independent of $\varphi$; one 2D unit-vector field carries both complementary tubes with no fixed $R_0$. The one-function form $\Phi=\chi_{\mathrm{geom}}+\varphi$ ($\chi_{\mathrm{geom}}=\operatorname{atan2}(z,r-R_0)$) is a fixed-phase ansatz, not exact.'''
N_gradPhi = Node('grad_Phi_is_A', 'DERIVED',
                 'within the fixed-phase ansatz Phi = chi_geom + varphi: |grad Phi|^2 = 1/D0 + 1/r^2 = A '
                 '(grad chi_geom in the (r,z) plane, grad varphi = e_varphi / r)',
                 [N_red], check=lambda: zero(grad_chi2 + 1 / r ** 2 - (1 / D0 + 1 / r ** 2)))
N_gradPhi.tex = r'''Within the fixed-phase ansatz $\Phi=\chi_{\mathrm{geom}}+\varphi$: $|\nabla\Phi|^2=1/D_0+1/r^2=A$ ($\nabla\chi_{\mathrm{geom}}$ in the $(r,z)$ plane, $\nabla\varphi=\mathbf e_\varphi/r$).'''

# ------------------------------------------------------------------ boundary conditions, checked on the solver's stored field
FIELD = os.path.join(REPO, 'papers', 'src_paper1', 'f_fb_beta0.45200.npy')


def chk_bc():
    fld = np.load(FIELD); h = 0.12
    i, j = np.unravel_index(np.argmax(fld), fld.shape)
    ok = (fld[0, :].max() == 0 and fld[-1, :].max() == 0 and fld[:, -1].max() == 0 and fld.max() == np.pi and j == 0
          and abs(h * (i + 0.5) - 3.0) <= h / 2 + 1e-12)
    return (True if ok else False,
            f'stored solver field: f = 0 on the axis row, the far r row and the far z row; max f = pi at (r, z) = ({h * (i + 0.5):.2f}, {h * j:.2f}), '
            f'the core circle at R0 = 3')


N_bc = Node('boundary_conditions', 'DEFINITION',
            'f = pi on the core circle (r, z) = (R0, 0) (FN: the core at the south pole), f = 0 on the axis r = 0 and at infinity '
            '(FN: vacuum outside the vortex, including the axis through the ring); in tube coordinates f(rho = 0) = pi',
            [N_red, R.N_vortex], check=chk_bc)
N_bc.tex = r'''$f=\pi$ on the core circle $(r,z)=(R_0,0)$ (FN: the core at the south pole), $f=0$ on the axis $r=0$ and at infinity (FN: vacuum outside the vortex, including the axis through the ring); in tube coordinates $f(\rho=0)=\pi$.'''

# ------------------------------------------------------------------ the three functionals
s2 = sp.sin(f) ** 2
kern = fr ** 2 + fz ** 2 + s2 * (1 / D0 + 1 / r ** 2)
N_J2iso = Node('J2iso_is_FN_E2', 'DERIVED',
               'J2iso = int kern dvol with kern = |grad f|^2 + sin^2 f A = (d n)^2: J2iso is FN\'s E2 (and J_fb is layer 1\'s feedback form of it)',
               [N_gradPhi, L2.N_sin2, L1.N_fb],
               check=lambda: zero(kern - (fr ** 2 + fz ** 2 + s2 * (grad_chi2 + 1 / r ** 2))))
N_J2iso.tex = r'''$J_{2\mathrm{iso}}=\int\mathrm{kern}\,d\mathrm{vol}$ with $\mathrm{kern}=|\nabla f|^2+\sin^2 f\,A=(\partial\mathbf n)^2$: $J_{2\mathrm{iso}}$ is FN's $E_2$ (and $J_{2\mathrm{iso}}^{\mathrm{fb}}$ is its feedback form).'''
gfv = sp.Matrix([fr, 0, fz])
gPv = sp.Matrix([sp.diff(chi, r), 1 / r, sp.diff(chi, z)])
cross2 = gfv.cross(gPv).dot(gfv.cross(gPv))
fDG = fr * (r - R0) + fz * z
std_J4 = (sp.sin(f) / D0 * fDG) ** 2 + (sp.sin(f) / r * fr) ** 2 + (sp.sin(f) / r * fz) ** 2
eta = f / 2
fin, fout = sp.sin(eta) ** 2, sp.cos(eta) ** 2
N_J4 = Node('J4_is_FN_E4', 'DERIVED',
            'the quartic term is standard unweighted Faddeev-Niemi: J4 = int sum_{i<j} F_ij^2 dvol with F_ij = n.(d_i n x d_j n); '
            'in the (f, Phi) ansatz, F13 = -(sin f / D0)(f_r(r-R0)+f_z z), F12 = (sin f / r) f_r, F23 = (sin f / r) f_z, so '
            'F^2 = sin^2 f |grad f x grad Phi|^2 (and in equivariant m(r,z), F^2 = [m.(m_r x m_z)]^2 + (m_a/r)^2 |grad m3|^2). '
            'Inserting an extra weight w = sin^2 f = 1 - n3^2 inside F_ij kills core stiffness at n3 = -1 and makes the '
            'functional pole-singular once beta > 0',
            [N_gradPhi, R.N_E4],
            check=lambda: ((True, 'unweighted F^2 - sin^2 f |grad f x grad Phi|^2 = 0')
                           if zero(std_J4 - s2 * cross2)[0] else (None, 'not shown')))
N_J4.tex = r'''The quartic term is standard unweighted Faddeev–Niemi: $J_4=\int\sum_{i<j}F_{ij}^2\,d\mathrm{vol}$ with $F_{ij}=\mathbf n\cdot(\partial_i\mathbf n\times\partial_j\mathbf n)$. In the $(f,\Phi)$ ansatz, $F_{13}=-\frac{\sin f}{D_0}(f_r(r-R_0)+f_z z)$, $F_{12}=\frac{\sin f}{r}f_r$, $F_{23}=\frac{\sin f}{r}f_z$, giving $F^2=\sin^2 f\,|\nabla f\times\nabla\Phi|^2$ (and in equivariant $\mathbf m(r,z)$, $F^2=[\mathbf m\cdot(\mathbf m_r\times\mathbf m_z)]^2+(m_a/r)^2|\nabla m_3|^2$). Inserting an extra factor $w=1-n_3^2$ kills core stiffness at $n_3=-1$ and causes a pole singularity once $\beta>0$.'''
N_J2a = Node('J2a_weight', 'AUTHOR-DEFINITION',
             'define the anisotropic two-tube kinetic term J2a = int sin^4 f kern dvol, weighting the gradient density kern by '
             'sin^4 f = J^2 (the square of the Hopf-map factor J = sin^2 f in the S^2 polar angle f)',
             [N_J2iso, L4.N_sin4])
N_J2a.tex = r'''Define the anisotropic two-tube kinetic term $J_{2a}=\int\sin^4 f\,\mathrm{kern}\,d\mathrm{vol}$, weighting $\mathrm{kern}$ by $\sin^4 f=J^2$ (the square of the Hopf-map factor $J=\sin^2 f$ in the $S^2$ polar angle $f$).'''
N_J2a_t = Node('J2a_weight_is_tube_product_squared', 'DERIVED',
               'sin^4 f kern = 16 (f_in f_out)^2 kern: the J2a weight is the square of the two-tube product', [N_J2a, L4.N_sin4],
               check=lambda: zero(sp.sin(f) ** 4 - 16 * (fin * fout) ** 2))
N_J2a_t.tex = r'''$\sin^4 f\,\mathrm{kern}=16\,(f_{\mathrm{in}}f_{\mathrm{out}})^2\,\mathrm{kern}$: the $J_{2a}$ weight is the square of the two-tube product.'''
s = sp.symbols('s', positive=True)
u_, w_ = sp.symbols('u w', positive=True)
g_ = sp.Function('f')(r / s, z / s)                                  # the dilated profile f_s(r, z) = f(r/s, z/s)


def dens(F_, RR):
    Fr_, Fz_ = sp.diff(F_, r), sp.diff(F_, z)
    S1_ = sp.sin(F_)
    S2_ = S1_ ** 2
    DD = (r - RR) ** 2 + z ** 2
    k_ = Fr_ ** 2 + Fz_ ** 2 + S2_ * (1 / DD + 1 / r ** 2)
    q_ = (S1_ / DD * (Fr_ * (r - RR) + Fz_ * z)) ** 2 + (S1_ / r * Fr_) ** 2 + (S1_ / r * Fz_) ** 2
    return k_, q_


def chk_scal():
    k1, q1 = dens(g_, s * R0)                                        # dilated field, ring radius s R0
    k0, q0 = dens(f, R0)
    k0s = k0.subs({r: r / s, z: z / s}, simultaneous=True)
    q0s = q0.subs({r: r / s, z: z / s}, simultaneous=True)
    a_ = sp.simplify((k1 - k0s / s ** 2).doit())
    b_ = sp.simplify((q1 - q0s / s ** 4).doit())
    return (True if a_ == 0 and b_ == 0 else None,
            f'kern[f_s, s R0](r,z) - s^-2 kern[f, R0](r/s, z/s) = {a_}; unweighted J4 density likewise with s^-4: {b_}; with dvol ~ s^3 the '
            f'functionals scale as s, s, 1/s')


N_scal = Node('functional_scaling', 'DERIVED',
              'under x -> s x (with no fixed R0 in equivariant m(r,z), or R0 -> s R0 in the fixed-phase ansatz): kern -> s^-2 kern and '
              'the unweighted J4 density F^2 -> s^-4 F^2 at the rescaled point, dvol -> s^3; so J2a, J2iso -> s J2a, s J2iso and '
              'J4 -> J4/s. At FIXED R0 the fixed-phase ansatz is not dilation covariant (R0 enters D0)',
              [N_J2iso, N_J4, N_J2a, R.N_deg], check=chk_scal)
N_scal.tex = r'''Under $x\to sx$ (with no fixed $R_0$ in equivariant $\mathbf m(r,z)$, or $R_0\to sR_0$ in the fixed-phase ansatz): $\mathrm{kern}\to s^{-2}\,\mathrm{kern}$ and the unweighted $J_4$ density $F^2\to s^{-4}F^2$ at the rescaled point, $d\mathrm{vol}\to s^3$; so $J_{2a},J_{2\mathrm{iso}}\to sJ_{2a},\,sJ_{2\mathrm{iso}}$ and $J_4\to J_4/s$. At FIXED $R_0$ the fixed-phase ansatz is not dilation covariant ($R_0$ enters $D_0$).'''


# ------------------------------------------------------------------ derivations (presentation; every step re-checked by derive())
_chir, _chiz = sp.diff(chi, r), sp.diff(chi, z)
derive(N_gradPhi, [
    (r"$\chi=\operatorname{atan2}(z,\,r-R_0)$ is the angle around the core circle: $\partial_r\chi=-\dfrac{z}{D_0}$", _chir, -z / D0),
    (r"$\partial_z\chi=\dfrac{r-R_0}{D_0}$, with $D_0=(r-R_0)^2+z^2$", _chiz, (r - R0) / D0),
    (r"$|\nabla\chi|^2=\dfrac{z^2+(r-R_0)^2}{D_0^2}=\dfrac{1}{D_0}$", _chir ** 2 + _chiz ** 2, 1 / D0),
    (r"$\varphi$ is the azimuth: $\nabla\varphi=\mathbf e_\varphi/r$, orthogonal to the $(r,z)$ plane, so $|\nabla\Phi|^2=|\nabla\chi|^2+\dfrac1{r^2}=\dfrac1{D_0}+\dfrac1{r^2}=A$",
     _chir ** 2 + _chiz ** 2 + 1 / r ** 2, 1 / D0 + 1 / r ** 2),
])
_cr = (fr * _chiz - fz * _chir) ** 2 + (fr ** 2 + fz ** 2) / r ** 2
derive(N_J4, [
    (r"In $(\mathbf e_r,\mathbf e_\varphi,\mathbf e_z)$: $\nabla f=(f_r,0,f_z)$, $\nabla\Phi=(\chi_r,1/r,\chi_z)$, so $|\nabla f\times\nabla\Phi|^2=(f_r\chi_z-f_z\chi_r)^2+\dfrac{f_r^2+f_z^2}{r^2}$",
     cross2, _cr),
    (r"$f_r\chi_z-f_z\chi_r=\dfrac{f_r(r-R_0)+f_z z}{D_0}$", fr * _chiz - fz * _chir, fDG / D0),
    (r"Hence the unweighted FN quartic density is $F^2=\sin^2\!f\,|\nabla f\times\nabla\Phi|^2=\Big(\dfrac{\sin\!f}{D_0}(f_r(r-R_0)+f_zz)\Big)^2+\Big(\dfrac{\sin\!f}{r}f_r\Big)^2+\Big(\dfrac{\sin\!f}{r}f_z\Big)^2$",
     s2 * cross2, std_J4),
])
derive(N_J2a_t, [
    (r"$\sin f=2\sin\tfrac f2\cos\tfrac f2$", sp.sin(f), 2 * sp.sin(f / 2) * sp.cos(f / 2)),
    (r"$\sin^4\!f=16\sin^4\!\tfrac f2\cos^4\!\tfrac f2=16\,\big(\sin^2\!\tfrac f2\cos^2\!\tfrac f2\big)^2=16\,(f_{\mathrm{in}}f_{\mathrm{out}})^2$", sp.sin(f) ** 4, 16 * (fin * fout) ** 2),
])
_rp, _zp = sp.symbols("r' z'", positive=True)
derive(N_scal, [
    (r"The dilated field is $f_s(r,z)=f(r/s,z/s)$ with ring radius $sR_0$. At the rescaled point $(r,z)=(sr',sz')$: $D_0[sR_0]=(sr'-sR_0)^2+s^2z'^2=s^2D_0[R_0](r',z')$",
     (s * _rp - s * R0) ** 2 + (s * _zp) ** 2, s ** 2 * ((_rp - R0) ** 2 + _zp ** 2)),
    (r"and $\dfrac1{r^2}=\dfrac{1}{s^2r'^2}$; by the chain rule $\partial_r f_s=\dfrac1s\,\partial_{r'}f$, $\partial_z f_s=\dfrac1s\,\partial_{z'}f$. So every term of $\mathrm{kern}$ carries $s^{-2}$, and every term of the unweighted $J_4$ density (two $\sin\!f/D_0$ or $\sin\!f/r$ factors, each with one derivative) carries $s^{-4}$.",),
    (r"Volume: $d\mathrm{vol}=2\pi r\,dr\,dz=2\pi(sr')(s\,dr')(s\,dz')=s^3\,d\mathrm{vol}'$", (s * _rp) * s * s, s ** 3 * _rp),
    (r"Hence $J_{2a},J_{2\mathrm{iso}}\to s^{3-2}=s$ times themselves and $J_4\to s^{3-4}=s^{-1}$ times itself. At fixed $R_0$ the identity $D_0[sR_0]=s^2D_0[R_0]$ is lost, so the reduction is not dilation covariant.",),
])

# ------------------------------------------------------------------ the vortex and its energy profile
N_vortex = Node('hopfion_is_vortex_profile_is_smoke_ring', 'AUTHOR-DEFINITION',
                'the hopfion is the vortex: the Hopf structure of layer 4 (one Q_H = 1 field, its fibres and its inner and '
                'complementary outer tube; Q_DFH = 2). The solver\'s f(r, z) of this layer is its density-feedback energy profile, '
                'the visible toroidal smoke ring. The energy profile is not required to match a Hopf-map field; downstream '
                'observables build on the energy profile, which is what is measured',
                [N_red, L4.N_tubes, L4.N_second])
N_vortex.tex = r"""The hopfion is the vortex: the Hopf structure of layer 4 (one $Q_{H}=1$ field, its fibres and its inner and complementary outer tube; $Q_{DFH}=2$). The solver's $f(r,z)$ of this layer is its density-feedback energy profile, the visible toroidal smoke ring. The energy profile is not required to match a Hopf-map field; downstream observables build on the energy profile, which is what is measured."""

HEADER = """LEDGER -- root (Faddeev & Niemi) + layers 1-11. Generated by proof/layer11.py.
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
             ('LAYER 10: modular flavour, Gamma_5 = A_5 = I, double cover = 2I', reg[L10.N_L9_END:N_L10_END]),
             ('LAYER 11: the functional (one profile, two tubes, J2iso, J4, J2a)', reg[N_L10_END:])]
    out = HEADER + ''.join(f'\n=== {t_} ===\n\n' + '\n\n'.join(n.line() for n in ns) + '\n' for t_, ns in parts)
    print(out)
    with open(os.path.join(os.path.dirname(os.path.abspath(__file__)), 'ledger.txt'), 'w') as fh:
        fh.write(out)
