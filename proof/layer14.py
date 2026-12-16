"""Layer 14: what Q_group = 10 is — the order of the Hopf charge's holonomy phase (author 2026-10-31), and the two "routes" to phi.
Run:  python3.11 proof/layer14.py  (writes proof/ledger.txt; ~6 min, rebuilds layers 1-13)

Builds on the root (Hopf invariant = int F ^ A), layer 4 (Hopf map, fibres, connection), layers 5-6 (2I, Q_group, phi as the
order-10 trace), layer 8 (k = 3 forced by ord(q) = Q_group; q + 1/q = phi; dim_q(1/2) = phi).
Paper I l.1130-1138 (P1:rem:hopf_ab) equates Q = 10 with the Hopf invariant; Paper I l.1855-1860 calls the two phi routes
independent. The graph supports sharper statements for both.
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
import layer6 as L6                                       # noqa: E402
import layer7 as L7                                       # noqa: E402
import layer8 as L8                                       # noqa: E402
import layer9 as L9                                       # noqa: E402
import layer10 as L10                                     # noqa: E402
import layer11 as L11                                     # noqa: E402
import layer12 as L12                                     # noqa: E402
import layer13 as L13                                     # noqa: E402
from engine import Node, zero, derive                                        # noqa: E402

N_L13_END = len(Node.registry)
P1 = 'papers/main_paper1.tex'

# ------------------------------------------------------------------ the holonomy period
n_ = sp.symbols('n', integer=True)
q = sp.exp(sp.I * sp.pi / 5)
N_period = Node('holonomy_phase_period_10', 'DERIVED',
                'with q = e^{i pi/5} (layer 8, k = 3), the phase q^{Q_H} of an integer Hopf charge Q_H satisfies q^{Q_H+10} = q^{Q_H}, and no smaller '
                'positive shift leaves every q^{Q_H} unchanged: the phase repeats with period exactly 10 = ord(q) = Q_group. '
                'q^2 = e^{2 pi i/5}, the 2 pi/5 rotation angle that the order-10 lift halves, has order 5, so it cannot carry period 10: '
                'Q_group = 10 requires q = e^{i pi/5}, not e^{2 pi i/5}',
                [L8.N_q, L5.N_Qg, L6.N_rot10],
                check=lambda: ((True, 'q^10 = 1; q^m != 1 for m = 1..9; (q^2)^5 = 1, (q^2)^m != 1 for m = 1..4')
                               if sp.simplify(q ** 10 - 1) == 0 and all(sp.simplify(q ** m - 1) != 0 for m in range(1, 10))
                               and sp.simplify(q ** 10 - 1) == 0 and all(sp.simplify(q ** (2 * m) - 1) != 0 for m in range(1, 5))
                               else (False, 'no')))
N_period.tex = r'''With $q=e^{i\pi/5}$ ($k=3$), the phase $q^{Q_H}$ of an integer Hopf charge $Q_H$ satisfies $q^{Q_H+10}=q^{Q_H}$, and no smaller positive shift leaves every $q^{Q_H}$ unchanged: the phase repeats with period exactly $10=\mathrm{ord}(q)=Q_{group}$. $q^2=e^{2\pi i/5}$, the $2\pi/5$ rotation angle that the order-10 lift halves, has order 5, so it cannot carry period 10: $Q_{group}=10$ requires $q=e^{i\pi/5}$, not $e^{2\pi i/5}$.'''

# ------------------------------------------------------------------ the Z_10 quotient of the Hopf bundle
eta, x1, x2, t = sp.symbols('eta xi1 xi2 t', real=True)
s1 = sp.Matrix([[0, 1], [1, 0]]); s2 = sp.Matrix([[0, -sp.I], [sp.I, 0]]); s3 = sp.Matrix([[1, 0], [0, -1]])
zv = sp.Matrix([sp.cos(eta) * sp.exp(sp.I * x1), sp.sin(eta) * sp.exp(sp.I * x2)])
nvec = lambda w: sp.Matrix([sp.simplify(sp.expand((w.H * S * w)[0])) for S in (s1, s2, s3)])
w10 = sp.exp(2 * sp.pi * sp.I / 10)


def chk_lens():
    invariant = (nvec(w10 * zv) - nvec(zv)).norm() ** 2                # Z_10 acts along the fibres: n unchanged
    # Hopf bundle Chern number: in the section xi1 = 0 the connection (layer 4) is A = sin^2 eta d xi2, F = 2 sin cos d eta ^ d xi2
    c1 = sp.integrate(sp.integrate(2 * sp.sin(eta) * sp.cos(eta), (eta, 0, sp.pi / 2)), (x2, 0, 2 * sp.pi)) / (2 * sp.pi)
    ok = sp.simplify(invariant) == 0 and sp.simplify(c1 - 1) == 0
    return (True if ok else None, f'n(w z) - n(z) = {sp.simplify(invariant)}; Hopf bundle c1 = {c1}; quotient c1 = 10 c1 = {10 * c1}')


N_lens = Node('Z10_quotient_bundle_chern_10', 'DERIVED',
              'the cyclic group Z_10 = {e^{2 pi i m/10}} acting on S^3 by z -> w z moves along the Hopf fibres (n unchanged) and acts '
              'freely; the quotient S^3/Z_10 = L(10,1) is a circle bundle over S^2. The Hopf bundle has Chern number 1 (int F/2pi over '
              'S^2 with the layer-4 connection); dividing the fibre period by 10 multiplies the normalised curvature by 10, so the '
              'quotient bundle has Chern number 10',
              [L4.N_hopf, L4.N_fiber, L4.N_conn], check=chk_lens)
N_lens.tex = r'''The cyclic group $\mathbb Z_{10}=\{e^{2\pi im/10}\}$ acting on $S^3$ by $z\to wz$ moves along the Hopf fibres ($\mathbf n$ unchanged) and acts freely; the quotient $S^3/\mathbb Z_{10}=L(10,1)$ is a circle bundle over $S^2$. The Hopf bundle has Chern number 1 ($\int F/2\pi$ over $S^2$ with the layer-4 connection); dividing the fibre period by 10 multiplies the normalised curvature by 10, so the quotient bundle has Chern number 10.'''

# ------------------------------------------------------------------ holonomy reading of Q_group
N_hol = Node('Q_group_is_holonomy_order', 'AUTHOR-DEFINITION',
             'Q_group = 10 (defined in layer 5 as max_{g in 2I} ord(g)) is physically identified as the order of the holonomy '
             'phase q^{Q_H} carried by the Hopf invariant Q_H (the self-linking number = abelian Chern-Simons helicity, an '
             'Aharonov-Bohm quantity rather than a local energy density), equivalently the Chern number of the Z_10-quotient '
             'Hopf bundle L(10,1), and NOT the value of Q_H itself (the two-tube density-feedback Hopfion has Q_H = 1, '
             'labelled Q_DFH = 2 in layer 4)',
             [N_period, N_lens, R.N_map, L4.N_Q, L13.N_Qg])
N_hol.tex = r'''$Q_{\mathrm{group}}=10$ (layer 5) is physically identified as the order of the holonomy phase $q^{Q_H}$ carried by the Hopf invariant $Q_H$ (the self-linking number = abelian Chern–Simons helicity, an Aharonov–Bohm quantity rather than a local energy density), equivalently the Chern number of the $\mathbb Z_{10}$-quotient Hopf bundle $L(10,1)$, and not the value of $Q_H$ itself (the two-tube density-feedback hopfion has $Q_H=1$, labelled $Q_{DFH}=2$).'''

# ------------------------------------------------------------------ the two "routes" to phi coincide by construction
N_same = Node('phi_routes_coincide', 'DERIVED',
              'with k = 3 fixed by ord(q) = 2(k+2) = Q_group = 10 (layer 8, forcing_identification), dim_q(1/2) = sin(2pi/5)/sin(pi/5) '
              '= q + 1/q = 2 cos(pi/5), which is the same expression as the 2I character on its order-10 elements (the lifts of the '
              'C5 rotations): the two "routes" to phi are one fact, independent only if k = 3 were fixed without Q_group',
              [L8.N_S, L8.N_q, L8.N_force, L6.N_phi],
              check=lambda: zero(sp.sin(2 * sp.pi / 5) / sp.sin(sp.pi / 5) - 2 * sp.cos(sp.pi / 5)))
N_same.tex = r'''With $k=3$ fixed by $\mathrm{ord}(q)=2(k+2)=Q_{\mathrm{group}}=10$ (forcing\_identification), $\dim_q(\tfrac12)=\sin(2\pi/5)/\sin(\pi/5)=q+1/q=2\cos(\pi/5)$, which is the same expression as the $2I$ character on its order-10 elements (the lifts of the $C_5$ rotations): the two "routes" to $\varphi$ are one fact, independent only if $k=3$ were fixed without $Q_{\mathrm{group}}$.'''

# ------------------------------------------------------------------ a self-similar route: the rotate-and-shrink circle
rr, th = sp.symbols('r theta', positive=True)
Pinf = 1 / (1 - rr * sp.exp(sp.I * th))                              # d0 = 1 (the identity scales with d0)
c_loc, R_loc = 1 / (1 - rr ** 2), rr / (1 - rr ** 2)
PHI14 = (1 + sp.sqrt(5)) / 2


def chk_circle():
    dev = sp.simplify(sp.expand_complex(sp.expand((Pinf - c_loc) * sp.conjugate(Pinf - c_loc))) - R_loc ** 2)
    roots = sp.solve(sp.Eq(R_loc, 1), rr)
    ctr = sp.simplify(c_loc.subs(rr, 1 / PHI14) - PHI14)
    ok = dev == 0 and roots == [sp.sqrt(5) / 2 - sp.Rational(1, 2)] and ctr == 0
    return (True if ok else None, f'|P - c|^2 - R^2 = {dev}; R = 1 at r = {roots}; centre at r = 1/phi minus phi = {ctr}')


N_circ = Node('circle_locus_selects_inverse_phi', 'DERIVED',
              'a chain of steps, each the previous one scaled by r < 1 and rotated by theta, ends at P = d0/(1 - r e^{i theta}); '
              'as theta varies, P traces the circle with centre d0/(1 - r^2) and radius |d0| r/(1 - r^2). The radius equals the '
              'first step |d0| iff r = 1 - r^2, i.e. r^2 + r = 1, whose positive root is r = 1/phi (layer 6\'s golden equation); '
              'then the centre is phi d0: |P - phi d0| = |d0|. phi is the unique self-similar ratio for which the rotate-and-shrink '
              'locus has radius equal to its first step', [L6.N_golden], check=chk_circle)
N_circ.tex = r"""A chain of steps, each the previous one scaled by $r<1$ and rotated by $\theta$, ends at $P=d_0/(1-r\,e^{i\theta})$; as $\theta$ varies, $P$ traces the circle
\[\Bigl|\,P-\frac{d_0}{1-r^2}\Bigr|=\frac{|d_0|\,r}{1-r^2}.\]
The radius equals the first step $|d_0|$ iff $r=1-r^2$, i.e. $r^2+r=1$, whose positive root is $r=1/\varphi$ (the golden equation); then the centre is $\varphi\,d_0$: $|P-\varphi\,d_0|=|d_0|$. $\varphi$ is the unique self-similar ratio for which the rotate-and-shrink locus has radius equal to its first step."""


# ------------------------------------------------------------------ the chain at the holonomy angle theta = pi/5
def chk_golden_triangle():
    cr, si = sp.cos(sp.pi / 5), sp.sin(sp.pi / 5)                     # q = e^{i pi/5}
    mod2 = sp.radsimp(sp.expand((1 - cr / PHI14) ** 2 + (si / PHI14) ** 2))   # |1 - q/phi|^2
    d1 = sp.simplify(mod2 - 1 / PHI14 ** 2)                           # => |P| = 1/|1 - q/phi| = phi
    # triangle start (0), centre (phi), endpoint P: sides |P| = phi, |centre| = phi, |P - centre| = 1 (layer-14 circle),
    # so by the law of cosines the apex angle A at the start has cos A = (phi^2 + phi^2 - 1)/(2 phi^2)
    d2 = sp.simplify((2 * PHI14 ** 2 - 1) / (2 * PHI14 ** 2) - cr)     # apex angle = pi/5
    w10 = sp.simplify(sp.expand(((cr + sp.I * si) / PHI14) ** 10, complex=True) - PHI14 ** -10)
    ok = d1 == 0 and d2 == 0 and sp.simplify(sp.nsimplify(w10)) == 0
    return (True if ok else None, f'|1 - q/phi|^2 - 1/phi^2 = {d1}; cos(apex) - cos(pi/5) = {d2}; (q/phi)^10 - phi^-10 = {w10}')


N_gtri = Node('locus_at_holonomy_angle_is_golden_triangle', 'DERIVED',
              'with rotation angle theta = pi/5, i.e. step factor w = q/phi with q = e^{i pi/5} (the holonomy phase of layer 14): '
              '|1 - q/phi| = 1/phi, so the chain endpoint is at distance phi|d0| from the start; start, centre (phi d0) and endpoint '
              'form the golden triangle (sides phi, phi, 1; apex angle pi/5 at the start). w^10 = phi^-10 > 0: the chain turns '
              'once in exactly ord(q) = 10 steps', [N_circ, N_period], check=chk_golden_triangle)
N_gtri.tex = r"""With rotation angle $\theta=\pi/5$, i.e. step factor $w=q/\varphi$ with $q=e^{i\pi/5}$ (the holonomy phase): $|1-q/\varphi|=1/\varphi$, so the chain endpoint is at distance $\varphi|d_0|$ from the start; start, centre ($\varphi d_0$) and endpoint form the golden triangle (sides $\varphi,\varphi,1$; apex angle $\pi/5$ at the start). $w^{10}=\varphi^{-10}>0$: the chain turns once in exactly $\mathrm{ord}(q)=10$ steps."""


# ------------------------------------------------------------------ the golden two-tube partition (pure S^3 geometry; lambda = phi^6 comes from lambda_geometric_scale_postulate in layer 8)
def chk_golden_partition():
    rg = 1 / PHI14                                                     # sin eta0 = 1/phi
    inner, outer = rg ** 2, 1 - rg ** 2                                # layer-4 tube fractions sin^2 eta0, cos^2 eta0
    d1 = sp.simplify(outer - rg)                                       # outer = 1/phi  (r^2 + r = 1)
    d2 = sp.simplify((inner * outer) ** 2 - PHI14 ** -6)               # (f_in f_out)^2 = phi^-6
    d3 = sp.simplify(16 * (inner * outer) ** 2 - 16 / PHI14 ** 6)      # sin^4 theta = 16 (f_in f_out)^2 = 16/phi^6
    ok = d1 == 0 and d2 == 0 and d3 == 0
    return (True if ok else None, f'outer - 1/phi = {d1}; (f_in f_out)^2 - phi^-6 = {d2}; sin^4 theta - 16/phi^6 = {d3}')


N_gpart = Node('golden_torus_two_tube_partition', 'DERIVED',
               'on the Hopf level torus sin eta0 = 1/phi in S^3, the inner and outer tube volume fractions are 1/phi^2 and 1/phi '
               '(r^2 + r = 1, r = 1/phi, matching the circle-locus identity); (f_in f_out)^2 = phi^-6 and the two-tube weight '
               'sin^4 theta = 16 (f_in f_out)^2 = 16/phi^6 there (pure S^3 geometry; the Skyrme coupling lambda = phi^6 is fixed '
               'independently by lambda_geometric_scale_postulate in layer 8)',
               [L4.N_tubes, L4.N_sin4, L6.N_golden, N_circ], check=chk_golden_partition)
N_gpart.tex = r"""On the Hopf level torus $\sin\eta_0=1/\varphi$ in $S^3$, the inner and outer tube volume fractions are $1/\varphi^2$ and $1/\varphi$ ($r^2+r=1$, $r=1/\varphi$); $(f_{\mathrm{in}}f_{\mathrm{out}})^2=\varphi^{-6}$ and $\sin^4\theta=16\,(f_{\mathrm{in}}f_{\mathrm{out}})^2=16/\varphi^6$ there (pure $S^3$ geometry; the Skyrme coupling $\lambda=\varphi^6$ comes from \texttt{lambda\_geometric\_scale\_postulate} in layer 8)."""
derive(N_gpart, [
    (r"Take the level torus with $\sin\eta_0=1/\varphi$; the inner tube fraction is $\sin^2\eta_0=1/\varphi^2$.",),
    (r"Outer fraction: $\cos^2\eta_0=1-\dfrac{1}{\varphi^2}=\dfrac{\varphi^2-1}{\varphi^2}=\dfrac{\varphi}{\varphi^2}=\dfrac1\varphi$ (using $\varphi^2=\varphi+1$)", 1 - 1 / PHI14 ** 2, 1 / PHI14),
    (r"So $\dfrac1{\varphi^2}+\dfrac1\varphi=1$: with $r=1/\varphi$, $r^2+r=1$ (the circle-locus identity)", 1 / PHI14 ** 2 + 1 / PHI14, 1),
    (r"$f_{\mathrm{in}}f_{\mathrm{out}}=\dfrac1{\varphi^2}\cdot\dfrac1\varphi=\dfrac1{\varphi^3}$", (1 / PHI14 ** 2) * (1 / PHI14), 1 / PHI14 ** 3),
    (r"$(f_{\mathrm{in}}f_{\mathrm{out}})^2=\Big(\dfrac1{\varphi^3}\Big)^2=\dfrac1{\varphi^6}$", (1 / PHI14 ** 3) ** 2, PHI14 ** -6),
    (r"$\sin^4\theta=16\,(f_{\mathrm{in}}f_{\mathrm{out}})^2=\dfrac{16}{\varphi^6}$", 16 * (1 / PHI14 ** 3) ** 2, 16 / PHI14 ** 6),
])

ss = sp.symbols('s', positive=True)
N_gsec = Node('golden_torus_is_golden_section_of_S3', 'DERIVED',
              'the level torus divides S^3 into the inner and outer tubes with volume fractions sin^2 eta and cos^2 eta. '
              'whole : outer = outer : inner (division in extreme and mean ratio) holds iff cos^4 eta = sin^2 eta, i.e. '
              'cos^2 eta = sin eta, i.e. s^2 + s - 1 = 0 with s = sin eta: s = 1/phi, the golden torus; the common ratio is phi',
              [L4.N_tubes, N_gpart],
              check=lambda: zero(sp.simplify(sp.solve(sp.Eq(1 - ss ** 2, ss), ss)[0] - 1 / PHI14) ** 2
                                 + sp.simplify(1 / (1 / PHI14) - (1 / PHI14) / (1 / PHI14 ** 2)) ** 2
                                 + sp.simplify(1 / (1 / PHI14) - PHI14) ** 2))
N_gsec.tex = r"""The level torus divides $S^3$ into the inner and outer tubes with volume fractions $\sin^2\eta$ and $\cos^2\eta$. Whole : outer $=$ outer : inner (division in extreme and mean ratio) holds iff $\cos^4\eta=\sin^2\eta$, i.e. $\cos^2\eta=\sin\eta$, i.e. $s^2+s-1=0$ with $s=\sin\eta$: $s=1/\varphi$, the golden torus; the common ratio is $\varphi$."""
derive(N_gsec, [
    (r"Whole : outer $=1:\cos^2\eta$; outer : inner $=\cos^2\eta:\sin^2\eta$. Equal iff $\cos^4\eta=\sin^2\eta$, i.e. $\cos^2\eta=\sin\eta$ (both positive).",),
    (r"With $s=\sin\eta$: $1-s^2=s$, i.e. $s^2+s-1=0$, positive root $s=\dfrac{\sqrt5-1}2=\dfrac1\varphi$", lambda: sp.solve(sp.Eq(1 - ss ** 2, ss), ss)[0], 1 / PHI14),
    (r"Then outer $=\cos^2\eta_0=\dfrac1\varphi$, inner $=\dfrac1{\varphi^2}$, and both ratios equal $\varphi$: $\dfrac{1}{1/\varphi}=\varphi$", 1 / (1 / PHI14), PHI14),
    (r"$\dfrac{1/\varphi}{1/\varphi^2}=\varphi$", (1 / PHI14) / (1 / PHI14 ** 2), PHI14),
])

# ------------------------------------------------------------------ the projected Hopf torus and the self-reciprocal torus
tt = sp.symbols('t', real=True)
R_h, a_h = 1 / sp.cos(eta), sp.tan(eta)                                # ring radius, tube radius of the projected level torus
_X = sp.cos(eta) / (1 - sp.sin(eta) * sp.sin(tt))                      # slice x2 = 0 of |z2| = sin eta, projected from x4 = 1
_Z = sp.sin(eta) * sp.cos(tt) / (1 - sp.sin(eta) * sp.sin(tt))
N_proj = Node('projected_hopf_torus_R2_minus_a2', 'DERIVED',
              'stereographic projection of the unit S^3 from the point (z1, z2) = (0, i): the fibre z2 = 0 goes to the unit '
              'circle (the core circle of the inner tube; the other fibre z1 = 0 goes to the axis) and the level torus |z2| = sin eta to a torus of revolution about it with ring '
              'radius R = 1/cos eta and tube radius a = tan eta. For every eta: R^2 - a^2 = 1, a/R = sin eta, and the inner and '
              'outer edges r_in = R - a, r_out = R + a are inverse in the core circle, r_in r_out = 1',
              [L4.N_tubes], check=lambda: zero(sp.simplify((_X - R_h) ** 2 + _Z ** 2 - a_h ** 2) ** 2
                                               + sp.simplify(R_h ** 2 - a_h ** 2 - 1) ** 2 + sp.simplify(a_h / R_h - sp.sin(eta)) ** 2))
N_proj.tex = r"""Stereographic projection of the unit $S^3$ from $(z_1,z_2)=(0,i)$: the fibre $z_2=0$ goes to the unit circle (the core circle of the inner tube; the other fibre $z_1=0$ goes to the axis) and the level torus $|z_2|=\sin\eta$ to a torus of revolution about it with ring radius $R=1/\cos\eta$ and tube radius $a=\tan\eta$. For every $\eta$: $R^2-a^2=1$, $a/R=\sin\eta$, and the inner and outer edges $r_{\mathrm{in}}=R-a$, $r_{\mathrm{out}}=R+a$ are inverse in the core circle, $r_{\mathrm{in}}r_{\mathrm{out}}=1$."""
derive(N_proj, [
    (r"Slice $x_2=0$ of the level torus: $(x_1,x_3,x_4)=(\cos\eta,\ \sin\eta\cos t,\ \sin\eta\sin t)$; projection from $x_4=1$: $X=\dfrac{x_1}{1-x_4}$, $Z=\dfrac{x_3}{1-x_4}$.",),
    (r"$\Big(X-\dfrac1{\cos\eta}\Big)^2+Z^2=\tan^2\eta$ for every $t$: a circle of centre $R=\dfrac1{\cos\eta}$ and radius $a=\tan\eta$", (_X - R_h) ** 2 + _Z ** 2, a_h ** 2),
    (r"$R^2-a^2=\dfrac{1}{\cos^2\eta}-\dfrac{\sin^2\eta}{\cos^2\eta}=\dfrac{\cos^2\eta}{\cos^2\eta}=1$", R_h ** 2 - a_h ** 2, 1),
    (r"$\dfrac aR=\tan\eta\cos\eta=\sin\eta$", a_h / R_h, sp.sin(eta)),
    (r"$r_{\mathrm{in}}\,r_{\mathrm{out}}=(R-a)(R+a)=R^2-a^2=1$", (R_h - a_h) * (R_h + a_h), 1),
])

xx = sp.symbols('x', positive=True)
_Rg, _ag = sp.sqrt(PHI14), 1 / sp.sqrt(PHI14)
N_selfrec = Node('self_reciprocal_torus_is_golden', 'DERIVED',
                 'among the projected level tori (R^2 - a^2 = 1) the one whose tube radius is the reciprocal of its ring radius, '
                 'a R = 1, has x = R^2 solving x^2 - x - 1 = 0: R^2 = phi, a^2 = 1/phi, a/R = sin eta0 = 1/phi (the golden torus of '
                 'the two-tube partition). Its edges are r_in = phi^(-3/2), r_out = phi^(3/2): r_out/r_in = phi^3 and '
                 '(r_out/r_in)^2 = phi^6 (pure Hopf-torus geometry; not selected by the relaxed soliton energy functional)',
                 [N_proj, N_gpart],
                 check=lambda: zero(sp.simplify(sp.solve(sp.Eq(xx - 1 / xx, 1), xx)[0] - PHI14) ** 2
                                    + sp.simplify(_ag / _Rg - 1 / PHI14) ** 2
                                    + sp.simplify(((_Rg + _ag) / (_Rg - _ag)) ** 2 - PHI14 ** 6) ** 2))
N_selfrec.tex = r"""Among the projected level tori ($R^2-a^2=1$) the one whose tube radius is the reciprocal of its ring radius, $aR=1$, has $x=R^2$ solving $x^2-x-1=0$: $R^2=\varphi$, $a^2=1/\varphi$, $a/R=\sin\eta_0=1/\varphi$ (the golden torus of the two-tube partition). Its edges are $r_{\mathrm{in}}=\varphi^{-3/2}$, $r_{\mathrm{out}}=\varphi^{3/2}$: $r_{\mathrm{out}}/r_{\mathrm{in}}=\varphi^3$ and $(r_{\mathrm{out}}/r_{\mathrm{in}})^2=\varphi^6$ (pure Hopf-torus geometry; not selected by the relaxed soliton energy functional)."""
derive(N_selfrec, [
    (r"Put $a=1/R$ in $R^2-a^2=1$: $R^2-\dfrac1{R^2}=1$; with $x=R^2$: $x^2-x-1=0$, positive root $x=\varphi$", lambda: sp.solve(sp.Eq(xx - 1 / xx, 1), xx)[0], PHI14),
    (r"So $R=\sqrt\varphi$, $a=\dfrac1{\sqrt\varphi}$, and $\dfrac aR=\dfrac1\varphi=\sin\eta_0$", _ag / _Rg, 1 / PHI14),
    (r"$r_{\mathrm{in}}=R-a=\dfrac{\varphi-1}{\sqrt\varphi}=\dfrac{1/\varphi}{\sqrt\varphi}=\varphi^{-3/2}$ (using $\varphi-1=1/\varphi$)", (PHI14 - 1) / sp.sqrt(PHI14), PHI14 ** sp.Rational(-3, 2)),
    (r"$r_{\mathrm{out}}=R+a=\dfrac{\varphi+1}{\sqrt\varphi}=\dfrac{\varphi^2}{\sqrt\varphi}=\varphi^{3/2}$ (using $\varphi+1=\varphi^2$)", (PHI14 + 1) / sp.sqrt(PHI14), PHI14 ** sp.Rational(3, 2)),
    (r"$\dfrac{r_{\mathrm{out}}}{r_{\mathrm{in}}}=\varphi^{3}$, $\ \Big(\dfrac{r_{\mathrm{out}}}{r_{\mathrm{in}}}\Big)^2=\varphi^6$", (PHI14 ** sp.Rational(3, 2) / PHI14 ** sp.Rational(-3, 2)) ** 2, PHI14 ** 6),
])


# ------------------------------------------------------------------ derivations (presentation; every step re-checked by derive())
derive(N_lens, [
    (r"$w=e^{2\pi im/10}$ multiplies both $z_1,z_2$ by the same phase, i.e. moves $\xi_1,\xi_2$ together along the fibre: $\mathbf n(wz)=\mathbf n(z)$", lambda: nvec(w10 * zv), lambda: nvec(zv)),
    (r"In the section $\xi_1=0$ the connection is $A=\sin^2\eta\,d\xi_2$, so $F=dA=2\sin\eta\cos\eta\,d\eta\wedge d\xi_2$", sp.diff(sp.sin(eta) ** 2, eta), 2 * sp.sin(eta) * sp.cos(eta)),
    (r"$c_1=\dfrac1{2\pi}\displaystyle\int_{S^2}F=\frac1{2\pi}\int_0^{2\pi}\!\!\int_0^{\pi/2}2\sin\eta\cos\eta\,d\eta\,d\xi_2=1$",
     lambda: sp.integrate(sp.integrate(2 * sp.sin(eta) * sp.cos(eta), (eta, 0, sp.pi / 2)), (x2, 0, 2 * sp.pi)) / (2 * sp.pi), 1),
    (r"In $S^3/\mathbb Z_{10}$ the fibre has period $2\pi/10$; the connection normalised to that period is $10A$, so the quotient bundle has $c_1=10$.",),
])
_w = rr * sp.exp(sp.I * th)
derive(N_circ, [
    (r"Steps $d_0,\,d_0w,\,d_0w^2,\dots$ with $w=re^{i\theta}$, $|w|<1$: the endpoint is the geometric sum $P=d_0/(1-w)$. Take $d_0=1$ (the result scales with $d_0$).",),
    (r"With $c=\dfrac{1}{1-r^2}$: $\ P-c=\dfrac{(1-r^2)-(1-re^{i\theta})}{(1-re^{i\theta})(1-r^2)}=\dfrac{r\,(e^{i\theta}-r)}{(1-re^{i\theta})(1-r^2)}$",
     Pinf - c_loc, rr * (sp.exp(sp.I * th) - rr) / ((1 - _w) * (1 - rr ** 2))),
    (r"$|e^{i\theta}-r|^2=1-2r\cos\theta+r^2=|1-re^{i\theta}|^2$, so the fraction has modulus $\dfrac{r}{1-r^2}$: $\ |P-c|=\dfrac{r}{1-r^2}$ for every $\theta$",
     lambda: sp.expand(sp.expand_complex((sp.exp(sp.I * th) - rr) * (sp.exp(-sp.I * th) - rr))),
     lambda: sp.expand(sp.expand_complex((1 - _w) * (1 - rr * sp.exp(-sp.I * th))))),
    (r"Radius equal to the first step: $\dfrac{r}{1-r^2}=1\iff r^2+r-1=0\iff r=\dfrac{\sqrt5-1}{2}=\dfrac1\varphi$", lambda: sp.solve(sp.Eq(R_loc, 1), rr)[0], 1 / PHI14),
    (r"Then $1-r^2=1-\dfrac1{\varphi^2}=\dfrac1\varphi$, so the centre is $c=\dfrac{d_0}{1/\varphi}=\varphi\,d_0$", c_loc.subs(rr, 1 / PHI14), PHI14),
])
_c5, _s5 = sp.cos(sp.pi / 5), sp.sin(sp.pi / 5)
derive(N_gtri, [
    (r"$|1-q/\varphi|^2=\Big(1-\dfrac{\cos\frac\pi5}{\varphi}\Big)^2+\dfrac{\sin^2\frac\pi5}{\varphi^2}=1-\dfrac{2\cos\frac\pi5}{\varphi}+\dfrac{1}{\varphi^2}$",
     (1 - _c5 / PHI14) ** 2 + (_s5 / PHI14) ** 2, 1 - 2 * _c5 / PHI14 + 1 / PHI14 ** 2),
    (r"$\cos\frac\pi5=\dfrac\varphi2$", _c5, PHI14 / 2),
    (r"So $|1-q/\varphi|^2=1-1+\dfrac1{\varphi^2}=\dfrac1{\varphi^2}$, and $|P|=\dfrac{1}{|1-q/\varphi|}=\varphi$", 1 - 2 * (PHI14 / 2) / PHI14 + 1 / PHI14 ** 2, 1 / PHI14 ** 2),
    (r"Triangle start, centre, endpoint: sides $\varphi,\varphi,1$. Law of cosines at the start: $\cos A=\dfrac{\varphi^2+\varphi^2-1}{2\varphi^2}=1-\dfrac{1}{2\varphi^2}=\dfrac\varphi2=\cos\frac\pi5$",
     (2 * PHI14 ** 2 - 1) / (2 * PHI14 ** 2), PHI14 / 2),
    (r"$w^{10}=\dfrac{q^{10}}{\varphi^{10}}$ and $q^{10}=e^{2\pi i}=1$: $w^{10}=\varphi^{-10}$, real and positive", q ** 10, 1),
])

HEADER = """LEDGER -- root (Faddeev & Niemi) + layers 1-14. Generated by proof/layer14.py.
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
             ('LAYER 13: the swap (tube exchange), its SU(2) path, the mixing-angle field', reg[L13.N_L12_END:N_L13_END]),
             ('LAYER 14: Q_group = 10 as the holonomy order; the two phi routes', reg[N_L13_END:])]
    out = HEADER + ''.join(f'\n=== {t_} ===\n\n' + '\n\n'.join(n.line() for n in ns) + '\n' for t_, ns in parts)
    print(out)
    with open(os.path.join(os.path.dirname(os.path.abspath(__file__)), 'ledger.txt'), 'w') as fh:
        fh.write(out)
