"""Layer 13: the swap of the two tubes, its SU(2) path, and azimuthal averages under R1(gamma).
Run:  python3.11 proof/layer13.py  (writes proof/ledger.txt)

Builds on layer 4 (inner/outer tubes on S^3), layer 5 (left action of SU(2)), layer 11 (the equivariant functional).
The exchange z1 <-> z2 of the two tubes is the pi rotation of the target about n1; the left SU(2) action gives the
continuous path. One rotation sense throughout: n' = R1(gamma) n, R1 the rotation about n1 by +gamma, so
n3' = cos(gamma) n3 + sin(gamma) n2, from U(gamma) = cos(gamma/2) - i sin(gamma/2) sigma1.
With unweighted J4 = int F^2 (layer 11), both J2iso_fb and J4 are O(3)-invariant under constant gamma; only J2a breaks
O(3) -> U(1) via w'^2 = (1 - n3'^2)^2. (Exploratory mixing_angle_field and retired smoothed_feedback_medium removed after
the exact equivariant m(r,z) solver and 3D stability proof of notes (k), (nn), (oo).)
"""
import math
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
from engine import Node, zero, derive, cached_expr                                        # noqa: E402

N_L12_END = len(Node.registry)

s1 = sp.Matrix([[0, 1], [1, 0]]); s2 = sp.Matrix([[0, -sp.I], [sp.I, 0]]); s3 = sp.Matrix([[1, 0], [0, -1]])
eta, x1, x2, t = sp.symbols('eta xi1 xi2 gamma', real=True)
zv = sp.Matrix([sp.cos(eta) * sp.exp(sp.I * x1), sp.sin(eta) * sp.exp(sp.I * x2)])
nvec = lambda w: sp.Matrix([sp.simplify(sp.expand((w.H * S * w)[0])) for S in (s1, s2, s3)])
R1 = lambda a: sp.Matrix([[1, 0, 0], [0, sp.cos(a), -sp.sin(a)], [0, sp.sin(a), sp.cos(a)]])
zs = sp.Matrix([zv[1], zv[0]])                                       # z1 <-> z2

# ------------------------------------------------------------------ the swap on S^3
n0, ns = nvec(zv), nvec(zs)
N_swap = Node('swap_is_tube_exchange', 'DERIVED',
              'z1 <-> z2 sends (eta, xi1, xi2) -> (pi/2 - eta, xi2, xi1): f = 2 eta -> pi - f, Phi = xi2 - xi1 -> -Phi, and '
              'n -> (n1, -n2, -n3), the pi rotation of S^2 about n1; the inner tube (around z2 = 0) and the outer tube (around '
              'z1 = 0) are exchanged', [L4.N_tubes, L4.N_hopf],
              check=lambda: zero((ns - sp.Matrix([n0[0], -n0[1], -n0[2]])).dot(ns - sp.Matrix([n0[0], -n0[1], -n0[2]]))
                                 + (zs - sp.Matrix([sp.cos(sp.pi / 2 - eta) * sp.exp(sp.I * x2),
                                                    sp.sin(sp.pi / 2 - eta) * sp.exp(sp.I * x1)])).norm() ** 2))
N_swap.tex = r'''$z_1 \leftrightarrow z_2$ sends $(\eta,\xi_1,\xi_2)\mapsto(\tfrac{\pi}{2}-\eta,\;\xi_2,\;\xi_1)$: $f=2\eta\mapsto\pi-f$, $\Phi=\xi_2-\xi_1\mapsto-\Phi$, and $\mathbf n\mapsto(n_1,-n_2,-n_3)$, the $\pi$ rotation of $S^2$ about $n_1$. The inner tube (around $z_2=0$) and the outer tube (around $z_1=0$) are exchanged.'''
Acomp = lambda w: [sp.im(sp.expand((w.H * w.diff(v))[0])) for v in (x1, x2)]
N_swapA = Node('swap_preserves_connection', 'DERIVED',
               'the Hopf connection A = cos^2 eta grad xi1 + sin^2 eta grad xi2 is unchanged by z1 <-> z2', [N_swap, L4.N_conn],
               check=lambda: zero(sum((p - q) ** 2 for p, q in zip(Acomp(zs), Acomp(zv)))))
N_swapA.tex = r'''The Hopf connection $A=\cos^2\eta\,\nabla\xi_1+\sin^2\eta\,\nabla\xi_2$ is unchanged by $z_1\leftrightarrow z_2$.'''
fs, Ps = sp.symbols('f Phi', real=True)
gf = sp.symbols('f_r f_z', real=True); gP = sp.symbols('Phi_r Phi_z Phi_phi', real=True)
kern_s = lambda f_, sgn: ((sgn * gf[0]) ** 2 + (sgn * gf[1]) ** 2) + sp.sin(f_) ** 2 * sum((sgn * v) ** 2 for v in gP)
cross_s = lambda f_, sgn: (((sgn * gf[0]) * (sgn * gP[1]) - (sgn * gf[1]) * (sgn * gP[0])) ** 2
                           + ((sgn * gf[0]) ** 2 + (sgn * gf[1]) ** 2) * (sgn * gP[2]) ** 2)
N_swapW = Node('swap_preserves_densities', 'DERIVED',
               'under f -> pi - f, Phi -> -Phi (grad f -> -grad f, grad Phi -> -grad Phi): kern, the two-tube weights sin^2 f, '
               'sin^4 f, and the unweighted J4 density sin^2 f |grad f x grad Phi|^2 are unchanged -- the swapped field has the same energy',
               [N_swap, L11.N_J2iso, L11.N_J4, L11.N_J2a_t],
               check=lambda: zero((sp.sin(sp.pi - fs) ** 2 - sp.sin(fs) ** 2) ** 2
                                  + (sp.sin(sp.pi - fs) ** 2 * cross_s(sp.pi - fs, -1) - sp.sin(fs) ** 2 * cross_s(fs, 1)) ** 2
                                  + (kern_s(sp.pi - fs, -1) - kern_s(fs, 1)) ** 2))
N_swapW.tex = r'''Under $f\mapsto\pi-f$, $\Phi\mapsto-\Phi$ ($\nabla f\mapsto-\nabla f$, $\nabla\Phi\mapsto-\nabla\Phi$): $\mathrm{kern}$, the two-tube weights $\sin^2 f$, $\sin^4 f$, and the unweighted $J_4$ density $\sin^2 f\,|\nabla f\times\nabla\Phi|^2$ are unchanged. The swapped field has the same energy.'''

# ------------------------------------------------------------------ the continuous path: left SU(2) action
U = sp.cos(t / 2) * sp.eye(2) - sp.I * sp.sin(t / 2) * s1
N_path = Node('swap_path_is_left_action', 'DERIVED',
              'U(gamma) = cos(gamma/2) - i sin(gamma/2) sigma1 acting on z rotates n about n1 by +gamma: n -> R1(gamma) n; '
              'U(pi) z = -i (z2, z1), the swap times a common fiber phase (invisible to n, layer 4): gamma in [0, pi] is a '
              'continuous path from the field to its tube-exchanged image', [L5.N_left, N_swap, L4.N_fiber],
              check=lambda: zero((nvec(U * zv) - R1(t) * n0).norm() ** 2
                                 + (sp.simplify(U.subs(t, sp.pi) * zv) + sp.I * zs).norm() ** 2))
N_path.tex = r'''$U(\gamma)=\cos\tfrac{\gamma}{2}-i\sin\tfrac{\gamma}{2}\,\sigma_1$ acting on $z$ rotates $\mathbf n$ about $n_1$ by $+\gamma$: $\mathbf n\mapsto R_1(\gamma)\,\mathbf n$. $U(\pi)\,z=-i\,(z_2,z_1)$ is the swap times a common fibre phase (invisible to $\mathbf n$), so $\gamma\in[0,\pi]$ is a continuous path from the field to its tube-exchanged image.'''

# ------------------------------------------------------------------ a position-dependent rotation gamma(x)
X = sp.symbols('x y z', real=True)
gx, fx, Px = (sp.Function(nm)(*X) for nm in ('gamma', 'f', 'Phi'))
nx = sp.Matrix([sp.sin(fx) * sp.cos(Px), sp.sin(fx) * sp.sin(Px), sp.cos(fx)])
mx = R1(gx) * nx
dX = lambda v, i: v.diff(X[i])
E2l = sum(dX(mx, i).dot(dX(mx, i)) for i in range(3))
E2r = (sum(dX(nx, i).dot(dX(nx, i)) for i in range(3)) + sum(gx.diff(v) ** 2 for v in X) * (1 - nx[0] ** 2)
       + 2 * sum(gx.diff(v) * (nx[1] * nx[2].diff(v) - nx[2] * nx[1].diff(v)) for v in X))
N_E2g = Node('E2_under_gamma_field', 'DERIVED',
             'for n\' = R1(gamma(x)) n: (d n\')^2 = (d n)^2 + |grad gamma|^2 (1 - n1^2) + 2 grad gamma . (n2 grad n3 - n3 grad n2) '
             '(all three directions); a constant gamma leaves the FN E2 density unchanged', [N_path, R.N_H],
             check=lambda: zero(sp.expand(E2l - E2r)))
N_E2g.tex = r'''For $\mathbf n'=R_1(\gamma(x))\,\mathbf n$:
\[(\partial\mathbf n')^2=(\partial\mathbf n)^2+|\nabla\gamma|^2(1-n_1^2)+2\,\nabla\gamma\cdot(n_2\nabla n_3-n_3\nabla n_2)\]
(all three directions). A constant $\gamma$ leaves the FN $E_2$ density unchanged.'''
Fx = lambda v, i, j: v.dot(dX(v, i).cross(dX(v, j)))
pairs = [(0, 1), (0, 2), (1, 2)]
N_Fg = Node('F_under_gamma_field', 'DERIVED',
            'F\'_ij = F_ij + d_i gamma d_j n1 - d_j gamma d_i n1, i.e. F\' = F + d gamma ^ d n1; and F ^ d n1 = 0 pointwise '
            '(F and d n1 are pulled back from the 2-sphere); a constant gamma leaves F and the FN E4 density unchanged',
            [N_path, R.N_map],
            check=lambda: zero(sum(sp.expand(Fx(mx, i, j) - Fx(nx, i, j) - (gx.diff(X[i]) * nx[0].diff(X[j])
                                                                          - gx.diff(X[j]) * nx[0].diff(X[i]))) ** 2
                                   for i, j in pairs)
                               + sp.expand(Fx(nx, 0, 1) * nx[0].diff(X[2]) - Fx(nx, 0, 2) * nx[0].diff(X[1])
                                           + Fx(nx, 1, 2) * nx[0].diff(X[0])) ** 2))
N_Fg.tex = r'''$F'_{ij}=F_{ij}+\partial_i\gamma\,\partial_j n_1-\partial_j\gamma\,\partial_i n_1$, i.e. $F'=F+d\gamma\wedge dn_1$; and $F\wedge dn_1=0$ pointwise ($F$ and $dn_1$ are pulled back from $S^2$). A constant $\gamma$ leaves $F$ and the FN $E_4$ density unchanged.'''
N_Qg = Node('hopf_charge_under_gamma_field', 'DERIVED',
            'with F = dA: F\' = d(A + gamma d n1), and A\' ^ F\' = A ^ F + A ^ d gamma ^ d n1 (the gamma d n1 ^ F term vanishes '
            'by F ^ d n1 = 0, and d n1 ^ d gamma ^ d n1 = 0); A ^ d gamma ^ d n1 = -d(gamma A ^ d n1) + gamma F ^ d n1 = '
            '-d(gamma A ^ d n1), a total derivative whose boundary term vanishes when n -> constant at infinity: Q\' = Q for '
            'every smooth gamma(x) that is bounded at infinity', [N_Fg],
            check=lambda: zero(sp.expand(Fx(nx, 0, 1) * nx[0].diff(X[2]) - Fx(nx, 0, 2) * nx[0].diff(X[1])
                                         + Fx(nx, 1, 2) * nx[0].diff(X[0]))))
N_Qg.tex = r'''With $F=dA$: $F'=d(A+\gamma\,dn_1)$, and
\[A'\wedge F'=A\wedge F+A\wedge d\gamma\wedge dn_1\]
(the $\gamma\,dn_1\wedge F$ term vanishes by $F\wedge dn_1=0$, and $dn_1\wedge d\gamma\wedge dn_1=0$). Then $A\wedge d\gamma\wedge dn_1=-d(\gamma\,A\wedge dn_1)+\gamma\,F\wedge dn_1=-d(\gamma\,A\wedge dn_1)$, a total derivative whose boundary term vanishes when $\mathbf n\to$ const at infinity: $Q'=Q$ for every smooth $\gamma(x)$ bounded at infinity.'''
N_wg = Node('weights_see_gamma', 'DERIVED',
            'n3\' = cos(gamma) cos f + sin(gamma) sin f sin Phi, so w\' = 1 - n3\'^2 changes with gamma while both J2iso_fb '
            'and unweighted J4 = int F^2 are strictly O(3)-invariant under constant gamma; at gamma = pi, w\' = sin^2 f. '
            'Only the semi-Dirac two-tube term J2a (carrying w\'^2) singles out the n3 axis (O(3) -> U(1)) and carries the '
            'constant-gamma energy dependence along the swap path',
            [N_path, L11.N_J4, L11.N_J2a_t, N_E2g, N_Fg],
            check=lambda: zero((mx[2] - (sp.cos(gx) * sp.cos(fx) + sp.sin(gx) * sp.sin(fx) * sp.sin(Px))) ** 2
                               + ((1 - mx[2] ** 2).subs(gx, sp.pi) - sp.sin(fx) ** 2) ** 2))
N_wg.tex = r'''$n_3'=\cos\gamma\cos f+\sin\gamma\sin f\sin\Phi$, so $w'=1-n_3'^2$ changes with $\gamma$ while both $J_{2\mathrm{iso}}^{\mathrm{fb}}$ and unweighted $J_4=\int F^2$ are strictly $O(3)$-invariant under constant $\gamma$. At $\gamma=\pi$, $w'=\sin^2 f$. Only the semi-Dirac two-tube term $J_{2a}$ (carrying $w'^2$) singles out the $n_3$ axis ($O(3)\to U(1)$) and carries the constant-$\gamma$ energy dependence along the swap path.'''

# ------------------------------------------------------------------ azimuthal average in the axisymmetric reduction
f, g, P = sp.symbols('f gamma Phi', real=True)
fr, fz, gr, gz, cr, cz = sp.symbols('f_r f_z gamma_r gamma_z chi_r chi_z', real=True)
r = sp.symbols('r', positive=True)
n_ = sp.Matrix([sp.sin(f) * sp.cos(P), sp.sin(f) * sp.sin(P), sp.cos(f)])
m_ = R1(g) * n_
grads = {'f': [fr, fz, 0], 'g': [gr, gz, 0], 'P': [cr, cz, 1 / r]}      # orthonormal (r, z, varphi); Phi = chi + varphi
dm = [m_.diff(f) * grads['f'][i] + m_.diff(g) * grads['g'][i] + m_.diff(P) * grads['P'][i] for i in range(3)]
def _wallis(a, b):
    """Exact (1/2pi) int_0^{2pi} cos(t)^a sin(t)^b dt."""
    if (a & 1) or (b & 1):
        return sp.Integer(0)
    return sp.Rational(math.prod(range(1, a, 2)) * math.prod(range(1, b, 2)), math.prod(range(2, a + b + 1, 2)))


def avg(e):
    """Exact varphi-average via Wallis integrals for trigonometric polynomials in Phi (with exact cos^2 -> 1 - sin^2 reduction)."""
    c, s = sp.cos(P), sp.sin(P)
    ex = sp.expand(e)
    out = []
    for term in sp.Add.make_args(ex):
        a = b = 0
        rest = []
        for fac in sp.Mul.make_args(term):
            if fac == c:
                a += 1
            elif fac == s:
                b += 1
            elif fac.is_Pow and fac.base == c and fac.exp.is_Integer and fac.exp > 0:
                a += int(fac.exp)
            elif fac.is_Pow and fac.base == s and fac.exp.is_Integer and fac.exp > 0:
                b += int(fac.exp)
            elif fac.has(P):
                return sp.simplify(sp.integrate(sp.expand(sp.expand_trig(e)), (P, 0, 2 * sp.pi)) / (2 * sp.pi))
            else:
                rest.append(fac)
        w = _wallis(a, b)
        if w != 0:
            out.append(w * sp.Mul(*rest))
    res = sp.Add(*out)
    return sp.expand(res.replace(
        lambda x: x.is_Pow and x.base.func == sp.cos and x.exp.is_Integer and x.exp >= 2,
        lambda x: (1 - sp.sin(x.base.args[0]) ** 2) ** (int(x.exp) // 2) * (x.base if int(x.exp) % 2 else 1)))


A_ = cr ** 2 + cz ** 2 + 1 / r ** 2
kern0 = fr ** 2 + fz ** 2 + sp.sin(f) ** 2 * A_
cross0 = (fr * cz - fz * cr) ** 2 + (fr ** 2 + fz ** 2) / r ** 2
g0 = {g: 0, gr: 0, gz: 0}
mir = {fz: -fz, gz: -gz, cr: -cr}                                     # z -> -z with f, gamma even: chi_r odd, chi_z even


def chk_avg():
    w_ = sp.expand(1 - m_[2] ** 2)
    kern_ = sp.expand(sum(v.dot(v) for v in dm))
    F2_ = sp.expand(sum(m_.dot(dm[i].cross(dm[j])) ** 2 for i, j in pairs))
    K_av, W_av = avg(kern_), avg(w_)
    J2a_av, J4_av = avg(w_ ** 2 * kern_), avg(F2_)
    z_ = lambda e_: sp.Integer(0) if zero(e_)[0] else sp.simplify(e_)
    red = [z_(K_av.subs(g0) - kern0), z_(J2a_av.subs(g0) - sp.sin(f) ** 4 * kern0),
           z_(J4_av.subs(g0) - sp.sin(f) ** 2 * cross0)]
    kform = z_(K_av - kern0 - (gr ** 2 + gz ** 2) * (1 - sp.sin(f) ** 2 / 2))
    wform = z_(W_av - (sp.sin(f) ** 2 + sp.sin(g) ** 2 * (1 - sp.Rational(3, 2) * sp.sin(f) ** 2)))
    j4const = z_(J4_av.subs({gr: 0, gz: 0}) - sp.sin(f) ** 2 * cross0)
    even = [z_(e.subs(mir, simultaneous=True) - e) for e in (K_av, J2a_av, J4_av)]
    swp = [z_(e.subs({g: sp.pi, gr: 0, gz: 0}).subs(f, sp.pi - f) - e.subs(g0)) for e in (K_av, J2a_av, J4_av)]
    ok = all(v == 0 for v in red + [kform, wform, j4const] + even + swp)
    return (True if ok else None,
            f'gamma = 0 reductions {red}; <kern\'> - kern - |grad gamma|^2 (1 - sin^2 f/2) = {kform}; <w\'> form {wform}; '
            f'constant-gamma <F\'^2> = sin^2 f cross0 ({j4const}); z-mirror {even}; gamma = pi with f -> pi - f {swp}; '
            f'terms: <w\'^2 kern\'> {len(sp.expand(J2a_av).args)}, <F\'^2> {len(sp.expand(J4_av).args)}')


N_avg = Node('azimuthal_average_with_gamma', 'DERIVED',
             'in the fixed-phase ansatz (f(r, z), Phi = chi + varphi) with gamma = gamma(r, z), the exact varphi-averages of '
             'n\' = R1(gamma) n are closed-form functions of (f, gamma, grad f, grad gamma, grad chi, r): '
             '<kern\'> = kern + |grad gamma|^2 (1 - sin^2 f/2), <sin^2 f\'> = sin^2 f + sin^2 gamma (1 - 3 sin^2 f/2), '
             '<w\'^2 kern\'>, and unweighted <F\'^2> (which equals sin^2 f |grad f x grad Phi|^2 identically for any constant gamma). '
             'At gamma = 0 they reduce to kern, sin^4 f kern, and unweighted sin^2 f |grad f x grad Phi|^2; they are even under '
             'z -> -z and invariant at gamma = pi with f -> pi - f',
             [N_E2g, N_Fg, N_wg, N_swapW, L11.N_red, L11.N_gradPhi, L11.N_J4, L11.N_J2a_t], check=chk_avg)
N_avg.tex = r'''In the fixed-phase ansatz ($f(r,z)$, $\Phi=\chi+\varphi$) with $\gamma=\gamma(r,z)$, the exact $\varphi$-averages of $\mathbf n'=R_1(\gamma)\mathbf n$ are closed-form functions of $(f,\gamma,\nabla f,\nabla\gamma,\nabla\chi,r)$:
\[\langle\mathrm{kern}'\rangle=\mathrm{kern}+|\nabla\gamma|^2\bigl(1-\tfrac12\sin^2 f\bigr),\qquad \langle\sin^2 f'\rangle=\sin^2 f+\sin^2\gamma\,\bigl(1-\tfrac32\sin^2 f\bigr),\]
$\langle w'^2\mathrm{kern}'\rangle$, and unweighted $\langle F'^2\rangle$ (equal to $\sin^2 f\,|\nabla f\times\nabla\Phi|^2$ identically for any constant $\gamma$). At $\gamma=0$ they reduce to $\mathrm{kern}$, $\sin^4 f\,\mathrm{kern}$, and unweighted $\sin^2 f\,|\nabla f\times\nabla\Phi|^2$; they are even under $z\to-z$ and invariant at $\gamma=\pi$ with $f\to\pi-f$.'''

# ------------------------------------------------------------------ derivations (presentation; every step re-checked by derive())
derive(N_swap, [
    (r"$z=(\cos\eta\,e^{i\xi_1},\ \sin\eta\,e^{i\xi_2})$; the swap $z_1\leftrightarrow z_2$ gives $(\sin\eta\,e^{i\xi_2},\ \cos\eta\,e^{i\xi_1})=\big(\cos(\tfrac\pi2-\eta)\,e^{i\xi_2},\ \sin(\tfrac\pi2-\eta)\,e^{i\xi_1}\big)$",
     zs, sp.Matrix([sp.cos(sp.pi / 2 - eta) * sp.exp(sp.I * x2), sp.sin(sp.pi / 2 - eta) * sp.exp(sp.I * x1)])),
    (r"So $\eta\to\tfrac\pi2-\eta$ and $\xi_1\leftrightarrow\xi_2$: $f=2\eta\to\pi-f$ and $\Phi=\xi_2-\xi_1\to-\Phi$.",),
    (r"The Hopf map: $\mathbf n=z^\dagger\boldsymbol\sigma z=(\sin2\eta\cos\Phi,\ \sin2\eta\sin\Phi,\ \cos2\eta)=(\sin f\cos\Phi,\ \sin f\sin\Phi,\ \cos f)$",
     n0, sp.Matrix([sp.sin(2 * eta) * sp.cos(x2 - x1), sp.sin(2 * eta) * sp.sin(x2 - x1), sp.cos(2 * eta)])),
    (r"With $\sin(\pi-f)=\sin f$, $\cos(\pi-f)=-\cos f$, $\cos(-\Phi)=\cos\Phi$, $\sin(-\Phi)=-\sin\Phi$: $\mathbf n\to(n_1,-n_2,-n_3)$, the $\pi$ rotation about $n_1$",
     ns, sp.Matrix([n0[0], -n0[1], -n0[2]])),
    (r"The inner core ($\eta=0$, around $z_2=0$) and the outer core ($\eta=\pi/2$, around $z_1=0$) trade places.",),
])
derive(N_path, [
    (r"$U(\gamma)=\cos\tfrac\gamma2-i\sin\tfrac\gamma2\,\sigma_1$ acts on $z$; then $n'_j=(Uz)^\dagger\sigma_j(Uz)=z^\dagger\,(U^\dagger\sigma_jU)\,z$.",),
    (r"$U^\dagger\sigma_1U=\sigma_1$ ($U$ commutes with $\sigma_1$)", lambda: U.H * s1 * U, s1),
    (r"$U^\dagger\sigma_2U=\cos\gamma\,\sigma_2-\sin\gamma\,\sigma_3$", lambda: U.H * s2 * U, sp.cos(t) * s2 - sp.sin(t) * s3),
    (r"$U^\dagger\sigma_3U=\cos\gamma\,\sigma_3+\sin\gamma\,\sigma_2$", lambda: U.H * s3 * U, sp.cos(t) * s3 + sp.sin(t) * s2),
    (r"So $n_1'=n_1$, $n_2'=\cos\gamma\,n_2-\sin\gamma\,n_3$, $n_3'=\sin\gamma\,n_2+\cos\gamma\,n_3$: $\mathbf n'=R_1(\gamma)\,\mathbf n$",
     lambda: nvec(U * zv), lambda: R1(t) * n0),
    (r"$U(\pi)=-i\sigma_1$, so $U(\pi)\,z=-i\,(z_2,z_1)$: the swap times the common fibre phase $-i$", lambda: sp.simplify(U.subs(t, sp.pi) * zv), -sp.I * zs),
])
_L1 = sp.Matrix([[0, 0, 0], [0, 0, -1], [0, 1, 0]])
_e1 = sp.Matrix([1, 0, 0])
derive(N_E2g, [
    (r"$\partial\mathbf n'=\partial\big(R_1(\gamma)\mathbf n\big)=R_1\big(\partial\mathbf n+\partial\gamma\,L_1\mathbf n\big)$ with $L_1=R_1^{\mathsf T}\,\partial_\gamma R_1$",
     R1(t).T * R1(t).diff(t), _L1),
    (r"$L_1\mathbf n=\mathbf e_1\times\mathbf n=(0,-n_3,n_2)$", _L1 * nx, _e1.cross(nx)),
    (r"$R_1$ is orthogonal, so $|\partial\mathbf n'|^2=|\partial\mathbf n|^2+2\,\partial\gamma\;\partial\mathbf n\cdot L_1\mathbf n+(\partial\gamma)^2\,|L_1\mathbf n|^2$",),
    (r"$\partial\mathbf n\cdot L_1\mathbf n=n_2\,\partial n_3-n_3\,\partial n_2$", dX(nx, 0).dot(_L1 * nx), nx[1] * dX(nx, 0)[2] - nx[2] * dX(nx, 0)[1]),
    (r"$|L_1\mathbf n|^2=n_2^2+n_3^2=1-n_1^2$ ($|\mathbf n|=1$)", (_L1 * nx).dot(_L1 * nx), 1 - nx[0] ** 2),
    (r"Summed over the three directions: $(\partial\mathbf n')^2=(\partial\mathbf n)^2+|\nabla\gamma|^2(1-n_1^2)+2\,\nabla\gamma\cdot(n_2\nabla n_3-n_3\nabla n_2)$",
     E2l, E2r),
])
_a = sp.Matrix(sp.symbols('a1 a2 a3')); _m = sp.Matrix(sp.symbols('m1 m2 m3'))
derive(N_Fg, [
    (r"A rotation leaves the triple product unchanged: $F'_{ij}=\mathbf n\cdot\big[(\partial_i\mathbf n+\partial_i\gamma\,L_1\mathbf n)\times(\partial_j\mathbf n+\partial_j\gamma\,L_1\mathbf n)\big]$",),
    (r"$=F_{ij}+\partial_j\gamma\;\mathbf n\cdot(\partial_i\mathbf n\times L_1\mathbf n)+\partial_i\gamma\;\mathbf n\cdot(L_1\mathbf n\times\partial_j\mathbf n)$; the $\partial_i\gamma\,\partial_j\gamma$ term has $L_1\mathbf n\times L_1\mathbf n=0$",),
    (r"With $L_1\mathbf n=\mathbf e_1\times\mathbf n$: $\ \mathbf n\cdot\big(\mathbf a\times(\mathbf e_1\times\mathbf n)\big)=(\mathbf a\cdot\mathbf n)(\mathbf n\cdot\mathbf e_1)-(\mathbf a\cdot\mathbf e_1)(\mathbf n\cdot\mathbf n)$",
     _m.dot(_a.cross(_e1.cross(_m))), _a.dot(_m) * _m.dot(_e1) - _a.dot(_e1) * _m.dot(_m)),
    (r"For $\mathbf a=\partial_i\mathbf n$: $\partial_i\mathbf n\cdot\mathbf n=0$ ($|\mathbf n|=1$) and $\mathbf n\cdot\mathbf n=1$, so $\mathbf n\cdot(\partial_i\mathbf n\times L_1\mathbf n)=-\partial_in_1$",
     nx.dot(dX(nx, 0)), 0),
    (r"Hence $F'_{ij}=F_{ij}+\partial_i\gamma\,\partial_jn_1-\partial_j\gamma\,\partial_in_1$, i.e. $F'=F+d\gamma\wedge dn_1$.",),
])
_A = sp.Matrix([sp.Function(n_)(*X) for n_ in ('A_1', 'A_2', 'A_3')]); _n1 = sp.Function('n_1')(*X)
_grad = lambda h: sp.Matrix([h.diff(v) for v in X])
_div = lambda V: sum(V[i_].diff(X[i_]) for i_ in range(3))
_curl = lambda V: sp.Matrix([V[2].diff(X[1]) - V[1].diff(X[2]), V[0].diff(X[2]) - V[2].diff(X[0]), V[1].diff(X[0]) - V[0].diff(X[1])])
derive(N_Qg, [
    (r"$d(\gamma\,dn_1)=d\gamma\wedge dn_1$, so $F'=F+d\gamma\wedge dn_1=d(A+\gamma\,dn_1)$: take $A'=A+\gamma\,dn_1$.",),
    (r"$A'\wedge F'=A\wedge F+A\wedge d\gamma\wedge dn_1+\gamma\,dn_1\wedge F+\gamma\,dn_1\wedge d\gamma\wedge dn_1$; the third term is $\gamma\,F\wedge dn_1=0$ and the fourth has $dn_1\wedge dn_1=0$.",),
    (r"In components ($A\wedge d\gamma\wedge dn_1=\mathbf A\cdot(\nabla\gamma\times\nabla n_1)$, $d(\gamma A\wedge dn_1)=\nabla\cdot(\gamma\,\mathbf A\times\nabla n_1)$, $F\wedge dn_1=(\nabla\times\mathbf A)\cdot\nabla n_1$): $\ \mathbf A\cdot(\nabla\gamma\times\nabla n_1)=-\nabla\cdot(\gamma\,\mathbf A\times\nabla n_1)+\gamma\,(\nabla\times\mathbf A)\cdot\nabla n_1$",
     _A.dot(_grad(gx).cross(_grad(_n1))), -_div(gx * _A.cross(_grad(_n1))) + gx * _curl(_A).dot(_grad(_n1))),
    (r"With $F\wedge dn_1=0$ the extra term is $-d(\gamma A\wedge dn_1)$, a total derivative; its boundary term vanishes when $\mathbf n\to$ const at infinity, so $Q'=\int A'\wedge F'=\int A\wedge F=Q$.",),
])
derive(N_wg, [
    (r"$n_3'=\sin\gamma\,n_2+\cos\gamma\,n_3=\cos\gamma\cos f+\sin\gamma\sin f\sin\Phi$", mx[2], sp.cos(gx) * sp.cos(fx) + sp.sin(gx) * sp.sin(fx) * sp.sin(Px)),
    (r"At $\gamma=\pi$: $n_3'=-\cos f$, so $\sin^2\!f'=1-n_3'^2=\sin^2\!f$", (1 - mx[2] ** 2).subs(gx, sp.pi), sp.sin(fx) ** 2),
])
_f, _g, _P = sp.symbols('f gamma Phi', real=True)
_av = lambda e: sp.integrate(sp.expand(e), (_P, 0, 2 * sp.pi)) / (2 * sp.pi)
_n3p = sp.cos(_g) * sp.cos(_f) + sp.sin(_g) * sp.sin(_f) * sp.sin(_P)
derive(N_avg, [
    (r"Average over the azimuth $\varphi$ (equivalently over $\Phi=\chi+\varphi$): $\langle\cos^2\Phi\rangle=\langle\sin^2\Phi\rangle=\tfrac12$, $\langle\sin\Phi\rangle=0$.",),
    (r"$\langle1-n_1^2\rangle=1-\sin^2\!f\,\langle\cos^2\Phi\rangle=1-\tfrac12\sin^2\!f$", lambda: _av(1 - (sp.sin(_f) * sp.cos(_P)) ** 2), 1 - sp.sin(_f) ** 2 / 2),
    (r"So $\langle\mathrm{kern}'\rangle=\mathrm{kern}+|\nabla\gamma|^2\big(1-\tfrac12\sin^2\!f\big)$, the cross term $2\nabla\gamma\cdot\langle n_2\nabla n_3-n_3\nabla n_2\rangle$ averaging to 0 (this node's check).",),
    (r"$\langle\sin^2\!f'\rangle=\langle1-n_3'^2\rangle=1-\cos^2\!\gamma\cos^2\!f-\tfrac12\sin^2\!\gamma\sin^2\!f$",
     lambda: _av(1 - _n3p ** 2), 1 - sp.cos(_g) ** 2 * sp.cos(_f) ** 2 - sp.sin(_g) ** 2 * sp.sin(_f) ** 2 / 2),
    (r"$=\sin^2\!f+\sin^2\!\gamma\,\big(1-\tfrac32\sin^2\!f\big)$",
     1 - sp.cos(_g) ** 2 * sp.cos(_f) ** 2 - sp.sin(_g) ** 2 * sp.sin(_f) ** 2 / 2, sp.sin(_f) ** 2 + sp.sin(_g) ** 2 * (1 - sp.Rational(3, 2) * sp.sin(_f) ** 2)),
])

HEADER = """LEDGER -- root (Faddeev & Niemi) + layers 1-13. Generated by proof/layer13.py.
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
             ('LAYER 12: Derrick balance, E_geom, Remark P1:rem:stability', reg[L12.N_L11_END:N_L12_END]),
             ('LAYER 13: the swap (tube exchange), its SU(2) path, the mixing-angle field', reg[N_L12_END:])]
    out = HEADER + ''.join(f'\n=== {t_} ===\n\n' + '\n\n'.join(n.line() for n in ns) + '\n' for t_, ns in parts)
    print(out)
    with open(os.path.join(os.path.dirname(os.path.abspath(__file__)), 'ledger.txt'), 'w') as fh:
        fh.write(out)
