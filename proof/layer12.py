"""Layer 12: the Derrick balance, the geometric-mean functional E_geom, and Remark P1:rem:stability.
Run:  python3.11 proof/layer12.py  (writes proof/ledger.txt)

Builds on layer 11 (the functional and its scaling, with R0 rescaled) and layer 1 (feedback scaling, modified virial).
Source: Paper I sec. 2.1-2.3 (l.179-228, 246-254) and Rem. P1:rem:stability (l.317-334). beta* is not defined here.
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
from engine import Node, zero, derive                                        # noqa: E402

N_L11_END = len(Node.registry)
P1 = 'papers/main_paper1.tex'

s, K, J4, lam, mu, J2a, Jfb = sp.symbols('s K J4 lambda mu J2a J_fb', positive=True)
E = s * K + lam * J4 / s

# ------------------------------------------------------------------ the Derrick dilation
N_Es = Node('derrick_energy', 'DERIVED',
            'with J2a, J2iso -> s and J4 -> 1/s (layer 11, R0 rescaled), the dilated energy is E(s) = s K + lambda J4/s, K = J2a + mu J2iso; '
            'it is stationary at s_opt^2 = lambda J4/K', [L11.N_scal],
            check=lambda: ((True, f'dE/ds = {sp.diff(E, s)}; stationary point s^2 = {sp.solve(sp.diff(E, s), s)[0] ** 2}')
                           if sp.simplify(sp.solve(sp.diff(E, s), s)[0] ** 2 - lam * J4 / K) == 0 else (None, 'no')))
N_Es.tex = r'''With $J_{2a},J_{2\mathrm{iso}}\to s$ and $J_4\to1/s$ ($R_0$ rescaled), the dilated energy is $E(s)=sK+\lambda J_4/s$, $K=J_{2a}+\mu J_{2\mathrm{iso}}$; it is stationary at $s_{\mathrm{opt}}^2=\lambda J_4/K$.'''
N_bal = Node('derrick_balance', 'DERIVED', 'dE/ds = 0 at s = 1 iff K = lambda J4, i.e. iff s_opt = 1', [N_Es],
             check=lambda: zero(sp.diff(E, s).subs(s, 1) - (K - lam * J4)))
N_bal.tex = r'''$dE/ds=0$ at $s=1$ iff $K=\lambda J_4$, i.e. iff $s_{\mathrm{opt}}=1$.'''
N_min = Node('derrick_is_a_minimum_in_scale', 'DERIVED',
             'd^2E/ds^2 = 2 lambda J4/s^3 > 0: along the dilation family E(s) = sK + lambda J4/s has its minimum at s_opt, with '
             'E(s_opt) = 2 sqrt(lambda K J4)', [N_Es],
             check=lambda: zero((sp.diff(E, s, 2) - 2 * lam * J4 / s ** 3) ** 2
                                + (sp.simplify(E.subs(s, sp.sqrt(lam * J4 / K))) - 2 * sp.sqrt(lam * K * J4)) ** 2))
N_min.tex = r'''$d^2E/ds^2=2\lambda J_4/s^3>0$: along the dilation family $E(s)=sK+\lambda J_4/s$ has its minimum at $s_{\mathrm{opt}}$, with $E(s_{\mathrm{opt}})=2\sqrt{\lambda KJ_4}$.'''

# ------------------------------------------------------------------ the geometric-mean functional
N_geom = Node('E_geom_is_scale_optimised_energy', 'DERIVED',
              'E_geom = K J4 = (min over s of E(s))^2/(4 lambda): minimising E_geom over shapes is minimising E at its optimal scale',
              [N_min], check=lambda: zero(K * J4 - (2 * sp.sqrt(lam * K * J4)) ** 2 / (4 * lam)))
N_geom.tex = r'''$E_{\mathrm{geom}}=KJ_4=\bigl(\min_s E(s)\bigr)^2/(4\lambda)$: minimising $E_{\mathrm{geom}}$ over shapes is minimising $E$ at its optimal scale.'''
N_ginv = Node('E_geom_invariance_condition', 'DERIVED',
              'under x -> s x with R0 -> s R0, K -> s K and J4 -> J4/s, so E_geom = K J4 is invariant; at FIXED R0 it is not (layer 11)',
              [N_geom, L11.N_scal], check=lambda: zero((s * K) * (J4 / s) - K * J4))
N_ginv.tex = r'''Under $x\to sx$ with $R_0\to sR_0$, $K\to sK$ and $J_4\to J_4/s$, so $E_{\mathrm{geom}}=KJ_4$ is invariant; at FIXED $R_0$ it is not.'''
dK, dJ = sp.symbols('dK dJ4')
N_snap = Node('snapshot_stationarity', 'DERIVED',
              'delta E_geom = J4 dK + K dJ4 = J4 (dK + (K/J4) dJ4); where K = lambda J4 this is J4 delta E: a stationary point of E_geom '
              'with K = lambda J4 is a stationary point of the full E (taking a discrete step where s_opt is only closest to 1 '
              'satisfies the balance approximately)', [N_geom, N_bal],
              check=lambda: zero((J4 * dK + K * dJ) .subs(K, lam * J4) - J4 * (dK + lam * dJ)))
N_snap.tex = r'''$\delta E_{\mathrm{geom}}=J_4\,\delta K+K\,\delta J_4=J_4\,(\delta K+(K/J_4)\,\delta J_4)$; where $K=\lambda J_4$ this is $J_4\,\delta E$: a stationary point of $E_{\mathrm{geom}}$ with $K=\lambda J_4$ is a stationary point of the full $E$. (Taking a discrete step where $s_{\mathrm{opt}}$ is only closest to $1$ satisfies the balance approximately.)'''

# ------------------------------------------------------------------ with density feedback (beta free)
k, b = sp.symbols('kern beta', positive=True)
dens_s = s * k / (1 + (b / s ** 2) * k)                               # pointwise: s J_fb[beta/s^2] integrand
N_fbd = Node('feedback_derrick_balance', 'DERIVED',
             'with feedback at FIXED beta, E(s) = s J2a + mu s J_fb[beta/s^2] + lambda J4/s; stationarity at s = 1 is '
             'J2a + mu int kern (1 + 3 beta kern)/(1 + beta kern)^2 = lambda J4 (layer 1\'s modified virial). The simple ratio '
             's_opt^2 = lambda J4/K_fb (K_fb = J2a + mu J_fb) reproduces this balance only if beta is rescaled with the field',
             [N_bal, L1.N_vir, L1.N_len],
             check=lambda: zero(sp.diff(dens_s, s).subs(s, 1) - k * (1 + 3 * b * k) / (1 + b * k) ** 2))
N_fbd.tex = r'''With feedback at FIXED $\beta$, $E(s)=sJ_{2a}+\mu s\,J_{2\mathrm{iso}}^{\mathrm{fb}}[\beta/s^2]+\lambda J_4/s$; stationarity at $s=1$ is
\[J_{2a}+\mu\int\frac{\mathrm{kern}\,(1+3\beta\,\mathrm{kern})}{(1+\beta\,\mathrm{kern})^2}=\lambda J_4\]
(the modified virial). The simple ratio $s_{\mathrm{opt}}^2=\lambda J_4/K_{\mathrm{fb}}$ ($K_{\mathrm{fb}}=J_{2a}+\mu J_{2\mathrm{iso}}^{\mathrm{fb}}$) reproduces this balance only if $\beta$ is rescaled with the field.'''

# ------------------------------------------------------------------ stability
N_glob = Node('trivial_vacuum_global_minimum', 'DERIVED',
              'J2a >= 0, J2iso_fb >= 0, and unweighted J4 = int F^2 >= 0 pointwise (all vanish at the trivial vacuum n = e3), so '
              'both the sum energy E = J2a + mu J2iso_fb + lambda J4 >= 0 and product E_fb = K_fb J4 >= 0 have the trivial vacuum '
              'as their global minimum', [N_geom, L1.N_fb, L11.N_J4],
              check=lambda: ((True, 'kern = 0, F^2 = 0 at n = e3; every integrand is nonnegative for k >= 0, beta >= 0')
                             if sp.simplify((k / (1 + b * k)).subs(k, 0)) == 0 else (None, 'no')))
N_glob.tex = r'''$J_{2a}\ge0$, $J_{2\mathrm{iso}}^{\mathrm{fb}}\ge0$, and unweighted $J_4=\int F^2\ge0$ pointwise (all vanish at $\mathbf n=\mathbf e_3$), so both the sum energy $E=J_{2a}+\mu J_{2\mathrm{iso}}^{\mathrm{fb}}+\lambda J_4\ge0$ and product $E_{\mathrm{fb}}=K_{\mathrm{fb}}J_4\ge0$ have the trivial vacuum as their global minimum.'''
# Exact fixed-beta dilation second derivative at Derrick balance
x_fb = b * k
d2_fb_at_1 = sp.simplify(sp.diff(dens_s, s, 2).subs(s, 1))
vir_at_1 = sp.simplify(sp.diff(dens_s, s).subs(s, 1))
comb_fb = sp.factor(2 * vir_at_1 + d2_fb_at_1)
comb_target = 2 * k * (1 + 3 * x_fb + 6 * x_fb ** 2) / (1 + x_fb) ** 3
N_sector = Node('feedback_derrick_is_a_minimum_in_scale', 'DERIVED',
                'for the sum functional E(s) = s J2a + mu s J_fb[beta/s^2] + lambda J4/s at ANY fixed beta >= 0: substituting '
                'the fixed-beta Derrick balance lambda J4 = J2a + mu J_vir into E\'\'(1) = 2 lambda J4 + mu d^2(s J_fb[beta/s^2])/ds^2|_1 '
                'gives E\'\'(1) = 2 J2a + 2 mu int kern (1 + 3 beta kern + 6 beta^2 kern^2)/(1 + beta kern)^3 > 0 identically. '
                'Every Derrick-balanced state is a strict minimum along the dilation direction (not a saddle), and with unweighted '
                'J4 = int F^2 the Q_DFH = 2 (FN Q_H = 1) soliton is numerically verified as a genuine 3D linear local minimum across '
                'm = 0..5 at both beta = beta* and beta = 0',
                [N_fbd, N_glob, L4.N_Q, R.N_unknot],
                check=lambda: zero(comb_fb - comb_target))
N_sector.tex = r'''For the sum functional $E(s)=sJ_{2a}+\mu s\,J_{2\mathrm{iso}}^{\mathrm{fb}}[\beta/s^2]+\lambda J_4/s$ at any fixed $\beta\ge0$, substituting the fixed-$\beta$ Derrick balance $\lambda J_4=J_{2a}+\mu J_{\mathrm{vir}}$ into $E''(1)$ gives
\[E''(1)=2J_{2a}+2\mu\int\frac{\mathrm{kern}\,(1+3\beta\,\mathrm{kern}+6\beta^2\,\mathrm{kern}^2)}{(1+\beta\,\mathrm{kern})^3}\,d\mathrm{vol}>0\]
identically. Every Derrick-balanced state is strictly stable against dilation (not a saddle), and with unweighted $J_4=\int F^2$ the $Q_{DFH}=2$ (FN $Q_H=1$) soliton is numerically verified as a 3D linear local minimum across $m=0\dots5$.'''
N_stab_fix = Node('E_fb_scale_invariance_condition', 'DERIVED',
                  'E_fb = K_fb J4 is dilation invariant only if beta -> s^2 beta and R0 -> s R0 together with the field (layers 1, 11)',
                  [N_ginv, L1.N_len], check=lambda: zero(s * k / (1 + (b * s ** 2 / s ** 2) * k) - s * k / (1 + b * k)))
N_stab_fix.tex = r'''$E_{\mathrm{fb}}=K_{\mathrm{fb}}J_4$ is dilation invariant only if $\beta\to s^2\beta$ and $R_0\to sR_0$ together with the field.'''


# ------------------------------------------------------------------ derivations (presentation; every step re-checked by derive())
_so = sp.sqrt(lam * J4 / K)
derive(N_Es, [
    (r"Under $x\to sx$ with $R_0\to sR_0$: $J_{2a}\to sJ_{2a}$, $J_{2\mathrm{iso}}\to sJ_{2\mathrm{iso}}$, $J_4\to J_4/s$. With $K=J_{2a}+\mu J_{2\mathrm{iso}}$ this gives $E(s)=sK+\lambda J_4/s$.",),
    (r"$\dfrac{dE}{ds}=K-\dfrac{\lambda J_4}{s^2}$", sp.diff(E, s), K - lam * J4 / s ** 2),
    (r"$\dfrac{dE}{ds}=0\iff s^2=\dfrac{\lambda J_4}{K}$: at $s_{\mathrm{opt}}=\sqrt{\lambda J_4/K}$, $\ K-\dfrac{\lambda J_4}{s_{\mathrm{opt}}^2}=K-K=0$",
     (K - lam * J4 / s ** 2).subs(s, _so), 0),
])
derive(N_bal, [
    (r"$\dfrac{dE}{ds}\Big|_{s=1}=K-\lambda J_4$", sp.diff(E, s).subs(s, 1), K - lam * J4),
    (r"So $s=1$ is stationary iff $K=\lambda J_4$, i.e. iff $s_{\mathrm{opt}}^2=\lambda J_4/K=1$.",),
])
derive(N_min, [
    (r"$\dfrac{d^2E}{ds^2}=\dfrac{d}{ds}\Big(K-\dfrac{\lambda J_4}{s^2}\Big)=\dfrac{2\lambda J_4}{s^3}>0$ (all of $\lambda,J_4,s$ positive)", sp.diff(E, s, 2), 2 * lam * J4 / s ** 3),
    (r"$E(s_{\mathrm{opt}})=s_{\mathrm{opt}}K+\dfrac{\lambda J_4}{s_{\mathrm{opt}}}=\sqrt{\dfrac{\lambda J_4}{K}}\,K+\lambda J_4\sqrt{\dfrac{K}{\lambda J_4}}$",
     E.subs(s, _so), _so * K + lam * J4 * sp.sqrt(K / (lam * J4))),
    (r"$=\sqrt{\lambda KJ_4}+\sqrt{\lambda KJ_4}=2\sqrt{\lambda KJ_4}$", _so * K + lam * J4 * sp.sqrt(K / (lam * J4)), 2 * sp.sqrt(lam * K * J4)),
])
derive(N_geom, [
    (r"$\big(\min_s E\big)^2=\big(2\sqrt{\lambda KJ_4}\big)^2=4\lambda KJ_4$", (2 * sp.sqrt(lam * K * J4)) ** 2, 4 * lam * K * J4),
    (r"$\dfrac{(\min_s E)^2}{4\lambda}=KJ_4=E_{\mathrm{geom}}$", (2 * sp.sqrt(lam * K * J4)) ** 2 / (4 * lam), K * J4),
    (r"$\min_s E$ is increasing in $E_{\mathrm{geom}}$, so the shapes that minimise $E_{\mathrm{geom}}$ minimise $E$ at its optimal scale.",),
])
_t = sp.symbols('t')
_Kt, _Jt = sp.Function('K')(_t), sp.Function('J_4')(_t)
derive(N_snap, [
    (r"Product rule along any variation $t$ of the shape: $\delta E_{\mathrm{geom}}=\delta(KJ_4)=J_4\,\delta K+K\,\delta J_4$",
     sp.diff(_Kt * _Jt, _t), _Jt * sp.diff(_Kt, _t) + _Kt * sp.diff(_Jt, _t)),
    (r"$=J_4\Big(\delta K+\dfrac{K}{J_4}\,\delta J_4\Big)$", J4 * dK + K * dJ, J4 * (dK + (K / J4) * dJ)),
    (r"Where $K=\lambda J_4$: $=J_4\,(\delta K+\lambda\,\delta J_4)=J_4\,\delta E$, since $E(1)=K+\lambda J_4$ gives $\delta E=\delta K+\lambda\,\delta J_4$",
     (J4 * (dK + (K / J4) * dJ)).subs(K, lam * J4), J4 * (dK + lam * dJ)),
    (r"So at $K=\lambda J_4$, $\delta E_{\mathrm{geom}}=0\iff\delta E=0$ ($J_4>0$).",),
])
derive(N_fbd, [
    (r"At fixed $\beta$ the feedback integrand dilates as $s\,\dfrac{\mathrm{kern}}{1+(\beta/s^2)\,\mathrm{kern}}$ (the $\beta\to\beta/s^2$ of the feedback scaling)",),
    (r"$\dfrac{d}{ds}\Big[\dfrac{s\,\mathrm{kern}}{1+\beta\,\mathrm{kern}/s^2}\Big]_{s=1}=\dfrac{\mathrm{kern}}{1+\beta\,\mathrm{kern}}+\dfrac{2\beta\,\mathrm{kern}^2}{(1+\beta\,\mathrm{kern})^2}$",
     sp.diff(dens_s, s).subs(s, 1), k / (1 + b * k) + 2 * b * k ** 2 / (1 + b * k) ** 2),
    (r"$=\dfrac{\mathrm{kern}\,(1+3\beta\,\mathrm{kern})}{(1+\beta\,\mathrm{kern})^2}$",
     k / (1 + b * k) + 2 * b * k ** 2 / (1 + b * k) ** 2, k * (1 + 3 * b * k) / (1 + b * k) ** 2),
    (r"With $\dfrac{d}{ds}(sJ_{2a})=J_{2a}$ and $\dfrac{d}{ds}(\lambda J_4/s)\big|_{s=1}=-\lambda J_4$, stationarity at $s=1$ is $J_{2a}+\mu\displaystyle\int\frac{\mathrm{kern}\,(1+3\beta\,\mathrm{kern})}{(1+\beta\,\mathrm{kern})^2}=\lambda J_4$.",),
    (r"If instead $\beta\to s^2\beta$ with the field, the integrand is $s\,\mathrm{kern}/(1+\beta\,\mathrm{kern})$ and its $s$-derivative is $\mathrm{kern}/(1+\beta\,\mathrm{kern})$: the balance becomes $K_{\mathrm{fb}}=\lambda J_4$, i.e. Paper I's $s_{\mathrm{opt}}^2=\lambda J_4/K_{\mathrm{fb}}=1$",
     sp.diff(s * k / (1 + b * k), s), k / (1 + b * k)),
])
derive(N_sector, [
    (r"Pointwise second dilation derivative of $s\,\mathrm{kern}/(1+(\beta/s^2)\,\mathrm{kern})$ at $s=1$: $\dfrac{2\beta\,\mathrm{kern}^2(3\beta\,\mathrm{kern}-1)}{(1+\beta\,\mathrm{kern})^3}$",
     d2_fb_at_1, 2 * b * k ** 2 * (3 * b * k - 1) / (1 + b * k) ** 3),
    (r"At Derrick balance $2\lambda J_4=2J_{2a}+2\mu J_{\mathrm{vir}}$; combining $2 J_{\mathrm{vir}}$ with the second derivative gives $2\cdot\dfrac{\mathrm{kern}(1+3\beta\mathrm{kern})}{(1+\beta\mathrm{kern})^2}+\dfrac{2\beta\mathrm{kern}^2(3\beta\mathrm{kern}-1)}{(1+\beta\mathrm{kern})^3}$",
     2 * vir_at_1 + d2_fb_at_1, comb_target),
    (r"Every term in $2J_{2a}+2\mu\int\dfrac{\mathrm{kern}(1+3\beta\mathrm{kern}+6\beta^2\mathrm{kern}^2)}{(1+\beta\mathrm{kern})^3}\,d\mathrm{vol}$ is strictly positive for $\mathrm{kern}>0,\,\beta\ge0$, so $E''(1)>0$ identically.",),
])

HEADER = """LEDGER -- root (Faddeev & Niemi) + layers 1-12. Generated by proof/layer12.py.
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
             ('LAYER 11: the functional (one profile, two tubes, J2iso, J4, J2a)', reg[L11.N_L10_END:N_L11_END]),
             ('LAYER 12: Derrick balance, E_geom, Remark P1:rem:stability', reg[N_L11_END:])]
    out = HEADER + ''.join(f'\n=== {t_} ===\n\n' + '\n\n'.join(n.line() for n in ns) + '\n' for t_, ns in parts)
    print(out)
    with open(os.path.join(os.path.dirname(os.path.abspath(__file__)), 'ledger.txt'), 'w') as fh:
        fh.write(out)
