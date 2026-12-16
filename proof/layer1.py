"""Layer 1: the density-feedback modification -- the framework's one invention -- on the Faddeev-Niemi root.
Run:  python3.11 proof/layer1.py   (rebuilds root + layer 1, writes proof/ledger.txt)

Premise (author, Paper I sec. P1:sec:feedback, l.230-243): replace the FN E2 density (d n)^2 by the saturated form
(d n)^2 / (1 + beta (d n)^2). beta is left free here (its value is not part of this layer). Everything else in this file
is either the author's naming or follows from the premise and the root by exact algebra.
"""
import os
import sys

import sympy as sp

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import root as R                                                     # noqa: E402  (builds the root nodes)
from engine import Node, zero, derive                                        # noqa: E402

N_ROOT = len(Node.registry)
P1 = 'papers/main_paper1.tex'

# ------------------------------------------------------------------ the invention
k, b, g, s, E4 = sp.symbols('k beta g s E4', positive=True)          # k = (d n)^2 >= 0 pointwise, beta > 0
fb = k / (1 + b * k)
N_fb = Node('density_feedback', 'AUTHOR-DEFINITION',
            'E2 -> E2_fb = int g^2 (d n)^2 / (1 + beta (d n)^2): the FN gradient density is saturated by density feedback; '
            'beta > 0 is a free coupling of dimension length^2. Stated motivation: a chameleon scalar coupled to field '
            'gradients, effective mass m(rho) ~ rho, screens short-wavelength fluctuations; at lowest order a factor '
            '1/(1 + beta rho_field) on the gradient energy with rho_field ~ (d n)^2. E4 and the Hopf invariant are unchanged.',
            [R.N_H, R.N_E2])
N_fb.tex = r'''\[E_2\to E_{2,\mathrm{fb}}=\int\frac{g^2(\partial\mathbf n)^2}{1+\beta(\partial\mathbf n)^2}\]
The FN gradient density is saturated by density feedback; $\beta>0$ is a free coupling of dimension length$^2$. Stated motivation: a chameleon scalar coupled to field gradients, effective mass $m(\rho)\sim\rho$, screens short-wavelength fluctuations; at lowest order a factor $1/(1+\beta\rho_{\mathrm{field}})$ on the gradient energy with $\rho_{\mathrm{field}}\sim(\partial\mathbf n)^2$. $E_4$ and the Hopf invariant are unchanged.'''

# ------------------------------------------------------------------ consequences (exact)
N_lim = Node('fb_recovers_FN', 'DERIVED',
             'beta -> 0 recovers the FN E2 density exactly; to first order E2_fb density = (d n)^2 - beta (d n)^4 + O(beta^2)',
             [N_fb], check=lambda: zero(sp.limit(fb, b, 0) - k + (sp.series(fb, b, 0, 2).removeO() - (k - b * k ** 2))))
N_lim.tex = r'''$\beta\to0$ recovers the FN $E_2$ density exactly; to first order the $E_{2,\mathrm{fb}}$ density $=(\partial\mathbf n)^2-\beta(\partial\mathbf n)^4+O(\beta^2)$.'''
N_sat = Node('fb_saturates', 'DERIVED',
             'the feedback density is increasing in (d n)^2 and bounded: 1/beta - (d n)^2/(1+beta (d n)^2) = 1/(beta(1+beta '
             '(d n)^2)) > 0, with limit 1/beta as (d n)^2 -> infinity (no ultraviolet growth of the gradient energy)',
             [N_fb], check=lambda: zero((sp.diff(fb, k) - 1 / (1 + b * k) ** 2) ** 2
                                        + (1 / b - fb - 1 / (b * (1 + b * k))) ** 2 + (sp.limit(fb, k, sp.oo) - 1 / b) ** 2))
N_sat.tex = r'''The feedback density is increasing in $(\partial\mathbf n)^2$ and bounded:
\[\frac1\beta-\frac{(\partial\mathbf n)^2}{1+\beta(\partial\mathbf n)^2}=\frac{1}{\beta\,(1+\beta(\partial\mathbf n)^2)}>0,\]
with limit $1/\beta$ as $(\partial\mathbf n)^2\to\infty$ (no ultraviolet growth of the gradient energy).'''
N_len = Node('fb_scaling', 'DERIVED',
             'under x -> s x: (d n)^2 -> s^-2 (d n)^2, d^3x -> s^3 d^3x, so E2_fb[beta] -> s E2_fb[beta/s^2]: beta carries '
             'length^2 and the FN scaling E2 -> s E2 holds only together with beta -> s^2 beta',
             [N_fb, R.N_deg], check=lambda: zero(s ** 3 * (k / s ** 2) / (1 + b * k / s ** 2) - s * k / (1 + (b / s ** 2) * k)))
N_len.tex = r'''Under $x\to sx$: $(\partial\mathbf n)^2\to s^{-2}(\partial\mathbf n)^2$, $d^3x\to s^3d^3x$, so $E_{2,\mathrm{fb}}[\beta]\to s\,E_{2,\mathrm{fb}}[\beta/s^2]$: $\beta$ carries length$^2$ and the FN scaling $E_2\to sE_2$ holds only together with $\beta\to s^2\beta$.'''
# modified virial: E(s) = s E2_fb[beta/s^2] + E4/s ; dE/ds at s = 1, pointwise in the E2 integrand
Es = s * g ** 2 * k / (1 + (b / s ** 2) * k) + E4 / s
virial_density = sp.diff(Es, s).subs(s, 1) + E4                       # integrand part of dE/ds|_1 (E4 enters once)
N_vir = Node('fb_virial', 'DERIVED',
             'stationarity under dilation (FN virial E2 = E4, modified): int g^2 (d n)^2 (1 + 3 beta (d n)^2)/(1 + beta (d n)^2)^2 '
             '= E4; at beta = 0 this is FN\'s E2 = E4',
             [N_fb, N_len, R.N_scale],
             check=lambda: zero((virial_density - g ** 2 * k * (1 + 3 * b * k) / (1 + b * k) ** 2) ** 2
                                + (virial_density.subs(b, 0) - g ** 2 * k) ** 2))
N_vir.tex = r'''Stationarity under dilation (FN virial $E_2=E_4$, modified):
\[\int\frac{g^2(\partial\mathbf n)^2\,\bigl(1+3\beta(\partial\mathbf n)^2\bigr)}{\bigl(1+\beta(\partial\mathbf n)^2\bigr)^2}=E_4;\]
at $\beta=0$ this is FN's $E_2=E_4$.'''
_dens = s * g ** 2 * k / (1 + b * k / s ** 2)                         # dilated feedback density, kappa = (d n)^2 -> k
derive(N_vir, [
    (r"Under $x\to sx$ with $\beta$ fixed: $(\partial\mathbf n)^2\to s^{-2}(\partial\mathbf n)^2$, $d^3x\to s^3\,d^3x$. Writing $\kappa=(\partial\mathbf n)^2$, the feedback density per original volume becomes $s^3\,\dfrac{g^2\kappa/s^2}{1+\beta\kappa/s^2}=\dfrac{s\,g^2\kappa}{1+\beta\kappa/s^2}$",
     s ** 3 * g ** 2 * (k / s ** 2) / (1 + b * k / s ** 2), _dens),
    (r"$\dfrac{d}{ds}\Big[\dfrac{s\,g^2\kappa}{1+\beta\kappa/s^2}\Big]_{s=1}=\dfrac{g^2\kappa}{1+\beta\kappa}+\dfrac{2\beta g^2\kappa^2}{(1+\beta\kappa)^2}$",
     sp.diff(_dens, s).subs(s, 1), g ** 2 * k / (1 + b * k) + 2 * b * g ** 2 * k ** 2 / (1 + b * k) ** 2),
    (r"$=\dfrac{g^2\kappa\,(1+\beta\kappa)+2\beta g^2\kappa^2}{(1+\beta\kappa)^2}=\dfrac{g^2\kappa\,(1+3\beta\kappa)}{(1+\beta\kappa)^2}$",
     g ** 2 * k / (1 + b * k) + 2 * b * g ** 2 * k ** 2 / (1 + b * k) ** 2, g ** 2 * k * (1 + 3 * b * k) / (1 + b * k) ** 2),
    (r"$E_4\to E_4/s$, so $\dfrac{d}{ds}\big[E_4/s\big]_{s=1}=-E_4$", sp.diff(E4 / s, s).subs(s, 1), -E4),
    (r"Stationarity at $s=1$: $\displaystyle\int\frac{g^2\kappa\,(1+3\beta\kappa)}{(1+\beta\kappa)^2}-E_4=0$, the modified virial.",),
    (r"At $\beta=0$ the integrand is $g^2\kappa$: FN's $E_2=E_4$.", (g ** 2 * k * (1 + 3 * b * k) / (1 + b * k) ** 2).subs(b, 0), g ** 2 * k),
])

derive(N_lim, [
    (r"Geometric series in $\beta\kappa$: $\dfrac{\kappa}{1+\beta\kappa}=\kappa\,(1-\beta\kappa+\beta^2\kappa^2-\dots)$; to first order $\kappa-\beta\kappa^2$",
     sp.series(fb, b, 0, 2).removeO(), k - b * k ** 2),
    (r"At $\beta=0$ every correction vanishes: the density is exactly $\kappa=(\partial\mathbf n)^2$", fb.subs(b, 0), k),
])
derive(N_sat, [
    (r"$\dfrac{d}{d\kappa}\,\dfrac{\kappa}{1+\beta\kappa}=\dfrac{(1+\beta\kappa)-\beta\kappa}{(1+\beta\kappa)^2}=\dfrac{1}{(1+\beta\kappa)^2}>0$", sp.diff(fb, k), 1 / (1 + b * k) ** 2),
    (r"$\dfrac1\beta-\dfrac{\kappa}{1+\beta\kappa}=\dfrac{(1+\beta\kappa)-\beta\kappa}{\beta(1+\beta\kappa)}=\dfrac{1}{\beta(1+\beta\kappa)}>0$", 1 / b - fb, 1 / (b * (1 + b * k))),
    (r"As $\kappa\to\infty$ the difference $\to0$: the density approaches $1/\beta$ from below", sp.limit(fb, k, sp.oo), 1 / b),
])
derive(N_len, [
    (r"Under $x\to sx$: $\kappa\to\kappa/s^2$ and $d^3x\to s^3d^3x$, so the density per original volume is $s^3\,\dfrac{\kappa/s^2}{1+\beta\kappa/s^2}=s\,\dfrac{\kappa}{1+(\beta/s^2)\,\kappa}$",
     s ** 3 * (k / s ** 2) / (1 + b * k / s ** 2), s * k / (1 + (b / s ** 2) * k)),
    (r"That is $s$ times the feedback density with $\beta/s^2$: $E_{2,\mathrm{fb}}[\beta]\to s\,E_{2,\mathrm{fb}}[\beta/s^2]$. With $\beta\to s^2\beta$ as well, the FN scaling $s\,E_2$ returns",
     (s * k / (1 + (b / s ** 2) * k)).subs(b, s ** 2 * b), s * k / (1 + b * k)),
])

HEADER = """LEDGER -- root (Faddeev & Niemi) + layers 1-1. Generated by proof/layer1.py.
CITED = published result quoted from source. DEFINED = definition (AUTHOR-DEFINITION = the author's premise).
PROVEN = exact check passed. [open: ...] = rests on an author question. fix: = a correction to a paper this node supports.
"""

if __name__ == '__main__':
    reg = Node.registry
    parts = [('ROOT: Faddeev & Niemi', reg[:N_ROOT]),
             ('LAYER 1: density feedback', reg[N_ROOT:])]
    out = HEADER + ''.join(f'\n=== {t_} ===\n\n' + '\n\n'.join(n.line() for n in ns) + '\n' for t_, ns in parts)
    print(out)
    with open(os.path.join(os.path.dirname(os.path.abspath(__file__)), 'ledger.txt'), 'w') as fh:
        fh.write(out)
