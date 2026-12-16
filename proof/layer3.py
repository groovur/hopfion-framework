"""Layer 3: the Madelung / quantum-pressure comparison (Paper I Rem. P1:rem:chameleon (iii), l.293-314).
Run:  python3.11 proof/layer3.py  (writes proof/ledger.txt)

Builds on layer 1 (feedback density) and layer 2 (parent Lagrangian, scalar rho). The Bogoliubov dispersion is derived by
linearising the Gross-Pitaevskii equation. The feedback correction is then compared with the quantum-pressure term by
derivative order (they match) and by amplitude order (they do not), and its actual effect on small fluctuations is computed.
"""
import os
import sys

import sympy as sp

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import root as R                                                     # noqa: E402
import layer1 as L1                                       # noqa: E402
import layer2 as L2                                       # noqa: E402
from engine import Node, zero, derive                                        # noqa: E402

N_L2_END = len(Node.registry)
P1 = 'papers/main_paper1.tex'

# ------------------------------------------------------------------ cited and standard
N_mad = Node('madelung_bogoliubov', 'CITED',
             'Madelung hydrodynamics of the Schroedinger field; the Madelung-Bogoliubov dispersion omega^2 = c_L^2 k^2 + D^2 k^4, the k^4 '
             'term being the quantum-pressure correction',
             source='H. White et al., Phys. Rev. Research 8, 013264 (2026): "The full linearized Madelung dispersion has '
                    f'the form omega^2 = c_L^2 k^2 + D^2 k^4", D = hbar/(2 m_eff), "the short-wavelength limit of the standard Bogoliubov '
                    'relation omega^2 = c_s^2 q^2 + (hbar^2/4 m_eff^2) q^4"; E. Madelung, Z. Phys. 40, 322 (1927)')
N_mad.tex = r'''Madelung hydrodynamics of the Schrödinger field; the Madelung–Bogoliubov dispersion $\omega^2=c_L^2k^2+D^2k^4$, the $k^4$ term being the quantum-pressure correction.'''
x, t, k, m, g, n0, w, ep = sp.symbols('x t k m g n0 omega epsilon', positive=True)
psi = sp.Function('psi')(x, t)
N_gp = Node('gross_pitaevskii', 'DEFINITION',
            'i psi_t = -psi_xx/(2m) + g |psi|^2 psi (hbar = 1), uniform condensate psi = sqrt(n0) e^{-i mu t} with mu = g n0',
            [N_mad], check=lambda: zero(sp.I * sp.diff(sp.sqrt(n0) * sp.exp(-sp.I * g * n0 * t), t)
                                        - g * n0 * sp.sqrt(n0) * sp.exp(-sp.I * g * n0 * t)), source='standard')
N_gp.tex = r'''$i\psi_t=-\psi_{xx}/(2m)+g|\psi|^2\psi$ ($\hbar=1$), uniform condensate $\psi=\sqrt{n_0}\,e^{-i\mu t}$ with $\mu=gn_0$.'''

# linearise: psi = (sqrt(n0) + ep d) e^{-i mu t}; d = u E + conj(v) conj(E), E = e^{i(kx - wt)}
u, v = sp.symbols('u v')
phase = k * x - w * t
d = u * sp.exp(sp.I * phase) + sp.conjugate(v) * sp.exp(-sp.I * phase)
dc = sp.conjugate(u) * sp.exp(-sp.I * phase) + v * sp.exp(sp.I * phase)
full = (sp.sqrt(n0) + ep * d)
fullc = (sp.sqrt(n0) + ep * dc)
# equation for the slowly varying part phi (psi = phi e^{-i mu t}):  i phi_t + mu phi = -phi_xx/2m + g |phi|^2 phi
res = sp.I * sp.diff(full, t) + g * n0 * full + sp.diff(full, x, 2) / (2 * m) - g * full * full * fullc
lin = sp.expand(sp.diff(res, ep).subs(ep, 0))
Px, Qt = sp.symbols('P Q')                                          # P = e^{ikx}, Q = e^{-i omega t}: E = P Q, conj(E) = 1/(P Q)
lin = sp.expand(lin.subs({sp.exp(sp.I * k * x): Px, sp.exp(-sp.I * k * x): 1 / Px,
                          sp.exp(-sp.I * w * t): Qt, sp.exp(sp.I * w * t): 1 / Qt}))
cE = lin.coeff(Px, 1).coeff(Qt, 1)
cEc = sp.conjugate(lin.coeff(Px, -1).coeff(Qt, -1))                 # conjugate the conj(E) equation (k, omega real)
Mlin = sp.Matrix([[sp.diff(cE, u), sp.diff(cE, v)], [sp.diff(cEc, u), sp.diff(cEc, v)]]).applyfunc(sp.simplify)
detM = sp.factor(Mlin.det())
eps_k = k ** 2 / (2 * m)
N_bog = Node('bogoliubov_dispersion', 'DERIVED',
             'linearising GP about the uniform condensate gives a 2x2 system for (u, v) whose determinant vanishes iff '
             'omega^2 = c^2 k^2 + (k^2/2m)^2, c^2 = g n0/m: the Madelung-Bogoliubov form with D = 1/(2m); the k^4 term is quadratic '
             'in the fluctuation amplitude', [N_gp],
             check=lambda: ((True, f'det = {detM}; roots omega^2 = {sp.simplify(sp.solve(detM, w)[0] ** 2) if sp.solve(detM, w) else None}')
                            if sp.simplify(sp.solve(detM, w)[0] ** 2 - (g * n0 / m * k ** 2 + eps_k ** 2)) == 0 else (None, f'det = {detM}')))
N_bog.tex = r'''Linearising GP about the uniform condensate gives a $2\times2$ system for $(u,v)$ whose determinant vanishes iff
\[\omega^2=c^2k^2+\Bigl(\frac{k^2}{2m}\Bigr)^2,\qquad c^2=gn_0/m:\]
the Madelung–Bogoliubov form with $D=1/(2m)$; the $k^4$ term is quadratic in the fluctuation amplitude.'''

# ------------------------------------------------------------------ the comparison
b, K, s = sp.symbols('beta K s', positive=True)
fb_amp = ep ** 2 * K / (1 + b * ep ** 2 * K)                          # feedback density for a fluctuation of amplitude ep: kern = ep^2 K
N_deriv = Node('same_derivative_order', 'DERIVED',
               'both corrections carry four spatial derivatives: beta kern^2 ~ (grad)^4 scales as s^-4 under x -> s x, as does '
               '(k^2/2m)^2 under k -> k/s', [L1.N_lim, N_bog],
               check=lambda: zero(((K / s ** 2) ** 2 - K ** 2 / s ** 4) + ((k / s) ** 4 / (4 * m ** 2) - eps_k ** 2 / s ** 4)))
N_deriv.tex = r'''Both corrections carry four spatial derivatives: $\beta\,\mathrm{kern}^2\sim(\nabla)^4$ scales as $s^{-4}$ under $x\to sx$, as does $(k^2/2m)^2$ under $k\to k/s$.'''
ser = sp.series(fb_amp, ep, 0, 6).removeO()
N_amp = Node('different_amplitude_order', 'DERIVED',
             'around the uniform vacuum the feedback density is ep^2 K - beta ep^4 K^2 + O(ep^6): the correction is QUARTIC in the '
             'fluctuation amplitude, so it adds nothing to the linear dispersion, whereas the quantum-pressure k^4 term is quadratic in '
             'amplitude', [L1.N_fb, N_bog], check=lambda: zero(ser - (ep ** 2 * K - b * ep ** 4 * K ** 2)))
N_amp.tex = r'''Around the uniform vacuum the feedback density is $\epsilon^2K-\beta\epsilon^4K^2+O(\epsilon^6)$: the correction is QUARTIC in the fluctuation amplitude, so it adds nothing to the linear dispersion, whereas the quantum-pressure $k^4$ term is quadratic in amplitude.'''
G, a, q = sp.symbols('G alpha q', positive=True)
Xg = (G + ep * q * sp.cos(a)) ** 2 + (ep * q * sp.sin(a)) ** 2        # |grad rho|^2 with background gradient G e_x + ep grad u
quad = sp.series(Xg / (1 + b * Xg), ep, 0, 3).removeO().coeff(ep, 2)
along = sp.factor(sp.simplify(quad.subs(a, 0) / q ** 2))
across = sp.factor(sp.simplify(quad.subs(a, sp.pi / 2) / q ** 2))


def chk_aniso():
    a_ok = sp.simplify(along - (1 - 3 * b * G ** 2) / (1 + b * G ** 2) ** 3) == 0
    c_ok = sp.simplify(across - 1 / (1 + b * G ** 2) ** 2) == 0
    root_ = sp.solve(sp.Eq(1 - 3 * b * G ** 2, 0), G)
    return (True if a_ok and c_ok else None,
            f'along G: {along}; across G: {across}; the along-G stiffness vanishes at G = {root_} (beta G^2 = 1/3) and is negative beyond')


N_aniso = Node('feedback_anisotropic_stiffness', 'DERIVED',
               'around a background gradient G (e.g. a tube), the feedback density |grad rho|^2/(1+beta |grad rho|^2) gives fluctuations '
               'a k^2 stiffness (1 - 3 beta G^2)/(1 + beta G^2)^3 along G and 1/(1 + beta G^2)^2 across G: softened along the gradient, '
               'zero at beta G^2 = 1/3, negative beyond -- a direction-dependent k^2 response, not a k^4 dispersion term',
               [L2.N_parent, L1.N_sat], check=chk_aniso)
N_aniso.tex = r'''Around a background gradient $G$ (e.g. a tube), the feedback density $|\nabla\rho|^2/(1+\beta|\nabla\rho|^2)$ gives fluctuations a $k^2$ stiffness $(1-3\beta G^2)/(1+\beta G^2)^3$ along $G$ and $1/(1+\beta G^2)^2$ across $G$: softened along the gradient, zero at $\beta G^2=1/3$, negative beyond — a direction-dependent $k^2$ response, not a $k^4$ dispersion term.'''


# ------------------------------------------------------------------ derivations (presentation; every step re-checked by derive())
derive(N_bog, [
    (r"Write $\psi=(\sqrt{n_0}+\epsilon\,\delta)\,e^{-i\mu t}$ with $\delta=u\,e^{i(kx-\omega t)}+\bar v\,e^{-i(kx-\omega t)}$ and keep the terms linear in $\epsilon$.",),
    (r"Coefficient of $e^{i(kx-\omega t)}$: $\ \Big(\omega-\dfrac{k^2}{2m}-gn_0\Big)u-gn_0\,v=0$", cE, (w - k ** 2 / (2 * m) - g * n0) * u - g * n0 * v),
    (r"Conjugate of the $e^{-i(kx-\omega t)}$ coefficient: $\ -gn_0\,u-\Big(\omega+\dfrac{k^2}{2m}+gn_0\Big)v=0$", cEc, -g * n0 * u - (w + k ** 2 / (2 * m) + g * n0) * v),
    (r"Non-trivial $(u,v)$ needs $\det=\Big(gn_0+\dfrac{k^2}{2m}\Big)^2-\omega^2-g^2n_0^2=\dfrac{gn_0}{m}k^2+\Big(\dfrac{k^2}{2m}\Big)^2-\omega^2=0$", detM, g * n0 * k ** 2 / m + eps_k ** 2 - w ** 2),
    (r"So $\omega^2=c^2k^2+\big(k^2/2m\big)^2$ with $c^2=gn_0/m$; the $k^4$ term enters already at linear order in $\epsilon$, i.e. at quadratic order in the energy.",),
])
derive(N_amp, [
    (r"A fluctuation of amplitude $\epsilon$ has $\mathrm{kern}=\epsilon^2K$: $\ \dfrac{\epsilon^2K}{1+\beta\epsilon^2K}=\epsilon^2K\,(1-\beta\epsilon^2K+\dots)=\epsilon^2K-\beta\epsilon^4K^2+O(\epsilon^6)$", ser, ep ** 2 * K - b * ep ** 4 * K ** 2),
    (r"The linear dispersion comes from the $\epsilon^2$ term alone, which is $\epsilon^2K$ for every $\beta$: the feedback correction starts at $\epsilon^4$.",),
])
_h = lambda X_: X_ / (1 + b * X_)
_Xs = sp.symbols('X', positive=True)
derive(N_aniso, [
    (r"Background gradient $G\,\mathbf e_x$ plus a fluctuation $\epsilon\nabla u$, $|\nabla u|=q$ at angle $\alpha$ to $\mathbf e_x$: $\ |\nabla\rho|^2=G^2+2\epsilon Gq\cos\alpha+\epsilon^2q^2$",
     sp.expand(Xg), G ** 2 + 2 * ep * G * q * sp.cos(a) + ep ** 2 * q ** 2),
    (r"With $h(X)=\dfrac{X}{1+\beta X}$: $\ h'(X)=\dfrac{1}{(1+\beta X)^2}$", sp.diff(_h(_Xs), _Xs), 1 / (1 + b * _Xs) ** 2),
    (r"$h''(X)=-\dfrac{2\beta}{(1+\beta X)^3}$", sp.diff(_h(_Xs), _Xs, 2), -2 * b / (1 + b * _Xs) ** 3),
    (r"$\epsilon^2$ coefficient: $h'(G^2)\,q^2+\tfrac12h''(G^2)\,(2Gq\cos\alpha)^2=\dfrac{q^2}{(1+\beta G^2)^2}-\dfrac{4\beta G^2q^2\cos^2\alpha}{(1+\beta G^2)^3}$",
     quad, q ** 2 / (1 + b * G ** 2) ** 2 - 4 * b * G ** 2 * q ** 2 * sp.cos(a) ** 2 / (1 + b * G ** 2) ** 3),
    (r"Along $G$ ($\alpha=0$): $\dfrac{(1+\beta G^2)-4\beta G^2}{(1+\beta G^2)^3}=\dfrac{1-3\beta G^2}{(1+\beta G^2)^3}$", along, (1 - 3 * b * G ** 2) / (1 + b * G ** 2) ** 3),
    (r"Across $G$ ($\alpha=\pi/2$): $\dfrac{1}{(1+\beta G^2)^2}$", across, 1 / (1 + b * G ** 2) ** 2),
])

HEADER = """LEDGER -- root (Faddeev & Niemi) + layers 1-3. Generated by proof/layer3.py.
CITED = published result quoted from source. DEFINED = definition (AUTHOR-DEFINITION = the author's premise).
PROVEN = exact check passed. [open: ...] = rests on an author question. fix: = a correction to a paper this node supports.
"""

if __name__ == '__main__':
    reg = Node.registry
    parts = [('ROOT: Faddeev & Niemi', reg[:L1.N_ROOT]),
             ('LAYER 1: density feedback', reg[L1.N_ROOT:L2.N_L1_END]),
             ('LAYER 2: parent Lagrangian', reg[L2.N_L1_END:N_L2_END]),
             ('LAYER 3: Madelung / quantum pressure comparison', reg[N_L2_END:])]
    out = HEADER + ''.join(f'\n=== {t_} ===\n\n' + '\n\n'.join(n.line() for n in ns) + '\n' for t_, ns in parts)
    print(out)
    with open(os.path.join(os.path.dirname(os.path.abspath(__file__)), 'ledger.txt'), 'w') as fh:
        fh.write(out)
