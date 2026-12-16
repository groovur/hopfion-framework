"""Independent audit of Paper XIV's f2 BVP (P14:thm:jacobi) and its use in P14:thm:second_order.
Checks, all symbolic unless stated:
 A. f0 = 2 arctan(rho^-C) solves the stated thin-torus EL  f'' + f'/rho = V'(f) = C^2 sin f cos f / rho^2.
 B. Linearising that EL about f0 gives g'' + g'/rho - V'' g; the paper/scripts use g'' - V'' g (no g'/rho).
    Test: is the scripts' operator the linearisation of any equation f0 satisfies? (f0'' vs V'(f0)).
    Indicial exponents of each operator at rho->0.
 C. The source steps P14:eq:el_correction -> P14:eq:source_derived: identity check.
 D. Direct 1/R0 expansion of the exact toroidal Laplacian (r = R0 + rho cos chi) for the same model EL:
    which Fourier modes are sourced at O(R0^-2), and does h (the O(1/R0) cos chi term) feed the n=0 source.
 F. The exact toroidal Laplacian chi-term vs a Cartesian evaluation.
 E. Numerics: second_order_toroidal_correction.py's ratio with f2*cos(2chi)/R0^2 (as published), with
    chi-independent f2/R0^2, and with chi-independent f2 (no extra 1/R0^2, since S2 already carries 1/R0^2).
"""
import sympy as sp, numpy as np, importlib.util, sys, io, contextlib
rho, C, R0, chi = sp.symbols('rho C R0 chi', positive=True)
f0 = 2*sp.atan(rho**(-C))
Vp = lambda f: C**2*sp.sin(f)*sp.cos(f)/rho**2
Vpp = C**2*sp.cos(2*f0)/rho**2
num = lambda e: [sp.N(e.subs({C: sp.Rational(34318, 10000), rho: v})) for v in (sp.Rational(3, 10), 1, sp.Rational(5, 2))]

print('A. residual of f0 in  f\'\'+f\'/rho - V\'(f):', num(sp.diff(f0, rho, 2)+sp.diff(f0, rho)/rho - Vp(f0)))
print('B. residual of f0 in  f\'\' - V\'(f) (equation the scripts linearise):', num(sp.diff(f0, rho, 2) - Vp(f0)))
p = sp.symbols('p')
print('   indicial, scripts  g\'\'-C^2 g/rho^2      : p =', sp.solve(p*(p-1)-C**2, p))
print('   indicial, correct  g\'\'+g\'/rho-C^2 g/rho^2: p =', sp.solve(p**2-C**2, p))
lhs = -sp.diff(rho**2*sp.diff(f0, rho, 2), rho)/rho/(2*R0**2)
mid = -rho/(2*R0**2)*sp.diff(rho*sp.diff(f0, rho), rho)
S2 = C/(2*R0**2)*sp.sin(f0)*(1-C*sp.cos(f0))
print('C. eq:el_correction  first form - second form :', num((lhs-mid).subs(R0, 3)))
print('   second form - final S2 (eq:source_derived)  :', num((mid-S2).subs(R0, 3)))

# D. exact toroidal Laplacian for f(rho,chi): (1/(rho r)) [d_rho(rho r f_rho) + d_chi((r/rho) f_chi)]
e = sp.symbols('e', positive=True)                       # e = 1/R0
h, a, b = [sp.Function(n)(rho) for n in ('h', 'a', 'b')]
F0 = sp.Function('F0')(rho)
f = F0 + e*h*sp.cos(chi) + e**2*(a + b*sp.cos(2*chi))
r = 1/e + rho*sp.cos(chi)
lap = (sp.diff(rho*r*sp.diff(f, rho), rho) + sp.diff(r/rho*sp.diff(f, chi), chi))/(rho*r)
V = sp.Function('V')
EL = sp.series(lap - sp.diff(V(f), f) if False else lap, e, 0, 3).removeO()
# potential part expanded by hand-free Taylor: V'(F0+d) = V'(F0) + V''(F0) d + V'''(F0) d^2/2
d = f - F0
v1, v2, v3 = sp.symbols('v1 v2 v3')                       # V'(F0), V''(F0), V'''(F0)
pot = sp.series(v1 + v2*d + v3*d**2/2, e, 0, 3).removeO()
full = sp.expand(EL - pot)
for k in (1, 2):
    ck = sp.expand(full.coeff(e, k))
    modes = {n: sp.simplify(sp.integrate(ck*sp.cos(n*chi), (chi, 0, 2*sp.pi))/(sp.pi*(2 if n == 0 else 1))) for n in range(4)}
    print(f'D. O(e^{k}) Fourier projections of [Lap_tor f - V\'(f)]:')
    for n, m in modes.items():
        if m != 0: print(f'   n={n}:', m)

# E. numerics with the repo script's own functions
spec = importlib.util.spec_from_file_location('so', sys.argv[1]); so = importlib.util.module_from_spec(spec)
with contextlib.redirect_stdout(io.StringIO()): spec.loader.exec_module(so)
Rv, Cs = 3.0, 3.4318
grid = np.exp(np.linspace(np.log(1e-4), np.log(50), 4000))
f2, f2p = so.solve_bvp(grid, Cs, Rv)
base = so.assemble_3D(so.compute_integrals(grid, Cs, Rv), Rv)[2]
def ratio(scale, angular):
    old = np.cos
    so.np.cos = (lambda x: old(x)) if angular else (lambda x: np.ones_like(x))
    try: return so.assemble_3D(so.compute_integrals(grid, Cs, Rv, f2*scale, f2p*scale, N_chi=16), Rv)[2]
    finally: so.np.cos = old
gap = lambda r_: (r_ - so.R_WZW)/so.R_WZW*100
print(f'E. r_WZW gap (%): f0 only {gap(base):+.4f}')
print(f'   f2 cos(2chi)/R0^2 (published)        {gap(ratio(1.0, True)):+.4f}')
print(f'   f2/R0^2, chi-independent              {gap(ratio(1.0, False)):+.4f}')
print(f'   f2 chi-independent, no extra 1/R0^2   {gap(ratio(Rv**2, False)):+.4f}')

# F. exact toroidal Laplacian vs Cartesian at one point (checks P14:eq:laplacian_split's chi-derivative term)
x, y, z = sp.symbols('x y z', real=True)
s = sp.sqrt(x**2+y**2); rr = sp.sqrt((s-3)**2+z**2); cc = sp.atan2(z, s-3)
P, X = sp.symbols('P X', positive=True); rt = 3+P*sp.cos(X)
g = P**3*sp.cos(2*X)+P**2*sp.cos(X)
base_l = sp.diff(g, P, 2)+sp.diff(g, P)/P+sp.diff(g, X, 2)/P**2+sp.cos(X)/rt*sp.diff(g, P)
pt = {x: sp.Rational(37, 10), y: sp.Rational(1, 3), z: sp.Rational(1, 2)}; sub = {P: rr.subs(pt), X: cc.subs(pt)}
print('F. Cartesian Laplacian          :', sp.N(sum(sp.diff(g.subs({P: rr, X: cc}), v, 2) for v in (x, y, z)).subs(pt)))
print('   chi-term -sin chi/(rho r) f_chi :', sp.N((base_l-sp.sin(X)/(P*rt)*sp.diff(g, X)).subs(sub)))
print('   chi-term -rho sin chi/r^2 f_chi (eq:laplacian_split):', sp.N((base_l-P*sp.sin(X)/rt**2*sp.diff(g, X)).subs(sub)))
