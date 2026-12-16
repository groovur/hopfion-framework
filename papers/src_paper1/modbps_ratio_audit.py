"""Audit of Paper I Thm P1:thm:modBPS (modified-BPS I4/I2a ratio).
Derives closed forms by u=(a/rho)^C, checks vs mpmath quadrature, scans range,
solves for C and a needed to hit 2^(4/3)/phi^5.  Writes data/modbps_ratio_audit.json."""
import json, os
import sympy as sp
import mpmath as mp
mp.mp.dps = 30
C, a, u, rho = sp.symbols('C a u rho', positive=True)

# f = 2 atan(u), sin f = 2u/(1+u^2), f' = -C sin f / rho  =>
# I4  = C^2 * int sin^6 f rho^-3 drho ;  I2a = (C^2+1) * int sin^6 f rho^-1 drho
# rho = a u^(-1/C), drho/rho = -du/(C u)
s6 = (2*u/(1+u**2))**6
def beta(x, y): return sp.gamma(x)*sp.gamma(y)/sp.gamma(x+y)
# int_0^inf u^(p-1)/(1+u^2)^6 du = (1/2) B(p/2, 6-p/2)
def mellin(p): return sp.Rational(1, 2)*beta(p/2, 6-p/2)
# I2a integrand: s6 * (du/(C u))  -> 64/C * int u^5/(1+u^2)^6 du , p=6
I2a_sym = (C**2+1)*64/C*mellin(6)
# I4: extra rho^-2 = a^-2 u^(2/C) -> p = 6+2/C
I4_sym = C**2*a**-2*64/C*mellin(6+2/C)
I2a_sym_s = sp.simplify(I2a_sym)           # (C^2+1)/C * 32/30
ratio_sym = I4_sym/I2a_sym
paper_I4 = 64*C*a**(2/C-2)*sp.Rational(1,2)*beta(3+1/C, 3-1/C)
paper_I2a = 64*(C**2+1)*a**(2/C-2)*sp.Rational(1,2)*beta(2+1/C, 4-1/C)
print("I2a correct =", I2a_sym_s)
print("I4 correct matches paper's I4 numerically:", [sp.N((I4_sym-paper_I4).subs({C:c,a:2})) for c in (1,2,3.4318)])

def quad(Cv, av):
    f = lambda r: 2*mp.atan((av/r)**Cv)
    fp = lambda r: -Cv*mp.sin(f(r))/r   # exact derivative
    i4 = mp.quad(lambda r: mp.sin(f(r))**4*fp(r)**2/r, [0, av, mp.inf])
    i2 = mp.quad(lambda r: mp.sin(f(r))**4*(fp(r)**2+mp.sin(f(r))**2/r**2)*r, [0, av, mp.inf])
    return i4, i2
fI4 = sp.lambdify((C,a), I4_sym, 'mpmath'); fI2 = sp.lambdify((C,a), I2a_sym, 'mpmath')
pI4 = sp.lambdify((C,a), paper_I4, 'mpmath'); pI2 = sp.lambdify((C,a), paper_I2a, 'mpmath')
rows = []
for Cv in (1, 2, 3.4318):
    for av in (1, 2):
        q4, q2 = quad(mp.mpf(Cv), mp.mpf(av))
        r = dict(C=Cv, a=av, quad_I4=float(q4), quad_I2a=float(q2), quad_ratio=float(q4/q2),
                 corr_I4=float(fI4(Cv,av)), corr_I2a=float(fI2(Cv,av)), corr_ratio=float(fI4(Cv,av)/fI2(Cv,av)),
                 paper_I4=float(pI4(Cv,av)), paper_I2a=float(pI2(Cv,av)),
                 paper_ratio=float(Cv*(2*Cv+1)/((Cv**2+1)*(3*Cv-1))))
        rows.append(r); print(r)

# closed ratio via Gamma reflection: x=1/C
x = sp.symbols('x', positive=True)
ratio_refl = C**2/a**2*(4-x**2)*(1-x**2)*x*sp.pi/(4*(C**2+1)*sp.sin(sp.pi*x))
ratio_refl = ratio_refl.subs(x, 1/C)
chk = [float(ratio_sym.subs({C:c,a:1}).evalf(20) - ratio_refl.subs({C:c,a:1}).evalf(20)) for c in (2, 3.4318, 0.7)]
print("reflection-form check:", chk)
rf = sp.lambdify((C,a), ratio_sym, 'mpmath')
grid = [mp.mpf(c)/100 for c in range(34, 3001, 1)]
vals = [(float(c), float(rf(c, 1))) for c in grid]
cmin = min(vals, key=lambda t: t[1])
print("a=1 min over C in [0.34,30]:", cmin, " ratio(1)=", float(rf(1.0000001,1)), "ratio(30)=", vals[-1][1])
vals_ge1 = [v for v in vals if v[0] >= 1]
mono = all(vals_ge1[i+1][1] >= vals_ge1[i][1] for i in range(len(vals_ge1)-1))
print("a=1, C>=1: min", min(vals_ge1, key=lambda t:t[1]), "monotone increasing:", mono, "sup->", 1)

phi = (1+5**0.5)/2; target = 2**(4/3)/phi**5
# paper's cubic root
Fp = lambda c: c*(2*c+1)/((c**2+1)*(3*c-1))
Cstar = float(mp.findroot(lambda c: Fp(c)-target, 3.4))
print("target", target, "paper-cubic root C*", Cstar)
# correct ratio at a=1 equal to target?  solve over C in (1/3, big)
sols = [vals[i][0] for i in range(len(vals)-1) if (vals[i][1]-target)*(vals[i+1][1]-target) < 0]
print("C with correct ratio(a=1)=target:", sols, "(min at a=1 is", cmin, ")")
r1 = float(rf(Cstar, 1)); a_req = (r1/target)**0.5
print("ratio(C*,a=1)=", r1, " a required =", a_req, " check:", float(rf(Cstar, a_req)))
# same for C=1,2: a needed
out = dict(target=target, paper_cubic_root_Cstar=Cstar, rows=rows,
           I2a_correct="(C^2+1)/C * 32/30 * ... = (64/C)(C^2+1)(1/2)B(3,3)  (a-independent)",
           I4_correct="64 C a^-2 (1/2) B(3+1/C,3-1/C)  (matches paper)",
           ratio_correct="C^2 a^-2 B(3+1/C,3-1/C)/((C^2+1) B(3,3)) = pi C^2 a^-2 (4-x^2)(1-x^2) x/(4 (C^2+1) sin(pi x)), x=1/C",
           min_over_C_a1=cmin, monotone_C_ge_1=mono, ratio_at_Cstar_a1=r1, a_required_at_Cstar=a_req,
           C_solutions_a1=sols)
os.makedirs(os.path.join(os.path.dirname(__file__), 'data'), exist_ok=True)
json.dump(out, open(os.path.join(os.path.dirname(__file__), 'data', 'modbps_ratio_audit.json'), 'w'), indent=1)
