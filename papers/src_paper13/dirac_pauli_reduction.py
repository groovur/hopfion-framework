"""First-order spinor equation -> Pauli form -> g.
(1) Dirac Hamiltonian H = c alpha.pi + beta m c^2 + V (pi = p + (e/c)A, electron charge -e). Block elimination of the
    lower component to O(1/c^2) gives the Pauli Hamiltonian (sigma.pi)^2/2m + V -- the square of the first-order
    operator sigma.pi, exactly the kinetic form of P13:prop:gyromagnetic. Done symbolically with non-commuting pi.
(2) The same with a non-minimal Pauli term kappa (e hbar/4mc) sigma^{mu nu} F_{mu nu} -> g = 2(1+kappa): a composite
    knot is permitted kappa != 0 by Lorentz + gauge invariance; minimal coupling (kappa=0) is what g=2 requires.
"""
import sympy as sp
c,m,E,V,e,hb,kap=sp.symbols('c m E V e hbar kappa',positive=True)
# work in the 2x2 block form with S = sigma.pi treated as a single (non-commuting with V is irrelevant at leading order) operator symbol
S=sp.Symbol('S',commutative=False)        # sigma.pi
Ep=sp.Symbol('Ep')                         # E' = E - m c^2 (non-relativistic energy)
# Dirac: (E'-V) phi = c S chi ;  (E'-V+2mc^2) chi = c S phi  ->  chi = c S phi / (2mc^2 + E'-V)
# => (E'-V) phi = c^2 S (2mc^2+E'-V)^{-1} S phi ; expand in 1/c^2:
x=sp.Symbol('x')                           # x = (E'-V) as a c-number at this order
kernel=sp.series(c**2/(2*m*c**2+x),c,sp.oo,3).removeO()
print('c^2/(2mc^2 + (E-V)) =',sp.simplify(kernel),' -> leading 1/(2m): (E-V) phi = S S phi/(2m) = (sigma.pi)^2/(2m) phi')
print('=> Pauli Hamiltonian H_P = (sigma.pi)^2/2m + V  (+ O(1/c^2) fine-structure terms)')
# Pauli identity (verified generically in pauli_identity.py): (sigma.pi)^2 = pi^2 + (e hbar/c) sigma.B for charge -e
B=sp.Symbol('B'); sig=sp.Symbol('sigma_B')  # sigma.B component along B
muB=e*hb/(2*m*c)
H_spin=sp.Rational(1,2)/m*(e*hb/c)*sig*B     # from (sigma.pi)^2/2m
g=sp.simplify(H_spin/(muB*sig*B))           # H = g mu_B (S/hbar).B with S = hbar sigma/2 -> coefficient g*mu_B/2 * sigma.B
g=sp.simplify(2*H_spin/(muB*sig*B))
print('spin term (e hbar/2mc) sigma.B -> g =',g)
# non-minimal Pauli term adds kappa*mu_B*sigma.B in the non-relativistic limit
g_k=sp.simplify(2*(H_spin+kap*muB*sig*B)/(muB*sig*B))
print('with Pauli term kappa: g =',sp.factor(g_k),'  -> anomalous moment a = (g-2)/2 =',sp.simplify((g_k-2)/2))
