"""Fibre-sector ripple (photon) in a density-modulated fabric.
Picture (author): time = movement through space; density slows ALL movement by N(x) (clocks) and reshapes paths by
A(x) (rulers). Static isotropic geometry ds^2 = -N^2 c^2 dt^2 + A^2 dx^2, with N, A ARBITRARY functions of position.
Covariant fibre ripple = Maxwell, L = -(1/4) sqrt(-g) F_{mu nu} F^{mu nu}. Reduce to a medium L = (eps E^2 - B^2/mu)/2
and read off eps, mu, the index, impedance, and the deflection. Every step symbolic.
"""
import sympy as sp
x,y,z,t=sp.symbols('x y z t',real=True)
N=sp.Function('N',positive=True)(x,y,z); A=sp.Function('A',positive=True)(x,y,z)
X=[t,x,y,z]
g=sp.diag(-N**2, A**2, A**2, A**2)          # c=1
gi=g.inv(); sqrtg=sp.sqrt(-g.det())
# generic field strength via E_i = F_{0i}, B_k = (1/2) eps_kij F_ij
E=sp.symbols('E1:4',real=True); B=sp.symbols('B1:4',real=True)
F=sp.zeros(4,4)
for i in range(3):
    F[0,i+1]=E[i]; F[i+1,0]=-E[i]
F[1,2]=B[2]; F[2,1]=-B[2]; F[2,3]=B[0]; F[3,2]=-B[0]; F[3,1]=B[1]; F[1,3]=-B[1]
Fup=gi*F*gi.T
FF=sum(F[m,n]*Fup[m,n] for m in range(4) for n in range(4))
L=sp.simplify(-sp.Rational(1,4)*sqrtg*FF)
E2=sum(e**2 for e in E); B2=sum(b**2 for b in B)
eps=sp.simplify(sp.diff(L,E[0],2)); inv_mu=sp.simplify(-sp.diff(L,B[0],2)); mu=sp.simplify(1/inv_mu)
print('L =', L)
print('epsilon =', eps, '   mu =', mu, '   eps==mu:', sp.simplify(eps-mu)==0)
print('index n = sqrt(eps mu) =', sp.simplify(sp.sqrt(eps*mu)), '   impedance sqrt(mu/eps) =', sp.simplify(sp.sqrt(mu/eps)))
# conformal invariance: N->W N, A->W A
W=sp.Function('W',positive=True)(x,y,z)
print('conformal rescale: eps ->', sp.simplify(eps.subs({N:W*N, A:W*A})), ' (unchanged)')

# deflection for weak field: N = 1-U, A = 1+gam*U, U = GM/(r c^2); index n = A/N
G,M,b,zz,gam,bb=sp.symbols('G M b z gamma bb',positive=True)
U=G*M/sp.sqrt(bb**2+zz**2)
def defl(nm1):
    return sp.simplify(-sp.integrate(sp.diff(nm1,bb),(zz,-sp.oo,sp.oo)).subs(bb,b))
cases={
 'equal responses (A=1/N to 1st order, gamma=1)': (1+U)/(1-U),
 'movement slows only (A=1)':                    1/(1-U),
 'paths reshape only (N=1, gamma=1)':            (1+U),
 'general gamma':                                (1+gam*U)/(1-U),
}
for k,nn in cases.items():
    nm1=sp.series(nn-1,G,0,2).removeO()
    print(f'{k:48s} n-1 = {sp.simplify(nm1)}   deflection = {defl(nm1)}')
# single-coefficient alternative: density changes ONLY the static (magnetic) stiffness, eps=1, 1/mu = 1-2U
mu1=1/(1-2*U); n1=sp.series(sp.sqrt(mu1)-1,G,0,2).removeO()
print(f"{'density in the static B^2 term only (eps=1)':48s} n-1 = {sp.simplify(n1)}   deflection = {defl(n1)}"
      f"   impedance = {sp.simplify(sp.series(sp.sqrt(mu1),G,0,2).removeO())} (!=1 -> reflects)")
