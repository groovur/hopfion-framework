"""Winding and magnetic moments of a REGULAR (standard degree-1) Hopfion -- mechanism level, not the lepton.
Hopf map: z1 = (r^2-1+2iz)/(r^2+1), z2 = 2(x+s*iy)/(r^2+1) (s=+1 standard, s=-1 reversed winding = reflection y->-y);
fibre field A = i z^dag grad z, B = curl A, structural current J = curl B.
Full-3D work only where required (the derivatives, which need y before y=0); every simplification and integral is
done on the phi=0 half-plane, exactly, in spherical coordinates (axisymmetric densities).
Outputs: helicity (1/4pi^2) int A.B; toroidal vs poloidal field energy; magnetic dipole m_z = (1/2) int (r x J)_z dV;
toroidal (anapole) moment T_z = (1/10) int [(r.J) z - 2 r^2 J_z] dV.
"""
import sympy as sp
x,y,z=sp.symbols('x y z',real=True); X=[x,y,z]
r,u=sp.symbols('r u',real=True)                     # u = cos(theta)
S={x:r*sp.sqrt(1-u**2),y:0,z:r*u}
def vol(e):   # int over all space of an axisymmetric density, from its phi=0 half-plane values
    d=sp.cancel(sp.expand(e.subs(S)))
    return sp.simplify(sp.integrate(sp.integrate(d*2*sp.pi*r**2,(u,-1,1)),(r,0,sp.oo)))
curl=lambda V:[V[2].diff(y)-V[1].diff(z), V[0].diff(z)-V[2].diff(x), V[1].diff(x)-V[0].diff(y)]
for s,label in ((1,'standard winding'),(-1,'reversed winding (y -> -y)')):
    R2=x**2+y**2+z**2
    Z=[(R2-1+2*sp.I*z)/(R2+1), 2*(x+s*sp.I*y)/(R2+1)]
    Zc=[(R2-1-2*sp.I*z)/(R2+1), 2*(x-s*sp.I*y)/(R2+1)]
    A=[sp.I*sum(Zc[k]*sp.diff(Z[k],v) for k in range(2)) for v in X]
    B=curl(A); J=curl(B)
    print(f'===== {label} =====')
    print('B on the core circle (r=1,z=0): B_phi =',sp.cancel(sp.expand(B[1].subs({x:1,y:0,z:0}))),
          ' B_z =',sp.cancel(sp.expand(B[2].subs({x:1,y:0,z:0}))))
    print('helicity (1/4pi^2) int A.B =', sp.simplify(vol(sum(a*b for a,b in zip(A,B)))/(4*sp.pi**2)))
    print('toroidal field energy =',vol(B[1]**2),'   poloidal =',vol(B[0]**2+B[2]**2))
    print('magnetic dipole m_z =',vol((x*J[1]-y*J[0])/2),'   toroidal moment T_z =',vol(((x*J[0]+y*J[1]+z*J[2])*z-2*R2*J[2])/10))
    print()
