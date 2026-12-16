"""Photon as a fibre-sector ripple: linearize the Hopf 2-form F_ij = n.(d_i n x d_j n) around a background.
(1) uniform vacuum -> no linear F (no photon); (2) helically wound vacuum -> linear F ~ winding density k, one
polarization; planar in-plane mode exactly invisible; (3) genuine 3D texture -> two polarizations, delta A exact curl.
"""
import sympy as sp
x,y,z,eps,k,k1,k2=sp.symbols('x y z epsilon k k1 k2',real=True)
X=[x,y,z]
def Fmap(n):
    d=[n.diff(v) for v in X]
    return {(i,j):n.dot(d[i].cross(d[j])) for i,j in [(0,1),(0,2),(1,2)]}
def lin(n0,dn):
    n=n0+eps*dn; n=n/sp.sqrt(n.dot(n))
    return {kk:sp.simplify(sp.diff(v,eps).subs(eps,0)) for kk,v in Fmap(n).items()}
a,b,c=[sp.Function(s)(x,y,z) for s in 'abc']
print('(1) uniform vacuum, O(eps) F:', list(lin(sp.Matrix([0,0,1]),sp.Matrix([a,b,c])).values()))
print('(2) helical vacuum, O(eps) F:', list(lin(sp.Matrix([sp.cos(k*z),sp.sin(k*z),0]),sp.Matrix([a,b,c])).values()))
s=sp.Function('s')(x,y,z)
print('    planar in-plane mode, exact F:', [sp.simplify(v) for v in Fmap(sp.Matrix([sp.cos(k*z+eps*s),sp.sin(k*z+eps*s),0])).values()])
th,ph=k1*x,k2*z
n0=sp.Matrix([sp.sin(th)*sp.cos(ph),sp.sin(th)*sp.sin(ph),sp.cos(th)])
u,w=[sp.Function(q)(x,y,z) for q in 'uw']
L=lin(n0,u*sp.Matrix([sp.cos(th)*sp.cos(ph),sp.cos(th)*sp.sin(ph),-sp.sin(th)])+w*sp.Matrix([-sp.sin(ph),sp.cos(ph),0]))
dA=sp.Matrix([-k1*w,0,k2*sp.sin(th)*u])
curl={(0,1):dA[1].diff(x)-dA[0].diff(y),(0,2):dA[2].diff(x)-dA[0].diff(z),(1,2):dA[2].diff(y)-dA[1].diff(z)}
print('(3) 3D texture: dF == curl(dA), dA=(-k1 w, 0, k2 sin(k1 x) u):', all(sp.simplify(L[kk]-curl[kk])==0 for kk in L))
