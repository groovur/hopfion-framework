"""Positivity-bound (EFT-hedron) check of the solver functional's 4-derivative terms.
See notes/external_literature_connections.md sec. 5 (2026-12-10).
Lorentz-covariant completion (mostly-minus), O(3) field n, X=(dn.dn), Y=(d_m n.d_n n)^2:
  L4 = c1 X^2 + c2 Y.  Bounds: c2 >= 0, c1 + c2 >= 0.
Solver (two_tube_axi_s2.py): lam*J4, J4 = int sum_{i<j} F_ij^2  ->  L ⊃ -(lam/2) H_mn H^mn = -(lam/2)(X^2 - Y)
  -> c1 = -lam/2, c2 = +lam/2;  mu*J2iso_fb = mu g^2/(1+beta g^2) -> c1 += mu*beta.  J2a ~ pi^4 g^2: no 4-pt vertex.
"""
import itertools, numpy as np, sympy as sp
eta=np.diag([1.,-1,-1,-1])  # mostly minus
dot=lambda a,b: a@eta@b
rng=np.random.default_rng(0)
# (1) identity: H_{mn}H^{mn} = X^2 - Y for unit n (S^2), H_{mn}=n.(d_m n x d_n n)
n=rng.normal(size=3); n/=np.linalg.norm(n)
D=rng.normal(size=(4,3)); D-= np.outer(D@n,n)   # tangent derivatives
X=sum(eta[m,m]*D[m]@D[m] for m in range(4))
Y=sum(eta[m,m]*eta[k,k]*(D[m]@D[k])**2 for m in range(4) for k in range(4))
HH=sum(eta[m,m]*eta[k,k]*(n@np.cross(D[m],D[k]))**2 for m in range(4) for k in range(4))
print("FN identity HH - (X^2-Y) =",HH-(X**2-Y))
# (2) contact 4-pt amplitude of L4 = c1 (dpi.dpi)^2 + c2 (d_m pi.d_n pi)^2, two flavours (O(3)/O(2) Goldstones)
def amp(c1,c2,p,f):   # p: 4 incoming momenta, f: flavour vectors (incoming; outgoing use same real vectors)
    tot=0
    for perm in itertools.permutations(range(4)):
        a,b,c,d=perm  # slots: (pi_a . pi_b)(pi_c . pi_d) with derivatives
        fl=(f[a]@f[b])*(f[c]@f[d])
        tot+=fl*(c1*dot(p[a],p[b])*dot(p[c],p[d]) + c2*dot(p[a],p[c])*dot(p[b],p[d]))
    return tot   # i^4 * (i p)^4 factors -> overall + sign for real derivative couplings
def fwd(c1,c2,u,v,E=1.0):
    p1=np.array([E,0,0,E]); p2=np.array([E,0,0,-E])
    p=[p1,p2,-p1,-p2]           # forward: p3=p1, p4=p2 outgoing -> incoming -p
    return amp(c1,c2,p,[u,v,u,v])/(4*E**2)**2   # coefficient of s^2
for name,(c1,c2) in {"FN only (c1=-1,c2=1)":(-1,1),"FN+fb (c1=-1+0.3,c2=1)":(-0.7,1),"fb only":(1,0),"c2<0":(1,-0.5)}.items():
    vals=[]
    for th in np.linspace(0,np.pi,61):
        for ph in np.linspace(0,np.pi,61):
            u=np.array([np.cos(th),np.sin(th)]); v=np.array([np.cos(ph),np.sin(ph)])
            vals.append(fwd(c1,c2,u,v))
    print(f"{name:28s} min forward s^2 coeff = {min(vals):+.4f}  max = {max(vals):+.4f}")
# (2b) framework values: lam=phi^6, mu=3-phi, beta from N=256 npz
phi=(1+5**.5)/2; lam=phi**6; mu=3-phi; beta=0.696727
c1,c2=-lam/2+mu*beta, lam/2
print(f"framework: c1={c1:+.4f} c2={c2:+.4f} c1+c2=mu*beta={c1+c2:+.4f} ->",
      "INSIDE" if (c2>0 and c1+c2>0) else "VIOLATES")
# (3) P(X)=X/(1+bX) sound speed
Xs,b=sp.symbols('X beta',real=True); P=Xs/(1+b*Xs)
cs2=sp.simplify(sp.diff(P,Xs)/(sp.diff(P,Xs)+2*Xs*sp.diff(P,Xs,2)))
rd=sp.symbols('rhodot',positive=True)
print("c_s^2 =",cs2," ; at X=-rhodot^2 (mostly-plus timelike):",sp.simplify(cs2.subs(Xs,-rd**2)))
