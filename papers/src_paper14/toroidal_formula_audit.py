"""Direct (r,z) quadrature audit of Paper XIV thm:toroidal_formula.
Definitions copied from src_paper1/fn_hopfion_solver.py compute() (l.258-279):
  A=1/D0+1/R^2, F13=-s2/D0*fDG, F12=s2/R*fr, F23=s2/R*fz, kern=fr^2+fz^2+s2*A
  J2a=sum(s4*kern*vol), J4=sum((F13^2+F12^2+F23^2)*vol), vol=2pi*2R*h^2 on z>=0 (== 2pi R dr dz on all z)
  D0=(R-R0)^2+z^2=rho^2, fDG=fr*(R-R0)+fz*z=rho*f'(rho) for f=f(rho).
In (rho,chi) about (R0,0): J4=2pi Int rho r s4 f'^2(1/rho^2+1/r^2); J2a=2pi Int rho r s4[f'^2+s2(1/rho^2+1/r^2)].
Domain r>0 (the 1/r^2 term is log-divergent at r->0 for the untruncated profile; cutoff r>rc, effect reported).
"""
import numpy as np, json, os
from scipy.integrate import quad
phi=(1+5**.5)/2; C=3.4318; K=phi**8+1
def prof(rho,a):
    u=(a/rho)**C; f=2*np.arctan(u); fp=-2*C*u/(rho*(1+u*u)); s=np.sin(f); return fp,s
def gl_panels(lo,hi,npan,n):
    x,w=np.polynomial.legendre.leggauss(n); edges=np.linspace(np.log(lo),np.log(hi),npan+1)
    T=[];W=[]
    for i in range(npan):
        a,b=edges[i],edges[i+1]; T.append(0.5*(b-a)*x+0.5*(a+b)); W.append(0.5*(b-a)*w)
    t=np.concatenate(T); return np.exp(t),np.concatenate(W)*np.exp(t)   # rho, weight drho
def integrals(R0,a,npan=24,ng=16,nchi=256,rc=1e-3,rho_lo=1e-3,rho_max=None):
    rho_max=rho_max or max(20*R0,60*a)
    rho,w=gl_panels(rho_lo*a,rho_max,npan,ng)
    J4=0.;J2=0.;J4t=0.;J2t=0.  # J4t,J2t: the 1/r^2 (toroidal) pieces
    chi=(np.arange(nchi)+.5)*2*np.pi/nchi
    for p,wp in zip(rho,w):
        fp,s=prof(p,a); s2=s*s; s4=s2*s2
        if p<0.9*R0:
            r=R0+p*np.cos(chi); m=lambda g:np.mean(g)*2*np.pi
            # integrand per rho (without 2pi): int dchi rho r s4 ...
            A1=m(p*r*s4*fp**2/p**2); A2=m(p*r*s4*fp**2/r**2)
            B1=m(p*r*s4*(fp**2+s2/p**2)); B2=m(p*r*s4*s2/r**2)
        else:
            chim=np.pi if p<=R0 else np.arccos(max(-1,-(R0-rc)/p))
            def I(g): return 2*quad(g,0,chim if p>R0 else np.pi,limit=400,epsabs=0,epsrel=1e-10)[0]
            A1=I(lambda c:p*(R0+p*np.cos(c))*s4*fp**2/p**2)
            A2=I(lambda c:p*s4*fp**2/(R0+p*np.cos(c)))
            B1=I(lambda c:p*(R0+p*np.cos(c))*s4*(fp**2+s2/p**2))
            B2=I(lambda c:p*s4*s2/(R0+p*np.cos(c)))
        J4+=2*np.pi*wp*(A1+A2); J4t+=2*np.pi*wp*A2
        J2+=2*np.pi*wp*(B1+B2); J2t+=2*np.pi*wp*B2
    return J4,J2,J4t,J2t
def oneD(a=1.0):
    rho,w=gl_panels(1e-4*a,1e3*a,60,16); fp,s=prof(rho,a); s2=s*s; s4=s2*s2
    I4=np.sum(w*s4*fp**2/rho); I2a=np.sum(w*s4*(fp**2+s2/rho**2)*rho); return I4,I2a
def tor(R0,a,n=200000):
    # XIV: I4tor, I2ator over rho in [0,R0] with weight rho/sqrt(R0^2-rho^2); sub rho=R0 sin th
    x,w=np.polynomial.legendre.leggauss(400); th=0.5*(np.pi/2)*(x+1); wt=0.5*(np.pi/2)*w
    rho=R0*np.sin(th); fp,s=prof(rho,a); s4=s**4
    return np.sum(wt*rho*R0*np.cos(th)/ (R0*np.cos(th))*s4*fp**2*R0*np.cos(th)/ (R0*np.cos(th)) )*1.0, None
def tor2(R0,a):
    # int_0^R0 g(rho) rho/sqrt(R0^2-rho^2) drho ; rho=R0 sin th => drho=R0 cos th dth, sqrt=R0 cos th => rho dth
    th,wt=np.polynomial.legendre.leggauss(600); th=0.25*np.pi*(th+1)*2/ (1) ; 
    x,w=np.polynomial.legendre.leggauss(600); th=(np.pi/4)*(x+1); wt=(np.pi/4)*w
    rho=R0*np.sin(th); fp,s=prof(rho,a)
    return np.sum(wt*rho*s**4*fp**2), np.sum(wt*rho*s**6)
def xiv(R0,a,I4,I2a):
    I4t,I2t=tor2(R0,a)
    J4=R0*I4+K*I2t; J2=R0*I2a+K*I4t; return J4,J2,J4/J2,I4t,I2t
if __name__=="__main__":
    import sys,time
    out={}
    I4,I2a=oneD(1.0); print("1D a=1: I4=%.5f I2a=%.5f ratio=%.5f"%(I4,I2a,I4/I2a)); out['oneD']=dict(I4=I4,I2a=I2a,ratio=I4/I2a)
    print("XIV K=phi^8+1=%.4f; target 2^(4/3)/phi^5=%.6f"%(K,2**(4/3)/phi**5))
    # convergence at R0=3,a=1
    t0=time.time(); print("convergence R0=3 a=1: (npan,ng,nchi) J4/(2pi)^2 J2a/(2pi)^2 ratio")
    conv=[]
    for cfg in [(12,8,64),(24,16,128),(24,16,256),(48,16,256),(48,24,512)]:
        J4,J2,_,_=integrals(3.,1.,*cfg); conv.append(dict(cfg=cfg,J4=J4/(2*np.pi)**2,J2a=J2/(2*np.pi)**2,ratio=J4/J2))
        print(cfg,"%.6f %.6f %.6f"%(J4/(2*np.pi)**2,J2/(2*np.pi)**2,J4/J2),"t=%.1fs"%(time.time()-t0))
    out['conv']=conv
    print("rc sensitivity (R0=3,a=1):")
    for rc in [1e-2,1e-3,1e-5]:
        J4,J2,_,_=integrals(3.,1.,24,16,256,rc=rc); print(rc,"%.8f %.8f %.8f"%(J4/(2*np.pi)**2,J2/(2*np.pi)**2,J4/J2))
    rows=[]
    print("%5s %4s | %9s %9s %8s | J4/(4pi^2R0I4) J2a/(4pi^2R0I2a) | XIV: J4  J2a  ratio | tor/(R0 I) direct J4t,J2t vs I4tor,I2ator"%("R0","a","J4/4pi2","J2a/4pi2","ratio"))
    for R0,a in [(3,1),(6,1),(12,1),(24,1),(3,2),(3,.5),(6,2),(12,4)]:
        I4a,I2aa=oneD(a)
        J4,J2,J4t,J2t=integrals(float(R0),float(a),24,16,256)
        x4,x2,xr,I4t,I2t=xiv(float(R0),float(a),I4,I2a)  # XIV with fixed (a=1) baselines, as the paper's table
        x4b,x2b,xrb,_,_=xiv(float(R0),float(a),I4a,I2aa)   # XIV with a-consistent 1D baselines
        n=(2*np.pi)**2
        row=dict(R0=R0,a=a,J4=J4/n,J2a=J2/n,ratio=J4/J2,J4_over_thin=J4/n/(R0*I4a),J2a_over_thin=J2/n/(R0*I2aa),
                 XIV_ratio_fixedbaseline=xr,XIV_ratio_abaseline=xrb,XIV_J4=x4b,XIV_J2a=x2b,
                 J4tor_direct=J4t/n,J2tor_direct=J2t/n,I4tor=I4t,I2ator=I2t,I4_a=I4a,I2a_a=I2aa)
        rows.append(row)
        print("%5g %4g | %9.4f %9.4f %8.5f | %8.4f %8.4f | %9.3f %9.3f %8.5f (fixed-baseline ratio %.5f) | %.4f %.4f vs %.4f %.4f"%(R0,a,J4/n,J2/n,J4/J2,row['J4_over_thin'],row['J2a_over_thin'],x4b,x2b,xrb,xr,J4t/n,J2t/n,I4t,I2t))
    out['rows']=rows
    json.dump(out,open(os.path.join(os.path.dirname(os.path.abspath(__file__)),'data','toroidal_formula_audit.json'),'w'),indent=1,default=float)
