"""Which fibre-sector mechanisms can produce a Coulomb (monopole) source?  Analytic, mechanism-level only --
no lepton field is used (the physical lepton is two tubes; this tests mechanism classes, not the lepton).
(1) A static point defect (hedgehog, degree d) of the director: magnetic flux of the fibre field
    Phi_B = oint B.dS = -(1/2) oint n.(dn x dn) = -2 pi d  -> a DIRAC MAGNETIC monopole of the fibre bundle.
(2) Iso-rotation of a texture about n_z (z1 -> e^{i w t/2} z1, z2 -> e^{-i w t/2} z2): A_0 = i z^dag d_t z,
    E = -grad A_0 - d_t A. Electric flux through a large sphere for a tail n_z = 1 - C/r^p.
"""
import sympy as sp
th,ph,r,t,w,C,p=sp.symbols('theta phi r t omega C p',positive=True)
# (1) hedgehog n = r-hat, degree 1 (and degree d via phi -> d phi)
d=sp.symbols('d',integer=True,positive=True)
n=sp.Matrix([sp.sin(th)*sp.cos(d*ph),sp.sin(th)*sp.sin(d*ph),sp.cos(th)])
area=sp.simplify(n.dot(n.diff(th).cross(n.diff(ph))))
flux=sp.integrate(sp.integrate(-sp.Rational(1,2)*area,(th,0,sp.pi)),(ph,0,2*sp.pi))
print('(1) hedgehog: n.(d_th n x d_ph n) =',area,'  magnetic flux of fibre field =',sp.simplify(flux))
# (2) iso-rotation: A_0 for generic unit spinor with time-dependent opposite phases
f,a,b=[sp.Function(q,real=True)(r,th,ph) for q in 'fab']
z=sp.Matrix([sp.cos(f/2)*sp.exp(sp.I*(a+w*t/2)), sp.sin(f/2)*sp.exp(sp.I*(b-w*t/2))])
A0=sp.simplify(sp.I*(z.H*z.diff(t))[0])
nz=sp.simplify(sp.cos(f/2)**2-sp.sin(f/2)**2)
print('(2) iso-rotation: A_0 =',A0,'  ;  -(w/2) n_z =',sp.simplify(-w/2*nz),'  equal:',sp.simplify(A0+w/2*nz)==0)
Ar=sp.simplify(sp.I*(z.H*z.diff(r))[0])
print('    d_t A_r =',sp.simplify(sp.diff(Ar,t)),' -> E = -grad A_0 = (w/2) grad n_z')
nz_tail=1-C/r**p
E_r=sp.Rational(1,2)*w*sp.diff(nz_tail,r)
Phi_E=sp.simplify(4*sp.pi*r**2*E_r)
print('    tail n_z = 1 - C/r^p : electric flux through sphere =',Phi_E)
for pp in (1,2,3,6):
    print(f'      p={pp}: flux as r->oo ->',sp.limit(Phi_E.subs(p,pp),r,sp.oo))
# energy cost of a p=1 tail: n_perp ~ r^{-1/2}, |grad n|^2 ~ r^{-3}
print('    p=1 tail needs |n_perp| ~ r^(-1/2): gradient energy ~ int r^-3 r^2 dr ->',
      sp.integrate(r**-3*r**2,(r,1,sp.Symbol('R',positive=True))),'(log-divergent: long-range, defect-like)')
