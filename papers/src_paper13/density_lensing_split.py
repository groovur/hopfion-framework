"""How much of the fabric's gravity does LIGHT see?  (density-scalar vs tensor split)
Paper VII action (P7:eq:Seff): M^2/2 R + xi rho R + (d rho)^2/[phi^6(1+beta rho)] + Lambda  -> scalar-tensor,
omega_BD = phi^12/(3 beta) (P7:eq:oBD). Weak field of a point mass M, scalar unscreened, m_xi r << 1:
  tensor part (fabric geometry):    h00 = hij = 2U0            (U0 = G0 M / r)
  density-scalar part (conformal):  g -> (1 - delta) g  with delta = 2 s U0, s = 1/(3+2 omega)  [BD scalar eqn]
Compute N (movement / clock) and A (path / ruler), gamma, the dynamical vs lensing G, and the photon index
n = A/N from fibre_ripple_metric.py.  Then numbers for the framework's omega.
"""
import sympy as sp
U0,s,om=sp.symbols('U0 s omega',positive=True)
# metric perturbations: g00 = -(1 - h00), gij = (1 + hij) delta_ij   (h00 > 0 attractive)
h00_t=2*U0; hij_t=2*U0                      # tensor (GR-like)
delta=2*s*U0                                # conformal factor perturbation from the density scalar
h00_c=delta; hij_c=-delta                   # g -> (1-delta) g : g00 -> -(1-delta) => h00 += delta ; gij -> (1-delta) => hij -= delta
h00=h00_t+h00_c; hij=hij_t+hij_c
N=sp.sqrt(1-h00); A=sp.sqrt(1+hij)
gamma=sp.simplify(hij/h00)
G_dyn=sp.simplify(h00/(2*U0))               # what slow matter (orbits) measures, in units of G0
n=sp.series(A/N,U0,0,2).removeO()           # photon index (fibre ripple)
G_lens=sp.simplify((n-1)/(2*U0))            # n-1 = 2 G_lens M/r  (GR normalization: G_lens=G0 -> 4GM/bc^2)
print('gamma            =', sp.simplify(gamma.subs(s,1/(3+2*om))), '  (expect (1+w)/(2+w))')
print('G_dyn / G0       =', sp.simplify(G_dyn.subs(s,1/(3+2*om))))
print('G_lens / G0      =', sp.simplify(G_lens), '   <- density scalar drops out of light entirely')
ratio=sp.simplify((G_lens/G_dyn).subs(s,1/(3+2*om)))
print('lensing/dynamical mass =', ratio, '=', sp.simplify(ratio - (1+gamma.subs(s,1/(3+2*om)))/2), '+ (1+gamma)/2')
phi=(1+sp.sqrt(5))/2
print(f'\nphi^12/3 = {float(phi**12/3):.4f}   (Paper VII writes 107.6/beta)')
for beta in [0.1,0.452,1.0]:
    w=float(phi**12/(3*beta)); r=float(ratio.subs(om,w))
    print(f'  beta={beta:<5}: omega={w:8.1f}  gamma={(1+w)/(2+w):.5f}  lensing/dynamical={r:.5f}  (deficit {100*(1-r):.3f}%)')
