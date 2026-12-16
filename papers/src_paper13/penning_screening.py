"""Is a Penning-trap electron screened, by Paper XIII's OWN chameleon relation?
P13 l.98-102, eq P13:eq:rho_atom: the atom's own EM field drives beta*rho; beta*rho_atom(r) ~ r^-4 (= the Coulomb
EM energy-density profile), normalized beta*rho_atom(a0) = 2.57e25 (P13:eq:rho_atom_a0). eps = 1/[phi^6(1+beta*rho)].
Assumptions (stated, from P13's own wording): the EM-driven part of beta*rho tracks local EM energy density u,
beta*rho_EM(u) = 2.57e25 * u/u(a0), ADDED to the field-free attractor floor beta*rho_inf = phi. Evaluate for a Penning trap's magnetic field and compare eps to the cosmic 1/phi^8 and to
Earth-lab electron-anisotropy bounds (~1e-18 to 1e-21, Ca+ 2015 / Yb+ 2019).
"""
import numpy as np
phi=(1+5**0.5)/2
eps0=8.8541878128e-12; mu0=4e-7*np.pi; e=1.602176634e-19; a0=5.29177210903e-11
E_a0=e/(4*np.pi*eps0*a0**2); u_a0=0.5*eps0*E_a0**2
bst_a0=2.57e25
def eps_of(bst): return 1/(phi**6*(1+bst))
print(f"u(a0) Coulomb = {u_a0:.3e} J/m^3 ;  eps(a0) = {eps_of(bst_a0):.2e}  (P13 quotes 2.2e-27)")
print(f"cosmic background: beta*rho = phi -> eps = 1/phi^8 = {eps_of(phi):.5f}")
for B in (1.0, 5.0, 6.0):
    u=B**2/(2*mu0); bst=phi+bst_a0*u/u_a0
    print(f"Penning B = {B:>3} T: u = {u:.2e} J/m^3 -> beta*rho = {bst:.2e} -> anisotropy eps = {eps_of(bst):.1e}")
for Bname,B in (("intergalactic ~1 nG",1e-13),("galactic ~3 uG",3e-10)):
    u=B**2/(2*mu0); bst=phi+bst_a0*u/u_a0
    print(f"{Bname:22s}: beta*rho = {bst:.2e} -> eps = {eps_of(bst):.4f}  (vs 1/phi^8 = {eps_of(phi):.4f})")
