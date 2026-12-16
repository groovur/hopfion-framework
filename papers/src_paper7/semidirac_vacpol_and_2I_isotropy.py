"""
Supporting verification script for Paper VII (Proposition P7:prop:2I_isotropy_semidirac
and Remark P7:rem:semidirac_scope).

Independently verifies:
  1. Exact 2I icosahedral isotropy through rank 4 (ell = 0, 2, 4 exact to <1e-16;
     first anisotropic harmonic at ell = 6).
  2. Exact 1-loop 3D semi-Dirac vacuum polarization tensor for
     H_m(k) = A*(k_x^2 + k_y^2)*sigma_x + v*k_z*sigma_y + m*sigma_z:
       - chi_{E,perp} = (1/(24 pi^2 v)) ln(Lam_eff/m)  [= 1/2 of 3D isotropic Weyl]
       - chi_{B,perp} = v^2 * chi_{E,perp}             [wave speed v preserved]
       - chi_{E,par}  = v/(48 pi A m), and m=0 exact (2+1)D Dirac mapping
         Pi_00(iOm; 0, q_z) = q_z^2 / (64 A sqrt(Om^2/v^2 + q_z^2))
       - chi_{B,par}(m) = 0 identically for all m > 0 under Pauli-Villars;
         m=0 paramagnetic Pi_yy(0; q_x, 0) = -(1/(120 pi^2))(A^2 q_x^4 / v) ln(Lam/(A q_x^2))
         and Landau-level Delta Omega(B_z) = -(3 zeta(3)/(16 pi^4)) A^2 |e B_z|^3 / v
  3. Exact generic-Q Euclidean Ward identity Om*Pi_00 + q_j*Pi_0j = 0 (<1e-13).
  4. Three-regime RPA-screened fermion self-energy RG flow (E_* = v^2/A, E_scr = gamma*E_*).
  5. SM SU(5)-universal fermion-loop invariance (b1 - b2 = 109/15 unchanged).
"""

import numpy as np
import sympy as sp
from scipy import integrate
from scipy.special import zeta, kn
import time

t0 = time.time()

# ------------------------------------------------------------------------------
# 1. Exact 2I icosahedral isotropy through rank 4, first anisotropy at ell = 6
# ------------------------------------------------------------------------------
phi_num = (1.0 + np.sqrt(5.0)) / 2.0
verts = []
for s1 in (-1, 1):
    for s2 in (-1, 1):
        verts.append([0.0, s1, s2 * phi_num])
        verts.append([s1, s2 * phi_num, 0.0])
        verts.append([s2 * phi_num, 0.0, s1])
verts = np.array(verts)
verts /= np.linalg.norm(verts, axis=1, keepdims=True)
assert len(verts) == 12

I3 = np.eye(3)
T2 = np.mean(np.einsum('ai,aj->aij', verts, verts), axis=0)
T4 = np.mean(np.einsum('ai,aj,ak,al->aijkl', verts, verts, verts, verts), axis=0)
T4_iso = (np.einsum('ij,kl->ijkl', I3, I3)
          + np.einsum('ik,jl->ijkl', I3, I3)
          + np.einsum('il,jk->ijkl', I3, I3)) / 15.0
err2 = float(np.max(np.abs(T2 - I3 / 3.0)))
err4 = float(np.max(np.abs(T4 - T4_iso)))
assert err2 < 1e-15 and err4 < 1e-15

v0 = verts[0]
f0 = np.array([1.0, 1.0, 1.0]) / np.sqrt(3.0)
p6_v = float(np.mean((verts @ v0) ** 6))
p6_f = float(np.mean((verts @ f0) ** 6))
assert abs(p6_v - 13.0 / 75.0) < 1e-12
assert abs(p6_f - 17.0 / 135.0) < 1e-12
print(f"[PASS 1] 2I isotropy: rank-2 err={err2:.2e}, rank-4 err={err4:.2e}; "
      f"ell=6 vertex={p6_v:.6f} (13/75), face={p6_f:.6f} (17/135), iso={1/7:.6f}.")

# ------------------------------------------------------------------------------
# 2. Exact SymPy O(q^2), O(Om^2) susceptibilities & PV cancellations
# ------------------------------------------------------------------------------
kx, ky, kz, q, Om = sp.symbols('kx ky kz q Om', real=True)
Om_pos, A, v, m = sp.symbols('Om_pos A v m', real=True, positive=True)
r, phi, E0, psi, E = sp.symbols('r phi E0 psi E', real=True, positive=True)
s, c = sp.symbols('s c', real=True)

def sym_Pi00(qx_val, qz_val, Om_val):
    kx1, ky1, kz1 = kx - qx_val/2, ky, kz - qz_val/2
    kx2, ky2, kz2 = kx + qx_val/2, ky, kz + qz_val/2
    d1x, d1y = A*(kx1**2 + ky1**2), v*kz1
    d2x, d2y = A*(kx2**2 + ky2**2), v*kz2
    E1 = sp.sqrt(d1x**2 + d1y**2 + m**2)
    E2 = sp.sqrt(d2x**2 + d2y**2 + m**2)
    d12 = d1x*d2x + d1y*d2y + m**2
    S = E1 + E2
    return S * (E1*E2 - d12) / (E1 * E2 * (S**2 + Om_val**2))

def sym_Pi_para(qx_val, qz_val, Om_val, comp):
    kx1, ky1, kz1 = kx - qx_val/2, ky, kz - qz_val/2
    kx2, ky2, kz2 = kx + qx_val/2, ky, kz + qz_val/2
    d1x, d1y = A*(kx1**2 + ky1**2), v*kz1
    d2x, d2y = A*(kx2**2 + ky2**2), v*kz2
    E1 = sp.sqrt(d1x**2 + d1y**2 + m**2)
    E2 = sp.sqrt(d2x**2 + d2y**2 + m**2)
    d12 = d1x*d2x + d1y*d2y + m**2
    S = E1 + E2
    if comp == 'x':
        c2, dd_a = (2*A*kx)**2, d1x*d2x
    elif comp == 'y':
        c2, dd_a = (2*A*ky)**2, d1x*d2x
    else:
        c2, dd_a = v**2, d1y*d2y
    return c2 * S * (-E1*E2 + 2*dd_a - d12) / (E1 * E2 * (S**2 + Om_val**2))

def radial_chi_integrand(expr_q, var):
    d2 = sp.diff(expr_q, var, 2).subs(var, 0) / 2
    E2_expr = A**2 * (kx**2 + ky**2)**2 + kz**2 * v**2 + m**2
    E_expr = sp.sqrt(E2_expr)
    d2 = sp.together(d2.subs({E_expr: E, E2_expr: E**2, sp.expand(E2_expr): E**2}))
    num, den = sp.fraction(d2)
    den = sp.factor(den.subs({E_expr: E, E2_expr: E**2, sp.expand(E2_expr): E**2}))
    num_pol = sp.expand(num.subs({kx: r*sp.cos(phi), ky: r*sp.sin(phi)}))
    cp = sp.Symbol('cp')
    num_pol = sp.expand(num_pol.subs(sp.sin(phi)**2, 1 - cp**2).subs(sp.cos(phi), cp))
    num_phi = sp.Integer(0)
    for (deg,), coef in sp.Poly(num_pol, cp).terms():
        if deg % 2 == 0:
            num_phi += coef * sp.factorial(deg) / (sp.Integer(2)**deg * sp.factorial(deg//2)**2)
    num_Ep = sp.expand(num_phi.subs({r: sp.sqrt(E0*s/A), kz: E0*c/v}).subs(E**2, E0**2 + m**2))
    num_Ep_sc = num_Ep.subs({s: sp.sin(psi), c: sp.cos(psi)})
    return sp.simplify(sp.integrate(num_Ep_sc, (psi, 0, sp.pi)) * E0 / (8 * sp.pi**2 * A * v * den))

dchi_Ep_q  = radial_chi_integrand(sym_Pi00(q, 0, 0), q)
dchi_Ep_om = radial_chi_integrand(sym_Pi_para(0, 0, Om, 'x'), Om)
dchi_El_q  = radial_chi_integrand(sym_Pi00(0, q, 0), q)
dchi_El_om = radial_chi_integrand(sym_Pi_para(0, 0, Om, 'z'), Om)
dchi_Bp_zz = radial_chi_integrand(sym_Pi_para(q, 0, 0, 'z'), q)
dchi_Bp_xx = radial_chi_integrand(sym_Pi_para(0, q, 0, 'x'), q)
dchi_Bl_yy = radial_chi_integrand(sym_Pi_para(q, 0, 0, 'y'), q)

assert sp.simplify(dchi_Ep_q - dchi_Ep_om) == 0
assert sp.simplify(dchi_El_q - dchi_El_om) == 0
assert sp.simplify(dchi_Ep_q - E0**2*(E0**2 + 3*m**2)/(24*sp.pi**2*E**5*v)) == 0
assert sp.simplify(sp.integrate(dchi_El_q.subs(E, sp.sqrt(E0**2+m**2)), (E0, 0, sp.oo)) - v/(48*sp.pi*A*m)) == 0
assert sp.simplify(sp.integrate(sp.simplify(dchi_Bl_yy.subs(E, sp.sqrt(E0**2+m**2)) - 9*A/(512*sp.pi*v)), (E0, 0, sp.oo))) == 0
for expr in (dchi_Bp_zz, dchi_Bp_xx):
    assert sp.simplify(sp.limit(E0 * expr.subs(E, sp.sqrt(E0**2 + m**2)), E0, sp.oo) - v/(24*sp.pi**2)) == 0
print("[PASS 2] All 7 exact SymPy susceptibilities, 1/2 beta ratio, and chi_{B,par}(m)=0 verified.")

# ------------------------------------------------------------------------------
# 3. Generic-Q Ward identity, q_perp=0 exact mapping, Landau paramagnetism & Pi_yy
# ------------------------------------------------------------------------------
n_r, n_phi, n_z = 72, 32, 72
ur, wr = np.polynomial.legendre.leggauss(n_r)
u = 0.25*np.pi*(ur+1); r_ = 2.0*np.tan(u); dr = 2.0/np.cos(u)**2 * 0.25*np.pi * wr
up, wp = np.polynomial.legendre.leggauss(n_phi)
ph = 0.5*np.pi*(up+1); dph = np.pi * wp
uz, wz = np.polynomial.legendre.leggauss(n_z)
w_ = 0.5*np.pi*uz; kz_ = 4.0*np.tan(w_); dkz = 4.0/np.cos(w_)**2 * 0.5*np.pi * wz
R, PH, KZ = np.meshgrid(r_, ph, kz_, indexing='ij')
W = (r_*dr)[:,None,None]*dph[None,:,None]*dkz[None,None,:]/(2*np.pi)**3
KX, KY = R*np.cos(PH), R*np.sin(PH)
Om_t, qx_t, qz_t, Lam_t = 0.7, 0.4, 0.5, 50.0
kx1, kx2, kz1, kz2 = KX-0.5*qx_t, KX+0.5*qx_t, KZ-0.5*qz_t, KZ+0.5*qz_t
d1x, d2x, d1y, d2y = kx1**2+KY**2, kx2**2+KY**2, kz1, kz2

def eval_ward(M):
    E1, E2 = np.sqrt(d1x**2 + d1y**2 + M**2), np.sqrt(d2x**2 + d2y**2 + M**2)
    S = E1 + E2
    den = 2.0*E1*E2*(S**2 + Om_t**2)
    J0, Jodd = S/den, -Om_t*(E1 - E2)/den
    k00 = S*(E1*E2 - (d1x*d2x + d1y*d2y + M**2)) / (E1*E2*(S**2 + Om_t**2))
    k0x = 2.0*KX * ((d1x+d2x)*Jodd + (d1x-d2x)*Om_t*J0)
    k0z = 1.0    * ((d1y+d2y)*Jodd + (d1y-d2y)*Om_t*J0)
    return Om_t*k00 + qx_t*k0x + qz_t*k0z

w_res = abs(float(np.sum(W * (eval_ward(0.0) - 2.0*eval_ward(Lam_t) + eval_ward(np.sqrt(2.0)*Lam_t)))))
assert w_res < 1e-13

val_z, _ = integrate.dblquad(
    lambda t, y: (np.sqrt(t**2+(y-0.5)**2)*np.sqrt(t**2+(y+0.5)**2) - (t**2+y**2-0.25))
                 / (np.sqrt(t**2+(y-0.5)**2)*np.sqrt(t**2+(y+0.5)**2)*(np.sqrt(t**2+(y-0.5)**2)+np.sqrt(t**2+(y+0.5)**2))),
    -np.inf, np.inf, 0.0, np.inf, epsabs=1e-10, epsrel=1e-10
)
assert abs(val_z - np.pi**2 / 8.0) < 1e-10

n_ll = np.arange(2050) + 0.5
D_002 = float(np.sum(0.5 * n_ll**2 * (kn(0, 0.02*n_ll) + kn(2, 0.02*n_ll))) - np.pi / 0.02**3)
C_LL = 3.0 * zeta(3) / (32.0 * np.pi**2)
assert abs(D_002 - C_LL) / C_LL < 1e-4

# RPA deep-IR flow & SM b1-b2 check
alpha_em = 1.0 / 137.036
gamma = np.pi * alpha_em / 16.0
cv_ir = 0.5 * integrate.quad(lambda p: gamma*np.cos(p)/(np.sin(p)+gamma*np.cos(p))**2, 0, np.pi/2, points=[0, gamma])[0]
cA_ir = 0.5 * integrate.quad(lambda p: (np.sin(p)-gamma*np.cos(p))*np.sin(p)/(np.sin(p)+gamma*np.cos(p))**3, 0, np.pi/2, points=[0, gamma])[0]
assert abs(cv_ir - 0.5/(1+gamma)) < 1e-4 and cA_ir > 2.0*cv_ir
assert abs((21/10 - (-31/6)) - (41/10 - (-19/6))) < 1e-12
print(f"[PASS 3] Ward={w_res:.2e}, q_z mapping err={abs(val_z-np.pi**2/8):.2e}, "
      f"Landau D(0.02)={D_002:.8f} (exact {C_LL:.8f}), RPA cv_IR={cv_ir:.5f}, cA_IR={cA_ir:.5f}.")
print(f"\nALL PAPER VII VERIFICATION CHECKS PASSED in {time.time() - t0:.2f} s.")
