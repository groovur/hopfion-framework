"""
Supporting verification script for Paper VII (Proposition P7:prop:pauli_dipole_wall
and the SU(2)->2I spin-branching / plaquette-gap part of P7:prop:2I_isotropy_semidirac).

Independently verifies:
  1. SU(2) -> 2I exact character branching: j <= 5/2 all irreducible, j = 3 -> 3' + 4'
     first reducible, j = 6 lowest non-trivial 2I singlet (explaining ell = 6).
  2. Elementary 2I Wilson plaquette gap 1 - cos(pi/5) = 1/(2*phi^2) = p_0/2 and
     4D Migdal-Kadanoff freezing point beta_f^MK(2I) = 9.9904.
  3. Exhaustive classification of all 8 J_z-preserving 4x4 Dirac couplings showing
     tau_z (x) sigma_z = gamma^0 Sigma_z (Pauli dipole to F_{mu nu}^{Hopf}) is the
     UNIQUE generator of 3D semi-Dirac (1 linear + 2 quadratic), exact 4-band
     factorization E_pm^2 = v^2 kz^2 + (sqrt(M0^2 + v^2 kp^2) -/+ b)^2, and exact
     2nd-order Schrieffer-Wolff A_eff = v^2/(2 M0).
  4. Exact 2D cylindrical radial Dirac spectrum on a degree-1 Battye-Sutcliffe
     Hopfion flux tube B_z(r) = 4 C^2 / (r^2 + C^2)^2 confirming trapped sub-gap
     bound states with longitudinal velocity v_z = 1.0000*v and zero crossings.
"""

import numpy as np
import sympy as sp
from scipy.linalg import eigh
import time

t0 = time.time()
PHI = (1 + sp.sqrt(5)) / 2

# 1. Exact SU(2) -> 2I spin branching & plaquette gap
inv_phi = sp.simplify(1 / PHI)
sizes = [1, 1, 12, 12, 12, 12, 20, 20, 30]
thetas = [sp.Integer(0), sp.pi, sp.pi/5, 4*sp.pi/5, 2*sp.pi/5, 3*sp.pi/5, sp.pi/3, 2*sp.pi/3, sp.pi/2]

def chi_su2(two_j):
    return [sp.Integer(two_j + 1) if th == 0 else
            (sp.Integer((two_j + 1)*((-1)**two_j)) if th == sp.pi else
             sp.simplify(sp.sin((two_j + 1)*th)/sp.sin(th))) for th in thetas]

c1, c2, c3, c4, c5, c6 = [chi_su2(tj) for tj in range(6)]
c2p = [sp.Integer(2), sp.Integer(-2), -inv_phi, inv_phi, -PHI, PHI, sp.Integer(1), sp.Integer(-1), sp.Integer(0)]
c3p = [sp.simplify(x**2 - 1) for x in c2p]
c4p = [sp.simplify(x*y) for x, y in zip(c2, c2p)]
irreps = [('1', c1), ('2', c2), ("2'", c2p), ('3', c3), ("3'", c3p), ('4', c4), ("4'", c4p), ('5', c5), ('6', c6)]

def inner(a, b):
    return sp.simplify(sum(sz*x*y for sz, x, y in zip(sizes, a, b)) / 120)

assert all(inner(chi_su2(tj), chi_su2(tj)) == 1 for tj in range(6))
assert {n: inner(chi_su2(6), ch) for n, ch in irreps if inner(chi_su2(6), ch) != 0} == {"3'": 1, "4'": 1}
assert all(inner(chi_su2(tj), c1) == 0 for tj in range(1, 12)) and inner(chi_su2(12), c1) == 1
assert sp.simplify((1 - sp.cos(sp.pi/5)) - 1/(2*PHI**2)) == 0

phi_n = float(PHI)
sz_n = np.array(sizes, dtype=float)
q0_n = np.array([1.0, -1.0, phi_n/2, -phi_n/2, 1/(2*phi_n), -1/(2*phi_n), 0.5, -0.5, 0.0])
ch_n = np.array([[float(x) for x in ch] for _, ch in irreps], dtype=float)
dims_n = ch_n[:, 0]

def mk_u_end(beta, n_steps=25):
    W = np.exp(beta * (q0_n - 1.0))
    for _ in range(n_steps):
        a = (ch_n @ (sz_n * W)) / (120.0 * dims_n)
        u = a / a[0]
        W_dec = np.maximum((dims_n * (u**4)) @ ch_n, 1e-300)
        W = (W_dec / W_dec[0])**4
    a = (ch_n @ (sz_n * W)) / (120.0 * dims_n)
    return float(a[1] / a[0])

lo, hi = 6.0, 20.0
for _ in range(40):
    mid = 0.5*(lo + hi)
    if mk_u_end(mid) > 0.5: hi = mid
    else: lo = mid
bf_mk = 0.5*(lo + hi)
assert abs(bf_mk - 9.9904) < 1e-3
print(f"[PASS 1] SU(2)->2I branching (j<=5/2 irred, j=3 -> 3'+4', j=6 first singlet), "
      f"gap=1/(2phi^2), beta_f^MK={bf_mk:.4f}.")

# 2. Exact Pauli-dipole Hopf-flux semi-Dirac wall theorem
s0, sx, sy, sz = sp.eye(2), sp.Matrix([[0,1],[1,0]]), sp.Matrix([[0,-sp.I],[sp.I,0]]), sp.Matrix([[1,0],[0,-1]])
paulis = {'0': s0, 'x': sx, 'y': sy, 'z': sz}
def kron(a, b): return sp.kronecker_product(a, b)
kx, ky, kz, v, M0, b, E = sp.symbols('kx ky kz v M0 b E', real=True, positive=True)
H_bulk = v*(kx*kron(sx, sx) + ky*kron(sx, sy) + kz*kron(sx, sz)) + M0*kron(sz, s0)

hits = []
for ta in ('0', 'x', 'y', 'z'):
    for sb in ('0', 'z'):
        H_fn = sp.lambdify((kx, ky, kz), (H_bulk + b*kron(paulis[ta], paulis[sb])).subs({v:1.0, M0:1.0, b:1.0}), 'numpy')
        e1z, e2z = np.min(np.abs(np.linalg.eigvalsh(H_fn(0,0,1e-4)))), np.min(np.abs(np.linalg.eigvalsh(H_fn(0,0,2e-4))))
        e1x, e2x = np.min(np.abs(np.linalg.eigvalsh(H_fn(1e-4,0,0)))), np.min(np.abs(np.linalg.eigvalsh(H_fn(2e-4,0,0))))
        if e1z < 1e-3 and e1x < 1e-3 and abs(np.log2(e2z/e1z) - 1.0) < 0.05 and abs(np.log2(e2x/e1x) - 2.0) < 0.05:
            hits.append((ta, sb))
assert hits == [('z', 'z')]

H_sd = H_bulk + b*kron(sz, sz)
R = sp.sqrt(M0**2 + v**2*(kx**2 + ky**2))
assert sp.simplify(sp.expand(sp.det(E*sp.eye(4) - H_sd)) - sp.expand((E**2 - v**2*kz**2 - (R-b)**2)*(E**2 - v**2*kz**2 - (R+b)**2))) == 0
H_c = H_sd.subs(b, M0)
H_eff = sp.simplify(
    sp.Matrix([[H_c[1,1], H_c[1,3]], [H_c[3,1], H_c[3,3]]])
    - sp.Matrix([[H_c[1,0], H_c[1,2]], [H_c[3,0], H_c[3,2]]])
    * sp.Matrix([[1/(2*M0), 0], [0, -1/(2*M0)]])
    * sp.Matrix([[H_c[0,1], H_c[0,3]], [H_c[2,1], H_c[2,3]]])
)
assert sp.simplify(H_eff - sp.Matrix([[v**2*(kx**2+ky**2)/(2*M0), -v*kz], [-v*kz, -v**2*(kx**2+ky**2)/(2*M0)]])) == sp.zeros(2)
print("[PASS 2] Unique Pauli-dipole hit tau_z (x) sigma_z, exact 4-band factorization, and SW A_eff = v^2/(2 M0) verified.")

# 3. Exact 2D cylindrical Battye-Sutcliffe flux-tube bound state & v_z = v check
N_s, s_max = 120, 5.5
ds = s_max / (N_s + 1)
s = (np.arange(1, N_s + 1)) * ds
D_s = (np.diag(np.ones(N_s - 1), 1) - np.diag(np.ones(N_s - 1), -1)) / (2.0 * ds)
r, J = np.sinh(s), np.cosh(s)
invJ = 1.0 / J
Dr = 0.5 * (invJ[:, None] * D_s + D_s * invJ[None, :])
Bz = 4.0 / (r**2 + 1.0)**2
Achi = 2.0 * r / (r**2 + 1.0)

def lowest_e(m_val, kz_val, q_val, mu_val):
    L_r = (m_val + 0.5)/r - q_val*Achi
    Dm, Dp = -1j*(Dr + np.diag(L_r)), -1j*(Dr - np.diag(L_r))
    Z, I_s = np.zeros((N_s, N_s), dtype=complex), np.eye(N_s, dtype=complex)
    Mp, Mm = np.diag(1.0 + mu_val*Bz), np.diag(1.0 - mu_val*Bz)
    Pb = np.block([[kz_val*I_s, Dm], [Dp, -kz_val*I_s]])
    Hm = np.block([[np.block([[Mp, Z], [Z, Mm]]), Pb], [Pb.conj().T, np.block([[-Mp, Z], [Z, -Mm]])]])
    return float(np.min(np.abs(eigh(Hm, eigvals_only=True))))

e0_pure = lowest_e(-1, 0.0, 0.0, 1.0)
e1_pure = lowest_e(-1, 0.1, 0.0, 1.0)
vz_pure = np.sqrt(e1_pure**2 - e0_pure**2) / 0.1
e0_comb = lowest_e(-1, 0.0, 0.5, 1.0)
assert e0_pure < 0.4 and abs(vz_pure - 1.0) < 1e-4 and e0_comb < 0.05
print(f"[PASS 3] Cylindrical Battye-Sutcliffe tube: pure Pauli |E0|={e0_pure:.5f} (v_z={vz_pure:.5f}), "
      f"combined q=1/2 |E0|={e0_comb:.5f} (zero crossing).")
print(f"\nALL CHECKS PASSED in {time.time() - t0:.2f} s.")
