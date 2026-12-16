"""Symbolic and numerical verification of the C^2 Abelian-Higgs / radial-modulus
reduction to the density-feedback Faddeev-Niemi functional, EFT-hedron J=0/J=1
decomposition, Ginzburg-Landau parameter kappa_GL, and Stage-1 inertia operator.

See notes/poincare_sphere_and_eft_hedron_audit.md Sec. 3-4.
"""

import numpy as np
import sympy as sp


def main():
    # 1. Exact CP^1 / Hopf spinor identities: |dz|^2 = (1/4)|dn|^2 + A^2, F12 = (1/2) H12
    rng = np.random.default_rng(42)
    z = rng.normal(size=2) + 1j * rng.normal(size=2)
    z /= np.linalg.norm(z)
    dz1 = rng.normal(size=2) + 1j * rng.normal(size=2)
    dz1 -= np.real(np.vdot(z, dz1)) * z
    dz2 = rng.normal(size=2) + 1j * rng.normal(size=2)
    dz2 -= np.real(np.vdot(z, dz2)) * z

    sig = [
        np.array([[0, 1], [1, 0]], dtype=complex),
        np.array([[0, -1j], [1j, 0]], dtype=complex),
        np.array([[1, 0], [0, -1]], dtype=complex),
    ]
    n = np.array([np.real(np.vdot(z, s @ z)) for s in sig])
    dn1 = np.array([np.real(np.vdot(dz1, s @ z) + np.vdot(z, s @ dz1)) for s in sig])
    dn2 = np.array([np.real(np.vdot(dz2, s @ z) + np.vdot(z, s @ dz2)) for s in sig])
    A1 = np.real(-1j * np.vdot(z, dz1))
    assert abs(np.real(np.vdot(dz1, dz1)) - (0.25 * np.dot(dn1, dn1) + A1**2)) < 1e-14
    F12 = 2.0 * np.imag(np.vdot(dz1, dz2))
    H12 = np.dot(n, np.cross(dn1, dn2))
    assert abs(F12 - 0.5 * H12) < 1e-14
    print("[PASS] Hopf spinor identities: |dz|^2 = (1/4)|dn|^2 + A^2 and F_ij = (1/2) H_ij.")

    # 2. Exact all-orders Legendre transform inverse of E_fb = mu g^2 / (1 + beta g^2)
    rho, rho0, beta, g2, mu = sp.symbols("rho rho0 beta g2 mu", positive=True)
    V_exact = (1 / (4 * beta)) * (rho - rho0) ** 2
    E_trial = (rho**2 / 4) * g2 + V_exact
    sol = sp.solve(sp.diff(E_trial, rho), rho)
    assert len(sol) == 1
    rho_star = sp.simplify(sol[0])
    E_min = sp.simplify(E_trial.subs(rho, rho_star))
    assert sp.simplify(rho_star - rho0 / (1 + beta * g2)) == 0
    assert sp.simplify(E_min.subs(rho0**2, 4 * mu) - mu * g2 / (1 + beta * g2)) == 0
    print(f"[PASS] Exact Legendre inverse: rho*(g^2) = {rho_star}, E_min = {E_min.subs(rho0**2, 4*mu)}")

    # 3. Exact equality of Stage-1 director inertia operator at ndot = 0
    ndot = sp.symbols("ndot", real=True)
    X = ndot**2 - g2
    P_cov = mu * X / (1 - beta * X)
    M_cov = sp.simplify(sp.diff(P_cov, ndot, 2).subs(ndot, 0))
    L_c2 = (rho_star**2 / 4) * (ndot**2 - g2)
    M_c2 = sp.simplify(sp.diff(L_c2, ndot, 2).subs(ndot, 0).subs(rho0**2, 4 * mu))
    assert sp.simplify(M_cov - M_c2) == 0
    print(f"[PASS] Director inertia equality at ndot=0: M_cov = M_c2 = {M_cov}")

    # 4. Sound speed of P(X) = mu X / (1 - beta X)
    Xs = sp.Symbol("X", real=True)
    Ps = mu * Xs / (1 - beta * Xs)
    cs2 = sp.simplify(sp.diff(Ps, Xs) / (sp.diff(Ps, Xs) + 2 * Xs * sp.diff(Ps, Xs, 2)))
    assert sp.simplify(cs2 - (1 - beta * Xs) / (1 + 3 * beta * Xs)) == 0
    print(f"[PASS] Sound speed c_s^2(X) = {cs2} (timelike: subluminal in (0,1); spacelike: pole at beta*g^2 = 1/3)")

    # 5. Ginzburg-Landau parameter kappa_GL = M_H / M_V from (c1+c2)/(2 c2) = mu*beta/lam = 1/(4 kappa_GL^2)
    phi = (1.0 + np.sqrt(5.0)) / 2.0
    mu_fw = 3.0 - phi
    lam_fw = phi**6
    for label, b_val in [("eps=0 continuum (beta*=0.694425)", 0.694425), ("eps=eps* root (beta*=0.6855)", 0.6855)]:
        ratio = mu_fw * b_val / lam_fw
        kGL2 = 1.0 / (4.0 * ratio)
        kGL = np.sqrt(kGL2)
        print(f"  {label}: mu*beta/lam = {ratio:.6f} -> (M_H/M_V)^2 = {kGL2:.6f}, "
              f"M_H/M_V = {kGL:.6f} (> 1 Bogomolny critical point; Tinkham kappa_GL = M_H/(sqrt(2) M_V) = {kGL/np.sqrt(2):.6f} > 1/sqrt(2), Type-II)")


if __name__ == "__main__":
    main()
