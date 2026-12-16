"""
Semi-Dirac Landau-level engine with self-validation.

Hamiltonian (3D, easy axis z, hbar = e = 1):
    H = A (kx^2 + ky^2) sigma_x + v kz sigma_y ,   E^2 = A^2 (kx^2+ky^2)^2 + v^2 kz^2
Magnetic field by Peierls substitution k -> k - A_vec(r).

ORIENTATION 1 (B || z, easy axis). Landau gauge A_vec=(0,Bx,0); grid in x, ky=0, kz=0:
    H1 = A [ (-i d/dx)^2 + (B x)^2 ] sigma_x     (expected E_n = +-A(2n+1)B)
ORIENTATION 2 (B || x, perpendicular to easy axis). Landau gauge A_vec=(0,0,By); grid in y, kx=0, kz=0:
    H2 = A (-i d/dy)^2 sigma_x + v (-B y) sigma_y
    (expected, Dietl-Pichon-Montambaux, PRL 100, 236405 (2008): E_n ~ [(n+1/2)B]^{2/3})
Controls: (e) Dirac  H = v(-i d/dy) sigma_x + v(-By) sigma_y (E_n ~ sqrt(nB));
          (f) Schroedinger  H = A[(-i d/dy)^2 + (By)^2] sigma_x (same as orientation 1).

Discretization: uniform grid, Dirichlet walls, central differences; full 2N x 2N sparse
Hermitian matrix, lowest positive eigenvalues by shift-invert eigsh. All "expected" values
are checked against the numerics via log-log least-squares exponent fits; convergence by
halving h at fixed box.  Run: python3.11 semidirac_landau.py
"""
import json, os, time
import numpy as np
import scipy.sparse as sp
import scipy.sparse.linalg as sla

NLEV = 12
SX = sp.csr_matrix(np.array([[0, 1], [1, 0]], dtype=complex))
SY = sp.csr_matrix(np.array([[0, -1j], [1j, 0]], dtype=complex))


def ops(N, h):
    e = np.ones(N)
    D2 = sp.diags([e[:-1], -2 * e, e[:-1]], [-1, 0, 1]) / h**2          # d^2/dy^2
    D1 = sp.diags([-e[:-1], e[:-1]], [-1, 1]) / (2 * h)                  # d/dy (central)
    return D1.tocsr(), D2.tocsr()


def build(kind, N, W, A, v, B):
    h = 2 * W / (N + 1)
    y = -W + h * np.arange(1, N + 1)
    D1, D2 = ops(N, h)
    I = sp.identity(N, format="csr")
    if kind == "o1" or kind == "schro":
        a = A * (-D2 + sp.diags(B**2 * y**2)); b = None
        H = sp.kron(a, SX)
    elif kind == "o2":
        H = sp.kron(A * (-D2), SX) + sp.kron(sp.diags(-v * B * y), SY)
    elif kind == "dirac":
        H = sp.kron(v * (-1j * D1), SX) + sp.kron(sp.diags(-v * B * y), SY)
    else:
        raise ValueError(kind)
    return H.tocsc(), h


def box(kind, B, A, v):
    nm = NLEV + 3
    if kind in ("o1", "schro"):
        W = 4 * np.sqrt((2 * nm + 1) / B)      # turning point sqrt((2n+1)/B), x4
    elif kind == "o2":
        E = 2.5 * (v**2 * A)**(1/3) * (nm * B)**(2/3)
        W = 3 * E / (v * B)
    else:
        E = v * np.sqrt(2 * nm * B)
        W = 3 * E / (v * B)
    return W


def levels(kind, B, A=1.0, v=1.0, N=1000, boxfac=1.0, nlev=NLEV):
    W = boxfac * box(kind, B, A, v)
    H, h = build(kind, N, W, A, v, B)
    k = 2 * nlev + 6
    if kind == "dirac":
        k = 4 * nlev + 8   # central-difference first derivative has a fermion doubler: every level is exactly doubly degenerate
    w = np.sort(np.real(sla.eigsh(H, k=k, sigma=1e-7, which="LM", return_eigenvectors=False)))
    if kind == "dirac":    # remove exact doubler copies
        keep = [w[0]]
        for x in w[1:]:
            if abs(x - keep[-1]) > 1e-8 * max(1.0, abs(x)):
                keep.append(x)
        w = np.array(keep)
    zero = None
    pos = w[w > 1e-4] if kind == "dirac" else w[w > 0]
    if kind == "dirac":
        zero = float(w[np.abs(w) < 1e-4][0]) if np.any(np.abs(w) < 1e-4) else None
    return pos[:nlev], h, zero


def fit(x, y):
    p = np.polyfit(np.log(x), np.log(y), 1)
    return float(p[0])


def main():
    t0 = time.time()
    A = v = 1.0
    N = 1200
    out = {"params": {"A": A, "v": v, "N": N, "NLEV": NLEV, "units": "hbar=e=1"}}
    checks = []

    def add(name, fitted, expected, tol, extra=None):
        dev = abs(fitted - expected) / expected
        ok = bool(dev < tol)
        d = dict(name=name, fitted=fitted, expected=expected, rel_dev=float(dev), tol=tol, passed=ok)
        if extra: d.update(extra)
        checks.append(d)

    Bs = np.geomspace(0.1, 1.0, 7)
    Bref = 0.5
    n = np.arange(NLEV)

    # (a)
    E, h, _ = levels("o1", Bref, A, v, N)
    cdev = float(np.max(np.abs(E / ((2 * n + 1) * A * Bref) - 1)))
    add("(a) o1 E_n vs (2n+1)", fit(2 * n + 1, E), 1.0, 0.02, {"max_dev_E_over_(2n+1)AB": cdev})
    checks[-1]["passed"] = bool(checks[-1]["passed"] and cdev < 0.02)
    # (b)
    E0 = [levels("o1", B, A, v, N)[0][0] for B in Bs]
    add("(b) o1 E_0 vs B", fit(Bs, E0), 1.0, 0.02)
    # (c)
    E, _, _ = levels("o2", Bref, A, v, N)
    add("(c) o2 E_n vs (n+1/2), n=0..8", fit(n[:9] + 0.5, E[:9]), 2 / 3, 0.03)
    # supplementary diagnostics for (c): NOT part of the required verdict
    from scipy.optimize import least_squares
    En, _, _ = levels("o2", Bref, A, v, N)
    loc = (np.diff(np.log(En)) / np.diff(np.log(n + 0.5))).tolist()
    r = least_squares(lambda p: np.log(p[0]) + (2/3)*np.log(n + p[1]) - np.log(En), [1.0, 0.5])
    out["o2_supplementary"] = dict(
        local_exponent=loc,
        fit_n4_to_11=fit(n[4:] + 0.5, En[4:]),
        free_offset_gamma_with_exponent_2over3=float(r.x[1]),
        free_offset_rms_log_residual=float(np.sqrt(np.mean(r.fun**2))))
    # (d)
    E0_2 = [levels("o2", B, A, v, N)[0][0] for B in Bs]
    add("(d) o2 E_0 vs B", fit(Bs, E0_2), 2 / 3, 0.03)
    # (e)
    E, _, z = levels("dirac", Bref, A, v, N)
    add("(e) Dirac E_n vs n, n=1..8", fit(np.arange(1, 9), E[:8]), 0.5, 0.03, {"zero_mode": z})
    Ed = [levels("dirac", B, A, v, N)[0][0] for B in Bs]
    add("(e) Dirac E_1 vs B", fit(Bs, Ed), 0.5, 0.03)
    # (f)
    E, _, _ = levels("schro", Bref, A, v, N)
    add("(f) Schroedinger E_n vs (2n+1)", fit(2 * n + 1, E), 1.0, 0.02)
    Es = [levels("schro", B, A, v, N)[0][0] for B in Bs]
    add("(f) Schroedinger E_0 vs B", fit(Bs, Es), 1.0, 0.02)

    # convergence: halve h at fixed box (N -> 2N+1 keeps h/2) and enlarge box x1.5 (same h approx via N*1.5)
    conv = []
    for kind in ("o1", "o2", "dirac", "schro"):
        for B in (0.1, 1.0):
            e1, _, _ = levels(kind, B, A, v, N)
            e2, _, _ = levels(kind, B, A, v, 2 * N + 1)
            e3, _, _ = levels(kind, B, A, v, int(1.5 * N), boxfac=1.5)
            dh = float(np.max(np.abs(e2[:8] / e1[:8] - 1)))
            db = float(np.max(np.abs(e3[:8] / e1[:8] - 1)))
            conv.append(dict(kind=kind, B=B, max_rel_delta_halve_h=dh, max_rel_delta_box1p5=db,
                             passed=bool(dh < 0.01 and db < 0.01)))
    out["convergence"] = conv

    # reference levels / anisotropy
    ref = {}
    for B in (0.1, 1.0):
        e1, _, _ = levels("o1", B, A, v, N)
        e2, _, _ = levels("o2", B, A, v, N)
        ref[str(B)] = dict(o1_lowest6=e1[:6].tolist(), o1_spacings=np.diff(e1[:6]).tolist(),
                           o2_lowest6=e2[:6].tolist(), o2_spacings=np.diff(e2[:6]).tolist(),
                           E0_ratio_o2_over_o1=float(e2[0] / e1[0]))
    out["reference"] = ref
    out["anisotropy"] = dict(B_exponent_o1=checks[1]["fitted"], B_exponent_o2=checks[3]["fitted"],
                             E0_ratio_by_B={k: r["E0_ratio_o2_over_o1"] for k, r in ref.items()})
    out["checks"] = checks
    allc = all(c["passed"] for c in checks) and all(c["passed"] for c in conv)
    out["runtime_s"] = time.time() - t0
    out["verdict"] = ("ALL CHECKS PASSED: " if allc else "FAILURES PRESENT: ") + "; ".join(
        f"{c['name']}={'PASS' if c['passed'] else 'FAIL'}" for c in checks) + \
        "; convergence " + ("PASS" if all(c["passed"] for c in conv) else "FAIL")

    print(f"{'check':36s} {'fitted':>9s} {'expect':>8s} {'dev%':>7s} {'tol%':>5s}  result")
    for c in checks:
        print(f"{c['name']:36s} {c['fitted']:9.4f} {c['expected']:8.4f} {100*c['rel_dev']:7.3f} {100*c['tol']:5.1f}  {'PASS' if c['passed'] else 'FAIL'}")
    print("(a) max |E_n/((2n+1)AB)-1| =", checks[0]["max_dev_E_over_(2n+1)AB"])
    print("Convergence (halve h; box x1.5), max rel delta over lowest 8 levels:")
    for c in conv:
        print(f"  {c['kind']:6s} B={c['B']:<4} dh={c['max_rel_delta_halve_h']:.2e} dbox={c['max_rel_delta_box1p5']:.2e} {'PASS' if c['passed'] else 'FAIL'}")
    for B, r in ref.items():
        print(f"B={B}: o1 {np.round(r['o1_lowest6'],5)}  o2 {np.round(r['o2_lowest6'],5)}  E0 ratio o2/o1 = {r['E0_ratio_o2_over_o1']:.5f}")
        print(f"      spacings o1 {np.round(r['o1_spacings'],5)}  o2 {np.round(r['o2_spacings'],5)}")
    print("o2 supplementary (not in verdict):", {k: (np.round(v_, 4).tolist() if isinstance(v_, list) else round(v_, 5)) for k, v_ in out["o2_supplementary"].items()})
    print("B-exponents: o1 %.4f  o2 %.4f" % (out["anisotropy"]["B_exponent_o1"], out["anisotropy"]["B_exponent_o2"]))
    print("runtime %.1f s\nVERDICT:" % out["runtime_s"], out["verdict"])
    path = os.path.join(os.path.dirname(os.path.abspath(__file__)), "data", "semidirac_landau.json")
    os.makedirs(os.path.dirname(path), exist_ok=True)
    with open(path, "w") as f:
        json.dump(out, f, indent=2)


if __name__ == "__main__":
    main()
