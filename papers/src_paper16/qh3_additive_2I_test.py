#!/usr/bin/env python3.11
"""qh3_additive_2I_test.py -- 3D relaxation test of Q_H=3 unknot ring, Q_H=3 trefoil,
and Q_H=1 trefoil-deformed lepton in the physical unweighted-J4 additive density-feedback
+ 2I-invariant A_5 vacuum functional (Papers I, XIV, XVI; notes/two_tube_swap_solver.md (tt)).

Functional:
  E[n] = J_2a + mu* J_2iso^fb(beta*) + lam* J_4(unweighted) + eps* int (1 - I_6(n)) d^3x
where:
  mu*   = 3 - phi = 1.381966011...
  lam*  = phi^6   = 17.94427191...
  beta* = 0.6855   (continuum N=256 simultaneous V=phi, LSC root)
  eps*  = 1.42e-4  (unique lowest 2I-invariant A_5 harmonic I_6(n))
  I_6(n) = P_6(n_3) + (21/8) n_3 Re((n_1 + i n_2)^5) in [-5/9, +1].

Usage:
  python3.11 papers/src_paper16/qh3_additive_2I_test.py                  # full suite (FD gate + N=64 runs)
  python3.11 papers/src_paper16/qh3_additive_2I_test.py continue <npz> [steps]
"""
import math
import os
import sys
import time

import numpy as np
import torch

HERE = os.path.dirname(os.path.abspath(__file__))
PAPERS = os.path.dirname(HERE)
sys.path.insert(0, os.path.join(PAPERS, "src_paper13"))
sys.path.insert(0, os.path.join(PAPERS, "src_paper1"))
import two_tube_link3d as L3   # noqa: E402
import two_tube_relax as TR    # noqa: E402
import preimage_links as pl    # noqa: E402

PHI = (1.0 + 5.0 ** 0.5) / 2.0
MU = 3.0 - PHI
LAM = PHI ** 6
BETA = 0.6855
EPS = 1.42e-4


def pot_2I_grad(n, mass, eps):
    """Exact 2I-invariant A_5 potential eps * int (1 - I_6(n)) dV and its gradient wrt n."""
    if eps == 0.0:
        return 0.0, torch.zeros_like(n)
    x, y, z = n[0], n[1], n[2]
    z2 = z * z
    P6 = (231.0 * z2 * z2 * z2 - 315.0 * z2 * z2 + 105.0 * z2 - 5.0) / 16.0
    dP6 = (6.0 * 231.0 * z2 * z2 * z - 4.0 * 315.0 * z2 * z + 2.0 * 105.0 * z) / 16.0
    x2, y2 = x * x, y * y
    R5 = x * (x2 * x2 - 10.0 * x2 * y2 + 5.0 * y2 * y2)
    dR5_dx = 5.0 * x2 * x2 - 30.0 * x2 * y2 + 5.0 * y2 * y2
    dR5_dy = -20.0 * x2 * x * y + 20.0 * x * y2 * y
    c5 = 21.0 / 8.0
    I6 = P6 + c5 * z * R5
    Epot = float((eps * (1.0 - I6) * mass).sum(dtype=torch.float64))
    w = -eps * mass
    G = torch.empty_like(n)
    G[0] = w * (c5 * z * dR5_dx)
    G[1] = w * (c5 * z * dR5_dy)
    G[2] = w * (dP6 + c5 * R5)
    return Epot, G


def energy_grad_full(n, Ggrid, core, lam=LAM, beta=BETA, mu=MU, eps=EPS):
    """8-corner unweighted-J4 additive density-feedback energy + 2I potential + Derrick virial."""
    E0, p, Gr = L3.energy_grad_avg(n, Ggrid.H, core, lam, beta, mu, p4=0)
    Epot, Gpot = pot_2I_grad(n, Ggrid.mass, eps)
    E = E0 + Epot
    Gr = Gr + Gpot
    p["Epot"] = Epot
    p["E"] = E
    p["D"] = (p["J2a"] + mu * p["Jvir"] + 3.0 * Epot - lam * p["J4"]) / (lam * p["J4"])
    return E, p, Gr


def order_loop(S, E):
    """Order segments of a single closed component into a vertex cycle (M, 3)."""
    pts = np.concatenate([S, E], axis=0)
    key, inv = np.unique(np.round(pts, 9), axis=0, return_inverse=True)
    m = len(S)
    adj = {}
    for i in range(m):
        u, v = int(inv[i]), int(inv[m + i])
        adj.setdefault(u, []).append(v)
    start = int(inv[0])
    cyc = [start]
    cur = adj[start][0]
    for _ in range(m + 2):
        if cur == start:
            break
        cyc.append(cur)
        nxts = adj.get(cur, [])
        if not nxts:
            break
        cur = nxts[0]
    return key[cyc]


def knot_determinant(V, proj_axis=None):
    """Exact Alexander determinant |Delta_K(-1)| of a closed 3D polyline V (M, 3).
    Unknot -> 1, Trefoil 3_1 -> 3, Figure-eight 4_1 -> 5."""
    if len(V) < 4:
        return 1, 0
    v = np.array([0.314159, 0.271828, 0.9095], dtype=float) if proj_axis is None else np.asarray(proj_axis, float)
    v /= np.linalg.norm(v)
    a = np.array([1.0, 0.0, 0.0]) if abs(v[0]) < 0.9 else np.array([0.0, 1.0, 0.0])
    e1 = a - (a @ v) * v
    e1 /= np.linalg.norm(e1)
    e2 = np.cross(v, e1)
    P2 = np.stack([V @ e1, V @ e2], axis=1)
    Z = V @ v
    M = len(V)
    crossings = []
    for i in range(M):
        i2 = (i + 1) % M
        p0, p1 = P2[i], P2[i2]
        dp = p1 - p0
        for j in range(i + 2, M):
            j2 = (j + 1) % M
            if j2 == i:
                continue
            q0, q1 = P2[j], P2[j2]
            dq = q1 - q0
            denom = dp[0] * dq[1] - dp[1] * dq[0]
            if abs(denom) < 1e-12:
                continue
            r = q0 - p0
            s = (r[0] * dq[1] - r[1] * dq[0]) / denom
            u = (r[0] * dp[1] - r[1] * dp[0]) / denom
            if 0.0 < s < 1.0 and 0.0 < u < 1.0:
                zi = Z[i] + s * (Z[i2] - Z[i])
                zj = Z[j] + u * (Z[j2] - Z[j])
                crossings.append((i, s, j, u) if zi > zj else (j, u, i, s))
    nc = len(crossings)
    if nc == 0:
        return 1, 0
    under_pos = sorted([(c[2] + c[3], idx) for idx, c in enumerate(crossings)])
    under_cuts = [p for p, _ in under_pos]
    cut_to_cross = [idx for _, idx in under_pos]

    def arc_of(pos):
        for k in range(nc):
            if pos < under_cuts[k]:
                return k
        return 0

    Mat = np.zeros((nc, nc), dtype=np.float64)
    for k, cidx in enumerate(cut_to_cross):
        so, to, su, tu = crossings[cidx]
        Mat[k, arc_of(so + to)] += 2.0
        Mat[k, k] -= 1.0
        Mat[k, (k + 1) % nc] -= 1.0
    if nc == 1:
        return 1, 1
    return int(round(abs(np.linalg.det(Mat[:-1, :-1])))), nc


def diagnose_topology(n_np, Ggrid):
    S0, E0, _ = pl.crossings(n_np, Ggrid.x, (0, 0, -1))
    nc, _, nbr, nodd = pl.components(S0, E0, Ggrid.xc)
    S1, E1, _ = pl.crossings(n_np, Ggrid.x, (1, 0, 0))
    lk = float(pl.gauss_link(S0, E0, S1, E1)) if len(S0) > 0 and len(S1) > 0 else 0.0
    det, ncr, Llen, r_mean, z_rms = -1, -1, 0.0, 0.0, 0.0
    if nc == 1 and nbr == 0 and nodd == 0 and len(S0) >= 6:
        V = order_loop(S0, E0)
        Llen = float(np.linalg.norm(np.roll(V, -1, axis=0) - V, axis=1).sum())
        r_mean = float(np.hypot(V[:, 0], V[:, 1]).mean())
        z_rms = float(np.sqrt((V[:, 2] ** 2).mean()))
        det, ncr = knot_determinant(V)
    jd = L3.jump_diag(n_np, Ggrid, beta=BETA)
    return dict(nc=nc, segs=len(S0), nbr=nbr, nodd=nodd, lk=round(lk, 4),
                det=det, ncr=ncr, Llen=round(Llen, 2), r_mean=round(r_mean, 2),
                z_rms=round(z_rms, 3), jump_max=round(jd["jump_max"], 3),
                pole_links=jd["pole_links"])


def make_initial(kind, Ggrid, scale=5.5, r_taper=0.0):
    X, Y, Z = np.meshgrid(Ggrid.x, Ggrid.x, Ggrid.x, indexing="ij")
    x_, y_, z_ = X / scale, Y / scale, Z / scale
    r2 = x_ ** 2 + y_ ** 2 + z_ ** 2
    Z1 = 2.0 * (x_ + 1j * y_) / (r2 + 1.0)
    Z2 = (r2 - 1.0 + 2j * z_) / (r2 + 1.0)
    if kind == "Q3_trefoil":
        W = Z1 / (Z1 ** 2 + Z2 ** 3 + 1e-30)
    elif kind == "Q3_ring":
        W = (Z1 ** 3) / (Z2 + 0.15 * Z1 + 0.08 * np.conj(Z1) + 1e-30)
    elif kind == "Q1_trefoil":
        W = (Z1 * np.conj(Z2)) / (Z1 ** 2 + Z2 ** 3 + 1e-30)
    elif kind == "Q1_lepton":
        W = Z1 / (Z2 + 1e-30)
    else:
        raise ValueError(kind)
    if r_taper > 0.0:
        R = np.sqrt(X * X + Y * Y + Z * Z)
        W = W * np.exp(-((R / r_taper) ** 4))
    abs2 = np.abs(W) ** 2
    denom = 1.0 + abs2
    inf_m = ~np.isfinite(abs2)
    n1 = np.where(inf_m, 0.0, 2.0 * np.real(W) / denom)
    n2 = np.where(inf_m, 0.0, 2.0 * np.imag(W) / denom)
    n3 = np.where(inf_m, -1.0, (1.0 - abs2) / denom)
    n = np.stack([n1, n2, n3], axis=0)
    n[:, 0, :, :] = n[:, -1, :, :] = np.array([0, 0, 1])[:, None, None]
    n[:, :, 0, :] = n[:, :, -1, :] = np.array([0, 0, 1])[:, None, None]
    n[:, :, :, 0] = n[:, :, :, -1] = np.array([0, 0, 1])[:, None, None]
    return n


def run_relax(kind, N=64, h0=0.25, steps=400, scale=5.5, eps=EPS, beta=BETA,
              dtfac=0.10, max_dth=0.05, r_taper=0.0, diag_every=50,
              core=None, init_npz=None, out_npz=None):
    G = L3.SGrid(N, h0, torch.float32)
    G64 = G.to(torch.float64)
    if init_npz is not None:
        d = np.load(init_npz)
        n0 = d["n"].astype(np.float64)
        step0 = int(d["step"]) if "step" in d.files else 0
    else:
        n0 = make_initial(kind, G64, scale=scale, r_taper=r_taper)
        step0 = 0
    n = torch.from_numpy(n0).float()
    fm = TR.frozen_mask(N)
    fmf = fm[None].expand(3, N, N, N)
    fz = n.clone()
    m = G.mass
    dt = dtfac * h0
    dt_max = dt
    E, p, Gr = energy_grad_full(n, G, core, LAM, beta, MU, eps)
    a = -TR.project(Gr, n).masked_fill(fmf, 0) / m
    v = torch.zeros_like(n)
    Eprev = E
    t0 = time.time()
    topo0 = diagnose_topology(n.double().numpy(), G64)
    print(f"\n=== {kind} (N={N}, h0={h0}, sc={scale}, beta={beta}, eps={eps}, step0={step0}) ===", flush=True)
    print(f"  step {step0:4d}: E={E:9.2f}  V={p['V']:.4f}  D={p['D']:+.4f}  Epot={p['Epot']:.2f}  topo={topo0}", flush=True)
    nrej = 0
    topo = topo0
    for s in range(1, steps + 1):
        v = v + 0.5 * dt * a
        if float((v * a).sum()) < 0.0:
            v.zero_()
        dn = dt * v
        dmax = float(dn.norm(dim=0).max())
        if dmax > max_dth:
            dn = dn * (max_dth / dmax)
            v = dn / dt
        n_new = TR.renorm(n + dn)
        n_new = torch.where(fmf, fz, n_new)
        E_new, p_new, Gr_new = energy_grad_full(n_new, G, core, LAM, beta, MU, eps)
        if E_new > Eprev * (1.0 + 1e-5) or not math.isfinite(E_new):
            nrej += 1
            v.zero_()
            dt *= 0.5
            if dt < 1e-6:
                print(f"  step {step0 + s:4d}: dt underflow, stopping", flush=True)
                break
            continue
        a_new = -TR.project(Gr_new, n_new).masked_fill(fmf, 0) / m
        v = v + 0.5 * dt * a_new
        if float((v * a_new).sum()) < 0.0:
            v.zero_()
        n, E, p, Gr, a, Eprev = n_new, E_new, p_new, Gr_new, a_new, E_new
        dt = min(dt_max, dt * 1.05)
        if s % diag_every == 0 or s == steps:
            E64, p64, _ = energy_grad_full(n.double(), G64, None, LAM, beta, MU, eps)
            topo = diagnose_topology(n.double().numpy(), G64)
            print(f"  step {step0 + s:4d} ({time.time()-t0:5.1f}s, rej={nrej:2d}): E={E64:9.2f}  V={p64['V']:.4f}  D={p64['D']:+.4f}  Epot={p64['Epot']:.2f}  topo={topo}", flush=True)
            if out_npz is not None:
                np.savez(out_npz, n=n.double().numpy(), x=G64.x, E=E64, step=step0 + s)
    if out_npz is not None:
        np.savez(out_npz, n=n.double().numpy(), x=G64.x, E=E, step=step0 + steps)
    return E, p, topo


def fd_gate():
    G_t = L3.SGrid(24, 0.5, torch.float64)
    torch.manual_seed(7)
    nt = TR.renorm(torch.from_numpy(make_initial("Q3_trefoil", G_t, scale=2.0)) + 0.05 * torch.randn(3, 24, 24, 24))
    _, _, gt = energy_grad_full(nt, G_t, None, LAM, BETA, MU, EPS)
    vt = TR.project(torch.randn_like(nt), nt)
    e = 1e-6
    fd = (energy_grad_full(TR.renorm(nt + e * vt), G_t, None, LAM, BETA, MU, EPS)[0]
          - energy_grad_full(TR.renorm(nt - e * vt), G_t, None, LAM, BETA, MU, EPS)[0]) / (2 * e)
    an = float((gt * vt).sum())
    rel = abs(fd - an) / abs(fd)
    print(f"FD gradient gate (p4=0 + 2I potential): rel_err = {rel:.2e}", flush=True)
    assert rel < 1e-6


if __name__ == "__main__":
    torch.set_num_threads(4)
    if len(sys.argv) >= 2 and sys.argv[1] == "n128":
        os.makedirs("/tmp/qh3_n128", exist_ok=True)
        nsteps = int(sys.argv[2]) if len(sys.argv) >= 3 else 350
        core_c = torch.compile(L3.energy_grad_core_p4_0, dynamic=False)
        run_relax("Q3_trefoil", N=128, h0=0.125, steps=nsteps, scale=5.5,
                  max_dth=0.03, r_taper=35.0, diag_every=50, core=core_c,
                  out_npz="/tmp/qh3_n128/q3_trefoil_n128.npz")
        run_relax("Q3_ring", N=128, h0=0.125, steps=nsteps, scale=5.5,
                  max_dth=0.03, r_taper=0.0, diag_every=50, core=core_c,
                  out_npz="/tmp/qh3_n128/q3_ring_n128.npz")
    elif len(sys.argv) >= 3 and sys.argv[1] == "continue":
        npz_in = sys.argv[2]
        nsteps = int(sys.argv[3]) if len(sys.argv) >= 4 else 400
        N_c = int(sys.argv[4]) if len(sys.argv) >= 5 else 64
        h0_c = 0.25 * (64.0 / N_c)
        core_c = torch.compile(L3.energy_grad_core_p4_0, dynamic=False)
        run_relax("cont", N=N_c, h0=h0_c, steps=nsteps, max_dth=0.03, core=core_c,
                  init_npz=npz_in, out_npz=npz_in)
    else:
        fd_gate()
        core_c = torch.compile(L3.energy_grad_core_p4_0, dynamic=False)
        run_relax("Q3_ring",    N=64, h0=0.25, steps=700, scale=5.5, core=core_c)
        run_relax("Q3_trefoil", N=64, h0=0.25, steps=400, scale=5.5, core=core_c)
        run_relax("Q1_trefoil", N=64, h0=0.25, steps=300, scale=5.5, core=core_c)
