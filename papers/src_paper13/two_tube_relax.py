#!/usr/bin/env python3.11
"""
two_tube_relax.py -- 3D arrested-Newton relaxation of the two-tube Hopf-link fields
(plan: notes/two_tube_relaxation_plan.md).  PHASE 1: engine + code-level gates.

Functionals (|n|=1, sigma-model field n(x) on a cell-centred cubic box, outer cell layer frozen at e3):
  FN : E = int g2 dV + kappa * J4                      (plain Faddeev-Niemi sum form)
  DF : E = K_fb + lam*J4,  K_fb = int [ s4*g2 + mu* g2/(1+beta g2) ] dV,
       mu* = 3-phi, lam = phi^6, beta = 0.452          (framework density-feedback sum form)
  g2 = sum_i |d_i n|^2,  s4 = (1-n_z^2)^2,  J4 = int sum_{i<j} [n.(d_i n x d_j n)]^2
  V = J2iso_fb/J2a  (-> phi),  sopt = sqrt(lam*J4/K_fb)  (-> 1)   [Paper I self-consistency]
Discretizations:
  L : forward/link differences (n_{i+1}-n_i)/h (Hietarinta-Salo), energy density at cell (i,j,k), cells 0..N-2
  C : central stencil (n_{i+1}-n_{i-1})/2h, interior cells 1..N-2
Flows: arrested Newton (velocity Verlet, v=0 whenever E rises) and plain steepest descent.
Initial fields (reused from two_tube_moments): E (+1,-1) link, F (+1,+1) link, A21 single tube w=+2.
Topological guard: gauge-invariant helicity Q (two_tube_moments.helicity) every q_every steps;
|Q-Q0|>0.15 flags the run INVALID (numerical escape).  The guard does NOT constrain tube count.
"""
import os, sys, json, time, argparse, fcntl
import numpy as np
import torch
from scipy import ndimage

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import two_tube_moments as tm   # validated construction + helicity (reused, not reimplemented)

OUTJSON = os.path.join(HERE, "data", "two_tube_relax_phase1.json")
CACHE = "/private/tmp/claude-501/-Users-frederick-Dropbox-Computing-Course-Work-Physics-PDF-Hopfion-Series-src-hopfion-framework/a64ae4ff-7b69-4b66-b6ef-b1eeeec15fc6/scratchpad"

PHI = (1 + 5**0.5)/2
LAM = PHI**6
MU = 3 - PHI
BETA = 0.452


# ------------------------------------------------------------------ energy
def energy(n, h, mode, disc, beta=BETA, kappa=1.0):
    """n: (3,N,N,N) torch.  Returns total E and dict of parts (tensors)."""
    if disc == 'L':
        c = n[:, :-1, :-1, :-1]
        d = [(n[:, 1:, :-1, :-1] - c)/h, (n[:, :-1, 1:, :-1] - c)/h, (n[:, :-1, :-1, 1:] - c)/h]
    else:
        c = n[:, 1:-1, 1:-1, 1:-1]
        d = [(n[:, 2:, 1:-1, 1:-1] - n[:, :-2, 1:-1, 1:-1])/(2*h),
             (n[:, 1:-1, 2:, 1:-1] - n[:, 1:-1, :-2, 1:-1])/(2*h),
             (n[:, 1:-1, 1:-1, 2:] - n[:, 1:-1, 1:-1, :-2])/(2*h)]
    g2 = (d[0]**2).sum(0) + (d[1]**2).sum(0) + (d[2]**2).sum(0)
    s4 = (1 - c[2]**2)**2
    J4d = 0
    for i, j in ((0, 1), (0, 2), (1, 2)):
        cr = torch.cross(d[i], d[j], dim=0)
        J4d = J4d + ((c*cr).sum(0))**2
    dV = h**3
    J4 = J4d.sum()*dV
    if mode == 'FN':
        G2 = g2.sum()*dV
        E = G2 + kappa*J4
        parts = dict(G2=G2, J4=J4)
    else:
        J2a = (s4*g2).sum()*dV
        J2iso = (g2/(1 + beta*g2)).sum()*dV
        K = J2a + MU*J2iso
        E = K + LAM*J4
        parts = dict(K_fb=K, J2a=J2a, J2iso=J2iso, J4=J4)
    return E, parts, g2


def energy_grad(n, h, mode, disc, beta=BETA, kappa=1.0):
    x = n.detach().clone().requires_grad_(True)
    E, parts, g2 = energy(x, h, mode, disc, beta, kappa)
    g, = torch.autograd.grad(E, x)
    return E.detach(), {k: float(v.detach()) for k, v in parts.items()}, g, g2.detach()


def cross3(a, b):
    return torch.stack([a[1]*b[2]-a[2]*b[1], a[2]*b[0]-a[0]*b[2], a[0]*b[1]-a[1]*b[0]])


def energy_grad_an(n, h, mode, disc, beta=BETA, kappa=1.0):
    """Hand-written analytic gradient (same E as energy()); ~2-3x faster than autograd."""
    N = n.shape[1]
    if disc == 'L':
        c = n[:, :-1, :-1, :-1]
        d = [(n[:, 1:, :-1, :-1] - c)/h, (n[:, :-1, 1:, :-1] - c)/h, (n[:, :-1, :-1, 1:] - c)/h]
    else:
        c = n[:, 1:-1, 1:-1, 1:-1]
        d = [(n[:, 2:, 1:-1, 1:-1] - n[:, :-2, 1:-1, 1:-1])/(2*h),
             (n[:, 1:-1, 2:, 1:-1] - n[:, 1:-1, :-2, 1:-1])/(2*h),
             (n[:, 1:-1, 1:-1, 2:] - n[:, 1:-1, 1:-1, :-2])/(2*h)]
    g2 = (d[0]*d[0]).sum(0) + (d[1]*d[1]).sum(0) + (d[2]*d[2]).sum(0)
    dV = h**3
    pairs = ((0, 1), (0, 2), (1, 2))
    cr = {p: cross3(d[p[0]], d[p[1]]) for p in pairs}
    t = {p: (c*cr[p]).sum(0) for p in pairs}
    J4 = sum((t[p]**2).sum() for p in pairs)*dV
    if mode == 'FN':
        w = torch.ones_like(g2)
        q4 = kappa
        E = g2.sum()*dV + kappa*J4
        parts = dict(G2=float(g2.sum()*dV), J4=float(J4))
        dc = torch.zeros_like(c)
    else:
        s4 = (1 - c[2]**2)**2
        den = 1 + beta*g2
        J2a = (s4*g2).sum()*dV
        J2iso = (g2/den).sum()*dV
        K = J2a + MU*J2iso
        E = K + LAM*J4
        parts = dict(K_fb=float(K), J2a=float(J2a), J2iso=float(J2iso), J4=float(J4))
        w = s4 + MU/den**2
        q4 = LAM
        dc = torch.zeros_like(c)
        dc[2] = -4*c[2]*(1 - c[2]**2)*g2
    # de/dd_i
    P = [2*w*d[i] for i in range(3)]
    for (i, j) in pairs:
        tt = 2*q4*t[(i, j)]
        P[i] = P[i] + tt*cross3(d[j], c)
        P[j] = P[j] + tt*cross3(c, d[i])
        dc = dc + tt*cr[(i, j)]
    G = torch.zeros_like(n)
    if disc == 'L':
        G[:, :-1, :-1, :-1] += dc*dV - (P[0] + P[1] + P[2])*(dV/h)
        G[:, 1:, :-1, :-1] += P[0]*(dV/h)
        G[:, :-1, 1:, :-1] += P[1]*(dV/h)
        G[:, :-1, :-1, 1:] += P[2]*(dV/h)
    else:
        G[:, 1:-1, 1:-1, 1:-1] += dc*dV
        f = dV/(2*h)
        G[:, 2:, 1:-1, 1:-1] += P[0]*f;  G[:, :-2, 1:-1, 1:-1] -= P[0]*f
        G[:, 1:-1, 2:, 1:-1] += P[1]*f;  G[:, 1:-1, :-2, 1:-1] -= P[1]*f
        G[:, 1:-1, 1:-1, 2:] += P[2]*f;  G[:, 1:-1, 1:-1, :-2] -= P[2]*f
    return E, parts, G, g2


def project(v, n):
    return v - (v*n).sum(0, keepdim=True)*n


def renorm(n):
    return n/torch.sqrt((n*n).sum(0, keepdim=True))


def frozen_mask(N):
    m = torch.zeros((N, N, N), dtype=torch.bool)
    m[0] = m[-1] = True
    m[:, 0] = m[:, -1] = True
    m[:, :, 0] = m[:, :, -1] = True
    return m


# ------------------------------------------------------------------ fields
def grid(L, N):
    h = 2*L/N
    return (np.arange(N) + 0.5)*h - L, h


def initial_field(name, L, N):
    os.makedirs(CACHE, exist_ok=True)
    fn = os.path.join(CACHE, f"init_{name}_L{L}_N{N}.npy")
    if os.path.exists(fn):
        return np.load(fn)
    ax, h = grid(L, N)
    X, Y, Z = np.meshgrid(ax, ax, ax, indexing='ij')
    if name == 'E':
        n = tm.build_two_tube(X, Y, Z, 1, -1, (1, 2))
    elif name == 'F':
        n = tm.build_two_tube(X, Y, Z, 1, 1, (1, 2))
    elif name == 'A21':
        n = tm.build_two_tube(X, Y, Z, 2, 0, (1,))
    else:
        raise ValueError(name)
    np.save(fn, n)
    return n


def helicity_Q(n_np, L, N):
    ax, h = grid(L, N)
    Bf, _ = tm.fields_from_n(n_np, h)
    return tm.helicity(Bf, h, L - 5*h, ax)/(4*np.pi**2)


# ------------------------------------------------------------------ topology diagnostics
def components(n_np, thr):
    lab, nc = ndimage.label(n_np[2] < thr)
    sizes = ndimage.sum(np.ones_like(lab), lab, index=np.arange(1, nc + 1)) if nc else np.array([])
    return lab, nc, sizes


def curve_from_component(lab, idx, ax, center, nb=240):
    """azimuthal-bin ordered core polyline about the z-axis through `center`; None if unreliable."""
    pts = np.argwhere(lab == idx)
    P = np.stack([ax[pts[:, 0]], ax[pts[:, 1]], ax[pts[:, 2]]], 1)
    ph = np.arctan2(P[:, 1] - center[1], P[:, 0] - center[0])
    b = ((ph + np.pi)/(2*np.pi)*nb).astype(int) % nb
    C = np.zeros((nb, 3))
    for k in range(nb):
        m = b == k
        if not m.any():
            return None
        C[k] = P[m].mean(0)
    return C


def gauss_link(C1, C2):
    d1 = np.roll(C1, -1, 0) - C1
    d2 = np.roll(C2, -1, 0) - C2
    m1 = C1 + 0.5*d1
    m2 = C2 + 0.5*d2
    r = m1[:, None, :] - m2[None, :, :]
    cr = np.cross(d1[:, None, :], d2[None, :, :])
    return float((np.einsum('ijk,ijk->ij', r, cr)/np.linalg.norm(r, axis=2)**3).sum()/(4*np.pi))


def diagnostics_topo(n_np, ax):
    out = {}
    for thr, key in ((-0.9, 'ncomp'), (-0.5, 'ncomp_m05')):
        lab, nc, sizes = components(n_np, thr)
        out[key] = int(nc)
        if thr == -0.9:
            out['comp_sizes'] = [int(s) for s in sorted(sizes, reverse=True)[:4]]
            lab9, nc9, s9 = lab, nc, sizes
    out['link'] = 'one component' if out['ncomp'] < 2 else None
    if out['ncomp'] >= 2:
        o = np.argsort(-s9)[:2] + 1
        cen = [(lab9 > 0).nonzero()[i].mean() for i in range(3)]
        cen = [ax[int(round(c))] for c in cen]
        C1 = curve_from_component(lab9, o[0], ax, cen)
        C2 = curve_from_component(lab9, o[1], ax, cen)
        out['link'] = gauss_link(C1, C2) if (C1 is not None and C2 is not None) else 'unreliable (non-monotone azimuth)'
    return out


# ------------------------------------------------------------------ relaxation
ENG = energy_grad_an


def relax(n0, L, mode, disc, flow='newton', steps=200, dt=None, beta=BETA, kappa=1.0,
          log_every=20, q_every=100, Q0=None, tag='', dtype=torch.float64, time_budget=None, verbose=True):
    N = n0.shape[1]
    ax, h = grid(L, N)
    if dt is None:
        dt = 0.15*h if flow == 'newton' else 0.02*h*h
    n = torch.tensor(n0, dtype=dtype)
    fm = frozen_mask(N)
    n[:, fm] = torch.tensor([0., 0., 1.], dtype=dtype)[:, None]
    fmf = fm[None].expand(3, N, N, N)
    h3 = h**3
    if Q0 is None:
        Q0 = helicity_Q(n.numpy().astype(np.float64), L, N)
    E, parts, g, g2 = ENG(n, h, mode, disc, beta, kappa)
    a = -project(g, n).masked_fill(fmf, 0)/h3
    v = torch.zeros_like(n)
    hist = []
    nrej = 0
    dt_max = dt
    invalid = False
    t0 = time.time()
    nstop = steps

    def logrow(step, E, parts, g2):
        nn = n.numpy().astype(np.float64)
        row = dict(step=step, E=float(E), t=time.time() - t0, dt=dt, nrej=nrej, **parts)
        if mode == 'DF':
            row['V'] = parts['J2iso']/parts['J2a']
            row['sopt'] = float(np.sqrt(LAM*parts['J4']/parts['K_fb']))
        row['max_norm_dev'] = float((n.double().pow(2).sum(0).sqrt() - 1).abs().max())
        row.update(diagnostics_topo(nn, ax))
        w = g2.numpy()
        sl = (slice(None),)*0
        X, Y, Z = np.meshgrid(ax, ax, ax, indexing='ij')
        o = 0 if disc == 'L' else 1
        sh = w.shape[0]
        Xs, Ys, Zs = X[o:o+sh, o:o+sh, o:o+sh], Y[o:o+sh, o:o+sh, o:o+sh], Z[o:o+sh, o:o+sh, o:o+sh]
        row['centroid'] = [float((c*w).sum()/w.sum()) for c in (Xs, Ys, Zs)]
        if step % q_every == 0 or step == nstop:
            row['Q'] = float(helicity_Q(nn, L, N))
        return row

    r0 = logrow(0, E, parts, g2); r0['Q'] = float(Q0); hist.append(r0)
    if verbose: print(fmt(r0, mode), flush=True)
    Eprev = float(E)
    for step in range(1, steps + 1):
        if flow == 'newton':
            while True:
                x = renorm(n + dt*v + 0.5*dt*dt*a)
                x = torch.where(fmf, n, x)
                E1, parts1, g1, g2_1 = ENG(x, h, mode, disc, beta, kappa)
                if (not np.isfinite(float(E1))) or float(E1) > Eprev*1.2 + 1e-12:
                    # stiff-mode blow-up: reject step, kill velocity, shrink dt (adaptive dt)
                    v = torch.zeros_like(v); dt *= 0.5; nrej += 1
                    if dt < 1e-6*h: break
                    continue
                break
            a1 = -project(g1, x).masked_fill(fmf, 0)/h3
            v = project(v + 0.5*dt*(a + a1), x)
            if float(E1) > Eprev:
                v = torch.zeros_like(v)
            n, a, E, parts, g, g2 = x, a1, E1, parts1, g1, g2_1
            dt = min(dt*1.01, dt_max)
        else:
            gp = project(g, n).masked_fill(fmf, 0)/h3
            x = renorm(n - dt*gp)
            x = torch.where(fmf, n, x)
            E, parts, g, g2 = ENG(x, h, mode, disc, beta, kappa)
            n = x
        Eprev = float(E)
        if not np.isfinite(Eprev):
            print('NON-FINITE energy; abort', flush=True); invalid = True; nstop = step; break
        if step % log_every == 0 or step == steps:
            r = logrow(step, E, parts, g2)
            hist.append(r)
            if 'Q' in r and abs(r['Q'] - Q0) > 0.15:
                invalid = True
                r['INVALID'] = True
                if verbose: print('*** |Q-Q0|>0.15: run flagged INVALID (numerical escape) ***', flush=True)
            if verbose: print(fmt(r, mode), flush=True)
        if time_budget and time.time() - t0 > time_budget:
            nstop = step
            r = logrow(step, E, parts, g2); hist.append(r)
            if verbose: print('time budget reached', fmt(r, mode), flush=True)
            break
    return dict(tag=tag, mode=mode, disc=disc, flow=flow, L=L, N=N, h=h, dt=dt, beta=beta, kappa=kappa,
                steps_done=nstop, Q0=float(Q0), invalid=invalid, wall_s=time.time() - t0,
                s_per_step=(time.time() - t0)/max(nstop, 1), history=hist), n.numpy()


def fmt(r, mode):
    s = f"[{r['step']:5d}] t={r['t']:6.0f}s dt={r['dt']:.4f} rej={r['nrej']} E={r['E']:.4f} J4={r['J4']:.4f}"
    if mode == 'DF':
        s += f" K={r['K_fb']:.3f} V={r['V']:.4f} sopt={r['sopt']:.4f}"
    s += f" ncomp(-0.9/-0.5)={r['ncomp']}/{r['ncomp_m05']} sizes={r['comp_sizes']} link={r['link']}"
    if 'Q' in r: s += f" Q={r['Q']:.4f}"
    s += f" dev={r['max_norm_dev']:.1e} cen={np.round(r['centroid'], 3).tolist()}"
    return s


# ------------------------------------------------------------------ unit checks
def unit_checks(L=7.0, N=40):
    res = {}
    torch.manual_seed(0)
    ax, h = grid(L, N)
    n0 = initial_field('E', L, N)
    n = torch.tensor(n0, dtype=torch.float64)
    fm = frozen_mask(N)
    n[:, fm] = torch.tensor([0., 0., 1.], dtype=torch.float64)[:, None]
    for mode in ('FN', 'DF'):
        for disc in ('L', 'C'):
            E, parts, g, _ = energy_grad(n, h, mode, disc, kappa=LAM if mode == 'FN' else 1.0)
            kap = LAM if mode == 'FN' else 1.0
            errs = []
            for trial in range(3):
                d = torch.randn_like(n)
                # smooth-ish random tangent perturbation on interior
                d = project(d, n).masked_fill(fm[None].expand(3, N, N, N), 0)
                eps = 1e-6
                Ep = energy(renorm(n + eps*d), h, mode, disc, BETA, kap)[0]
                Em = energy(renorm(n - eps*d), h, mode, disc, BETA, kap)[0]
                fd = float((Ep - Em)/(2*eps))
                an = float((project(g, n)*d).sum())
                errs.append(abs(fd - an)/max(abs(fd), 1e-12))
            Ea, pa, ga, _ = energy_grad_an(n, h, mode, disc, BETA, kap)
            pg, pga = project(g, n), project(ga, n)
            an_err = float((pg - pga).abs().max()/pg.abs().max())
            errs_an = []
            for trial in range(3):
                d = project(torch.randn_like(n), n).masked_fill(fm[None].expand(3, N, N, N), 0)
                eps = 1e-6
                fd = float((energy(renorm(n + eps*d), h, mode, disc, BETA, kap)[0] - energy(renorm(n - eps*d), h, mode, disc, BETA, kap)[0])/(2*eps))
                errs_an.append(abs(fd - float((pga*d).sum()))/abs(fd))
            res[f"{mode}_{disc}"] = dict(max_rel_err_autograd=max(errs), max_rel_err_analytic_vs_FD=max(errs_an),
                                         analytic_vs_autograd_maxrel=an_err, E=float(E), E_analytic=float(Ea))
            print(f"   analytic: vs FD {max(errs_an):.2e}, vs autograd (max rel) {an_err:.2e}, dE={float(Ea-E):.1e}")
            print(f"gradient check {mode}-{disc}: E={float(E):.5f} max rel err = {max(errs):.2e}", flush=True)
    return res


def q_check():
    """Q of initial fields vs two_tube_unit_winding.json (same grid L=12,N=144) + at the working grid."""
    js = json.load(open(os.path.join(HERE, "data", "two_tube_unit_winding.json")))
    out = {}
    for key, name in (('E_w+1,-1_linked', 'E'), ('F_w+1,+1_linked', 'F')):
        ref = [g for g in js[key]['grids'] if g['L'] == 12 and g['N'] == 144][0]['Q_helicity']
        n = initial_field(name, 12, 144)
        Q = helicity_Q(n, 12, 144)
        out[name] = dict(Q_now_L12_N144=float(Q), Q_json=ref, diff=float(Q - ref))
        print(f"Q check {name}: now {Q:.6f} json {ref:.6f}", flush=True)
    return out


def merge_json(key, val):
    os.makedirs(os.path.dirname(OUTJSON), exist_ok=True)
    with open(OUTJSON + '.lock', 'w') as lk:
        fcntl.flock(lk, fcntl.LOCK_EX)
        d = json.load(open(OUTJSON)) if os.path.exists(OUTJSON) else {}
        d[key] = val
        json.dump(d, open(OUTJSON, 'w'), indent=1, default=float)


def timing(Ns=(96, 128), L=7.0, nsteps=6, dtype=torch.float64):
    """pure step cost (energy+analytic gradient+Verlet update), excluding diagnostics."""
    out = {}
    for N in Ns:
        ax, h = grid(L, N)
        n0 = initial_field('E', L, N)
        for disc in ('L', 'C'):
            n = torch.tensor(n0, dtype=dtype); fm = frozen_mask(N); fmf = fm[None].expand(3, N, N, N)
            v = torch.zeros_like(n); dt = 0.15*h
            E, parts, g, g2 = ENG(n, h, 'DF', disc)
            a = -project(g, n).masked_fill(fmf, 0)/h**3
            t0 = time.time()
            for _ in range(nsteps):
                x = renorm(n + dt*v + 0.5*dt*dt*a); x = torch.where(fmf, n, x)
                E1, parts, g, g2 = ENG(x, h, 'DF', disc)
                a1 = -project(g, x).masked_fill(fmf, 0)/h**3
                v = project(v + 0.5*dt*(a + a1), x); n, a = x, a1
            sps = (time.time() - t0)/nsteps
            out[f"N{N}_{disc}_{str(dtype)[6:]}"] = sps
            print(f"timing N={N} {disc} {dtype}: {sps:.3f} s/step", flush=True)
    return out


if __name__ == '__main__':
    ap = argparse.ArgumentParser()
    ap.add_argument('--task', default='run', choices=['run', 'unit', 'timing'])
    ap.add_argument('--init', default='E')
    ap.add_argument('--mode', default='DF')
    ap.add_argument('--disc', default='L')
    ap.add_argument('--flow', default='newton')
    ap.add_argument('--N', type=int, default=96)
    ap.add_argument('--L', type=float, default=7.0)
    ap.add_argument('--steps', type=int, default=200)
    ap.add_argument('--dt', type=float, default=None)
    ap.add_argument('--dt_over_h', type=float, default=None)
    ap.add_argument('--kappa', type=float, default=1.0)
    ap.add_argument('--beta', type=float, default=BETA)
    ap.add_argument('--log_every', type=int, default=20)
    ap.add_argument('--q_every', type=int, default=100)
    ap.add_argument('--budget', type=float, default=None)
    ap.add_argument('--threads', type=int, default=4)
    ap.add_argument('--fp32', action='store_true')
    ap.add_argument('--tag', default=None)
    a = ap.parse_args()
    torch.set_num_threads(a.threads)
    if a.task == 'unit':
        r = unit_checks(); q = q_check()
        merge_json('unit_checks', dict(gradient=r, Q_initial=q))
    elif a.task == 'timing':
        old = json.load(open(OUTJSON)).get('timing', {}) if os.path.exists(OUTJSON) else {}
        old.update(timing(dtype=torch.float32 if a.fp32 else torch.float64)); merge_json('timing', old)
    else:
        ax, h = grid(a.L, a.N)
        dt = a.dt if a.dt else (a.dt_over_h*h if a.dt_over_h else None)
        n0 = initial_field(a.init, a.L, a.N)
        if a.kappa <= 0:   # auto: kappa = G2/J4 of the initial field (Derrick point E2=kappa*E4 at the construction scale)
            _nt = torch.tensor(n0, dtype=torch.float64); _fm = frozen_mask(a.N)
            _nt[:, _fm] = torch.tensor([0., 0., 1.], dtype=torch.float64)[:, None]
            _, _p, _, _ = ENG(_nt, ax[1] - ax[0], 'FN', a.disc, kappa=1.0)
            a.kappa = _p['G2']/_p['J4']
            print(f'auto kappa = {a.kappa:.5f}', flush=True)
        tag = a.tag or f"{a.init}_{a.mode}_{a.disc}_{a.flow}_N{a.N}_k{a.kappa:g}"
        res, nf = relax(n0, a.L, a.mode, a.disc, a.flow, a.steps, dt, a.beta, a.kappa, a.log_every, a.q_every,
                        tag=tag, dtype=torch.float32 if a.fp32 else torch.float64, time_budget=a.budget)
        merge_json(tag, res)
        np.save(os.path.join(CACHE, f"final_{tag}.npy"), nf)
        print('done', tag, 'INVALID' if res['invalid'] else 'valid', f"{res['s_per_step']:.3f}s/step")
