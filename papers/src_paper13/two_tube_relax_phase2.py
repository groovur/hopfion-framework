#!/usr/bin/env python3.11
"""
Phase 2 (SMOKE): Paper I route -- relax the PRODUCT form E = K_fb * J4 from beta=0 (E_geom), then beta-continuation
(each beta seeds the next).  Forward/link differences.  Fixed-scale arrested Newton.

Scale equivalence: under x -> s x, K_fb(s,beta) = s*K_fb(1,beta/s^2) and J4 -> J4/s, so the product
E = K_fb*J4 at (s,beta) equals the product at (1, beta_eff=beta/s^2) EXACTLY as a function of n.  We therefore relax in the
s=1 construction frame (R0=3) with beta_eff and read off the self-consistent scale afterwards:
   s_LSC = sopt1 / 2^(1/6),  beta = beta_eff * s_LSC^2,   sopt1 = sqrt(lam*J4/K_fb) evaluated at s=1.
(LSC target: sopt = 2^(1/6), J4/J2a = 2^(4/3)/phi^5 = 0.22721 at the scaled point, V = phi.)
Collapse guard: gradient and velocity are projected orthogonal to the dilation generator (x.grad)n (tangent-projected),
so the overall size cannot drift; the energy-weighted radius r_bar is monitored.
Time/mass preconditioning: acceleration = -grad(E)/(h^3 J4)  (changes the dynamics only, not the stationary points).
Topological guard: |Q-Q0|>0.15 flags INVALID (numerical-escape detector only; never constrains tube count).
"""
import os, sys, json, time, argparse, numpy as np, torch
import two_tube_relax as R
tm = R.tm
PHI, LAM, MU = R.PHI, R.LAM, R.MU
OUT = os.path.join(R.HERE, "data", "two_tube_relax_phase2_smoke.json")
P1B = os.path.join(R.HERE, "data", "two_tube_relax_phase1b.json")
SOPT_LSC = 2**(1/6)
JA_LSC = 2**(4/3)/PHI**5


def cross3(a, b):
    return torch.stack([a[1]*b[2]-a[2]*b[1], a[2]*b[0]-a[0]*b[2], a[0]*b[1]-a[1]*b[0]])


def prod_grad(n, h, beta):
    """Product E=K_fb*J4 (forward diffs): returns E, parts, gradient G (dE/dn per site), g2."""
    c = n[:, :-1, :-1, :-1]
    d = [(n[:, 1:, :-1, :-1]-c)/h, (n[:, :-1, 1:, :-1]-c)/h, (n[:, :-1, :-1, 1:]-c)/h]
    g2 = (d[0]*d[0]).sum(0)+(d[1]*d[1]).sum(0)+(d[2]*d[2]).sum(0)
    dV = h**3
    pairs = ((0, 1), (0, 2), (1, 2))
    cr = {p: cross3(d[p[0]], d[p[1]]) for p in pairs}
    t = {p: (c*cr[p]).sum(0) for p in pairs}
    s4 = (1-c[2]**2)**2
    den = 1+beta*g2
    J4 = sum((t[p]**2).sum() for p in pairs)*dV
    J2a = (s4*g2).sum()*dV
    J2iso = (g2/den).sum()*dV
    K = J2a+MU*J2iso
    w = s4+MU/den**2
    PK = [2*w*d[i] for i in range(3)]
    dcK = torch.zeros_like(c); dcK[2] = -4*c[2]*(1-c[2]**2)*g2
    PJ = [torch.zeros_like(d[0]) for _ in range(3)]
    dcJ = torch.zeros_like(c)
    for (i, j) in pairs:
        tt = 2*t[(i, j)]
        PJ[i] = PJ[i]+tt*cross3(d[j], c)
        PJ[j] = PJ[j]+tt*cross3(c, d[i])
        dcJ = dcJ+tt*cr[(i, j)]
    J4f, Kf = J4, K
    P = [J4f*PK[i]+Kf*PJ[i] for i in range(3)]
    dc = J4f*dcK+Kf*dcJ
    G = torch.zeros_like(n)
    G[:, :-1, :-1, :-1] += dc*dV-(P[0]+P[1]+P[2])*(dV/h)
    G[:, 1:, :-1, :-1] += P[0]*(dV/h)
    G[:, :-1, 1:, :-1] += P[1]*(dV/h)
    G[:, :-1, :-1, 1:] += P[2]*(dV/h)
    parts = dict(K_fb=float(K), J2a=float(J2a), J2iso=float(J2iso), J4=float(J4))
    return K*J4, parts, G, g2


def dilation_gen(n, h, coords):
    """tangent-projected (x.grad)n with central differences (interior)."""
    out = torch.zeros_like(n)
    for a in range(3):
        sl_p = [slice(None)]*4; sl_m = [slice(None)]*4; sl_c = [slice(None)]*4
        sl_p[a+1] = slice(2, None); sl_m[a+1] = slice(0, -2); sl_c[a+1] = slice(1, -1)
        out[tuple(sl_c)] += coords[a][tuple(sl_c[1:])]*(n[tuple(sl_p)]-n[tuple(sl_m)])/(2*h)
    return R.project(out, n)


def orth(vec, dil):
    return vec-((vec*dil).sum()/(dil*dil).sum().clamp_min(1e-30))*dil


def diag64(n32, L, N, ax, h, beta, Q=True):
    n = torch.tensor(n32.numpy().astype(np.float64))
    with torch.no_grad():
        E, p, G, g2 = prod_grad(n, h, beta)
    p = dict(p); p['E'] = float(E)
    p['V'] = p['J2iso']/p['J2a']
    p['sopt1'] = (LAM*p['J4']/p['K_fb'])**0.5
    p['J4_over_J2a_s1'] = p['J4']/p['J2a']
    s = p['sopt1']/SOPT_LSC
    p['s_LSC'] = s; p['beta_at_sLSC'] = beta*s*s
    p['J4_over_J2a_at_sLSC'] = p['J4']/(p['J2a']*s*s)       # target 0.22721
    p['K_over_J4_at_sLSC'] = s*s*p['K_fb']/p['J4']          # target lam/2^(1/3)=14.2424
    X, Y, Z = np.meshgrid(ax[:-1], ax[:-1], ax[:-1], indexing='ij')
    rr = np.sqrt(X**2+Y**2+Z**2); w = g2.numpy()
    p['r_bar'] = float((w*rr).sum()/w.sum())
    nn = n.numpy()
    p.update(R.diagnostics_topo(nn, ax))
    if Q:
        p['Q'] = float(R.helicity_Q(nn, L, N))
    p['max_norm_dev'] = float((n.pow(2).sum(0).sqrt()-1).abs().max())
    return p


def run_stage(n, L, N, beta, steps, dt0, fm, fmf, coords, ax, h, Q0, label, log_every=50, dtype=torch.float32):
    h3 = h**3
    E, parts, G, g2 = prod_grad(n, h, beta)
    mk_a = lambda G, x, J4: -orth(R.project(G, x).masked_fill(fmf, 0), dilation_gen(x, h, coords).masked_fill(fmf, 0))/(h3*J4)
    a = mk_a(G, n, parts['J4'])
    v = torch.zeros_like(n); dt = dt0; dtmax = dt0; nrej = 0; Eprev = float(E)
    t0 = time.time(); invalid = False; log = []
    for step in range(1, steps+1):
        while True:
            x = R.renorm(n+dt*v+0.5*dt*dt*a); x = torch.where(fmf, n, x)
            E1, p1, G1, g21 = prod_grad(x, h, beta)
            if (not np.isfinite(float(E1))) or float(E1) > Eprev*1.2+1e-12:
                v = torch.zeros_like(v); dt *= 0.5; nrej += 1
                if dt < 1e-7*h: break
                continue
            break
        a1 = mk_a(G1, x, p1['J4'])
        dil = dilation_gen(x, h, coords).masked_fill(fmf, 0)
        v = orth(R.project(v+0.5*dt*(a+a1), x), dil)
        if float(E1) > Eprev: v = torch.zeros_like(v)
        n, a, E, parts = x, a1, E1, p1; Eprev = float(E)
        dt = min(dt*1.01, dtmax)
        if step % log_every == 0:
            dg = diag64(n, L, N, ax, h, beta, Q=(step % (2*log_every) == 0))
            dg.update(step=step, dt=dt, nrej=nrej, t=time.time()-t0)
            if 'Q' in dg and abs(dg['Q']-Q0) > 0.15: invalid = True; dg['INVALID'] = True
            log.append(dg); print(label, short(dg), flush=True)
    dg = diag64(n, L, N, ax, h, beta)
    dg.update(step=steps, dt=dt, nrej=nrej, t=time.time()-t0, beta_eff=beta, label=label)
    if abs(dg['Q']-Q0) > 0.15: invalid = True; dg['INVALID'] = True
    print(label, 'END', short(dg), flush=True)
    return n, dg, log, invalid, (time.time()-t0)/steps


def short(d):
    return (f"st={d.get('step')} E={d['E']:.5g} K={d['K_fb']:.2f} J4={d['J4']:.2f} V={d['V']:.4f} sopt1={d['sopt1']:.4f} "
            f"J4/J2a(sLSC)={d['J4_over_J2a_at_sLSC']:.4f} r_bar={d['r_bar']:.4f} nc(-.9/-.5)={d['ncomp']}/{d['ncomp_m05']} "
            f"link={d['link']} Q={d.get('Q', float('nan')):.3f} dt={d.get('dt', 0):.4f} rej={d.get('nrej')}")


def equivalence_check(n32, N, L, s=1.7, be=0.01):
    ax, h = R.grid(L, N)
    n = torch.tensor(n32.numpy().astype(np.float64))
    E1, p1, G1, _ = prod_grad(n, h, be)
    E2, p2, G2, _ = prod_grad(n, h*s, be*s*s)
    cos = float((G1*G2).sum()/(G1.norm()*G2.norm()))
    return dict(s=s, beta_eff=be, E_frame1=float(E1), E_frame_s=float(E2), E_rel=abs(float(E1-E2))/float(E1),
                grad_rel_maxdiff=float((G1-G2).abs().max()/G1.abs().max()), grad_cos=cos,
                K_ratio=p2['K_fb']/p1['K_fb']/s, J4_ratio=p2['J4']/p1['J4']*s)


def timing(Ns=(128, 160, 192), L=6.0, nst=5):
    out = {}
    for N in Ns:
        ax, h = R.grid(L, N)
        n = torch.tensor(R.initial_field('E', L, N) if False else np.random.rand(3, N, N, N), dtype=torch.float32)
        n = R.renorm(n); fm = R.frozen_mask(N); fmf = fm[None].expand(3, N, N, N)
        coords = [torch.tensor(np.broadcast_to(np.moveaxis(np.arange(N)[:, None, None]*0+ax[:, None, None], 0, 0), (N, N, N)).copy(), dtype=torch.float32)]*0
        X, Y, Z = np.meshgrid(ax, ax, ax, indexing='ij'); coords = [torch.tensor(c, dtype=torch.float32) for c in (X, Y, Z)]
        t0 = time.time()
        for _ in range(nst):
            E, p, G, g2 = prod_grad(n, h, 0.005)
            a = orth(R.project(G, n), dilation_gen(n, h, coords))
            n = R.renorm(n-1e-12*a)
        out[f"N{N}_s_per_step_fp32"] = (time.time()-t0)/nst
        print('timing', N, out[f"N{N}_s_per_step_fp32"], flush=True)
    return out


if __name__ == '__main__':
    ap = argparse.ArgumentParser()
    ap.add_argument('--field', default='E'); ap.add_argument('--N', type=int, default=128)
    ap.add_argument('--L', type=float, default=6.0); ap.add_argument('--Cs', type=float, default=2.5062)
    ap.add_argument('--steps0', type=int, default=300); ap.add_argument('--stepsb', type=int, default=150)
    ap.add_argument('--nbeta', type=int, default=6); ap.add_argument('--threads', type=int, default=4)
    ap.add_argument('--dt_over_h', type=float, default=0.15); ap.add_argument('--task', default='run')
    a = ap.parse_args(); torch.set_num_threads(a.threads)
    if a.task == 'timing':
        res = timing(); 
        d = json.load(open(OUT)) if os.path.exists(OUT) else {}; d['timing'] = res; json.dump(d, open(OUT, 'w'), indent=1); sys.exit()
    N, L = a.N, a.L; ax, h = R.grid(L, N)
    tm.C_star = a.Cs
    w1, w2, which = {'E': (1, -1, (1, 2)), 'A21': (2, 0, (1,))}[a.field]
    X, Y, Z = np.meshgrid(ax, ax, ax, indexing='ij')
    n0 = tm.build_two_tube(X, Y, Z, w1, w2, which)
    coords = [torch.tensor(c, dtype=torch.float32) for c in (X, Y, Z)]
    n = torch.tensor(n0, dtype=torch.float32); fm = R.frozen_mask(N); n[:, fm] = torch.tensor([0., 0., 1.])[:, None]
    fmf = fm[None].expand(3, N, N, N)
    p1b = json.load(open(P1B))
    bstar = p1b[f"{a.field}_C2.5062_N256"]['beta_eff_star']
    betas = [0.0]+list(np.linspace(0.1, 1.5, a.nbeta)*bstar)
    d0 = diag64(n, L, N, ax, h, 0.0); Q0 = d0['Q']; d0['label'] = 'init'
    print('init', short(d0), flush=True)
    eq = equivalence_check(n, N, L); print('equivalence', eq, flush=True)
    stages = [d0]; logs = []; invalid = False; sps = []
    for k, be in enumerate(betas):
        n, dg, log, inv, s_ps = run_stage(n, L, N, be, a.steps0 if k == 0 else a.stepsb, a.dt_over_h*h, fm, fmf, coords, ax, h, Q0,
                                          f"[{a.field} be={be:.5f}]")
        stages.append(dg); logs += log; invalid |= inv; sps.append(s_ps)
        res = dict(field=a.field, N=N, L=L, Cstar=a.Cs, Q0=Q0, beta_eff_star_phase1b=bstar, invalid=invalid, equivalence=eq,
                   stages=stages, mean_s_per_step=float(np.mean(sps)), midstage_logs=logs, init_r_bar=d0['r_bar'])
        d = json.load(open(OUT)) if os.path.exists(OUT) else {}; d[f"{a.field}_N{N}"] = res
        json.dump(d, open(OUT, 'w'), indent=1, default=float)
    print('done', a.field, 'INVALID' if invalid else 'valid', 'mean s/step', np.mean(sps))
