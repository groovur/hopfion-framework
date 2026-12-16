#!/usr/bin/env python3.11
"""Phase 1b: NO-RELAXATION self-consistency sweep (energy evaluations only).
For field in {E,B,A21}, tube width C*, evaluate Paper-I quantities on the constructed 3D field (forward differences).
Exact scaling x->s x: g2->g2/s^2, J2a->s J2a, J2iso(beta)->s J2iso(beta/s^2), J4->J4/s, V=V(beta/s^2), sopt=sopt1/s.
=> V=phi fixes beta_eff*=beta*/s*^2 ; sopt=1 fixes s*=sopt1(beta_eff*) ; beta*=beta_eff* s*^2."""
import sys, os, json, time, numpy as np, torch
from scipy.optimize import brentq
import two_tube_relax as R
tm = R.tm
torch.set_num_threads(4)
PHI, LAM, MU = R.PHI, R.LAM, R.MU
OUT = os.path.join(R.HERE, "data", "two_tube_relax_phase1b.json")
FIELDS = {'E': (1, -1, (1, 2)), 'B': (0, 0, (1, 2)), 'A21': (2, 0, (1,))}
CSTARS = [1.0, 1.5, 2.0, 2.5062, 3.0, 3.4318]
LBOX = {1.0: 10.0, 1.5: 8.0, 2.0: 7.0, 2.5062: 6.0, 3.0: 5.5, 3.4318: 5.5}

def build(field, Cs, L, N):
    tm.C_star = Cs
    w1, w2, which = FIELDS[field]
    ax, h = R.grid(L, N)
    X, Y, Z = np.meshgrid(ax, ax, ax, indexing='ij')
    return tm.build_two_tube(X, Y, Z, w1, w2, which), h

def densities(n, h):
    with torch.no_grad():
        nt = torch.tensor(n, dtype=torch.float64)
        E, p, g2 = R.energy(nt, h, 'DF', 'L', 0.0)
        c = nt[2, :-1, :-1, :-1]
        s4 = (1 - c**2)**2
        J2a = float((s4*g2).sum()*h**3)
        J4 = float(p['J4'])
        return g2.flatten(), J2a, J4

def J2iso(g2, be, h):
    return float((g2/(1 + be*g2)).sum()*h**3)

def analyse(g2, J2a, J4, h):
    Vmax = J2iso(g2, 0.0, h)/J2a
    sopt1 = lambda be: (LAM*J4/(J2a + MU*J2iso(g2, be, h)))**0.5
    out = dict(J2a=J2a, J4=J4, V_max=Vmax, sopt1_beta0=sopt1(0.0))
    lb = np.logspace(-4, 3, 40)
    out['beta_grid'] = lb.tolist()
    out['V_grid'] = [J2iso(g2, b, h)/J2a for b in lb]
    out['sopt1_grid'] = [sopt1(b) for b in lb]
    if Vmax >= PHI:
        f = lambda lb_: J2iso(g2, 10**lb_, h)/J2a - PHI
        be = 10**brentq(f, -8, 8, xtol=1e-12) if f(-8) > 0 else None
        if be is not None:
            K1 = J2a + MU*J2iso(g2, be, h)
            s = sopt1(be)
            out.update(beta_eff_star=be, s_star=s, beta_star=be*s*s,
                       J4_over_J2a=J4/(J2a*s*s), K_over_J4=s*s*K1/J4, V_check=J2iso(g2, be, h)/J2a)
    return out

if __name__ == '__main__':
    N = int(sys.argv[1]); only = sys.argv[2] if len(sys.argv) > 2 else None
    cs_list = [float(x) for x in sys.argv[3].split(',')] if len(sys.argv) > 3 else CSTARS
    res = json.load(open(OUT)) if os.path.exists(OUT) else {}
    for field in FIELDS:
        if only and only != 'all' and field not in only.split(','): continue
        for Cs in cs_list:
            t0 = time.time(); L = LBOX[Cs] if Cs in LBOX else 6.0
            n, h = build(field, Cs, L, N)
            g2, J2a, J4, = densities(n, h)
            r = analyse(g2, J2a, J4, h)
            bdev = float(np.abs(n[:, 0] - np.array([0, 0, 1.])[:, None, None]).max())
            r.update(field=field, Cstar=Cs, N=N, L=L, h=h, points_across_core=2/(Cs*h), boundary_dev=bdev,
                     runtime_s=time.time() - t0, Q=None)
            if field == 'E' and Cs == 2.5062 and N == 192:   # direct rescale verification
                s, be = 1.7, 0.3
                nt = torch.tensor(n, dtype=torch.float64)
                with torch.no_grad():
                    E_, p_, g_ = R.energy(nt, h*s, 'DF', 'L', be)
                    c_ = nt[2, :-1, :-1, :-1]; J2a_d = float(((1 - c_**2)**2*g_).sum()*(h*s)**3)
                be_eff = be/s**2
                r['scaling_check'] = dict(s=s, beta=be, direct=dict(J2a=J2a_d, J2iso=p_['J2iso'], J4=p_['J4']),
                                          scaled=dict(J2a=s*J2a, J2iso=s*J2iso(g2, be_eff, h), J4=J4/s))
            print(field, Cs, N, f"pts={r['points_across_core']:.1f} Vmax={r['V_max']:.4f}",
                  {k: round(v, 5) for k, v in r.items() if k in ('beta_eff_star', 's_star', 'beta_star', 'J4_over_J2a', 'K_over_J4')},
                  f"bdev={bdev:.3f} t={r['runtime_s']:.0f}s", flush=True)
            res[f"{field}_C{Cs}_N{N}"] = r
            json.dump(res, open(OUT, 'w'), indent=1, default=float)
