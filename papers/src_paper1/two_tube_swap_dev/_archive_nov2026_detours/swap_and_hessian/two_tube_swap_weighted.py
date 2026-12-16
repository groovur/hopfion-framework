"""Density-weighted swap dynamics (author 2026-10-29): inertia density (rho0 + e)<1 - n1'^2> (e = local energy density,
mass-as-geometry; rho0 = background structured-vacuum density, scanned as a fraction of e_core = mean e over f > pi/2), and
the density-weighted inner-tube mass exchange constraint. Per (field, rho0): lowest 20 modes with their torus share of the
inertia norm (resonances = torus-dominated modes inside the vacuum continuum), and the constrained exchange mode
lambda_c = max_kappa lambda_min(H - kappa C, M) with guaranteed lowest eigenvalues (inertia counts).
Usage: python3.11 two_tube_swap_weighted.py"""
import json, time
import numpy as np, torch
from scipy.sparse.linalg import eigsh
from scipy.optimize import minimize_scalar
import two_tube_swap_solver as S, two_tube_swap_sparse as SP
torch.set_num_threads(4)
G = S.Grid(256, R0=3.0, M=8, stretch=29.0, gamma_pins=True)
cases = [('data/two_tube_swap_balanced_beta2.2795.npz', 2.2795, False), ('data/two_tube_swap_fba1_eps0_beta1.9.npz', 1.9, True)]
OUT = 'data/two_tube_swap_weighted_rho0C.json'; results = []
for field, beta, fba in cases:
    f = torch.from_numpy(np.load(field)['f'])
    # e_core: mean local energy density over the tube f > pi/2
    es, fs, ws = [], [], []
    for fv, gv, fr, fz, gr, gz, rc, zc, vol in S.p1_pieces(G, f, torch.zeros_like(f)):
        d = S._densities(fv, gv, fr, fz, gr, gz, rc, zc, 3.0, G.Phi0, beta, True, 0.0, 0.0, fba)
        es.append(d['e'].numpy().ravel()); fs.append(fv.numpy().ravel()); ws.append(vol.numpy().ravel())
    e, fv, vol = map(np.concatenate, (es, fs, ws)); sel = fv > np.pi / 2
    e_core = float(np.average(e[sel], weights=vol[sel]))
    for frac in (1e-3, 1e-2, 1e-1):
        t0 = time.time(); rho0 = frac * e_core
        H, M, C, idx = SP.assemble_weighted(G, f, beta, rho0, fb_aniso=fba, c_rho0=True)
        F = f.numpy().ravel()[idx]
        def share(v):
            w = v * (M @ v); w = w / w.sum()
            return dict(torus_f_gt_0p3=float(w[F > 0.3].sum()), inner_gt_pi2=float(w[F > np.pi / 2].sum()))
        res = dict(field=field, beta=beta, fb_aniso=fba, e_core=e_core, rho0_over_e_core=frac,
                   H_negative_count=SP.count_below(H, M, 0.0))
        vals, vecs = eigsh(H, k=20, M=M, sigma=-1e-6, which='LM'); o = np.argsort(vals)
        res['modes'] = [dict(eig=float(vals[i]), **share(vecs[:, i])) for i in o]
        res['resonance_search'] = {}
        for sg in (0.3, 1.0, 3.0, 10.0):                                   # shift-invert windows: torus-dominated modes in the continuum
            vv, ve = eigsh(H, k=30, M=M, sigma=sg, which='LM')
            sh = [share(ve[:, i])['torus_f_gt_0p3'] for i in range(len(vv))]
            j = int(np.argmax(sh))
            res['resonance_search'][str(sg)] = dict(eig_range=[float(vv.min()), float(vv.max())], max_torus_share=float(sh[j]),
                                                    at_eig=float(vv[j]), n_over_half=int(sum(x > 0.5 for x in sh)))
        results.append(res); json.dump(results, open(OUT, 'w'), indent=1)          # save modes before the exchange search
        lam = lambda k: float(SP.lowest_eig(H - k * C, M, lo=-1e3, hi=1e3, tol=1e-8)[0][0])
        scan = {float(k): lam(k) for k in (-100, -30, -10, -3, -1, -0.3, 0, 0.3, 1, 3, 10, 30, 100)}
        ks = sorted(scan)
        while max(scan, key=scan.get) in (ks[0], ks[-1]):
            k = 3 * (ks[0] if max(scan, key=scan.get) == ks[0] else ks[-1]); scan[float(k)] = lam(k); ks = sorted(scan)
        i = ks.index(max(scan, key=scan.get))
        opt = minimize_scalar(lambda k: -lam(k), bounds=(ks[i - 1], ks[i + 1]), method='bounded', options=dict(xatol=1e-6))
        kap = float(opt.x); vals_c, vecs_c = SP.lowest_eig(H - kap * C, M, lo=-1e3, hi=1e3, tol=1e-9)
        v = vecs_c[:, 0]
        res['exchange'] = dict(kappa=kap, lambda_c=float(vals_c[0]), vCv_over_vMv=float(v @ (C @ v)) / float(v @ (M @ v)), **share(v))
        res['lambda_min_vs_kappa'] = {str(k): scan[k] for k in ks}; res['t'] = time.time() - t0
        json.dump(results, open(OUT, 'w'), indent=1)
        top = max(res['modes'], key=lambda m: m['torus_f_gt_0p3'])
        print(f"fb_aniso={fba} rho0/e_core={frac:g}: H<0 count {res['H_negative_count']}; lowest eig {res['modes'][0]['eig']:.3e} "
              f"(torus {res['modes'][0]['torus_f_gt_0p3']:.2f}); most torus-heavy of 20: eig {top['eig']:.4f} torus {top['torus_f_gt_0p3']:.2f}; "
              f"exchange {res['exchange']}; resonances {res['resonance_search']}", flush=True)
