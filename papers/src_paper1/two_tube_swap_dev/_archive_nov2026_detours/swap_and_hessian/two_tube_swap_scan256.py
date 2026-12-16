"""Overnight beta scan on the stretched, compactified 256x256 grid (gamma = 0, f bounded, sum form, p1).
Warm-start chains from the converged beta* field. Each point stops when V, J4/J2a and the fixed-R0 Derrick residual change
by < 1e-5 relative over 200 iterations (cap 6000). Results appended to data/two_tube_swap_scan256.json after every point.
Inputs (Paper I, not graph-derived): mu = 3 - phi, lam = phi^6. beta: scan variable; at fixed R0 = 3 the scan is a scan of
beta/R0^2, and the R0-relaxed (Derrick-balanced) torus is where the residual crosses zero (layer 12)."""
import json, time
import numpy as np, torch
import two_tube_swap_solver as S
G = S.Grid(256, R0=3.0, M=8, stretch=29.0, gamma_pins=True)
start = 'data/two_tube_swap_stretched256_beta0.452245_cont.npz'
chains = [[0.6, 1.0, 1.6, 2.5, 4.0], [0.3]]
OUT = 'data/two_tube_swap_scan256.json'
results = []
def run(beta, f):
    logf = open(f'data/two_tube_swap_scan256_beta{beta:g}.log', 'w')
    log = lambda s: (logf.write(s + '\n'), logf.flush())
    prev = {}
    def obs(F):
        E, I = S.energy(G, F, 0 * F, beta)
        return dict(E=float(E), V=float(I['J2iso_fb'] / I['J2a']), J4_J2a=float(I['J4'] / I['J2a']),
                    derrick=float((I['J2a'] + S.MU * I['Jvir'] - S.LAM * I['J4']) / (S.LAM * I['J4'])),
                    J2a=float(I['J2a']), J2iso=float(I['J2iso']), J2iso_fb=float(I['J2iso_fb']), J4=float(I['J4']))
    def monitor(F, Gm, it):
        o = obs(F.detach()); log(f'  obs @ {it}: V={o["V"]:.8f} J4/J2a={o["J4_J2a"]:.8f} derrick={o["derrick"]:.8f} E={o["E"]:.6f}')
        stop = bool(prev) and all(abs(o[k] - prev[k]) <= 1e-5 * max(abs(prev[k]), 1e-3) for k in ('V', 'J4_J2a', 'derrick'))
        prev.update(o); return stop
    t0 = time.time()
    f, _, hist = S.relax(G, f, 0 * f, beta, relax_gamma=False, max_iter=6000, tol=1e-9, log=log, every=200, monitor=monitor)
    o = obs(f); F = f.numpy()
    res = dict(beta=beta, **o, iters=hist[-1][0], rel_grad=hist[-1][2] / hist[0][2], t=time.time() - t0,
               pin_neighbours_r=[float(F[G.iR0 - 1, 0]), float(F[G.iR0 + 1, 0])], f_range=[float(F.min()), float(F.max())])
    np.savez(f'data/two_tube_swap_scan256_beta{beta:g}.npz', f=F, r=G.r.numpy(), z=G.z.numpy(), beta=beta)
    results.append(res); json.dump(results, open(OUT, 'w'), indent=1)
    print(f"beta={beta:<6g} V={o['V']:.6f} J4/J2a={o['J4_J2a']:.6f} derrick={o['derrick']:+.6f} E={o['E']:.4f} iters={res['iters']} t={res['t']/3600:.2f}h", flush=True)
    return f
for chain in chains:
    f = torch.from_numpy(np.load(start)['f']); f, _ = G.apply_bc(f, 0 * f)
    for beta in chain:
        f = run(beta, f)
