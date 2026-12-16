"""Is the one-cell edge of the high-beta branch made by the f >= 0 bound?  64^2 stretched grid, eps = 0.5, anisotropic
feedback, beta = 4: relax the same warm start (runs/quick_fb_eps0.5/scan_beta4.npz, which has the edge) with the full
bound and with the lower bound off (only f <= pi), and report the edge and the energy."""
import os, sys, numpy as np, torch
sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
import two_tube_swap_solver as S
torch.set_num_threads(4)
G = S.Grid(64, R0=3.0, M=8, stretch=29.0, gamma_pins=True)
d = np.load('runs/quick_fb_eps0.5/scan_beta4.npz'); f0 = torch.from_numpy(d['f'])
for lower in (True, False):
    kw = dict(eps=0.5, fb_aniso=True, bound_lower=lower)
    f, g = G.apply_bc(f0.clone(), 0 * f0)
    f, _, hist = S.relax(G, f, g, 4.0, relax_gamma=False, max_iter=3000, tol=1e-9, every=500, log=lambda s: None, energy_kw=kw)
    E, I = S.energy(G, f, 0 * f, 4.0, **kw); F = f.numpy(); r = G.r.numpy()
    jr = np.abs(np.diff(F, axis=0)).max(); i, j = np.unravel_index(np.abs(np.diff(F, axis=0)).argmax(), (63, 64))
    print(f'bound_lower={lower}: iters {hist[-1][0]}  E={float(E):.3f}  V={float(I["J2iso_fb"]/I["J2a"]):.4f}  '
          f'J4/J2a={float(I["J4"]/I["J2a"]):.4f}  derrick={S.derrick_residual(I):+.4f}  max radial jump {jr:.3f} at r={r[i]:.2f}  '
          f'min f {F.min():.3f}  f(z=0) beyond r=7: {np.round(F[(r>7)&(r<12),0],3)}', flush=True)
