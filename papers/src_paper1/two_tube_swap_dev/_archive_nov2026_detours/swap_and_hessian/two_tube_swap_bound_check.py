"""Rerun beta* at N = 64 and N = 128 (uniform, axis node) with f bounded to [0, pi]; report the field around the core pin."""
import json, numpy as np, torch, two_tube_swap_solver as S
beta = 0.45224514
out = {}
for N, h in ((64, 0.5), (128, 0.25)):
    G = S.Grid(N, h, 3.0, 8, axis_node=True)
    f, g = S.rational_ic(G)
    f, _, hist = S.relax(G, f, g, beta, relax_gamma=False, max_iter=5000, tol=1e-7, log=None)
    E, I = S.energy(G, f, 0 * f, beta); F = f.numpy(); i0 = G.iR0
    out[N] = dict(E=float(E), V=float(I['J2iso_fb'] / I['J2a']), J4_J2a=float(I['J4'] / I['J2a']),
                  derrick=float((I['J2a'] + S.MU * I['Jvir'] - S.LAM * I['J4']) / (S.LAM * I['J4'])),
                  rel_grad=hist[-1][2] / hist[0][2], iters=hist[-1][0], f_min=float(F.min()), f_max=float(F.max()),
                  pin_neighbours_r=[float(F[i0 - 1, 0]), float(F[i0 + 1, 0])], pin_neighbours_z=[float(F[i0, 1]), float(F[i0, 2])],
                  max_f_excluding_pin=float(np.max(np.delete(F.ravel(), i0 * F.shape[1]))))
    np.savez(f'data/two_tube_swap_bounded_N{N}_beta0.452245.npz', f=F, r=G.r.numpy(), z=G.z.numpy())
    json.dump(out, open('data/two_tube_swap_bounded_check.json', 'w'), indent=1)
    print(N, out[N], flush=True)
