"""Critical points of the energy density e(r, z) on the meridian cross-section of a converged swap-solver field.

e = J2a' + mu J2iso_fb' + lam J4' density per unit volume (the solver's own _densities 'e', with the feedback the run used:
local 1/(1 + beta kern) at xi = 0, the medium 1/(1 + beta sigma) at xi > 0), projected from the P1 triangles to the nodes
exactly as medium() projects kern. The cross-section is the full meridian plane (r >= 0, z of both signs): z = 0 is a mirror
plane (e even in z), r = 0 the symmetry axis (e even in r). Discrete classification on the 8-neighbour ring:
0 sign changes of e_nb - e_c with all lower -> maximum, all higher -> minimum, 2k sign changes (k >= 2) -> saddle of
multiplicity k - 1. Ties broken by node index (simulation of simplicity). Vacuum nodes (e < floor) are skipped.
"""
import sys

import numpy as np
import torch

sys.path.insert(0, '..')
sys.path.insert(0, '.')
import two_tube_swap_solver as S


def node_density(G, f, beta, xi, eps, fb_aniso, keys=('e', 'kern')):
    g = 0 * f
    if xi:
        _, sig = S.medium(G, f, g, beta, True, eps, 0.0, fb_aniso, xi)
        sc = (sig[:-1, :-1], sig[1:, :-1], sig[:-1, 1:], sig[1:, 1:])
    out = {k: 0 for k in keys}
    for t, (fv, gv, fr, fz, gr, gz, rc, zc, vol) in enumerate(S.p1_pieces(G, f, g)):
        sp_ = sum(sc[k] for k in S._TRI[t]) / 3 if xi else None
        d = S._densities(fv, gv, fr, fz, gr, gz, rc, zc, G.R0, G.Phi0, beta, True, eps, 0.0, fb_aniso, sig=sp_)
        for k in keys:
            for kc in S._TRI[t]:
                out[k] = out[k] + S._to_node(vol * d[k] / 3, kc)
    m = S._node_mass_cached(G)
    return {k: (v / m).numpy() for k, v in out.items()}


def critical_points(e, floor):
    N0, N1 = e.shape
    # mirror-extend: r -> -r (axis) and z -> -z (mirror plane); the extended array covers both signs of z
    full = np.concatenate([e[:, :0:-1], e], axis=1)                     # z: -z_max .. z_max, index N1-1 is z = 0
    full = np.concatenate([full[:0:-1, :], full], axis=0) if axis_even else full
    return full


ring = [(-1, -1), (-1, 0), (-1, 1), (0, 1), (1, 1), (1, 0), (1, -1), (0, -1)]


def classify(full, floor, i_lo):
    """classify nodes of the extended array with row index >= i_lo (r >= 0 half); returns list of (kind, i, j, value)"""
    n0, n1 = full.shape
    order = np.arange(full.size).reshape(full.shape)
    res = []
    for i in range(max(i_lo, 1), n0 - 1):
        for j in range(1, n1 - 1):
            c = full[i, j]
            if c < floor:
                continue
            s = [1 if (full[i + a, j + b], order[i + a, j + b]) > (c, order[i, j]) else -1 for a, b in ring]
            ch = sum(s[k] != s[k - 1] for k in range(8))
            if ch == 0:
                res.append(('max' if s[0] < 0 else 'min', i, j, c))
            elif ch >= 4:
                res.append((f'saddle x{ch // 2 - 1}', i, j, c))
    return res


if __name__ == '__main__':
    G = S.Grid(256, R0=3.0, M=8, stretch=29.0, gamma_pins=True)
    r, z = G.r.numpy(), G.z.numpy()
    axis_even = r[0] == 0.0
    print('axis node at r = 0:', axis_even, ' r[0] =', r[0], ' z[0] =', z[0])
    runs = [('xi = 0    (local)', 'runs/hump256_fb_eps0.5_smooth/scan_beta2.6.npz', 0.0),
            ('xi = 0.45', 'runs/medium_xi0.45_beta2.6/beta_ref.npz', 0.45),
            ('xi = 1.2 ', 'runs/medium_xi1.2_beta2.6/beta_ref.npz', 1.2)]
    store = {}
    for lab, p, xi in runs:
        f = torch.from_numpy(np.load(p)['f']); f, _ = G.apply_bc(f, 0 * f)
        d = node_density(G, f, 2.6, xi, 0.5, True)
        e = d['e']
        full = np.concatenate([e[:, :0:-1], e], axis=1)
        zf = np.concatenate([-z[:0:-1], z])
        rf = r
        if axis_even:
            full = np.concatenate([full[:0:-1, :], full], axis=0); rf = np.concatenate([-r[:0:-1], r])
        i_lo = int(np.argmin(abs(rf - r[0])))
        floor = 1e-4 * e.max()
        cps = classify(full, floor, i_lo)
        # keep the z >= 0 half (z = 0 included) for reporting; the z < 0 copies are mirror images
        cps = [c for c in cps if zf[c[2]] >= 0]
        print(f'\n{lab}: e max {e.max():.4g} at (r, z) = ({r[np.unravel_index(e.argmax(), e.shape)[0]]:.3f}, '
              f'{z[np.unravel_index(e.argmax(), e.shape)[1]]:.3f}); floor {floor:.3g}')
        kinds = {}
        for k, i, j, c in cps:
            kinds[k] = kinds.get(k, 0) + 1
        print('  counts (z >= 0 half; z = 0 points are on the mirror plane):', kinds)
        for k, i, j, c in sorted(cps, key=lambda t: -t[3])[:25]:
            print(f'   {k:10s} r = {rf[i]:7.3f}  z = {zf[j]:7.3f}  e = {c:.5g}  e/max = {c / e.max():.4f}  f = '
                  f'{float(np.interp(rf[i], r, f.numpy()[:, min(abs(zf[j] - z).argmin(), len(z) - 1)])):.3f}')
        store[lab] = dict(e=e, f=f.numpy(), cps=[(k, rf[i], zf[j], c) for k, i, j, c in cps])
    np.save('two_tube_swap_dev/morse_count.npy', store, allow_pickle=True)
