"""Preimage circles of a 3D unit-vector field on a tensor grid, and their linking numbers (note (kk) follow-up).

For a target point p on S^2, the preimage n^-1(p) is located plaquette by plaquette: with a frame (t1, t2, p), t1 x t2 = p,
the stereographic coordinate u = (n.t1 + i n.t2)/(1 + n.p) is wound around each plaquette (corners in right-handed order
about the plaquette normal); a winding of +-1 means the preimage curve crosses that plaquette, along +-normal. Each crossing
is a dual-lattice segment between the centres of the two cubes that share the plaquette. Components = connected cube sets;
linking numbers = exact Gauss integral over pairs of straight segments (closed oriented segment sets need no ordering).

usage: python3.11 preimage_links.py <field.npz> [more.npz ...]     (npz with 'n' (3,N,N,N) and 'x' (N,))
"""
import sys, numpy as np
from scipy.sparse import coo_matrix
from scipy.sparse.csgraph import connected_components


def frame(p):
    p = np.asarray(p, float); p /= np.linalg.norm(p)
    a = np.array([1.0, 0, 0]) if abs(p[0]) < 0.9 else np.array([0, 1.0, 0])
    t1 = a - p * (a @ p); t1 /= np.linalg.norm(t1)
    t2 = np.cross(p, t1)                       # t1 x t2 = p
    return t1, t2, p


def crossings(n, x, p, minp=-0.5):
    """oriented dual segments (start, end) of the preimage of p; also counts of rejected plaquettes."""
    t1, t2, p = frame(p)
    a = np.einsum('i,i...->...', t1, n); b = np.einsum('i,i...->...', t2, n); c = np.einsum('i,i...->...', p, n)
    th = np.arctan2(b, a)                       # arg of u (the 1/(1+c) factor does not change the argument)
    ok = c > minp
    N = len(x); xm = 0.5 * (x[1:] + x[:-1])
    S, E, nbad = [], [], 0
    for k in range(3):                          # plaquette normal axis k, loop over axes (k+1, k+2) cyclic
        i1, i2 = (k + 1) % 3, (k + 2) % 3
        def sh(arr, d1, d2):
            s = [slice(None)] * 3
            s[i1] = slice(d1, N - 1 + d1); s[i2] = slice(d2, N - 1 + d2)
            return arr[tuple(s)]
        corners = [sh(th, 0, 0), sh(th, 1, 0), sh(th, 1, 1), sh(th, 0, 1)]
        okc = sh(ok, 0, 0) & sh(ok, 1, 0) & sh(ok, 1, 1) & sh(ok, 0, 1)
        w = 0
        for q in range(4):
            d = corners[(q + 1) % 4] - corners[q]
            w = w + (d + np.pi) % (2 * np.pi) - np.pi
        w = np.rint(w / (2 * np.pi)).astype(int)
        nbad += int(((w != 0) & ~okc).sum())
        w[~okc] = 0
        idx = np.argwhere(w != 0)
        sgn = w[tuple(idx.T)]
        keep = (idx[:, k] >= 1) & (idx[:, k] <= N - 2)   # need a cube on each side
        idx, sgn = idx[keep], sgn[keep]
        lo = idx.copy(); lo[:, k] -= 1                  # cube below (along k), cube above = idx
        cen = lambda I: np.stack([xm[I[:, 0]], xm[I[:, 1]], xm[I[:, 2]]], 1)
        A, B = cen(lo), cen(idx)
        S.append(np.where(sgn[:, None] > 0, A, B)); E.append(np.where(sgn[:, None] > 0, B, A))
        if not hasattr(crossings, 'cubes'): pass
        crossings._last = None
    return np.concatenate(S), np.concatenate(E), nbad


def components(Sg, Eg, xm):
    """connected components of the segment graph (nodes = cube centres)."""
    pts = np.concatenate([Sg, Eg])
    key, inv = np.unique(np.round(pts, 9), axis=0, return_inverse=True)
    inv = inv.ravel(); m = len(Sg)
    G = coo_matrix((np.ones(m), (inv[:m], inv[m:])), shape=(len(key), len(key)))
    nc, lab = connected_components(G, directed=False)
    seglab = lab[inv[:m]]
    deg = np.bincount(inv, minlength=len(key))
    return nc, seglab, int((deg > 2).sum()), int((deg % 2 == 1).sum())


def gauss_link(S1, E1, S2, E2, chunk=500):
    """exact linking of two closed oriented segment sets (sum of segment-pair solid angles / 4 pi)."""
    tot = 0.0
    for i in range(0, len(S1), chunk):
        a0 = S1[i:i + chunk, None, :]; a1 = E1[i:i + chunk, None, :]
        b0 = S2[None]; b1 = E2[None]
        # Klenin-Langowski: signed solid angle of quadrilateral (r13, r14, r24, r23)
        r13 = b0 - a0; r14 = b1 - a0; r23 = b0 - a1; r24 = b1 - a1
        def unit(v): return v / np.linalg.norm(v, axis=-1, keepdims=True)
        n1 = unit(np.cross(r13, r14)); n2 = unit(np.cross(r14, r24)); n3 = unit(np.cross(r24, r23)); n4 = unit(np.cross(r23, r13))
        cl = lambda v: np.clip(v, -1, 1)
        om = (np.arcsin(cl((n1 * n2).sum(-1))) + np.arcsin(cl((n2 * n3).sum(-1))) + np.arcsin(cl((n3 * n4).sum(-1)))
              + np.arcsin(cl((n4 * n1).sum(-1))))
        s = np.sign((np.cross(b1 - b0, a1 - a0) * r13).sum(-1))
        om = np.nan_to_num(om * s)
        tot += om.sum()
    return tot / (4 * np.pi)


def analyse(path, points=None):
    d = np.load(path); n = d['n'].astype(np.float64); x = d['x'].astype(np.float64)
    xm = 0.5 * (x[1:] + x[:-1])
    points = points or {'S (-e3)': (0, 0, -1), 'q1 (+e1)': (1, 0, 0), 'q2 (+e2)': (0, 1, 0), 'q3 (n3=-0.5)': (0.866, 0, -0.5)}
    print(f'== {path}  step {int(d["step"]) if "step" in d.files else "-"}')
    P = {}
    for name, p in points.items():
        S, E, nbad = crossings(n, x, p)
        nc, lab, nbr, nodd = components(S, E, xm)
        sizes = np.bincount(lab, minlength=nc)
        order = np.argsort(sizes)[::-1]
        comps = [(S[lab == c], E[lab == c]) for c in order]
        desc = []
        for (s, e) in comps[:6]:
            mid = 0.5 * (s + e); L = np.linalg.norm(e - s, axis=1).sum()
            r = np.hypot(mid[:, 0], mid[:, 1])
            desc.append(f'[seg {len(s)} len {L:.1f} cen ({mid[:,0].mean():.2f},{mid[:,1].mean():.2f},{mid[:,2].mean():.2f}) '
                        f'|x| {np.linalg.norm(mid,axis=1).min():.2f}-{np.linalg.norm(mid,axis=1).max():.2f}]')
        print(f' {name}: {len(S)} crossings, {nc} components (sizes {sizes[order][:8].tolist()}), branch cubes {nbr}, '
              f'odd-degree {nodd}, rejected {nbad}')
        for t in desc: print('    ', t)
        P[name] = (S, E, comps)
        if nc >= 2:
            big = [c for c in comps if len(c[0]) >= 10]
            for i in range(len(big)):
                for j in range(i + 1, len(big)):
                    print(f'     Lk(comp{i}, comp{j}) = {gauss_link(*big[i], *big[j]):+.3f}')
    names = list(P)
    for i in range(len(names)):
        for j in range(i + 1, len(names)):
            a, b = P[names[i]], P[names[j]]
            print(f' Lk({names[i]}, {names[j]}) = {gauss_link(a[0], a[1], b[0], b[1]):+.3f}')
    return P


if __name__ == '__main__':
    for f in sys.argv[1:]:
        analyse(f)
