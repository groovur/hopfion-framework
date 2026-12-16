"""Sparse assembly of the gamma-Hessian at gamma = 0 (and of the gamma mass and inner-volume matrices) from per-triangle
second derivatives, for fast, accurate shift-invert eigen-solves. Each triangle's density depends on its three node values
through (value, d/dr, d/dz) = L (g_a, g_b, g_c); the per-triangle 3x3 block is L^T D L, with D the second derivatives of the
Phi-averaged density in (gamma, gamma_r, gamma_z) at gamma = 0 (exact, by autograd; the triangle sum is separable).
Matrices returned on the free gamma nodes:
  H : Hessian of E;  Mm : consistent mass of int gamma^2 dvol (P1, centroid);  C : Hessian of the inner-tube volume
  V_in = int <(1 - n3')/2> dvol (its gamma-gradient vanishes at gamma = 0; second derivative = <cos f>/2 locally)."""
import numpy as np, torch, scipy.sparse as sps
import two_tube_swap_solver as S

TRI = [((0, 1, 3), (2 / 3, 1 / 3)), ((0, 3, 2), (1 / 3, 2 / 3)), ((0, 1, 2), (1 / 3, 1 / 3)), ((1, 3, 2), (2 / 3, 2 / 3))]


def _L(kind, hr, hz):
    """Map (g_a, g_b, g_c, g_e) corner values -> (centroid value, d/dr, d/dz) for triangle kind; returns 3 x 4 coefficient arrays."""
    z = np.zeros_like(hr); o = np.ones_like(hr)
    val = [o / 3 if k in TRI[kind][0] else z for k in range(4)]
    if kind == 0:   d_r = [-1 / hr, 1 / hr, z, z];      d_z = [z, -1 / hz, z, 1 / hz]
    elif kind == 1: d_r = [z, z, -1 / hr, 1 / hr];      d_z = [-1 / hz, z, 1 / hz, z]
    elif kind == 2: d_r = [-1 / hr, 1 / hr, z, z];      d_z = [-1 / hz, z, 1 / hz, z]
    else:           d_r = [z, z, -1 / hr, 1 / hr];      d_z = [z, -1 / hz, z, 1 / hz]
    return np.stack([np.stack(val), np.stack(d_r), np.stack(d_z)])      # (3, 4, cells)


def assemble(G, f, beta, eps=0.0, fb_aniso=False):
    N = G.N
    hr, hz = (x.numpy() for x in torch.meshgrid(G.hr, G.hz, indexing='ij'))
    ii, jj = np.meshgrid(np.arange(N - 1), np.arange(N - 1), indexing='ij')
    corner = [ii * N + jj, (ii + 1) * N + jj, ii * N + jj + 1, (ii + 1) * N + jj + 1]
    rows, cols, hv, mv, cv = [], [], [], [], []
    for kind, piece in enumerate(S.p1_pieces(G, f, torch.zeros_like(f))):
        fv, _, fr, fz, _, _, rc, zc, vol = piece
        a = [torch.zeros_like(fv, requires_grad=True) for _ in range(3)]   # gamma, gamma_r, gamma_z at the centroid
        d = S._densities(fv, a[0], fr, fz, a[1], a[2], rc, zc, G.R0, G.Phi0, beta, True, eps, 0.0, fb_aniso)
        e = (d['J2a'] + S.MU * d['J2iso_fb'] + S.LAM * d['J4']) * vol
        D = np.zeros((3, 3) + fv.shape)
        g1 = torch.autograd.grad(e.sum(), a, create_graph=True)
        for p in range(3):
            g2 = torch.autograd.grad(g1[p].sum(), a, retain_graph=True, allow_unused=True)
            for q in range(3):
                D[p, q] = 0 if g2[q] is None else g2[q].detach().numpy()
        cosf = np.cos(fv.detach().numpy()); v = vol.numpy()
        Dm = np.zeros_like(D); Dm[0, 0] = 2 * v                        # gamma^2 dvol  -> second derivative 2 vol (factor 1/2 below)
        Dc = np.zeros_like(D); Dc[0, 0] = cosf / 2 * v                  # V_in second derivative in uniform gamma: <cos f>/2 per dvol
        L = _L(kind, hr, hz)                                            # (3, 4, cells)
        for A, out in ((D, hv), (Dm / 2, mv), (Dc, cv)):
            blk = np.einsum('pk...,pq...,ql...->kl...', L, A, L)          # (4, 4, cells)
            out.append(blk)
        for k in range(4):
            for l in range(4):
                rows.append(corner[k].ravel()); cols.append(corner[l].ravel())
    rows = np.concatenate(rows); cols = np.concatenate(cols)
    mats = []
    for blocks in (hv, mv, cv):
        vals = np.concatenate([b[k, l].ravel() for b in blocks for k in range(4) for l in range(4)])
        mats.append(sps.coo_matrix((vals, (rows, cols)), shape=(N * N, N * N)).tocsr())
    _, fg = G.masks(); free = (~fg).numpy().ravel()
    idx = np.where(free)[0]
    return [m[idx][:, idx] for m in mats] + [idx]


def count_below(A, Mm, sigma):
    """Number of eigenvalues of A v = lam Mm v below sigma (Sylvester inertia): negative pivots of an LDL^T-type
    factorisation of A - sigma Mm (symmetric mode, no row pivoting)."""
    from scipy.sparse.linalg import splu
    lu = splu((A - sigma * Mm).tocsc(), permc_spec='MMD_AT_PLUS_A', diag_pivot_thresh=0.0,
              options=dict(SymmetricMode=True))
    return int((lu.U.diagonal() < 0).sum())


def lowest_eig(A, Mm, lo=-1e4, hi=1e3, tol=1e-7, k=1):
    """Guaranteed lowest eigenvalue (and vector) of A v = lam Mm v: bracket by inertia counts, bisect, then refine the
    eigenpair by shift-invert just below the bracket."""
    from scipy.sparse.linalg import eigsh
    while count_below(A, Mm, lo) > 0:                                    # widen until the bracket is below the spectrum
        lo *= 10.0
        if lo < -1e12:
            raise ValueError('spectrum unbounded below?')
    while count_below(A, Mm, hi) == 0:                                  # widen until the bracket contains an eigenvalue
        hi = hi * 10.0 if hi > 0 else 1.0
        if hi > 1e12:
            raise ValueError('no eigenvalue below 1e12')
    while hi - lo > tol * max(1.0, abs(hi)):
        mid = 0.5 * (lo + hi)
        if count_below(A, Mm, mid) >= 1: hi = mid
        else: lo = mid
    vals, vecs = eigsh(A, k=k, M=Mm, sigma=lo - 1e-6 * max(1.0, abs(lo)), which='LM')
    o = np.argsort(vals)
    return vals[o], vecs[:, o]


def assemble_weighted(G, f, beta, rho0, eps=0.0, fb_aniso=False, c_rho0=False):
    """As assemble(), plus density weighting (author 2026-10-29): inertia M = int (rho0 <1 - n1'^2> + <e (1 - n1'^2)>) gamma^2 dvol
    (e = local energy density, mass-as-geometry; rho0 = background structured-vacuum density), and the density-weighted inner-
    tube mass constraint C = second variation of int <e (1 - n3')/2> dvol in (gamma, gamma_r, gamma_z) (full, by autograd)."""
    N = G.N
    hr, hz = (x.numpy() for x in torch.meshgrid(G.hr, G.hz, indexing='ij'))
    ii, jj = np.meshgrid(np.arange(N - 1), np.arange(N - 1), indexing='ij')
    corner = [ii * N + jj, (ii + 1) * N + jj, ii * N + jj + 1, (ii + 1) * N + jj + 1]
    rows, cols, blocks = [], [], {'H': [], 'M': [], 'C': []}
    for kind, piece in enumerate(S.p1_pieces(G, f, torch.zeros_like(f))):
        fv, _, fr, fz, _, _, rc, zc, vol = piece
        a = [torch.zeros_like(fv, requires_grad=True) for _ in range(3)]
        d = S._densities(fv, a[0], fr, fz, a[1], a[2], rc, zc, G.R0, G.Phi0, beta, True, eps, 0.0, fb_aniso)
        v = vol.numpy(); L = _L(kind, hr, hz)
        for key, dens in (('H', (d['J2a'] + S.MU * d['J2iso_fb'] + S.LAM * d['J4']) * vol), ('C', ((rho0 * d['inner_0'] if c_rho0 else 0) + d['e_inner']) * vol)):
            D = np.zeros((3, 3) + fv.shape)
            g1 = torch.autograd.grad(dens.sum(), a, create_graph=True)
            for p in range(3):
                g2 = torch.autograd.grad(g1[p].sum(), a, retain_graph=True, allow_unused=True)
                for q in range(3):
                    D[p, q] = 0 if g2[q] is None else g2[q].detach().numpy()
            blocks[key].append(np.einsum('pk...,pq...,ql...->kl...', L, D, L))
        wI = (rho0 * d['inert_0'] + d['inert_e']).detach().numpy() * v
        Dm = np.zeros((3, 3) + fv.shape); Dm[0, 0] = wI
        blocks['M'].append(np.einsum('pk...,pq...,ql...->kl...', L, Dm, L))
        for k in range(4):
            for l in range(4):
                rows.append(corner[k].ravel()); cols.append(corner[l].ravel())
    rows = np.concatenate(rows); cols = np.concatenate(cols)
    _, fg = G.masks(); idx = np.where((~fg).numpy().ravel())[0]
    out = {}
    for key, bl in blocks.items():
        vals = np.concatenate([b[k, l].ravel() for b in bl for k in range(4) for l in range(4)])
        m = sps.coo_matrix((vals, (rows, cols)), shape=(N * N, N * N)).tocsr()[idx][:, idx]
        out[key] = (m + m.T) / 2
    return out['H'], out['M'], out['C'], idx
