"""Two-tube Hopfion with the swap (mixing) angle: axisymmetric (r, z >= 0) solver.

Field (proof/ layer 13, node mixing_angle_field -- EXPLORATORY):
    n' = R1(gamma(r, z)) n,   n = (sin f cos Phi, sin f sin Phi, cos f),   Phi = chi + varphi,
    R1 = rotation about n1 by +gamma, so n3' = cos(gamma) cos f + sin(gamma) sin f sin Phi.
gamma = 0 is layer 10's one-profile field; gamma = pi exchanges the two tubes (layer 13 swap_is_tube_exchange).

Energy (sum form, layer 12):  E = J2a' + mu * J2iso_fb' + lam * J4'
    kern' = |d n'|^2,  w' = 1 - n3'^2  (two-tube weight, = sin^2 f at gamma = 0)
    J2a'      = int w'^2 kern'
    J2iso_fb' = int kern' / (1 + beta kern')          (layer 1 feedback on the actual field n')
    J4'       = int w' sum_{i<j} F'_ij^2,   F'_ij = n' . (d_i n' x d_j n')
Every density depends on varphi through Phi; the varphi integral is done by an M-point trapezoid in Phi (exact for the
polynomial terms once M exceeds their trig degree; exponentially convergent for the feedback term).

Inputs (Paper I, NOT derived in the proof graph): mu = 3 - phi, lam = phi^6; beta free (scan variable).
Boundary conditions: f = 0 on the axis row, far r row, far z row; f = pi at the core node (iR0, 0) (layer 10);
gamma = 0 on the far r and z rows (no far-field interaction); gamma free on the axis and on z = 0 (natural Neumann).
z = 0 is a mirror plane (f, gamma even in z).

Stencils:
    'central' -- Paper I's np.gradient stencil and cell-volume weights (fn_hopfion_solver.py l.110-120, 256-280);
                 kept only as an evaluator, to reproduce numbers on the stored field. Has the checkerboard null mode.
    'p1'      -- linear triangle elements, both diagonal splits of every cell averaged, one-point (centroid) rule.
                 No zero-energy checkerboard/hourglass mode (gate_stencil).
    'q1'      -- bilinear square elements, 2x2 Gauss quadrature (full integration: no hourglass mode). No diagonal split, so a
                 different directional bias from 'p1': used to test whether features aligned with the grid are lattice-pinned.
"""
import math

import numpy as np
import torch

torch.set_default_dtype(torch.float64)
PHI = (1 + 5 ** 0.5) / 2
MU, LAM = 3 - PHI, PHI ** 6


class Grid:
    def __init__(self, N=256, h=0.12, R0=3.0, M=16, axis_node=False, stretch=None, gamma_pins=False):
        """axis_node=False: Paper I's grid r_i = h(i + 1/2), pin at iR0 = round(R0/h) - 1 (r = 2.94 at h = 0.12), used for the
        central-stencil gate. axis_node=True: r_i = h i (the axis is a node), pin at iR0 = round(R0/h), exactly at R0 when
        R0/h is an integer, so the core circle sits on a node on every level of a factor-2 hierarchy (p1 runs).
        stretch=a: compactified nodes r_i = a xi_i/(1 - xi_i), xi_i = i/N (same map for z); spacing a/N at the axis, growing
        outward; the last node is at a(N-1), effectively infinity. a is adjusted so that R0 is exactly a node.
        gamma_pins=True: gamma = 0 also on the axis row and at the core pin (where f is pinned), as agreed 2026-10-27."""
        self.N, self.R0, self.M, self.axis_node, self.stretch, self.gamma_pins = N, R0, M, axis_node, stretch, gamma_pins
        if stretch is not None:
            xi = torch.arange(N, dtype=torch.float64) / N
            i0 = int(round(N * R0 / (stretch + R0)))                     # node nearest R0 for the requested a
            a = R0 * (1 - i0 / N) / (i0 / N)                              # adjust a so that r_{i0} = R0 exactly
            self.a = a
            self.r = a * xi / (1 - xi)
            self.z = self.r.clone()
            self.iR0 = i0
            self.h = float(self.r[1] - self.r[0])
        else:
            self.h = h
            self.r = h * torch.arange(N, dtype=torch.float64) if axis_node else h * (torch.arange(N) + 0.5)
            self.z = h * torch.arange(N, dtype=torch.float64)
            self.iR0 = int(round(R0 / h)) if axis_node else max(1, int(round(R0 / h)) - 1)
        self.hr = self.r[1:] - self.r[:-1]
        self.hz = self.z[1:] - self.z[:-1]
        self.Phi0 = 2 * math.pi * torch.arange(M) / M                 # quadrature offsets in varphi (Phi = chi + varphi)

    def masks(self):
        N = self.N
        fixed_f = torch.zeros(N, N, dtype=torch.bool)
        fixed_f[0, :] = fixed_f[-1, :] = fixed_f[:, -1] = True
        fixed_f[self.iR0, 0] = True
        fixed_g = torch.zeros(N, N, dtype=torch.bool)
        fixed_g[-1, :] = fixed_g[:, -1] = True
        if self.gamma_pins:
            fixed_g[0, :] = True
            fixed_g[self.iR0, 0] = True
        return fixed_f, fixed_g

    def apply_bc(self, f, g):
        ff, fg = self.masks()
        f = torch.where(ff, torch.zeros_like(f), f)
        f = f.clone(); f[self.iR0, 0] = math.pi
        g = torch.where(fg, torch.zeros_like(g), g)
        return f, g


def _densities(f, g, fr, fz, gr, gz, r, z, R0, Phi0, beta, weights=True, eps=0.0, alpha=0.0, fb_aniso=False, sig=None,
               rho_env=0.0):
    """Pointwise densities averaged over Phi. All inputs broadcastable arrays at the quadrature points (r, z).
    sig: the smoothed feedback medium at the quadrature points (option B, author 2026-11-06); None = Paper I's local
    feedback 1/(1 + beta kern). With sig the denominators are 1/(1 + beta sig); 'vir'/'J2a_vir' keep the local form (the
    Derrick formula is not valid for the nonlocal medium)."""
    D0 = (r - R0) ** 2 + z ** 2 + 1e-14
    cr, cz = -z / D0, (r - R0) / D0                                  # grad chi
    chi = torch.atan2(z, r - R0)
    P = (chi[..., None] + Phi0)                                      # Phi = chi + varphi, varphi on the quadrature
    f_, g_ = f[..., None], g[..., None]
    sf, cf, sP, cP, sg, cg = torch.sin(f_), torch.cos(f_), torch.sin(P), torch.cos(P), torch.sin(g_), torch.cos(g_)
    # n = (sf cP, sf sP, cf);  m = R1(g) n = (sf cP, cg sf sP - sg cf, sg sf sP + cg cf)
    m = torch.stack([sf * cP, cg * sf * sP - sg * cf, sg * sf * sP + cg * cf])
    m_f = torch.stack([cf * cP, cg * cf * sP + sg * sf, sg * cf * sP - cg * sf])
    m_P = torch.stack([-sf * sP, cg * sf * cP, sg * sf * cP])
    m_g = torch.stack([torch.zeros_like(P), -sg * sf * sP - cg * cf, cg * sf * sP - sg * cf])
    ex = lambda a: a[..., None]
    d_r = m_f * ex(fr) + m_g * ex(gr) + m_P * ex(cr)
    d_z = m_f * ex(fz) + m_g * ex(gz) + m_P * ex(cz)
    d_p = m_P * ex(1 / r)                                            # (1/r) d/dvarphi
    kern = (d_r * d_r).sum(0) + (d_z * d_z).sum(0) + (d_p * d_p).sum(0)
    trip = lambda a, b: (m * torch.cross(a, b, dim=0)).sum(0)
    F2 = trip(d_r, d_z) ** 2 + trip(d_r, d_p) ** 2 + trip(d_z, d_p) ** 2
    w = (1 - m[2] ** 2) if weights else torch.ones_like(kern)
    w2a = w * w
    if eps:
        # icosahedral weight (author 2026-10-28, option A): w'^2 + eps (1 - I6(R3(alpha) n')), with the A5 invariant
        # I6 = P6(n3) + (21/8) Re[(n1 + i n2)^5 n3] (5-fold axis on e3); 1 - I6 >= 0, zero on all 12 five-fold axes.
        # alpha = azimuth of the swap axis relative to the pentagon (enters only through the D5 part).
        x3 = m[2]
        P6 = (231 * x3 ** 6 - 315 * x3 ** 4 + 105 * x3 ** 2 - 5) / 16
        c5 = torch.complex(m[0], m[1]) ** 5 * complex(math.cos(5 * alpha), math.sin(5 * alpha))
        w2a = w2a + eps * (1 - (P6 + 21 / 8 * c5.real * x3))
    vir = kern * (1 + 3 * beta * kern) / (1 + beta * kern) ** 2
    rho = kern if sig is None else sig[..., None]                     # what the feedback responds to
    if rho_env:
        # uniform environment density (author 2026-11-09): the feedback responds to the knot's own local kern PLUS the
        # background it sits in (a healing length >> the knot). 'vir'/'J2a_vir' are then not the dilation derivative;
        # use derrick_env().
        rho = rho + rho_env
    if fb_aniso:
        # density feedback on the anisotropic term (author 2026-10-29; Paper I S_eff = S(theta)/(1 + beta rho), P1:eq:Seff):
        # J2a' = int w2a kern/(1 + beta kern); its dilation (Derrick) derivative is int w2a kern(1 + 3 beta kern)/(1 + beta kern)^2
        J2a_d, J2a_vir = w2a * kern / (1 + beta * rho), w2a * vir
    else:
        J2a_d, J2a_vir = w2a * kern, w2a * kern
    fb_d = kern / (1 + beta * rho)
    e_pt = J2a_d + MU * fb_d + LAM * w * F2                               # local energy density per Phi (mass-as-geometry)
    out = {'kern': kern, 'J2a': J2a_d, 'J4': w * F2, 'J2iso_fb': fb_d,
           'vir': vir, 'J2a_vir': J2a_vir, 'w': w, 'F2': F2,
           'e': e_pt, 'e_inner': e_pt * (1 - m[2]) / 2, 'inner_0': (1 - m[2]) / 2,                     # density-weighted inner-tube mass density
           'inert_0': 1 - m[0] ** 2, 'inert_e': e_pt * (1 - m[0] ** 2)}     # gamma inertia weights: |d_t n'|^2 = gdot^2 (1 - n1'^2)
    return {k: v.mean(-1) for k, v in out.items()}


def integrals(grid, f, g, beta, stencil='p1', weights=True, eps=0.0, alpha=0.0, fb_aniso=False, xi=0.0, rho_env=0.0):
    """Return dict of the integrals J2a, J2iso, J2iso_fb, J4 (Phi-averaged, mirror-doubled) and the density maps.
    xi > 0 (P1 only): the feedback responds to the medium sigma, (1 - xi^2 lap) sigma = kern (option B, author 2026-11-06)."""
    h, R0 = grid.h, grid.R0
    if xi and xi > 0:
        assert not rho_env, 'rho_env is implemented for local feedback only'
        return _integrals_medium(grid, f, g, beta, weights, eps, alpha, fb_aniso, xi)
    if stencil == 'central':
        r, z = torch.meshgrid(grid.r, grid.z, indexing='ij')
        fr, fz = torch.gradient(f, spacing=h, dim=0)[0], torch.gradient(f, spacing=h, dim=1)[0]
        gr, gz = torch.gradient(g, spacing=h, dim=0)[0], torch.gradient(g, spacing=h, dim=1)[0]
        fz = fz.clone(); fz[:, 0] = 0; gz = gz.clone(); gz[:, 0] = 0
        vol = 2 * math.pi * 2 * r * h ** 2
        vol = vol.clone(); vol[:, 0] *= 0.5
        d = _densities(f, g, fr, fz, gr, gz, r, z, R0, grid.Phi0, beta, weights, eps, alpha, fb_aniso, rho_env=rho_env)
        tot = {k: (d[k] * vol).sum() for k in ('J2a', 'J4', 'J2iso_fb', 'kern', 'vir', 'J2a_vir', 'e_inner', 'inner_0')}
    else:
        tot = {k: 0.0 for k in ('J2a', 'J4', 'J2iso_fb', 'kern', 'vir', 'J2a_vir', 'e_inner', 'inner_0')}
        for fv, gv, fr, fz, gr, gz, rc, zc, vol in (q1_pieces if stencil == 'q1' else p1_pieces)(grid, f, g):
            d = _densities(fv, gv, fr, fz, gr, gz, rc, zc, R0, grid.Phi0, beta, weights, eps, alpha, fb_aniso, rho_env=rho_env)
            for k in tot:
                tot[k] = tot[k] + (d[k] * vol).sum()
    return {'J2a': tot['J2a'], 'J2iso': tot['kern'], 'J2iso_fb': tot['J2iso_fb'], 'J4': tot['J4'],
            'Jvir': tot['vir'], 'J2a_vir': tot['J2a_vir'],
            'K_e': tot['e_inner'], 'K_0': tot['inner_0']}   # inner-tube mass int <e (1-n3')/2>, inner volume int <(1-n3')/2>   # Jvir = int kern (1 + 3 beta kern)/(1 + beta kern)^2: layer 12 fixed-beta Derrick balance


def p1_pieces(grid, f, g):
    """The four triangles of the two diagonal splits of every cell: (value, value, d/dr, d/dz for f and g, centroid, weight).
    Corners a = (i,j), b = (i+1,j), c = (i,j+1), e = (i+1,j+1); cell sides hr_i, hz_j (non-uniform allowed);
    weight = 2 pi r_c x area hr hz/2 x mirror 2 x split 1/2."""
    cor = lambda u: (u[:-1, :-1], u[1:, :-1], u[:-1, 1:], u[1:, 1:])
    (a, b, c, e), (ga, gb, gc, ge) = cor(f), cor(g)
    hr, hz = torch.meshgrid(grid.hr, grid.hz, indexing='ij')
    r0, z0 = torch.meshgrid(grid.r[:-1], grid.z[:-1], indexing='ij')
    tris = [((0, 1, 3), lambda A, B, C, E: ((B - A) / hr, (E - B) / hz), (2 / 3, 1 / 3)),     # a b e
            ((0, 3, 2), lambda A, B, C, E: ((E - C) / hr, (C - A) / hz), (1 / 3, 2 / 3)),     # a e c
            ((0, 1, 2), lambda A, B, C, E: ((B - A) / hr, (C - A) / hz), (1 / 3, 1 / 3)),     # a b c
            ((1, 3, 2), lambda A, B, C, E: ((E - C) / hr, (E - B) / hz), (2 / 3, 2 / 3))]     # b e c
    F_, G_ = (a, b, c, e), (ga, gb, gc, ge)
    for idx, grad, off in tris:
        fv = sum(F_[k] for k in idx) / 3; gv = sum(G_[k] for k in idx) / 3
        fr, fz = grad(*F_); gr, gz = grad(*G_)
        rc, zc = r0 + off[0] * hr, z0 + off[1] * hz
        yield fv, gv, fr, fz, gr, gz, rc, zc, 2 * math.pi * 2 * rc * (hr * hz / 2) * 0.5


# ------------------------------------------------------------------ option B: the smoothed feedback medium (author 2026-11-06)
# The density the feedback responds to (Paper I: rho_field ~ kern) is the field's own gradient-energy density, spread over a
# healing length xi:  (1 - xi^2 lap) sigma = kern,  feedback 1/(1 + beta sigma). Sourced by the whole field (both tubes
# jointly); xi -> 0 is Paper I's local feedback (integrals() then skips this path entirely).
_TRI = [(0, 1, 3), (0, 3, 2), (0, 1, 2), (1, 3, 2)]                  # p1_pieces' triangles over the corners (a, b, c, e)
_OFF = [(0, 0), (1, 0), (0, 1), (1, 1)]                               # (i, j) offsets of a, b, c, e
_SMOOTH = {}


def _to_node(cell, k):
    """an (N-1, N-1) cell array placed at corner k of every cell, as an (N, N) array (differentiable)"""
    di, dj = _OFF[k]
    return torch.nn.functional.pad(cell, (dj, 1 - dj, di, 1 - di))


def _smoother(grid, xi):
    """A = V + xi^2 L for (1 - xi^2 lap) sigma = kern on the node grid: axisymmetric finite volumes (flux weight r), no flux
    through z = 0 (mirror) or the axis, sigma = 0 on the far r and z rows (eliminated symmetrically, so A stays symmetric).
    Returns (LU factorisation, V with the Dirichlet nodes zeroed)."""
    import numpy as np
    import scipy.sparse as sps
    from scipy.sparse.linalg import splu
    key = (id(grid), float(xi))
    if key in _SMOOTH:
        return _SMOOTH[key]
    r, hr, hz, N = grid.r.numpy(), grid.hr.numpy(), grid.hz.numpy(), grid.N
    dr = np.empty(N); dr[1:-1] = (hr[:-1] + hr[1:]) / 2; dr[0] = hr[0] / 2; dr[-1] = hr[-1] / 2
    dz = np.empty(N); dz[1:-1] = (hz[:-1] + hz[1:]) / 2; dz[0] = hz[0] / 2; dz[-1] = hz[-1] / 2
    rt = r.copy(); rt[0] = max(r[0], hr[0] / 4)                         # control-volume radius of the axis cell
    V = np.outer(rt * dr, dz)
    idx = np.arange(N * N).reshape(N, N)
    a = np.concatenate([idx[:-1, :].ravel(), idx[:, :-1].ravel()])
    b = np.concatenate([idx[1:, :].ravel(), idx[:, 1:].ravel()])
    c = np.concatenate([((r[:-1] + r[1:]) / 2)[:, None] * dz[None, :] / hr[:, None],
                        (rt * dr)[:, None] / hz[None, :]], axis=None)
    L = sps.coo_matrix((np.concatenate([c, c, -c, -c]), (np.concatenate([a, b, a, b]), np.concatenate([a, b, b, a]))),
                       shape=(N * N, N * N)).tocsr()
    A = sps.diags(V.ravel()) + xi ** 2 * L
    dmask = np.zeros((N, N), bool); dmask[-1, :] = True; dmask[:, -1] = True
    keep = (~dmask).ravel().astype(float)
    A = sps.diags(keep) @ A @ sps.diags(keep) + sps.diags(dmask.ravel().astype(float))
    out = (splu(A.tocsc()), V * (~dmask))
    _SMOOTH[key] = out
    return out


class _Smooth(torch.autograd.Function):
    """sigma = A^-1 (V kern); A symmetric, so the backward pass is one more solve with the same factorisation."""
    @staticmethod
    def forward(ctx, kern_node, lu, Vk):
        ctx.lu, ctx.Vk = lu, Vk
        return torch.from_numpy(lu.solve((Vk * kern_node.detach().numpy()).ravel()).reshape(kern_node.shape))

    @staticmethod
    def backward(ctx, gsig):
        y = ctx.lu.solve(gsig.detach().numpy().ravel()).reshape(gsig.shape)
        return torch.from_numpy(ctx.Vk * y), None, None


def medium(grid, f, g, beta, weights=True, eps=0.0, alpha=0.0, fb_aniso=False, xi=0.0):
    """(kern projected to the nodes, sigma at the nodes) -- for diagnostics and plots"""
    kn = 0
    for t, (fv, gv, fr, fz, gr, gz, rc, zc, vol) in enumerate(p1_pieces(grid, f, g)):
        k = _densities(fv, gv, fr, fz, gr, gz, rc, zc, grid.R0, grid.Phi0, beta, weights, eps, alpha, fb_aniso)['kern']
        for kc in _TRI[t]:
            kn = kn + _to_node(vol * k / 3, kc)
    kern_node = kn / _node_mass_cached(grid)
    if not xi:
        return kern_node, kern_node
    lu, Vk = _smoother(grid, xi)
    return kern_node, _Smooth.apply(kern_node, lu, Vk)


def _integrals_medium(grid, f, g, beta, weights, eps, alpha, fb_aniso, xi):
    _, sig = medium(grid, f, g, beta, weights, eps, alpha, fb_aniso, xi)
    sc = (sig[:-1, :-1], sig[1:, :-1], sig[:-1, 1:], sig[1:, 1:])
    tot = {k: 0.0 for k in ('J2a', 'J4', 'J2iso_fb', 'kern', 'vir', 'J2a_vir', 'e_inner', 'inner_0')}
    for t, (fv, gv, fr, fz, gr, gz, rc, zc, vol) in enumerate(p1_pieces(grid, f, g)):
        sp_ = sum(sc[k] for k in _TRI[t]) / 3
        d = _densities(fv, gv, fr, fz, gr, gz, rc, zc, grid.R0, grid.Phi0, beta, weights, eps, alpha, fb_aniso, sig=sp_)
        for k in tot:
            tot[k] = tot[k] + (d[k] * vol).sum()
    return {'J2a': tot['J2a'], 'J2iso': tot['kern'], 'J2iso_fb': tot['J2iso_fb'], 'J4': tot['J4'],
            'Jvir': tot['vir'], 'J2a_vir': tot['J2a_vir'], 'K_e': tot['e_inner'], 'K_0': tot['inner_0']}


def derrick_medium(grid, f, beta, xi, mu=MU, lam=LAM, eps=0.0, alpha=0.0, fb_aniso=False, ds=1e-4, g=None):
    """Derrick residual (dE/ds at s = 1)/(lam J4) for the smoothed medium (option B), under x -> s x with R0 -> s R0 and the
    physical constants beta, xi fixed. The dilated medium is sigma_s(x) = s^-2 tau(x/s), tau the medium at healing length xi/s,
    so E(s) = s (J2a + mu J2iso_fb)[beta/s^2, xi/s] + lam J4/s, evaluated on the ORIGINAL field and grid (central difference).
    At xi = 0 it equals derrick_residual() (checked)."""
    g = 0 * f if g is None else g

    def E(s_):
        I_ = integrals(grid, f, g, beta / s_ ** 2, 'p1', True, eps, alpha, fb_aniso, xi / s_)
        return s_ * (I_['J2a'] + mu * I_['J2iso_fb']) + lam * I_['J4'] / s_, I_
    with torch.no_grad():
        dE = (E(1 + ds)[0] - E(1 - ds)[0]) / (2 * ds)
        J4 = E(1.0)[1]['J4']
    return float(dE / (lam * J4))


def derrick_env(grid, f, beta, rho_env, mu=MU, lam=LAM, eps=0.0, alpha=0.0, fb_aniso=False, ds=1e-4, g=None, stencil='p1'):
    """Derrick residual (dE/ds at s = 1)/(lam J4) with a uniform environment density rho_env (local feedback). Under x -> s x
    the knot's kern -> kern/s^2 while rho_env is fixed, so 1 + beta (kern/s^2 + rho_env) = 1 + (beta/s^2)(kern + s^2 rho_env):
    E(s) = s (J2a + mu J2iso_fb)[beta/s^2, s^2 rho_env] + lam J4/s on the ORIGINAL field (central difference).
    At rho_env = 0 it equals derrick_residual() (checked)."""
    g = 0 * f if g is None else g

    def E(s_):
        I_ = integrals(grid, f, g, beta / s_ ** 2, stencil, True, eps, alpha, fb_aniso, 0.0, rho_env * s_ ** 2)
        return s_ * (I_['J2a'] + mu * I_['J2iso_fb']) + lam * I_['J4'] / s_, I_
    with torch.no_grad():
        dE = (E(1 + ds)[0] - E(1 - ds)[0]) / (2 * ds)
        J4 = E(1.0)[1]['J4']
    return float(dE / (lam * J4))


def q1_pieces(grid, f, g):
    """Bilinear (Q1) elements with 2x2 Gauss quadrature: in each cell (local xi, zeta in [0, 1]) the field is
    A(1-xi)(1-zeta) + B xi(1-zeta) + C(1-xi)zeta + E xi zeta, so d/dr = [(B-A)(1-zeta) + (E-C)zeta]/hr and
    d/dz = [(C-A)(1-xi) + (E-B)xi]/hz; Gauss points xi, zeta = 1/2 -+ 1/(2 sqrt3), weight 1/4 each.
    weight = 2 pi r_q x area hr hz x 1/4 x mirror 2. Same yield signature as p1_pieces."""
    cor = lambda u: (u[:-1, :-1], u[1:, :-1], u[:-1, 1:], u[1:, 1:])
    (a, b, c, e), (ga, gb, gc, ge) = cor(f), cor(g)
    hr, hz = torch.meshgrid(grid.hr, grid.hz, indexing='ij')
    r0, z0 = torch.meshgrid(grid.r[:-1], grid.z[:-1], indexing='ij')
    gp = (0.5 - 0.5 / math.sqrt(3), 0.5 + 0.5 / math.sqrt(3))
    for xi in gp:
        for ze in gp:
            w = ((1 - xi) * (1 - ze), xi * (1 - ze), (1 - xi) * ze, xi * ze)
            val = lambda A, B, C, E: w[0] * A + w[1] * B + w[2] * C + w[3] * E
            dr = lambda A, B, C, E: ((B - A) * (1 - ze) + (E - C) * ze) / hr
            dz = lambda A, B, C, E: ((C - A) * (1 - xi) + (E - B) * xi) / hz
            rq, zq = r0 + xi * hr, z0 + ze * hz
            yield (val(a, b, c, e), val(ga, gb, gc, ge), dr(a, b, c, e), dz(a, b, c, e), dr(ga, gb, gc, ge), dz(ga, gb, gc, ge),
                   rq, zq, 2 * math.pi * 2 * rq * (hr * hz) * 0.25)


def energy(grid, f, g, beta, stencil='p1', weights=True, mu=MU, lam=LAM, bound=1e4, eps=0.0, alpha=0.0, fb_aniso=False,
           bound_lower=True, xi=0.0, rho_env=0.0):
    """E = J2a + mu J2iso_fb + lam J4, plus a one-sided penalty bound * sum m_i [relu(f_i - pi)^2 + relu(-f_i)^2] that keeps f
    in [0, pi]: with Phi = chi + varphi fixed, f outside [0, pi] is the same direction as a reflected f with Phi shifted by pi,
    i.e. a phase jump between neighbouring nodes (a lattice defect, infinite energy in the continuum). Zero for f in range."""
    I = integrals(grid, f, g, beta, stencil, weights, eps, alpha, fb_aniso, xi, rho_env)
    E = (I['J2a'] if weights else 0.0) + mu * I['J2iso_fb'] + lam * I['J4']
    if bound:
        out = torch.relu(f - math.pi) ** 2 + (torch.relu(-f) ** 2 if bound_lower else 0.0)   # bound_lower=False: only f <= pi
        E = E + bound * (out * _node_mass_cached(grid)).sum()
    return E, I


_MASS = {}


def _node_mass_cached(grid):
    key = id(grid)
    if key not in _MASS:
        _MASS[key] = node_volume(grid)
    return _MASS[key]


def node_volume(grid):
    """Lumped (row-sum) mass per node for the p1 stencil: each triangle's weight shared equally by its 3 nodes."""
    N = grid.N
    m = torch.zeros(N, N)
    one = torch.ones(N, N)
    for idx, (_, _, _, _, _, _, _, _, vol) in zip([(0, 1, 3), (0, 3, 2), (0, 1, 2), (1, 3, 2)], p1_pieces(grid, one, one)):
        sl = [(slice(0, -1), slice(0, -1)), (slice(1, None), slice(0, -1)), (slice(0, -1), slice(1, None)),
              (slice(1, None), slice(1, None))]
        for k in idx:
            m[sl[k]] += vol / 3
    return m


def rational_ic(grid, C=None):
    r, z = torch.meshgrid(grid.r, grid.z, indexing='ij')
    C = 0.6 * grid.R0 if C is None else C
    f = math.pi / (1 + ((r - grid.R0) ** 2 + z ** 2) / C ** 2)
    return grid.apply_bc(f, torch.zeros_like(f))


def relax(grid, f, g, beta, relax_gamma=True, max_iter=2000, tol=1e-8, log=print, every=100, stencil='p1', precond='mass',
          monitor=None, energy_kw=None, extra=None):
    """Minimise E over the free nodes with L-BFGS (exact autodiff gradient), in variables scaled by sqrt(node mass) so
    that the r-weighted measure does not wreck the conditioning. Stops when the scaled gradient norm, relative to its
    initial value, is below tol, or after max_iter L-BFGS iterations. No snapshots, no reverting: returns the last field.
    The reported residual |grad|_M = sqrt(sum_i (dE/du_i)^2 / m_i) is the L2 norm of the Euler-Lagrange residual density."""
    ff, fg = grid.masks()
    free_f, free_g = ~ff, (~fg if relax_gamma else torch.zeros_like(fg))
    f, g = grid.apply_bc(f, g)
    m = node_volume(grid) if precond == 'mass' else node_stiffness(grid)
    sf_, sg_ = torch.sqrt(m[free_f]), torch.sqrt(m[free_g])
    yf = (f[free_f] * sf_).clone().requires_grad_(True)
    yg = (g[free_g] * sg_).clone().requires_grad_(True)
    params = [yf] + ([yg] if relax_gamma else [])
    opt = torch.optim.LBFGS(params, lr=1, max_iter=20, history_size=50, line_search_fn='strong_wolfe',
                            tolerance_grad=0, tolerance_change=0)

    def assemble():
        F = f.detach().clone().masked_scatter(free_f, yf / sf_)
        Gm = g.detach().clone()
        if relax_gamma:
            Gm = Gm.masked_scatter(free_g, yg / sg_)
        return F, Gm

    def closure():
        opt.zero_grad()
        F, Gm = assemble()
        E = energy(grid, F, Gm, beta, stencil, **(energy_kw or {}))[0]
        if extra is not None:
            E = E + extra(F, Gm)                                          # constraint penalties (stage 2)
        E.backward()
        return E

    hist, g0, done = [], None, 0
    while done < max_iter:
        E = opt.step(closure).item()
        done = opt.state[opt._params[0]]['n_iter']
        gn = torch.sqrt(sum((p.grad ** 2).sum() for p in params)).item()
        g0 = gn if g0 is None else g0
        F, Gm = assemble()
        hist.append((done, E, gn))
        if log and (len(hist) == 1 or len(hist) % max(1, every // 20) == 0):
            log(f'  iter {done:6d}  E = {E:.8f}  |grad|_M = {gn:.3e} (rel {gn / g0:.1e})  max f = {float(F.max()):.4f}  '
                f'max|gamma| = {float(Gm.abs().max()):.4f}')
        if monitor is not None and len(hist) % max(1, every // 20) == 0 and monitor(*assemble(), done):
            break
        if gn / g0 < tol or not math.isfinite(E):
            break
    F, Gm = assemble()
    return F.detach(), Gm.detach(), hist


def gamma_hessian_lowest(grid, f, beta, k=4, stencil='p1'):
    """Lowest eigenvalues of the gamma-block of the Hessian of E at gamma = 0, generalised with the lumped node mass:
    H v = lam M v. E is even in gamma (layer 13 / gate G4), so the f-gamma block vanishes at gamma = 0 and this block
    alone decides whether gamma = 0 is stable. Returns (eigenvalues, eigenvectors as fields)."""
    from scipy.sparse.linalg import LinearOperator, eigsh
    _, fg = grid.masks()
    free = ~fg
    Mn = node_volume(grid)[free]
    sM = torch.sqrt(Mn)
    nfree = int(free.sum())
    f = f.detach()

    def hvp(v):
        v = torch.from_numpy(np.asarray(v).ravel().copy()) / sM
        x = torch.zeros(nfree, requires_grad=True)
        G0 = torch.zeros_like(f).masked_scatter(free, x)
        E = energy(grid, f, G0, beta, stencil)[0]
        gx, = torch.autograd.grad(E, x, create_graph=True)
        Hv, = torch.autograd.grad(gx @ v, x)
        return (Hv / sM).numpy()

    op = LinearOperator((nfree, nfree), matvec=hvp, dtype=np.float64)
    vals, vecs = eigsh(op, k=k, which='SA', tol=1e-6, maxiter=5000)
    fields = []
    for c in range(vecs.shape[1]):
        u = torch.from_numpy(vecs[:, c]) / sM
        fields.append(torch.zeros_like(f).masked_scatter(free, u))
    return vals, fields


def prolong(coarse, grid_fine):
    """Bilinear prolongation from an N-grid to a (2N-1)-node aligned grid (fine node 2i = coarse node i), padded with the
    far-field value 0 out to grid_fine.N."""
    c = coarse[None, None]
    up = torch.nn.functional.interpolate(c, size=(2 * coarse.shape[0] - 1, 2 * coarse.shape[1] - 1), mode='bilinear',
                                         align_corners=True)[0, 0]
    out = torch.zeros(grid_fine.N, grid_fine.N)
    n = min(up.shape[0], grid_fine.N)
    out[:n, :n] = up[:n, :n]
    return out


def resample(field, r_src, z_src, grid):
    """Bilinear interpolation of a field given on nodes (r_src, z_src) onto grid's nodes; 0 outside the source box
    (the source box edge is a truncation, the relaxation then extends the wings)."""
    from scipy.interpolate import RegularGridInterpolator
    I = RegularGridInterpolator((np.asarray(r_src), np.asarray(z_src)), np.asarray(field), bounds_error=False, fill_value=0.0)
    R, Z = np.meshgrid(grid.r.numpy(), grid.z.numpy(), indexing='ij')
    return torch.from_numpy(I(np.stack([R.ravel(), Z.ravel()], 1)).reshape(R.shape))


def node_stiffness(grid):
    """Diagonal of the p1 Laplacian per node (sum over its triangles of weight x (1/hr^2 + 1/hz^2)): the variable scaling for
    preconditioned L-BFGS on stretched grids. Same energy, same minimiser; only the conditioning changes."""
    N = grid.N
    k = torch.zeros(N, N)
    one = torch.ones(N, N)
    hr, hz = torch.meshgrid(grid.hr, grid.hz, indexing='ij')
    sl = [(slice(0, -1), slice(0, -1)), (slice(1, None), slice(0, -1)), (slice(0, -1), slice(1, None)),
          (slice(1, None), slice(1, None))]
    for idx, piece in zip([(0, 1, 3), (0, 3, 2), (0, 1, 2), (1, 3, 2)], p1_pieces(grid, one, one)):
        vol = piece[-1]
        for kk in idx:
            k[sl[kk]] += vol * (1 / hr ** 2 + 1 / hz ** 2) / 3
    return k


def derrick_residual(I, mu=MU, lam=LAM):
    """Fixed-beta Derrick (dilation) residual (layer 12), general form: (J2a_vir + mu Jvir - lam J4)/(lam J4); J2a_vir = J2a
    without anisotropic feedback, = int w2a k(1 + 3 beta k)/(1 + beta k)^2 with it."""
    return float((I['J2a_vir'] + mu * I['Jvir'] - lam * I['J4']) / (lam * I['J4']))
