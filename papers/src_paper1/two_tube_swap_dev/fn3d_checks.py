"""Diagnostics for fn3d_cyl.py gates: (1) B2 against the solver WITHOUT its f-range penalty; (2) pointwise check of the
derivative algebra against autograd of an explicit n(r, z, varphi); (3) where the phase force g_vc on the base state lives;
(4) zero-mode Rayleigh quotients on 128^2 vs 256^2 (discretisation error must fall with h)."""
import math, sys, numpy as np, torch
import fn3d_cyl as Fm
S = Fm.S; torch.set_num_threads(2)
G, f, par = Fm.load_base(); g0 = torch.zeros_like(f); R, Z = torch.meshgrid(G.r, G.z, indexing='ij')
ff, _ = G.masks(); free = ~ff
# (1)
kw = dict(eps=0.0, fb_aniso=False, mu=par['mu'], lam=par['lam'], bound=0)
Fq = f.clone().requires_grad_(True); gs, = torch.autograd.grad(S.energy(G, Fq, g0, par['beta'], **kw)[0], Fq, create_graph=True)
torch.manual_seed(1); v = torch.randn_like(f) * free * torch.exp(-((R - 3) ** 2 + Z ** 2) / 16)
Hs = torch.autograd.grad((gs * v).sum(), Fq)[0]
sec = Fm.Sector(G, f, par, 0, '+'); g, Hx = sec.grad_hvp(sec.pack(dict(uc=v))); Ug, UH = sec.unpack(g), sec.unpack(Hx)
print(f'(1) no penalty: |g_uc - g_f|/|g_f| = {float((Ug["uc"] - gs.detach())[free].norm() / gs.detach()[free].norm()):.3e}  '
      f'|H_uc v - H_f v|/|H_f v| = {float((UH["uc"] - Hs)[free].norm() / Hs[free].norm()):.3e}')
print(f'    penalty: nodes with f > pi: {int((f > math.pi).sum())}, max f - pi = {float(f.max() - math.pi):.3e}')
# (3)
m = sec.mass; gv = Ug['vc']; dens = (gv ** 2 / m) * sec.free['vc']; tot = float(dens.sum())
print(f'(3) |g_vc|_M = {tot ** .5:.4f}; share within rho < 0.5 of the core circle: {float(dens[torch.hypot(R - 3, Z) < 0.5].sum()) / tot:.4f}; '
      f'rho < 1: {float(dens[torch.hypot(R - 3, Z) < 1].sum()) / tot:.4f}; rho < 2: {float(dens[torch.hypot(R - 3, Z) < 2].sum()) / tot:.4f}; '
      f'R > 20: {float(dens[torch.hypot(R, Z) > 20].sum()) / tot:.4f}')
i = np.unravel_index(int(dens.argmax()), dens.shape); print(f'    largest at r {float(G.r[i[0]]):.3f} z {float(G.z[i[1]]):.3f}; |g_uc|_M (same sector) {float(torch.sqrt((Ug["uc"] ** 2 / m)[sec.free["uc"]].sum())):.4f}')
# (2) pointwise algebra check: one triangle-like point, explicit n(r, z, phi)
torch.manual_seed(3); mm = 2
c = torch.randn(15, dtype=torch.float64) * 0.3
def nfun(x):
    r, z, p = x[0], x[1], x[2]
    fv = 1.1 + c[0] * (r - 2) + c[1] * z
    P = torch.atan2(z, r - 3.0) + p
    q = lambda a, b, d: a + b * (r - 2) + d * z
    u = q(c[2], c[3], c[4]) * torch.cos(mm * p) + q(c[5], c[6], c[7]) * torch.sin(mm * p)
    w = q(c[8], c[9], c[10]) * torch.cos(mm * p) + q(c[11], c[12], c[13]) * torch.sin(mm * p)
    sf, cf = torch.sin(fv), torch.cos(fv)
    N = torch.stack([sf * torch.cos(P), sf * torch.sin(P), cf]) + u * torch.stack([cf * torch.cos(P), cf * torch.sin(P), -sf]) + w * torch.stack([-torch.sin(P), torch.cos(P), 0 * P])
    return N / N.norm()
x = torch.tensor([2.0, 0.7, 0.4], dtype=torch.float64); J = torch.autograd.functional.jacobian(nfun, x)
dn_ref = [J[:, 0], J[:, 1], J[:, 2] / x[0]]; n = nfun(x)
kern_ref = sum((a * a).sum() for a in dn_ref); tr = lambda a, b: (n * torch.linalg.cross(a, b)).sum()
F2_ref = tr(dn_ref[0], dn_ref[1]) ** 2 + tr(dn_ref[0], dn_ref[2]) ** 2 + tr(dn_ref[1], dn_ref[2]) ** 2
# same point through the module's formulas (copied inline from integrals())
r, z, p = x; fv = torch.tensor(1.1 + 0.0); fr, fz = c[0], c[1]; fv = 1.1 + c[0] * (r - 2) + c[1] * z
D0 = (r - 3) ** 2 + z ** 2; Pr, Pz, Pp = -z / D0, (r - 3) / D0, 1 / r; P = torch.atan2(z, r - 3.0) + p
cm, sm = torch.cos(mm * p), torch.sin(mm * p); q = lambda a, b, d: a + b * (r - 2) + d * z
uc, us, vc, vs = q(c[2], c[3], c[4]), q(c[5], c[6], c[7]), q(c[8], c[9], c[10]), q(c[11], c[12], c[13])
u, ur, uz, up = uc * cm + us * sm, c[3] * cm + c[6] * sm, c[4] * cm + c[7] * sm, mm * Pp * (-uc * sm + us * cm)
w, wr, wz, wp = vc * cm + vs * sm, c[9] * cm + c[12] * sm, c[10] * cm + c[13] * sm, mm * Pp * (-vc * sm + vs * cm)
sf, cf, sP, cP = torch.sin(fv), torch.cos(fv), torch.sin(P), torch.cos(P); o = 0 * P
n0 = torch.stack([sf * cP, sf * sP, cf]); ef = torch.stack([cf * cP, cf * sP, -sf]); eP = torch.stack([-sP, cP, o]); er = torch.stack([cP, sP, o])
Nv = n0 + u * ef + w * eP; nrm = Nv.norm(); nn = Nv / nrm; dn = []
for fa, Pa, ua, va in ((fr, Pr, ur, wr), (fz, Pz, uz, wz), (0 * fr, Pp, up, wp)):
    dN = (ef * fa + sf * eP * Pa) + ua * ef + u * (-n0 * fa + cf * eP * Pa) + va * eP - w * er * Pa
    dn.append((dN - nn * (nn * dN).sum()) / nrm)
kern = sum((a * a).sum() for a in dn); F2 = tr(dn[0], dn[1]) ** 2 + tr(dn[0], dn[2]) ** 2 + tr(dn[1], dn[2]) ** 2
print(f'(2) pointwise: kern {float(kern):.12f} / {float(kern_ref):.12f}; F2 {float(F2):.12f} / {float(F2_ref):.12f}; max |dn - ref| {max(float((a - b).abs().max()) for a, b in zip(dn, dn_ref)):.2e}')
# (4)
for base in ('vphi_mu1.3820.npz', 'vphi256_mu1.3820.npz'):
    Gb, fb, pb = Fm.load_base(base)
    for name, (m_, parity, U) in Fm.zero_modes(Gb, fb).items():
        sc = Fm.Sector(Gb, fb, pb, m_, parity, pin=False); U = {k: a * sc.free[k] for k, a in U.items()}
        print(f'(4) N {Gb.N} {name}: Rayleigh {sc.rayleigh(U)[0]:+.4e}', flush=True)
