"""Relax the phase of the axisymmetric state: minimise E over (uc, vc) in the m = 0 '+' sector of fn3d_cyl.py
(uc even = the solver's profile freedom, vc odd in z = the phase leaving chi + varphi; core pin kept; n finite-rotated as
n = normalise(n0 + uc e_f + vc e_P), an exact parametrisation, not a linearisation). L-BFGS in mass-scaled variables.
usage: phase_relax.py [maxit=40] [base=vphi_mu1.3820.npz] [threads=2] [which=uv|v]"""
import json, math, os, sys, time
import numpy as np, torch
import fn3d_cyl as Fm
HERE = Fm.HERE
maxit = int(sys.argv[1]) if len(sys.argv) > 1 else 40
base = sys.argv[2] if len(sys.argv) > 2 else 'vphi_mu1.3820.npz'
torch.set_num_threads(int(sys.argv[3]) if len(sys.argv) > 3 else 2)
which = sys.argv[4] if len(sys.argv) > 4 else 'uv'
G, f, par = Fm.load_base(base); sec = Fm.Sector(G, f, par, 0, '+')
tag = f'phase_relax_N{G.N}_{which}'; lf = open(os.path.join(HERE, tag + '.log'), 'a'); log = lambda s: (lf.write(s + '\n'), lf.flush(), print(s, flush=True))
nu = sec.sizes[0]; y = torch.zeros(sec.n, requires_grad=True)
mask = torch.ones(sec.n); mask[:nu] = 1.0 if which == 'uv' else 0.0


def E_of(yy):
    return Fm.energy(G, f, sec.unpack(yy * mask / sec.sq), 0, par)


def report(it, t0):
    U = sec.unpack((y * mask / sec.sq).detach()); I = Fm.integrals(G, f, U, 0, par['beta'])
    g, = torch.autograd.grad(E_of(y), y)
    E = float(I['J2a'] + par['mu'] * I['J2iso_fb'] + par['lam'] * I['J4'])
    log(f'it {it:5d} E {E:.6f} dE {E - E0:+.6f} ({100 * (E - E0) / E0:+.4f}%) |grad|_M {float((g * mask).norm()):.3e} V {float(I["J2iso_fb"] / I["J2a"]):.5f} '
        f'J2a {float(I["J2a"]):.3f} muJ2 {par["mu"] * float(I["J2iso_fb"]):.3f} lamJ4 {par["lam"] * float(I["J4"]):.3f} '
        f'max|uc| {float(U["uc"].abs().max()):.4f} max|vc| {float(U["vc"].abs().max()):.4f} t {time.time() - t0:.0f}s')
    return E, U


E0 = float(E_of(y)); t0 = time.time(); log(f'base {base} which {which} E0 {E0:.6f}')
opt = torch.optim.LBFGS([y], lr=1, max_iter=20, history_size=50, line_search_fn='strong_wolfe', tolerance_grad=0, tolerance_change=0)
def closure():
    opt.zero_grad(); E = E_of(y); E.backward(); return E
it = 0; report(0, t0)
while it < maxit:
    opt.step(closure); it += 20; E, U = report(it, t0)
np.savez(os.path.join(HERE, tag + '.npz'), f=f.numpy(), uc=U['uc'].numpy(), vc=U['vc'].numpy(), r=G.r.numpy(), z=G.z.numpy(), **par)
