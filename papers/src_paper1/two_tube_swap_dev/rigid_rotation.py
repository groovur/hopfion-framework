"""Rigid (uniform) gamma_0 on the relaxed balanced V = phi field, NO pins on gamma, no relaxation: E(gamma_0).
kern' and F' are invariant under a global rotation; only the weights w' = 1 - n3'^2 (in J2a', J4') and the eps term change.
gamma_0 = pi maps n3 -> -n3 (vacuum pole <-> core pole): the completed tube exchange."""
import math, os, sys
import numpy as np, torch
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, os.path.join(HERE, '..'))
import two_tube_swap_solver as S
d = np.load(os.path.join(HERE, 'vphi_mu1.3820.npz')); mu, lam, beta = float(d['mu']), float(d['lam']), float(d['beta'])
G = S.Grid(128, R0=3.0, M=16, stretch=29.0, gamma_pins=True)
f = torch.from_numpy(d['f'])
for eps in (0.0, 0.5):
    print(f'eps {eps}:  gamma0/pi    J2a       mu*J2iso_fb   lam*J4       E          dE/E0')
    E0 = None
    for k in range(0, 17):
        g0 = math.pi * k / 16
        I = S.integrals(G, f, torch.full_like(f, g0), beta, eps=eps)
        a, b, c = float(I['J2a']), mu * float(I['J2iso_fb']), lam * float(I['J4']); E = a + b + c
        E0 = E0 or E
        print(f'        {k/16:7.4f}  {a:10.4f} {b:10.4f} {c:10.4f} {E:11.4f}  {(E-E0)/E0:+.5f}')
