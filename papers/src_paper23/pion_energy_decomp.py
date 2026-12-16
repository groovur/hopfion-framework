#!/usr/bin/env python3
"""
pion_energy_decomp.py -- Paper XXIII: decompose the pion-emission THROAT energy into the
forming-trefoil part and the emitted-pion (Q_H=1 twist) part, on the Brieskorn reaction family.

SETUP (same functional + grid as barrier_config / existence_saddle --reaction):
  The Brieskorn satellite-twist family  u = (a^2 + c*b^n)/a  (P18:prop:satellite_twist_family):
     n=1 -> UNKNOT  (Q_H=1)  = the PION (pure twist: Calugareanu Lk=Wr+Tw, round unknot Wr=0 => Tw=1)
     n=2 -> Hopf link (Q_H=2) = the reaction REACTANT  (reaction_doublet lambda=0)
     n=3 -> trefoil   (Q_H=3) = the reaction PRODUCT   (reaction_doublet lambda=1)
  Throat = reaction_doublet(lambda=0.40), the E_fb barrier located in reaction_fine.json.

  E_fb = (J2a + mu_fb*Integral g2/(1+beta g2)) * J4   (gate_field/Efb_diagnostics), beta=0.452, N=96,L=5.

DECOMPOSITION (the user's request): is the throat energy ~ trefoil + pion + overlap, and how much
twist energy does the Q_H=1 pion carry? Because the pion is pure twist, its ENTIRE E_fb is twist energy.

CAVEATS: E_fb is a PRODUCT (K_fb*J4), so additivity across objects is only approximate (exact only
for well-separated supports; the throat is where they overlap). E_fb is dimensionful (not scale-
invariant), so the pion's value depends on its construction SIZE -- reported with a construction spread.
Q_H is resolution-gated at N=96 (reads ~0.96/1.9/2.77 for 1/2/3). Magnitude is solver-units,
calibration-gated; the RATIOS (pion share of the throat) are the robust output. Prescribed path.

Writes only src_paper23/data/pion_energy_decomp.json.
"""
import os, json
import numpy as np, sys
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from knotted_map import s3_coords
from barrier_config import reaction_doublet
from validation import gate_field
from rational_map_ic import rational_map_doublet

HERE = os.path.dirname(os.path.abspath(__file__))
OUT  = os.path.join(HERE, 'data', 'pion_energy_decomp.json')
N, L, BETA = 96, 5.0, 0.452

def main():
    ax = np.linspace(-L, L, N); h = ax[1]-ax[0]
    X, Y, Z = np.meshgrid(ax, ax, ax, indexing='ij')
    a, b = s3_coords(X, Y, Z)
    def nrm(Z1, Z2):
        m = np.sqrt(np.abs(Z1)**2 + np.abs(Z2)**2) + 1e-30
        return Z1/m, Z2/m
    def ev(z1, z2):
        g = gate_field(z1, z2, h, beta=BETA)
        return dict(QH=float(g['QH']), E_fb=float(g['E_fb']), V=float(g['V']),
                    J4_over_J2a=float(g['J4_over_J2a']))

    # the four configurations on the SAME family + functional
    pion   = ev(*nrm(a, a**2 + b))                 # n=1 Brieskorn member (Q_H=1 pion, same family)
    hopf   = ev(*reaction_doublet(X, Y, Z, 0.00))  # n=2 Hopf link (reactant, Q_H=2)
    throat = ev(*reaction_doublet(X, Y, Z, 0.40))  # the E_fb barrier (transition state)
    tref   = ev(*reaction_doublet(X, Y, Z, 1.00))  # n=3 trefoil (product, Q_H=3)

    # pion construction spread (E_fb is size-dependent): alternatives
    pion_alt = dict(brieskorn_a2_3b=ev(*nrm(a, a**2 + 3*b))['E_fb'],
                    rational_A11=ev(*rational_map_doublet(X, Y, Z, 1, 1))['E_fb'])

    E = {k: v['E_fb'] for k, v in dict(pion=pion, hopf=hopf, throat=throat, tref=tref).items()}

    print("="*90)
    print(f"  PION-EMISSION ENERGY DECOMPOSITION  (Brieskorn family, N={N} L={L} beta={BETA})")
    print("="*90)
    print(f"  {'configuration':30s} {'Q_H':>6} {'E_fb (x1e6)':>12}")
    for name, g in [('pion  (n=1, Q_H=1, pure twist)', pion),
                    ('Hopf link (n=2, Q_H=2) reactant', hopf),
                    ('THROAT (lambda*=0.40) TS', throat),
                    ('trefoil (n=3, Q_H=3) product', tref)]:
        print(f"  {name:30s} {g['QH']:>6.2f} {g['E_fb']/1e6:>12.4f}")

    # --- decomposition of the throat energy ---
    add = tref['E_fb'] + pion['E_fb']
    resid = throat['E_fb'] - add
    print("\n  THROAT (transition state) energy decomposition:")
    print(f"    E_fb(throat)                       = {throat['E_fb']/1e6:7.4f}")
    print(f"    E_fb(trefoil, forming knot)        = {tref['E_fb']/1e6:7.4f}   ({100*tref['E_fb']/throat['E_fb']:4.1f}% of throat)")
    print(f"    E_fb(pion, Q_H=1 TWIST energy)     = {pion['E_fb']/1e6:7.4f}   ({100*pion['E_fb']/throat['E_fb']:4.1f}% of throat)")
    print(f"    trefoil + pion                     = {add/1e6:7.4f}")
    print(f"    residual (overlap/binding)         = {resid/1e6:7.4f}   ({100*resid/throat['E_fb']:+4.1f}% of throat)")

    # --- reaction energy balance ---
    print("\n  REACTION ENERGY BALANCE (solver units, x1e6):")
    abs_dE = tref['E_fb'] - (hopf['E_fb'] + pion['E_fb'])   # T(2,2)+pi -> T(2,3)
    emi_dE = (tref['E_fb'] + pion['E_fb']) - 2*hopf['E_fb']  # T(2,2)+T(2,2) -> T(2,3)+pi
    print(f"    absorption  T(2,2)+pi -> T(2,3):  dE = E(tref) - E(Hopf) - E(pion) = {abs_dE/1e6:+.4f}")
    print(f"    emission  2 T(2,2) -> T(2,3)+pi:  dE = E(tref)+E(pion) - 2 E(Hopf) = {emi_dE/1e6:+.4f}")
    print(f"    barrier over the trefoil (TS - product) = {(throat['E_fb']-tref['E_fb'])/1e6:+.4f}")
    print(f"    barrier over the reactant (TS - Hopf)   = {(throat['E_fb']-hopf['E_fb'])/1e6:+.4f}")

    print("\n  pion construction spread (E_fb size-dependence, x1e6):")
    print(f"    a^2+b (used) {pion['E_fb']/1e6:.4f} | a^2+3b {pion_alt['brieskorn_a2_3b']/1e6:.4f} "
          f"| rational A_11 {pion_alt['rational_A11']/1e6:.4f}")
    print("\n  => the Q_H=1 pion carries real TWIST energy (all of its E_fb, since Wr=0 => Tw=1);")
    print("     the throat ~ trefoil + pion + small overlap. Magnitudes solver-units (calibration-gated);")
    print("     the pion's SHARE of the throat is the robust output. q_pol/lambda NOT a physical time.")

    out = dict(meta=dict(N=N, L=L, beta=BETA, pion_construction='a^2+b (Brieskorn n=1)',
                         note='prescribed Brieskorn family; E_fb product so additivity approximate; '
                              'magnitude solver-units/calibration-gated; ratios are the robust output'),
               configs=dict(pion=pion, hopf=hopf, throat=throat, trefoil=tref),
               decomposition=dict(throat=throat['E_fb'], trefoil=tref['E_fb'], pion=pion['E_fb'],
                                  trefoil_plus_pion=add, residual=resid,
                                  pion_share_of_throat=pion['E_fb']/throat['E_fb']),
               balance=dict(absorption_dE=abs_dE, emission_dE=emi_dE,
                            barrier_over_trefoil=throat['E_fb']-tref['E_fb']),
               pion_construction_spread=pion_alt)
    with open(OUT, 'w') as fh:
        json.dump(out, fh, indent=2)
    print(f"\n  saved -> {os.path.relpath(OUT, HERE)}")

if __name__ == '__main__':
    main()
