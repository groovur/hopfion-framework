#!/usr/bin/env python3
"""
writhe_cp_audit.py -- audit of Paper XXII's "chiral writhe + delta_CP -> CP violation" claim
=============================================================================================
Paper XXII (P22:sec:baryo, l.163-167): "A baryon is a chiral wound state (trefoil writhe +3 vs
mirror); C and CP violation are the derived WZW phase delta_CP=65.0 deg (Paper V) together with
the chiral writhe." This audits that -- NOT by inventing an interference model, but by the
symmetry bookkeeping the advisor prescribed: a chiral OBJECT is not CP-violating DYNAMICS.

THREE cheap checks (validated tools, no new physics invented):
  (1) C/P/CP symmetry table on the Q_H=3 trefoil: if CP maps the trefoil to itself with the SAME
      Q_H and E_fb (formation rate), the knot GEOMETRY carries no CP violation -> writhe is a LABEL.
  (2) Jarlskog J from Paper V's CKM angles: the rephasing-INVARIANT CP measure. If J ~ 3e-5 (SM
      size) despite sin(delta_CP)=0.91, then P22 l.175-176 ("O(1), not the limiting factor") is
      using a non-invariant (sin delta) and overstates the CP source.
  (3) Jones mirror at q5: V_mirror = conj(V) => |V| equal for both handednesses -> a single
      writhe phase is rephasable, no rate asymmetry from it alone.

C = charge conjugation (baryon->antibaryon): doublet complex conjugation u->ubar (flips Q_H, an
    INTERNAL operation, not spatial). P = spatial reflection x->-x (mirror; flips the writhe).
Writes only src_paper23/data/writhe_cp_audit.json. Edits no papers.
"""
import os, json
import numpy as np, sys
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from knotted_map import s3_coords
from barrier_config import reaction_doublet
from validation import gate_field
from torsion_framing import gauss_wr_lk

HERE = os.path.dirname(os.path.abspath(__file__))
OUT  = os.path.join(HERE, 'data', 'writhe_cp_audit.json')
N, L, BETA = 96, 5.0, 0.452
phi = (1+5**0.5)/2

def trefoil_field():
    ax = np.linspace(-L, L, N); h = ax[1]-ax[0]
    X, Y, Z = np.meshgrid(ax, ax, ax, indexing='ij')
    z1, z2 = reaction_doublet(X, Y, Z, 1.0)   # lambda=1 -> Q_H=3 trefoil
    return z1, z2, h

def part1_symmetry_table():
    z1, z2, h = trefoil_field()
    # EMPIRICAL FINDING: internal complex conjugation (u->ubar) leaves Q_H UNCHANGED, so it is NOT
    # charge conjugation. The ONLY operations that flip Q_H (baryon->antibaryon) are orientation-
    # reversing SPATIAL reflections. Hence both C (->antibaryon) and P (->mirror) are reflections,
    # and CP (their composition = a proper rotation) must preserve Q_H.
    ops = {
        'identity':                       (z1, z2),
        'conj u->ubar (internal, NOT C)': (np.conj(z1), np.conj(z2)),
        'C  = reflect z->-z (antibaryon)':(z1[:, :, ::-1], z2[:, :, ::-1]),
        'P  = reflect x->-x (mirror)':    (z1[::-1, :, :], z2[::-1, :, :]),
        'CP = reflect z then x (rotation)':(z1[::-1, :, ::-1], z2[::-1, :, ::-1]),
    }
    rows = {}
    for name, (a, b) in ops.items():
        g = gate_field(a, b, h, beta=BETA)
        rows[name] = dict(QH=float(g['QH']), E_fb=float(g['E_fb']))
    # writhe of the trefoil centerline and its mirror (Gauss double integral)
    t = np.linspace(0, 2*np.pi, 400, endpoint=False)
    R0, r0 = 3.0, 0.874
    curve = np.stack([(R0+r0*np.cos(3*t))*np.cos(2*t),
                      (R0+r0*np.cos(3*t))*np.sin(2*t),
                      r0*np.sin(3*t)], axis=1)
    mirror = curve.copy(); mirror[:, 0] *= -1   # x->-x
    _, wr, _ = gauss_wr_lk([curve]); _, wr_m, _ = gauss_wr_lk([mirror])
    return rows, float(wr), float(wr_m)

def part2_jarlskog():
    # Paper V reproduces the physical CKM; use PDG-matched angles (s12=Cabibbo, s23=V_cb, s13=V_ub)
    s12, s23, s13 = 0.2250, 0.0432, 0.0037
    c12, c23, c13 = np.sqrt(1-s12**2), np.sqrt(1-s23**2), np.sqrt(1-s13**2)
    delta = np.deg2rad(65.0)
    J = c12*c23*(c13**2)*s12*s23*s13*np.sin(delta)
    return dict(s12=s12, s23=s23, s13=s13, delta_deg=65.0, sin_delta=float(np.sin(delta)),
                J=float(J), J_PDG=3.08e-5, ratio_to_PDG=float(J/3.08e-5))

def part3_jones_mirror():
    # right trefoil Jones V(t) = -t^-4 + t^-3 + t^-1 ; mirror (left) V*(t)=V(1/t).
    # at t=q5=e^{2pi i/5} on the unit circle, 1/t = conj(t) => V* = conj(V) => |V| equal.
    t = np.exp(2j*np.pi/5)
    V  = -t**-4 + t**-3 + t**-1
    Vm = -t**4  + t**3  + t**1     # = V(1/t) = V(conj t) = conj(V)
    return dict(q5='e^{2pi i/5}', V_abs=float(abs(V)), V_mirror_abs=float(abs(Vm)),
                V_phase_deg=float(np.rad2deg(np.angle(V))),
                V_mirror_phase_deg=float(np.rad2deg(np.angle(Vm))),
                mirror_is_conjugate=bool(np.allclose(Vm, np.conj(V))))

def main():
    rows, wr, wr_m = part1_symmetry_table()
    jar = part2_jarlskog()
    jon = part3_jones_mirror()

    print("="*92)
    print("  WRITHE -> CP AUDIT (Paper XXII P22:sec:baryo)   [symmetry bookkeeping, not interference]")
    print("="*92)
    print("\n  (1) C/P/CP SYMMETRY TABLE on the Q_H=3 trefoil (N=%d, beta=%.3f):" % (N, BETA))
    print(f"    {'operation':30s} {'Q_H':>8} {'E_fb (x1e6)':>14}")
    for name, r in rows.items():
        print(f"    {name:30s} {r['QH']:>8.3f} {r['E_fb']/1e6:>14.4f}")
    print(f"    writhe(centerline): trefoil={wr:+.3f}  mirror(x->-x)={wr_m:+.3f}  (flips under P)")
    cp = rows['CP = reflect z then x (rotation)']; idn = rows['identity']
    cp_inv = abs(cp['QH']-idn['QH']) < 0.05 and abs(cp['E_fb']-idn['E_fb'])/idn['E_fb'] < 1e-3
    print(f"    => These are SYMMETRY IDENTITIES, not findings (Hopf (deg)^2 rule):")
    print(f"       - internal conj = degree -1 target map -> (deg)^2=+1 -> Q_H UNCHANGED (NO internal C exists).")
    print(f"       - a spatial reflection = deg -1 -> Q_H -> -Q_H. So Q_H (baryon number) is a PSEUDOSCALAR here;")
    print(f"         parity maps B->Bbar -- UNLIKE real baryon number (odd under C, even under P).")
    print(f"       - E_fb is reflection-even (Faddeev) and |V_mirror|=|V| by construction (cp_inv={cp_inv}).")
    print(f"       CONSEQUENCE: the writhe ALONE gives no rate asymmetry BY SYMMETRY. What symmetry does NOT fix")
    print(f"       is whether the DYNAMICS (WZW/CS terms, absent from E_fb) is odd under the single orientation Z2.")

    print("\n  (2) JARLSKOG J (the rephasing-INVARIANT CP measure) from Paper V's CKM angles:")
    print(f"    s12={jar['s12']} s23={jar['s23']} s13={jar['s13']} delta=65deg (sin={jar['sin_delta']:.3f})")
    print(f"    J = c12 c23 c13^2 s12 s23 s13 sin(delta) = {jar['J']:.3e}")
    print(f"    PDG J = {jar['J_PDG']:.3e}  (ratio {jar['ratio_to_PDG']:.2f})")
    print(f"    => despite sin(delta)=0.91 O(1), J ~ 3e-5 (SM-size), suppressed by the SMALL angles.")
    print(f"       By rephasing invariance (Jarlskog's theorem) ANY physical CP asymmetry sourced by the")
    print(f"       quark CKM phase is proportional to J, NOT sin delta. Open: whether the strong reconnection")
    print(f"       sources CP from this quark phase (=> inherits J~3e-5) or from a non-flavour phase.")

    print("\n  (3) JONES MIRROR at q5 (one writhe phase is rephasable):")
    print(f"    |V_trefoil| = {jon['V_abs']:.4f}   |V_mirror| = {jon['V_mirror_abs']:.4f}  (equal)")
    print(f"    V_mirror = conj(V_trefoil): {jon['mirror_is_conjugate']}  "
          f"(phases {jon['V_phase_deg']:+.1f} vs {jon['V_mirror_phase_deg']:+.1f} deg)")
    print(f"    => equal magnitudes -> equal rates from the writhe phase alone; it cancels.")

    print("\n  SUMMARY: the chiral writhe supplies no rate asymmetry BY SYMMETRY (writhe is a B/Bbar label;")
    print("  Q_H is a PSEUDOSCALAR, no internal C). CP must come from a phase. If that phase is the quark")
    print("  CKM delta_CP, rephasing invariance forces the asymmetry proportional to J~3e-5 (SM-size).")
    print("  The Q_H=3 satellite monodromy q5^3/phi is complex (conjugates under the B<->Bbar mirror) -- a")
    print("  CANDIDATE non-flavour strong-sector phase, but UNTESTED (needs a 2nd amplitude + CP-even phase;")
    print("  theta_QCD=0, Paper V, removes the theta-term). Caveat drafted into P22:sec:open accordingly.")

    out = dict(meta=dict(N=N, L=L, beta=BETA, claim='P22:sec:baryo chiral writhe + delta_CP -> CP',
                         note='audit of P22 CP claim. Part-1 table is SYMMETRY IDENTITIES (Hopf deg^2 rule), '
                              'NOT findings: no internal C, Q_H is a pseudoscalar, E_fb/|V| mirror-equal by '
                              'construction => writhe alone gives no rate asymmetry BY SYMMETRY. Real content: '
                              'CP must come from a phase; if the quark CKM delta_CP, asymmetry ~ J (rephasing '
                              'invariance). Satellite q5^3/phi is a candidate non-flavour phase, untested.'),
               part1_symmetry=dict(rows=rows, writhe_trefoil=wr, writhe_mirror=wr_m,
                                   tautology_not_finding=True, writhe_no_rate_asymmetry_by_symmetry=True),
               part2_jarlskog=jar, part3_jones_mirror=jon)
    os.makedirs(os.path.dirname(OUT), exist_ok=True)
    with open(OUT, 'w') as fh:
        json.dump(out, fh, indent=2)
    print(f"\n  saved -> {os.path.relpath(OUT, HERE)}")

if __name__ == '__main__':
    main()
