"""
Winding of the per-strand poloidal angle chi_i (Proposition P16:prop:chi_winds).

chi_i(x) is the angle of x - Gamma(t_i) in the (N1(t_i), N2(t_i)) plane of the
arc-length-compensated Bishop frame (bishop_frame_v2), with t_i the parameter of
the nearest point on the nearest strand (robust three-lobe search). This is the
exact construction used by perstrand_s3lift_v2.py, imported from there.

Test: walk a transverse circle of radius 0.3 r0 centred on Gamma(t0), lying in
the normal plane (N1(t0), N2(t0)), and accumulate the unwrapped change of chi.

Verification gates:
  G1  winding of chi = 1 (|w - 1| < 1e-3) at every generic t0 tested.
  G2  the loop stays on one strand at fixed t_i: the nearest-strand parameter
      t_i stays within 0.02 rad of t0 all the way round (the loop does not jump
      to another strand, so chi is evaluated at fixed t_i as stated).
  G3  negative control: a small circle (radius 0.1 r0) that does NOT encircle
      the curve (centred 0.3 r0 off the curve) gives winding 0 (|w| < 1e-3).
"""
import numpy as np
from perstrand_s3lift_v2 import (r0, curve_at_t, frame_at_t,
                                 nearest_two_strands_robust, chi_for_t)

N_LOOP = 4000
R_LOOP = 0.3 * r0
# generic parameters, away from the three crossings t = pi/6 + 2 pi n/3
T0_LIST = [0.40, 1.30, 2.75, 3.90, 5.50]


def loop_winding(center, e1, e2, radius):
    a = np.linspace(0.0, 2*np.pi, N_LOOP, endpoint=False)
    pts = center[None, :] + radius*(np.cos(a)[:, None]*e1[None, :]
                                    + np.sin(a)[:, None]*e2[None, :])
    t1, d1, _, _ = nearest_two_strands_robust(pts)
    chi, _ = chi_for_t(pts, t1)
    dchi = np.diff(np.concatenate([chi, chi[:1]]))
    dchi = (dchi + np.pi) % (2*np.pi) - np.pi
    return dchi.sum()/(2*np.pi), t1


def main():
    gates = {}
    print(f"Transverse loop radius 0.3 r0 = {R_LOOP:.4f}, N_loop = {N_LOOP}")
    print(f"{'t0':>6} {'winding':>10} {'max|t_i - t0|':>14} {'control w':>10}")
    g1 = g2 = g3 = True
    for t0 in T0_LIST:
        c = curve_at_t(np.array([t0]))[0]
        N1, N2 = frame_at_t(np.array([t0]))
        N1, N2 = N1[0], N2[0]
        w, t_i = loop_winding(c, N1, N2, R_LOOP)
        dt = np.abs((t_i - t0 + np.pi) % (2*np.pi) - np.pi).max()
        wc, _ = loop_winding(c + 0.3*r0*N1, N1, N2, 0.1*r0)
        print(f"{t0:6.2f} {w:10.6f} {dt:14.2e} {wc:10.6f}")
        g1 &= abs(w - 1.0) < 1e-3
        g2 &= dt < 0.02
        g3 &= abs(wc) < 1e-3
    gates["G1_winding_one"] = g1
    gates["G2_fixed_strand_parameter"] = g2
    gates["G3_noncircling_control_zero"] = g3
    print()
    for k, v in gates.items():
        print(f"  [{'PASS' if v else 'FAIL'}] {k}")
    if not all(gates.values()):
        raise SystemExit("verification gate failed")


if __name__ == "__main__":
    main()
