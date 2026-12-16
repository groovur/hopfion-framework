#!/usr/bin/env python3
"""
efb_on_relaxed_path.py  --  Paper XXIII, Phase-1 SCREEN (read-only post-processing)
===================================================================================
QUESTION
  existence_saddle.py --reaction found an interior E_fb maximum (barrier) at lam*=0.40
  on a *prescribed* Brieskorn reaction path. The gfq_barrier sweep
  (src_paper18/gradient_flow_constrained_q.py) produced topology-protected *relaxed*
  director fields n_final.npy at q_pol = 2.0..3.0. Those fields were relaxed under
  E_geom = K*J4 (plain iso term), and their relaxed E_geom is MONOTONIC uphill, no hump.

  This script evaluates the FEEDBACK energy E_fb = K_fb*J4 on those already-relaxed
  fields, where the ONLY change from E_geom is the iso term:
      E_geom : K    = J2a + mu_fb * integral( g2 )
      E_fb   : K_fb = J2a + mu_fb * integral( g2 / (1 + beta*g2) )           (mu_fb = 3 - phi)
  (J2a, J4, s4, mu_fb are identical in both engines -- verified against
   src_paper23/existence_saddle.py + src_paper21/feedback_saddle_core.py.)

WHAT THIS IS (and is NOT) -- read before quoting any number
  * E_fb(n_geom(q)) is only an UPPER BOUND on each slice's E_fb-relaxed value (the field
    minimises E_geom, not E_fb). A hump here does NOT prove a hump survives E_fb relaxation;
    a monotonic curve here does NOT prove the lam*=0.40 barrier is a prescribed-path artifact.
  * The slices are separately-built ansaetze at fixed q_pol, NOT one continuous path; Q_H is a
    homotopy invariant, so the reconnection event itself is not sampled here.
  * This is a SCREEN: does the feedback reweighting change the energy *profile* across q on
    fixed relaxed fields, beyond the ~3-4% wiggle E_geom already has? Nothing here is a paper
    number. Absolute E is h-dependent; only the shape across the (uniform-h) sweep is compared.
  * Resolution: tube diameter ~4.6 grid pts at h=0.175 (feedback_saddle_core wants ~5,
    threading_barrier used 7.6); peak g2 is smeared and the feedback term is nonlinear in g2.

SAFETY: reads ../src_paper18/gfq_barrier/q*/n_final.npy via mmap (read-only); writes ONLY to
  src_paper23/data/. Does not import or run the gfq flow script. Overwrites no .npy.
"""
import os, re, json
import numpy as np

HERE  = os.path.dirname(os.path.abspath(__file__))
GFQ   = os.path.normpath(os.path.join(HERE, '..', 'src_paper18', 'gfq_barrier'))
OUT   = os.path.join(HERE, 'data', 'efb_on_relaxed_path.json')

phi    = (1 + 5**0.5) / 2
mu_fb  = 3 - phi                    # == gfq MU == existence_saddle mu_fb
QS     = [2.0, 2.2, 2.4, 2.5, 2.6, 2.8, 3.0]
H      = 0.175                      # grid spacing (all slices; from q*.log)
C_STAR = 2.5062
BETAS  = [0.0, 0.05, 0.452, 2.0, 10.0]
RTOL   = 2e-3                       # K,J4 validation tolerance vs summary Final

def cd(u, ax):                      # periodic central difference over 2h (matches gfq torch.roll)
    return (np.roll(u, -1, ax) - np.roll(u, 1, ax)) / (2 * H)

def integrals(n):
    nx, ny, nz = n[..., 0], n[..., 1], n[..., 2]
    nxx, nxy, nxz = cd(nx, 0), cd(nx, 1), cd(nx, 2)
    nyx, nyy, nyz = cd(ny, 0), cd(ny, 1), cd(ny, 2)
    nzx, nzy, nzz = cd(nz, 0), cd(nz, 1), cd(nz, 2)
    g2 = (nxx**2+nxy**2+nxz**2 + nyx**2+nyy**2+nyz**2 + nzx**2+nzy**2+nzz**2)
    s4 = np.clip(1 - nz**2, 0, 1)**2
    Fxy = nx*(nyx*nzy-nzx*nyy)+ny*(nzx*nxy-nxx*nzy)+nz*(nxx*nyy-nyx*nxy)
    Fxz = nx*(nyx*nzz-nzx*nyz)+ny*(nzx*nxz-nxx*nzz)+nz*(nxx*nyz-nyx*nxz)
    Fyz = nx*(nyy*nzz-nzy*nyz)+ny*(nzy*nxz-nxy*nzz)+nz*(nxy*nyz-nyy*nxz)
    dV  = H**3
    J2a = np.sum(s4 * g2) * dV
    J2iso = np.sum(g2) * dV
    J4  = np.sum(Fxy**2 + Fxz**2 + Fyz**2) * dV
    return dict(g2=g2, dV=dV, J2a=float(J2a), J2iso=float(J2iso), J4=float(J4))

def parse_summary_final():
    """reference Final K, J4 per q from gfq_barrier/summary.txt, to validate our recompute."""
    ref = {}
    path = os.path.join(GFQ, 'summary.txt')
    try:
        txt = open(path).read()
    except FileNotFoundError:
        return ref
    cur = None
    for line in txt.splitlines():
        m = re.search(r'q_pol=([0-9.]+)', line)
        if m: cur = float(m.group(1))
        m = re.search(r'Final:.*K=([0-9.eE+-]+)\s+J4=([0-9.eE+-]+)', line)
        if m and cur is not None:
            ref[round(cur, 2)] = (float(m.group(1)), float(m.group(2)))
    return ref

def main():
    ref = parse_summary_final()
    rows, valid_ok = [], True
    for q in QS:
        f = os.path.join(GFQ, f'q{q}', 'n_final.npy')
        n = np.asarray(np.load(f, mmap_mode='r'), dtype=np.float64)   # read-only load, then compute
        S = integrals(n)
        g2 = S['g2']
        Kgeom = S['J2a'] + mu_fb * S['J2iso']
        Egeom = Kgeom * S['J4']
        # validation vs summary Final (K and J4 SEPARATELY; E_geom alone is h-invariant so insufficient)
        vK = vJ4 = None; ok = True
        if round(q, 2) in ref:
            rK, rJ4 = ref[round(q, 2)]
            vK  = abs(Kgeom - rK) / rK
            vJ4 = abs(S['J4'] - rJ4) / rJ4
            ok  = (vK < RTOL) and (vJ4 < RTOL)
            valid_ok = valid_ok and ok
        # feedback energy at each beta
        efb = {}
        for b in BETAS:
            J2iso_fb = float(np.sum(g2 / (1 + b * g2)) * S['dV'])
            Kfb = S['J2a'] + mu_fb * J2iso_fb
            efb[f'{b:g}'] = Kfb * S['J4']
        bg2 = 0.452 * g2
        rows.append(dict(q=q, K=Kgeom, J2a=S['J2a'], J2iso=S['J2iso'], J4=S['J4'],
                         E_geom=Egeom, E_fb=efb,
                         valid_K_relerr=vK, valid_J4_relerr=vJ4, valid_ok=ok,
                         bg2_max=float(bg2.max()), bg2_med=float(np.median(bg2[g2 > 1e-9]))))

    # ---- report ----
    print("="*94)
    print("  E_fb ON gfq RELAXED FIELDS  (Phase-1 SCREEN -- upper bounds on E_geom-relaxed slices)")
    print(f"  mu_fb=3-phi={mu_fb:.4f}  h={H}  C*={C_STAR}  tube~4.6 pts/diam   beta in {BETAS}")
    print("="*94)
    print("  VALIDATION vs gfq summary Final (K and J4 separately; must be < %.1e):" % RTOL)
    for r in rows:
        tag = "ok" if r['valid_ok'] else "*** MISMATCH -- STOP ***"
        vk = f"{r['valid_K_relerr']:.1e}" if r['valid_K_relerr'] is not None else "n/a"
        vj = f"{r['valid_J4_relerr']:.1e}" if r['valid_J4_relerr'] is not None else "n/a"
        print(f"    q={r['q']:.1f}  K={r['K']:9.2f} (relerr {vk})   J4={r['J4']:8.2f} (relerr {vj})   {tag}")
    if not valid_ok:
        print("\n  VALIDATION FAILED -- the functional does not reproduce gfq K/J4. Not reporting E_fb.")
        _save(rows, valid_ok); return

    print("\n  betag2 (feedback argument) per slice at beta=0.452:")
    for r in rows:
        print(f"    q={r['q']:.1f}  beta*g2  max={r['bg2_max']:8.2f}  median={r['bg2_med']:7.3f}")

    print("\n  ENERGY PROFILES across q (x1e6):")
    hdr = "    q     E_geom " + " ".join(f"E_fb(b={b:g})" for b in BETAS)
    print(hdr)
    for r in rows:
        line = f"    {r['q']:.1f}  {r['E_geom']/1e6:8.4f} "
        line += " ".join(f"{r['E_fb'][f'{b:g}']/1e6:10.4f}" for b in BETAS)
        print(line)

    # beta=0 must reproduce E_geom exactly (built-in check)
    b0err = max(abs(r['E_fb']['0'] - r['E_geom'])/r['E_geom'] for r in rows)
    print(f"\n  [check] beta=0 reproduces E_geom:  max relerr = {b0err:.2e}  ({'OK' if b0err<1e-9 else 'FAIL'})")

    # significance screen (do NOT map q_pol->lam; compare only to E_geom's own wiggle)
    qs = [r['q'] for r in rows]
    eg = np.array([r['E_geom'] for r in rows])
    eg_wiggle = (eg.max() - eg.min()) / eg.min()
    print(f"\n  E_geom variation across the sweep (reference 'wiggle'): {eg_wiggle*100:.1f}%  "
          f"(argmax at q={qs[int(np.argmax(eg))]:.1f})")
    print("  An E_fb profile change COUNTS as a barrier-candidate only if, for beta>0, it is an")
    print("  INTERIOR maximum, exceeds this wiggle, is absent at beta=0, and is stable across beta.")
    print("  (A peak at q=2.4 is the E_geom wiggle restated under q=2+lam, NOT confirmation.)\n")
    for b in BETAS:
        ef = np.array([r['E_fb'][f'{b:g}'] for r in rows])
        imax = int(np.argmax(ef)); interior = 0 < imax < len(ef)-1
        prom = (ef[imax] - max(ef[0], ef[-1])) / max(ef[0], ef[-1]) if interior else 0.0
        flag = "candidate" if (interior and b > 0 and prom > eg_wiggle) else "no"
        print(f"    beta={b:>5g}: argmax q={qs[imax]:.1f}  interior={interior}  "
              f"prominence={prom*100:5.1f}%  -> barrier-candidate: {flag}")

    _save(rows, valid_ok)

def _save(rows, valid_ok):
    out = dict(meta=dict(mu_fb=mu_fb, h=H, C_star=C_STAR, betas=BETAS, rtol=RTOL,
                         source='src_paper18/gfq_barrier/q*/n_final.npy',
                         note='Phase-1 screen: E_fb on E_geom-relaxed fields = upper bounds; '
                              'not a paper number; shape/relative only; q_pol NOT mapped to lambda.',
                         validation_passed=bool(valid_ok)),
               rows=rows)
    os.makedirs(os.path.dirname(OUT), exist_ok=True)
    with open(OUT, 'w') as fh:
        json.dump(out, fh, indent=2)
    print(f"  saved -> {os.path.relpath(OUT, HERE)}")

if __name__ == '__main__':
    main()
