#!/usr/bin/env python3
"""
efb_emission_fine.py  --  Paper XXIII: E_fb across the FINE emission-window grid
=================================================================================
Combines the coarse gfq_barrier slices (src_paper18, q=2.0..3.0, spacing 0.2) with the
fine in-between slices from emission_fine_sweep.py (src_paper23/data/gfq_fine, q=2.25,
2.30, 2.35) and recomputes the feedback energy E_fb(q) on the union, to test whether a
pion-emission barrier (an interior E_fb maximum) hides between the coarse points.

Same functional + guards as efb_on_relaxed_path.py (reused): E_fb = (J2a + mu_fb*
integral g2/(1+beta g2)) * J4, mu_fb=3-phi, periodic central diff, h=0.175. Validates
each slice's K,J4 against its own gfq record; beta=0 must reproduce E_geom.

SAME CAVEATS as the Phase-1 screen: these are E_geom-relaxed fields, so E_fb(n_geom(q))
is an UPPER BOUND per slice; the slices are separate fixed-q ansaetze (Q_H homotopy-
invariant => the reconnection event itself is not sampled); resolution tube~4.6 pts;
absolute magnitude h-dependent (not a paper number); q_pol is NOT mapped to lambda.

Writes only src_paper23/data/efb_emission_fine.json.
"""
import os, re, json
import numpy as np
import efb_on_relaxed_path as base   # reuse integrals(), cd(), constants (H, mu_fb, BETAS, RTOL)

HERE  = os.path.dirname(os.path.abspath(__file__))
COARSE = os.path.normpath(os.path.join(HERE, '..', 'src_paper18', 'gfq_barrier'))
FINE   = os.path.join(HERE, 'data', 'gfq_fine')
OUT    = os.path.join(HERE, 'data', 'efb_emission_fine.json')

COARSE_Q = [2.0, 2.2, 2.4, 2.5, 2.6, 2.8, 3.0]
FINE_Q   = [2.25, 2.30, 2.35]

def ref_from_summary():
    out = {}
    try: txt = open(os.path.join(COARSE, 'summary.txt')).read()
    except FileNotFoundError: return out
    cur = None
    for ln in txt.splitlines():
        m = re.search(r'q_pol=([0-9.]+)', ln)
        if m: cur = round(float(m.group(1)), 2)
        m = re.search(r'Final:.*K=([0-9.eE+-]+)\s+J4=([0-9.eE+-]+)', ln)
        if m and cur is not None: out[cur] = (float(m.group(1)), float(m.group(2)))
    return out

def ref_from_logjson(outdir):
    """last K,J4 in a fine slice's log.json (validation reference)."""
    try: hist = json.load(open(os.path.join(outdir, 'log.json')))
    except (FileNotFoundError, json.JSONDecodeError): return None
    if not hist: return None
    last = hist[-1]
    return (last.get('K'), last.get('J4'))

def load_slice(q, path, ref):
    n = np.asarray(np.load(path, mmap_mode='r'), dtype=np.float64)
    S = base.integrals(n); g2 = S['g2']
    Kgeom = S['J2a'] + base.mu_fb * S['J2iso']
    Egeom = Kgeom * S['J4']
    vK = vJ4 = None; ok = True
    if ref is not None and ref[0] and ref[1]:
        vK = abs(Kgeom - ref[0]) / ref[0]; vJ4 = abs(S['J4'] - ref[1]) / ref[1]
        ok = (vK < base.RTOL) and (vJ4 < base.RTOL)
    efb = {}
    for b in base.BETAS:
        Jfb = float(np.sum(g2 / (1 + b * g2)) * S['dV'])
        efb[f'{b:g}'] = (S['J2a'] + base.mu_fb * Jfb) * S['J4']
    bg2 = 0.452 * g2
    return dict(q=q, K=Kgeom, J4=S['J4'], E_geom=Egeom, E_fb=efb, valid_ok=bool(ok),
                vK=vK, vJ4=vJ4, src=('fine' if q in FINE_Q else 'coarse'),
                bg2_max=float(bg2.max()))

def main():
    summ = ref_from_summary()
    rows = []
    for q in COARSE_Q:
        p = os.path.join(COARSE, f'q{q}', 'n_final.npy')
        if os.path.exists(p): rows.append(load_slice(q, p, summ.get(round(q,2))))
    for q in FINE_Q:
        od = os.path.join(FINE, f'q{q}'); p = os.path.join(od, 'n_final.npy')
        if os.path.exists(p): rows.append(load_slice(q, p, ref_from_logjson(od)))
        else: print(f"  [missing] fine slice q={q} not found at {p}")
    rows.sort(key=lambda r: r['q'])

    allok = all(r['valid_ok'] for r in rows)
    print("="*96)
    print("  E_fb ACROSS THE FINE EMISSION WINDOW  (coarse + fine fixed-q relaxed slices)")
    print(f"  mu_fb={base.mu_fb:.4f}  h={base.H}  beta in {base.BETAS}   [SCREEN: upper bounds; not paper numbers]")
    print("="*96)
    print("  validation (K,J4 vs gfq record, < %.0e):" % base.RTOL)
    for r in rows:
        vk = f"{r['vK']:.0e}" if r['vK'] is not None else "n/a"
        vj = f"{r['vJ4']:.0e}" if r['vJ4'] is not None else "n/a"
        print(f"    q={r['q']:.2f} [{r['src']:>6}]  K={r['K']:9.2f}({vk})  J4={r['J4']:8.2f}({vj})  "
              f"{'ok' if r['valid_ok'] else '*** MISMATCH'}")
    if not allok:
        print("\n  VALIDATION FAILED on >=1 slice -- inspect before trusting E_fb.")

    print("\n  E_fb(q) across the union (x1e6):")
    print("    q     src      E_geom " + " ".join(f"b={b:g}" for b in base.BETAS))
    for r in rows:
        line = f"    {r['q']:.2f} {r['src']:>6}  {r['E_geom']/1e6:8.4f}  "
        line += " ".join(f"{r['E_fb'][f'{b:g}']/1e6:8.4f}" for b in base.BETAS)
        print(line)

    b0 = max(abs(r['E_fb']['0'] - r['E_geom'])/r['E_geom'] for r in rows)
    print(f"\n  [check] beta=0 == E_geom: max relerr {b0:.1e} ({'OK' if b0<1e-9 else 'FAIL'})")

    # barrier test restricted to the resolved window [2.0, 2.6]
    win = [r for r in rows if 2.0 <= r['q'] <= 2.6]
    qs  = [r['q'] for r in win]
    print(f"\n  INTERIOR-MAX (barrier) test on the resolved window q in [{qs[0]:.2f},{qs[-1]:.2f}] "
          f"({len(qs)} slices, spacing down to 0.05):")
    def prom_of(b):
        ef = np.array([r['E_fb'][f'{b:g}'] for r in win])
        imax = int(np.argmax(ef)); interior = 0 < imax < len(ef)-1
        return (qs[imax], interior, (ef[imax]-max(ef[0],ef[-1]))/max(ef[0],ef[-1]) if interior else 0.0)
    # beta=0 interior prominence = the GEOMETRIC baseline wiggle (present without feedback)
    q0, int0, base_wiggle = prom_of(0.0)
    print(f"    [baseline] beta=0 (E_geom): interior={int0} at q={q0:.2f}, prominence={base_wiggle*100:.1f}% "
          f"-- any feedback barrier must EXCEED this geometric wiggle")
    verdict = {}
    for b in base.BETAS:
        qm, interior, prom = prom_of(b)
        # feedback-induced barrier: interior max at beta>0 whose prominence clears the beta=0
        # wiggle by a clear margin (>3 percentage points) -- i.e. NOT just the geometric bump.
        cand = interior and b > 0 and (prom - base_wiggle) > 0.03
        verdict[f'{b:g}'] = dict(argmax_q=qm, interior=interior, prominence=prom,
                                 excess_over_geom=prom - base_wiggle)
        print(f"    beta={b:>5g}: argmax q={qm:.2f}  interior={interior}  "
              f"prominence={prom*100:5.1f}%  (excess over geom {max(prom-base_wiggle,0)*100:4.1f}%)  "
              f"-> feedback-barrier: {'YES' if cand else 'no'}")
    print("\n  (Real feedback barrier: interior max at beta>0, prominence exceeding the beta=0")
    print("   geometric wiggle by a clear margin, and stable across beta. A bump present at beta=0")
    print("   is the E_geom wiggle, NOT a pion-emission feedback barrier.)")

    with open(OUT, 'w') as fh:
        json.dump(dict(meta=dict(mu_fb=base.mu_fb, h=base.H, betas=base.BETAS,
                                 note='fine emission-window screen; upper bounds; q_pol NOT lambda',
                                 validation_passed=bool(allok)),
                       rows=rows, window_verdict=verdict), fh, indent=2)
    print(f"\n  saved -> {os.path.relpath(OUT, HERE)}")

if __name__ == '__main__':
    main()
