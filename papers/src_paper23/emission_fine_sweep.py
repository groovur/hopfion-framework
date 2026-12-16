#!/usr/bin/env python3
"""
emission_fine_sweep.py  --  Paper XXIII: fine q_pol slices across the emission window
=====================================================================================
WHY
  efb_on_relaxed_path.py found E_fb monotonic across the COARSE gfq grid (q=2.0..3.0,
  spacing 0.2). The steepest rise is q=2.2->2.4 (E_fb roughly doubles). A barrier
  narrower than 0.2 in q cannot be resolved by that grid. This driver fills in fine
  fixed-q constrained-relaxation slices in that window so E_fb(q) can be checked for a
  hidden interior maximum (the pion-emission barrier).

WHAT
  Subprocess-calls the (copied) topology-protected constrained flow
  gradient_flow_constrained_q.py for each fine q, same settings as the coarse
  gfq_barrier set (N=64, h=0.175, C*=2.5062, n_steps=2000, default two-phase schedule),
  writing each relaxed field to src_paper23/data/gfq_fine/q<Q>/n_final.npy.

  The existing coarse fields (src_paper18/gfq_barrier/q{2.2,2.4}/n_final.npy) are reused
  as the window anchors -- only the in-between points are generated here.

SAFETY: writes only under src_paper23/data/gfq_fine/. Does not touch src_paper18.
"""
import os, sys, subprocess, time, json

HERE = os.path.dirname(os.path.abspath(__file__))
GFQ  = os.path.join(HERE, 'gradient_flow_constrained_q.py')   # the src_paper23 copy
OUT  = os.path.join(HERE, 'data', 'gfq_fine')

# fine in-between points across the steep (emission) window [2.2, 2.4];
# q=2.2 and 2.4 already exist in src_paper18/gfq_barrier and are reused as anchors.
Q_LIST   = [2.25, 2.30, 2.35]
N_STEPS  = 2000
J4K_GATE = 0.33   # clamp only after J4/K collapses below this (coarse set reached ~0.30-0.36)

def main():
    os.makedirs(OUT, exist_ok=True)
    py = sys.executable
    manifest = []
    t0 = time.time()
    for q in Q_LIST:
        od = os.path.join(OUT, f'q{q}')
        cmd = [py, GFQ, '--q_pol', str(q), '--n_steps', str(N_STEPS),
               '--j4k_gate', str(J4K_GATE), '--outdir', od]
        print(f"\n{'='*70}\n  FINE SLICE q_pol={q}  ->  {os.path.relpath(od, HERE)}\n{'='*70}", flush=True)
        ts = time.time()
        r = subprocess.run(cmd, capture_output=True, text=True)
        dt = time.time() - ts
        final = os.path.join(od, 'n_final.npy')
        ok = (r.returncode == 0) and os.path.exists(final)
        # pull the Final E/K/J4 line from the child's stdout for a quick record
        fin_line = next((ln for ln in r.stdout.splitlines() if ln.strip().startswith('Final:')), '')
        print(f"  [{'ok' if ok else 'FAIL'}] q={q}  {dt/60:.1f} min   {fin_line.strip()}", flush=True)
        if not ok:
            print(r.stdout[-1500:]); print(r.stderr[-1500:], file=sys.stderr)
        manifest.append(dict(q=q, outdir=os.path.relpath(od, HERE), ok=ok,
                             minutes=round(dt/60, 2), final_line=fin_line.strip()))
    with open(os.path.join(OUT, 'sweep_manifest.json'), 'w') as fh:
        json.dump(dict(q_list=Q_LIST, n_steps=N_STEPS, total_min=round((time.time()-t0)/60, 1),
                       slices=manifest), fh, indent=2)
    print(f"\nDONE: {len(Q_LIST)} fine slices in {(time.time()-t0)/60:.1f} min -> {os.path.relpath(OUT, HERE)}")

if __name__ == '__main__':
    main()
