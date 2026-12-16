#!/usr/bin/env python3.11
"""Unit-winding follow-up to two_tube_moments.py (same pipeline; UNRELAXED constructed
fields).  Variants E (+1,-1), F (+1,+1), G (single tube w=+1, w=-1), H (+1,-1, tube 2
translated along z so the curves are unlinked).  Output: data/two_tube_unit_winding.json."""
import json, time, numpy as np, os
import two_tube_moments as t
from scipy.spatial import KDTree

DZ = {'z': 0.0}
_c0 = t.curve
def curve(s, comp):
    G = _c0(s, comp)
    return G + (np.array([0, 0, DZ['z']]) if comp == 2 else 0)
t.curve = curve

def geom():
    dmin, _ = t.min_distance()
    return dict(min_distance=dmin, linking_number=float(t.linking_number(1000)), dz=DZ['z'])

def run(name, w1, w2, which, dz, cfgs):
    DZ['z'] = dz
    g = geom() if len(which) == 2 else dict(dz=dz)
    print(name, g, flush=True)
    out = []
    for L, N in cfgs:
        ff = lambda X, Y, Z: t.build_two_tube(X, Y, Z, w1, w2, which)
        r, _ = t.analyse(name, ff, L, N)
        e = r['extrap']
        row = dict(L=L, N=N, h=r['h'], Q_helicity=r['helicity_over_4pi2'], time_s=r['time_s'],
                   mB=e['mB'], mJ=e['mJ'], mB_2term=e['mB_2term'], mJ_2term=e['mJ_2term'])
        out.append(row)
        print(f"  L={L} N={N} h={r['h']:.4f} Q={row['Q_helicity']:.4f} mB={np.round(e['mB'],4)} mJ={np.round(e['mJ'],4)} t={r['time_s']:.0f}s", flush=True)
    hs = np.array([r['h'] for r in out]); H = np.array([r['Q_helicity'] for r in out])
    o = np.argsort(-hs); hs, H = hs[o], H[o]
    ext = None
    try:
        from scipy.optimize import brentq
        f = lambda p: (H[1]-H[0])/(H[2]-H[1]) - (hs[0]**p-hs[1]**p)/(hs[1]**p-hs[2]**p)
        p = brentq(f, 0.3, 8)
        ext = dict(p=p, limit=float(H[2]+(H[2]-H[1])*hs[2]**p/(hs[1]**p-hs[0]**0*hs[2]**p)))
    except Exception as ex:
        ext = str(ex)
    return dict(geometry=g, grids=out, Q_extrapolation=ext)

if __name__ == '__main__':
    T0 = time.time()
    cfgs = [(12, 144), (12, 192), (12, 256)]
    res = {}
    for name, w1, w2, which, dz in [('G1_strand1_w+1', 1, 0, (1,), 0.0), ('G1m_strand1_w-1', -1, 0, (1,), 0.0),
                                    ('E_w+1,-1_linked', 1, -1, (1, 2), 0.0), ('F_w+1,+1_linked', 1, 1, (1, 2), 0.0),
                                    ('H_w+1,-1_unlinked_dz4', 1, -1, (1, 2), 4.0)]:
        res[name] = run(name, w1, w2, which, dz, cfgs)
        res['runtime_s'] = time.time()-T0
        json.dump(res, open(os.path.join(t.HERE, 'data', 'two_tube_unit_winding.json'), 'w'), indent=1)
    print('total', time.time()-T0)
