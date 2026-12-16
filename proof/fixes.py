"""Collect every open paper correction the derivation graph supports (table: proof/node_fixes.py; the graph layers
root.py + layer1.py..layerN.py themselves remain 100% paper-free).  Run:  python3.11 proof/fixes.py  (writes proof/fixes.txt)

Builds the whole graph (the highest-numbered layer file), then lists each open `fix` entry grouped by paper and sorted
by line, with the node, its status and its hash, so every correction traces back to a checked node.
"""
import glob
import importlib
import os
import re
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
if HERE not in sys.path:
    sys.path.insert(0, HERE)
top = max((int(m.group(1)) for p in glob.glob(os.path.join(HERE, 'layer*.py'))
           if (m := re.match(r'layer(\d+)\.py$', os.path.basename(p)))), default=0)
importlib.import_module(f'layer{top}')
from engine import Node                                              # noqa: E402
from node_fixes import NODE_FIXES                                    # noqa: E402

# Open (unapplied) paper corrections recorded as notes without a graph node.
# All applied notes across Papers I-XI, XIII-XVII, and Foundational were retired on 2026-12-08.
NOTES = [
    ('papers/main_paper12.tex', 'l.417-486, 517-605, 652-717, 873-886 (SUPERSEDED / RETRACTED main proof, Thm. D pi-3 false, ultra-inverted torus)',
     'Thm. E claims (A) phi^9 sqrt(J2a J4)=10 <=> (B) E_fb/V=10 using wrong E_fb = J2a J4/phi^5 (not part of LSC!) and circular 1-eq-2-unknowns proof; '
     'on converged N=256 continuum unweighted-J4 soliton (beta*=0.6944) phi^9 sqrt(J2a J4) = 14540 (368 in 4pi^2 BS units), not 10 (already dropped in Papers 1-4 & 7); '
     'Thm. D has 4 errors: true (2/15)*2F1(2,2;7/2;-1) = (5 sqrt(2)/4) ln(1+sqrt(2)) - 3/2 = 0.058063 != pi-3 = 0.141593; '
     'ultra-inverted torus C*/R0 = 1.22e9 violates r<R0 and V=2 pi^2 R0 C*^2; eq. 695 fails by 10^5-10^14 at x*=8.21e-10; Q_H=2; duplicated open-problem heading',
     'logged as superseded/retracted (Theorems A, B, C remain exact: rho_CMB = 10 Lambda_cond^4, pentagon trig, and Newton series for q cot q = 8 phi/15; not needed by LSC or Paper 13)'),
]


class _Note:
    name, status, kind, hash, questions = '(note, no graph node)', 'NOTE', 'author note', '-', []


first_line = lambda s: int(m.group(1)) if (m := re.search(r'(\d+)', s)) else 0
by_name = {n.name: n for n in Node.registry}
missing = sorted(set(NODE_FIXES) - set(by_name))
if missing:
    raise SystemExit(f'node_fixes.py names nodes not in the graph: {missing}')
rows = sorted([(f_, first_line(l_), l_, a_, b_, by_name[k]) for k, v in NODE_FIXES.items() for f_, l_, a_, b_ in v]
              + [(f_, first_line(l_), l_, a_, b_, _Note) for f_, l_, a_, b_ in NOTES], key=lambda t: (t[0], t[1]))
out, cur = [f'PAPER FIXES -- open (unapplied) corrections generated from the derivation graph (layers up to {top}). Each entry cites the node it rests on.\n'], None
for f_, _, l_, a_, b_, n in rows:
    if f_ != cur:
        out.append(f'\n=== {f_} ===\n'); cur = f_
    out.append(f'{l_}\n  says:       {a_}\n  should say: {b_}\n  node:       {n.name} ({n.status}, {n.kind}, {n.hash})'
               + (f'\n  open:       {"; ".join(n.questions)}' if n.questions else '') + '\n')
text = '\n'.join(out)
print(text)
with open(os.path.join(HERE, 'fixes.txt'), 'w') as fh:
    fh.write(text)
