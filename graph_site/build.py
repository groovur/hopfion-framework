#!/usr/bin/env python3
"""Build the graph site from the derivation graph (proof/).  Run:  python3.11 graph_site/build.py

Builds the graph layer by layer (printing time and memory per layer; checks and derivations are cached and re-run only
when their layer or a layer below changes), exports it to
site/graph.json, and writes one page per layer plus an index and an open-questions page into graph_site/site/.
Deterministic: the same graph gives byte-identical pages (no timestamps), so rebuilding is idempotent.
Only the graph is read; no solver runs. Paper fixes are kept out of the site for now (they remain in proof/fixes.txt).
LaTeX (node.tex) and the 3D viewer load remotely (KaTeX, three.js); node.notes are curated text stored in the layer files.
"""
import json
import os
import re
import sys
from collections import defaultdict

from jinja2 import Environment, FileSystemLoader, select_autoescape
from markupsafe import Markup, escape

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(HERE)
sys.path.insert(0, os.path.join(ROOT, 'proof'))

import importlib                                                     # noqa: E402
import resource                                                      # noqa: E402
import time                                                          # noqa: E402

_T0 = time.time()
print('building the graph (each check runs only if it or something below it changed):', flush=True)
N_LAYERS = 23
for _name in ['root'] + [f'layer{i}' for i in range(1, N_LAYERS + 1)]:
    _t = time.time()
    importlib.import_module(_name)
    sys.modules['engine']._save_cache()                              # keep the cache even if a later layer is interrupted
    _mb = resource.getrusage(resource.RUSAGE_SELF).ru_maxrss / 1e9   # bytes on macOS
    print(f'  {_name:8s} {time.time() - _t:7.1f} s   peak memory {_mb:5.2f} GB', flush=True)
import engine                                                        # noqa: E402
from engine import Node, node_dict                                   # noqa: E402
print(f'graph built in {time.time() - _T0:.0f} s; {engine.cache_report()}', flush=True)

# ------------------------------------------------------------------ layers: (key, title, start index in the registry)
L = {f'L{i}': sys.modules[f'layer{i}'] for i in range(1, N_LAYERS + 1)}
starts = ([0, L['L1'].N_ROOT]
          + [getattr(L[f'L{i}'], f'N_L{i - 1}_END') for i in range(2, N_LAYERS + 1)]
          + [len(Node.registry)])
TITLES = [
    'Faddeev & Niemi (root)',
    'Density feedback',
    'Parent Lagrangian',
    'Madelung / quantum-pressure comparison',
    'Double cover and the two tubes',
    'The group 2I',
    'Group-theoretic origin of φ',
    'McKay correspondence',
    'Forcing the WZW level k = 3',
    'E8 ⊃ SU(5)×SU(5) ⊃ SU(5) ⊃ SM/Z6, and the physical identification',
    'Modular flavour: Γ5 ≅ A5 ≅ I, double cover 2I',
    'The functional (one profile, two tubes)',
    'Derrick balance, E_geom, stability',
    'The swap: tube exchange, SU(2) path, mixing-angle field',
    'Q_group = 10 as the holonomy order; the two φ routes',
    'The WZW level k = 3 and the Pentagon unification (k + 2 = 5)',
    'Unweighted-J4 equilibrium, thin-torus BPS, CMB scale, and A5 potential',
    'Variational bounds, two-of-three LSC algebra, thin-torus virial, Witten/AW embedding & V*(k) k = 3 selection',
    'α cascade, radian pairing, Casimir k = 3 uniqueness, generation T-matrix, and CMB ratios',
    'Higgs adjoint-gap, C* flexibility, Out(2T)/colour invisibility, Brieskorn Σ(2,3,5), and GKO M(5,6)',
    '2D_n/SO(2r)_1 obstruction, semi-Dirac adjoint Cl_3 Polyakov, Brieskorn singularity, norm-11 trefoil & Master Dictionary',
    'Bell 3D visibility, Fourier/Parseval/Malus Tsirelson, spectral zeta/q-Fibonacci/3-tier thermal, Rydberg & Newton b*',
    'QCD/2I-orbifold core, emergent scalar-tensor gravity/cosmology/Kerr & atomic QM/Hopf-fibre optics',
    'Poincaré 2I\\S³ & trefoil 2T\\S³ chiral spectra, Chern–Simons, Ê₈ Casimir polarity & ℂ² radial-modulus EFT-hedron',
]
# contiguous thematic tracks in strict dependency order
TRACKS = {
    'root': ('Faddeev–Niemi root & density feedback', [0, 1, 2, 3]),
    'group': ('Double cover, 2I group theory & particle embeddings', [4, 5, 6, 7, 8, 9, 10]),
    'smoke': ('The smoke ring: functional, Derrick balance & swap', [11, 12, 13]),
    'vortex': ('Holonomy Q_group = 10 & WZW k = 3 synthesis', [14, 15]),
    'papers': ('Soliton equilibrium, LSC algebra, α, scale ratios & topological sectors', [16, 17, 18, 19, 20, 21, 22, 23]),
}
TRACK_OF = {i: (k, name) for k, (name, idx) in TRACKS.items() for i in idx}
assert sorted(TRACK_OF) == list(range(N_LAYERS + 1)), 'every layer needs exactly one track'
layers = []
for i in range(N_LAYERS + 1):
    key = 'root' if i == 0 else f'layer{i:02d}'
    layers.append(dict(index=i, key=key, file=f'{key}.html', label='Root' if i == 0 else f'Layer {i}', title=TITLES[i],
                       track=TRACK_OF[i][0], track_name=TRACK_OF[i][1],
                       nodes=[node_dict(n) for n in Node.registry[starts[i]:starts[i + 1]]]))
where = {nd['name']: ly for ly in layers for nd in ly['nodes']}

# ------------------------------------------------------------------ links in both directions, layer dependencies
children = defaultdict(list)
for ly in layers:
    for nd in ly['nodes']:
        for p in nd['parents']:
            children[p].append(nd['name'])
for ly in layers:
    deps, used = set(), set()
    for nd in ly['nodes']:
        nd['children'] = sorted(children[nd['name']])
        nd['parent_links'] = [dict(name=p, file=where[p]['file'], label=where[p]['label']) for p in nd['parents']]
        nd['child_links'] = [dict(name=c, file=where[c]['file'], label=where[c]['label']) for c in nd['children']]
        deps |= {where[p]['index'] for p in nd['parents'] if where[p]['index'] != ly['index']}
        used |= {where[c]['index'] for c in nd['children'] if where[c]['index'] != ly['index']}
    ly['builds_on'] = [layers[j] for j in sorted(deps)]
    ly['used_by'] = [layers[j] for j in sorted(used)]
    ly['counts'] = {s: sum(1 for nd in ly['nodes'] if nd['status'] == s) for s in ('PROVEN', 'CITED', 'DEFINED', 'UNPROVEN', 'FAIL')}

# ------------------------------------------------------------------ write
OUT = os.path.join(HERE, 'site')
os.makedirs(OUT, exist_ok=True)
env = Environment(loader=FileSystemLoader(os.path.join(HERE, 'templates')), autoescape=select_autoescape(['html']),
                  trim_blocks=True, lstrip_blocks=True)

_MATH_SPLIT_RE = re.compile(r'(\$\$.*?\$\$|\$[^$]+\$|\\\(.*?\\\)|\\\[.*?\\\])', re.DOTALL)
_TEXT_ACCENTS = [
    (r'\~{n}', 'ñ'), (r'\~n', 'ñ'), (r'\~{N}', 'Ñ'), (r'\~N', 'Ñ'),
    (r"\'{e}", 'é'), (r"\'e", 'é'), (r'\"{o}', 'ö'), (r'\"o', 'ö'),
    (r'\"{a}', 'ä'), (r'\"a', 'ä'), (r'\"{u}', 'ü'), (r'\"u', 'ü'),
]


def _unwrap_text_macros(text: str) -> str:
    """Replace outer text-mode macros (\\textbf, \\emph, \\textit, \\texttt) with
    sentinel markers even when they contain $...$ math spans inside their braces."""
    macro_map = {'textbf': 'strong', 'emph': 'em', 'textit': 'em', 'texttt': 'code'}
    pat = re.compile(r'\\(textbf|emph|textit|texttt)\{')
    out = text
    while True:
        m = pat.search(out)
        if not m:
            break
        tag = macro_map[m.group(1)]
        i = m.end()
        depth = 1
        j = i
        while j < len(out) and depth > 0:
            if out[j] == '{' and out[j - 1] != '\\':
                depth += 1
            elif out[j] == '}' and out[j - 1] != '\\':
                depth -= 1
            j += 1
        inner = out[i : j - 1]
        out = out[:m.start()] + f'\x00<{tag}>\x00' + inner + f'\x00</{tag}>\x00' + out[j:]
    return out


def _render_text_latex(seg: str) -> str:
    """Convert LaTeX text-mode commands outside $...$ math spans into clean HTML."""
    for src, dst in _TEXT_ACCENTS:
        seg = seg.replace(src, dst)
    s = str(escape(seg))
    # Restore sentinel HTML tags inserted by _unwrap_text_macros
    s = re.sub(r'\x00&lt;(/?(?:strong|em|code))&gt;\x00', r'<\1>', s)
    # Escaped punctuation & spacing outside math mode
    s = s.replace(r'\_', '_').replace(r'\%', '%').replace(r'\&amp;', '&amp;')
    s = re.sub(r'\\\s+', ' ', s)      # vs.\ , i.e.\ , e.g.\
    s = s.replace('~', '&nbsp;')
    s = s.replace('---', '&mdash;').replace('--', '&ndash;')
    return s


def render_tex_html(text: str) -> Markup:
    """Preserve math spans verbatim for KaTeX while converting text-mode LaTeX to HTML."""
    unwrapped = _unwrap_text_macros(text)
    parts = _MATH_SPLIT_RE.split(unwrapped)
    out = []
    for idx, part in enumerate(parts):
        if idx % 2 == 1:
            out.append(str(escape(part)))
        else:
            out.append(_render_text_latex(part))
    return Markup(''.join(out))


env.filters['render_tex'] = render_tex_html
export = dict(layers=[dict(index=ly['index'], key=ly['key'], title=ly['title'], track=ly['track'],
                           nodes=[{k: v for k, v in nd.items() if k not in ('parent_links', 'child_links', 'fix')} for nd in ly['nodes']])
                      for ly in layers])
written = []


def write(name, text):
    path = os.path.join(OUT, name)
    old = open(path, encoding='utf-8').read() if os.path.exists(path) else None
    if old != text:
        open(path, 'w', encoding='utf-8').write(text)
        written.append(name)


write('graph.json', json.dumps(export, indent=1, ensure_ascii=False))

# ------------------------------------------------------------------ the ledger and the paper fixes, from the same build
LEDGER_HEADER = (f"""LEDGER -- root (Faddeev & Niemi) + layers 1-{N_LAYERS}. Generated by graph_site/build.py (and proof/layer{N_LAYERS}.py).
CITED = published result quoted from source. DEFINED = definition (AUTHOR-DEFINITION = the author's premise).
PROVEN = exact check passed. [open: ...] = rests on an author question. fix: = a correction to a paper this node supports.
""")
_reg = Node.registry
_ledger = LEDGER_HEADER + ''.join(f"\n=== {('ROOT' if ly['index'] == 0 else 'LAYER ' + str(ly['index']))}: {ly['title']} ===\n\n"
                                  + '\n\n'.join(n.line() for n in _reg[starts[ly['index']]:starts[ly['index'] + 1]]) + '\n'
                                  for ly in layers)
open(os.path.join(ROOT, 'proof', 'ledger.txt'), 'w').write(_ledger)
import contextlib, io                                                # noqa: E402,E401
_fixes_py = os.path.join(ROOT, 'proof', 'fixes.py')
if os.path.exists(_fixes_py):
    with contextlib.redirect_stdout(io.StringIO()):
        importlib.import_module('fixes')                             # writes proof/fixes.txt (graph already built)
    print('wrote proof/ledger.txt and proof/fixes.txt', flush=True)
else:
    print('wrote proof/ledger.txt (proof/fixes.py not present; skipped)', flush=True)
edges = sorted({(d['index'], ly['index']) for ly in layers for d in ly['builds_on']})
search = [dict(n=nd['name'], s=nd['statement'][:240], f=ly['file'], l=ly['label'], k=nd['kind'], st=nd['status'])
          for ly in layers for nd in ly['nodes']]
open_nodes = [dict(layer=ly, node=nd) for ly in layers for nd in ly['nodes'] if nd['questions'] or nd['tuned']]
_nd_by_name = {nd['name']: nd for ly in layers for nd in ly['nodes']}
root_open = []
for ly in layers:
    for nd in ly['nodes']:
        p_qs = {q for p in nd['parents'] for q in _nd_by_name[p]['questions']}
        for q in nd['questions']:
            if q not in p_qs:
                n_dep = sum(1 for it in open_nodes if q in it['node']['questions'])
                root_open.append(dict(layer=ly, node=nd, question=q, count=n_dep))
tracks = [dict(key=k, name=name, layers=[layers[i] for i in idx]) for k, (name, idx) in TRACKS.items()]
write('index.html', env.get_template('index.html').render(layers=layers, edges=edges, tracks=tracks, search=json.dumps(search, ensure_ascii=False),
                                                          total=sum(len(ly['nodes']) for ly in layers), n_open=len(root_open)))
FIGS_PATH = os.path.join(OUT, 'fig', 'manifest.json')               # written by graph_site/figures/make_figures.py
FIGS = json.load(open(FIGS_PATH, encoding='utf-8')) if os.path.exists(FIGS_PATH) else {}
for i, ly in enumerate(layers):
    write(ly['file'], env.get_template('layer.html').render(layer=ly, layers=layers, figs=FIGS.get(ly['key'], []),
                                                            prev=layers[i - 1] if i > 0 else None,
                                                            next=layers[i + 1] if i + 1 < len(layers) else None))
write('open.html', env.get_template('open.html').render(items=open_nodes, roots=root_open, layers=layers))
css = open(os.path.join(HERE, 'templates', 'style.css'), encoding='utf-8').read()
write('style.css', css)

# Deterministic LLM-friendly compact export (paper-free, mirrors graph.json)
_tot = sum(len(ly['nodes']) for ly in layers)
_st_counts = {s: sum(ly['counts'][s] for ly in layers) for s in ('PROVEN', 'CITED', 'DEFINED', 'UNPROVEN', 'FAIL')}
_llms = [
    '# Density-Feedback Faddeev-Niemi Hopfion -- Verified Derivation Graph (llms.txt)',
    '',
    '> Machine-verified mathematical DAG (100% paper-free). Full JSON: `graph.json`.',
    f'> Totals: {_tot} nodes across {len(layers)} layers | PROVEN={_st_counts["PROVEN"]}, CITED={_st_counts["CITED"]}, DEFINED={_st_counts["DEFINED"]}, FAIL={_st_counts["FAIL"]}',
    '',
    '## Epistemic Status Codes',
    '- `PROVEN` (`DERIVED`): Exact SymPy/SciPy check passed.',
    '- `CITED`: Published external theorem quoted from source.',
    '- `DEFINED` (`DEFINITION`): Standard mathematical definition.',
    '- `DEFINED` (`AUTHOR-DEFINITION`): Explicit Physical Identification / framework premise (never "proved").',
    '- `[open: ...]`: Propagated dependency on one of the root open questions below.',
    '',
    f'## Distinct Root Open Questions ({len(root_open)})',
]
for _i, _rq in enumerate(root_open, 1):
    _llms.append(f'{_i}. [{_rq["layer"]["key"]}:{_rq["node"]["name"]}] ({_rq["count"]} dependent nodes) {_rq["question"]}')
_llms.append('')
_llms.append('## Layers & Nodes')
for ly in layers:
    _llms.append(f'\n### {ly["label"]}: {ly["title"]} (`{ly["key"]}.html`)')
    for nd in ly['nodes']:
        _par = ', '.join(nd['parents']) if nd['parents'] else '-'
        _q = f' [open: {len(nd["questions"])}]' if nd['questions'] else ''
        _llms.append(f'- `{nd["name"]}` [{nd["status"]} | {nd["kind"]} | {nd["hash"][:12]}]{_q} (parents: {_par}): {nd["statement"]}')
write('llms.txt', '\n'.join(_llms) + '\n')

print(f'{sum(len(ly["nodes"]) for ly in layers)} nodes in {len(layers)} layers; wrote {len(written)} changed file(s): {written}')
