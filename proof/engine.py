"""A small verified-derivation engine.

A Node can only be built from parent Nodes. Building runs its check. Four kinds:
  CITED              -- a published result, quoted from the source with its location. Established, built on, never
                        "proved" here.
  DEFINITION         -- a standard mathematical definition; its check is a sanity check (e.g. |n| = 1).
  AUTHOR-DEFINITION  -- a premise the author chooses. Never "proved". It may carry an open question;
                        every node built on it inherits that question, so you always see what rests on it.
  DERIVED            -- must be PROVEN by an exact check (sympy simplify(...) == 0, or exact arithmetic).

Check outcomes: PROVEN, UNPROVEN (exact check did not reach 0: sympy can give false negatives, so this is
"not shown", not "false"), FAIL (shown false by an exact counterexample). A node whose parent is not PROVEN
or a definition cannot be built at all: nothing can rest on an unchecked step.

Every node gets a hash of (name, statement, check source, parent hashes, result). Change anything upstream
and every downstream hash changes. The optional `tex` (LaTeX statement) and `notes` (curated supporting notes) fields are
presentation for the graph site (graph_site/) and are deliberately left out of the hash. Tags TUNED / open questions propagate to all descendants.
"""
import atexit
import hashlib
import inspect
import json
import os
import re
import sys
import time

KINDS = ('CITED', 'DEFINITION', 'AUTHOR-DEFINITION', 'DERIVED')

# ------------------------------------------------------------------ check / derivation cache
# A check (or a derivation) is re-run only when something it can depend on changes. The key is the node itself (name, kind,
# statement, check code, parent hashes) plus a fingerprint of its layer file AND every layer below it (and q5.py), with the
# presentation-only parts (.tex / .notes assignments and derive(...) calls) removed, so LaTeX and notes edits never re-run a
# check. A cached result reproduces the same detail string, so node hashes are identical with or without the cache.
_PROOF = os.path.dirname(os.path.abspath(__file__))
_CACHE_PATH = os.path.join(_PROOF, '.cache', 'checks.json')
try:
    with open(_CACHE_PATH) as _fh:
        _CACHE = json.load(_fh)
except (OSError, ValueError):
    _CACHE = {}
STATS = dict(check_hit=0, check_run=0, derive_hit=0, derive_run=0, t_check=0.0, t_derive=0.0)
_FP = {}
_RAW = {}
VERBOSE = os.environ.get('PROOF_VERBOSE', '1') != '0'


def _say(msg):
    if VERBOSE:
        print(msg, file=sys.stderr, flush=True)


def _stmt_end(text, i):
    """index just after the statement starting at text[i] (bracket- and string-aware, Python syntax)"""
    depth, k, n = 0, i, len(text)
    while k < n:
        c = text[k]
        if c in 'rRbBfFuU' and k + 1 < n and text[k + 1] in '\'"' and (k == 0 or not (text[k - 1].isalnum() or text[k - 1] == '_')):
            k += 1; continue
        if text.startswith("'''", k) or text.startswith('"""', k):
            q = text[k:k + 3]; k = text.index(q, k + 3) + 3; continue
        if c in '\'"':
            k += 1
            while text[k] != c:
                k += 2 if text[k] == '\\' else 1
            k += 1; continue
        if c == '#':
            k = text.find('\n', k); k = n if k < 0 else k; continue
        if c in '([{':
            depth += 1
        elif c in ')]}':
            depth -= 1
        elif c == '\n' and depth == 0:
            return k + 1
        k += 1
    return n


_PRES = re.compile(r'^(?:\w+\.(?:tex|notes) = |derive\()', re.M)


def _clean(text):
    out, i = [], 0
    while True:
        m = _PRES.search(text, i)
        if not m:
            out.append(text[i:]); return ''.join(out)
        out.append(text[i:m.start()]); i = _stmt_end(text, m.start())


def _fingerprint(path):
    """hash of this layer file and every layer below it (presentation stripped), plus q5.py"""
    base = os.path.basename(path or '')
    m = re.match(r'layer(\d+)\.py$', base)
    if path is None or not (m or base == 'root.py'):
        return 'nofile'
    top = int(m.group(1)) if m else 0
    if top not in _FP:
        files = ['root.py'] + [f'layer{i}.py' for i in range(1, top + 1)] + ['q5.py']
        h = hashlib.sha256()
        for fn in files:
            p = os.path.join(_PROOF, fn)
            if os.path.exists(p):
                h.update(fn.encode()); h.update(_clean(open(p, encoding='utf-8').read()).encode())
        _FP[top] = h.hexdigest()
    return _FP[top]


def _save_cache():
    if STATS['check_run'] or STATS['derive_run']:
        os.makedirs(os.path.dirname(_CACHE_PATH), exist_ok=True)
        with open(_CACHE_PATH, 'w') as fh:
            json.dump(_CACHE, fh)


atexit.register(_save_cache)


def cached_expr(tag, expr, compute):
    """an exact sympy result cached on disk, keyed by the srepr of the input expression; recomputed if the input changes"""
    import sympy as sp
    key = f'e:{tag}:' + hashlib.sha256(sp.srepr(expr).encode()).hexdigest()
    hit = _CACHE.get(key)
    if hit is not None:
        STATS['check_hit'] += 1
        return sp.sympify(hit)
    t0 = time.time(); val = compute(); dt = time.time() - t0
    STATS['check_run'] += 1; STATS['t_check'] += dt
    _say(f'  [{tag}] computed in {dt:.1f} s')
    _CACHE[key] = sp.srepr(val)
    return val


def cache_report():
    return (f"checks: {STATS['check_hit']} cached, {STATS['check_run']} run ({STATS['t_check']:.1f} s); "
            f"derivations: {STATS['derive_hit']} cached, {STATS['derive_run']} run ({STATS['t_derive']:.1f} s)")
OK_PARENT = ('PROVEN', 'DEFINED', 'CITED')


class NotBuildable(Exception):
    pass


class Node:
    registry = []

    def __init__(self, name, kind, statement, parents=(), check=None, source='', question=None, tuned=False, fix=None, tex=None,
                 notes=None):
        if kind not in KINDS:
            raise ValueError(kind)
        for p in parents:
            if not isinstance(p, Node):
                raise NotBuildable(f'{name}: parent {p!r} is not a Node')
            if p.status not in OK_PARENT:
                raise NotBuildable(f'{name}: parent {p.name} has status {p.status}')
        self.name, self.kind, self.statement, self.parents, self.source = name, kind, statement, tuple(parents), source
        self.questions = sorted({q for p in parents for q in p.questions} | ({question} if question else set()))
        self.tuned = tuned or any(p.tuned for p in parents)
        code = inspect.getsource(check) if check is not None else ''
        if check is None:
            result, detail = True, 'no check'
        else:
            src = inspect.getsourcefile(check)
            key = hashlib.sha256('\x1f'.join([name, kind, statement, code, *[p.hash for p in parents],
                                                _fingerprint(src)]).encode()).hexdigest()
            hit = _CACHE.get('c:' + key)
            if hit is not None:
                result, detail = {1: True, 0: None, -1: False}[hit[0]], hit[1]
                STATS['check_hit'] += 1
            else:
                t0 = time.time(); result, detail = check(); dt = time.time() - t0
                STATS['check_run'] += 1; STATS['t_check'] += dt
                if dt > 5:
                    _say(f'  [check] {name}: {dt:.1f} s')
                if isinstance(detail, str):
                    _CACHE['c:' + key] = [{True: 1, None: 0, False: -1}[result], detail]
        if kind == 'DERIVED':
            self.status = {True: 'PROVEN', None: 'UNPROVEN', False: 'FAIL'}[result]
        elif kind == 'CITED':
            self.status = 'CITED'
        else:
            if result is False:
                raise NotBuildable(f'{name}: definition sanity check failed: {detail}')
            self.status = 'DEFINED'
        self.detail = detail
        self.fix = list(fix or [])            # [(file, lines, says, should_say)] -- paper corrections this node supports
        self.tex = tex                        # LaTeX form of the statement (presentation only: NOT part of the hash)
        self.notes = notes                    # curated, current supporting notes (presentation only: NOT part of the hash)
        h = hashlib.sha256()
        for part in (name, kind, statement, code, repr(detail), *[p.hash for p in self.parents]):
            h.update(part.encode())
        self.hash = h.hexdigest()[:12]
        # where the proof lives (presentation only: NOT part of the hash)
        self.check_name = getattr(check, '__name__', None) if check is not None else None
        try:
            self.check_file = os.path.relpath(inspect.getsourcefile(check), os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
            self.check_line = inspect.getsourcelines(check)[1]
        except (TypeError, OSError):
            self.check_file, self.check_line = None, None
        self.check_code = code
        self.derivation = None                # verified step-by-step derivation (derive(); presentation only)
        Node.registry.append(self)

    def line(self):
        q = f'  [open: {", ".join(self.questions)}]' if self.questions else ''
        t = '  [TUNED]' if self.tuned else ''
        par = ', '.join(p.name for p in self.parents) or '-'
        fx = ''.join(f'\n    fix: {f_} {l_}: says "{a_}" -> should say "{b_}"' for f_, l_, a_, b_ in self.fix)
        return (f'{self.hash}  {self.status:8s} {self.kind:17s} {self.name}\n'
                f'    {self.statement}\n    parents: {par}{t}{q}\n    source: {self.source or "-"}\n'
                f'    check: {self.detail}' + fx)


def _strip_pow_abs(t):
    import sympy as sp
    while True:
        if t.is_Pow and t.exp.is_Integer and t.exp > 0:
            t = t.base
        elif t.func is sp.Abs:
            t = t.args[0]
        else:
            return t


def _exact_zero(e):
    """Exact symbolic check that a sympy expression is identically zero, cheapest exact step first."""
    import sympy as sp
    e = sp.sympify(e)
    if e == 0:
        return True
    stripped = _strip_pow_abs(e)
    if stripped is not e and _exact_zero(stripped):
        return True
    if e.is_Add and len(e.args) <= 12:
        bases = [_strip_pow_abs(a) for a in e.args]
        if all(b is not a for b, a in zip(bases, e.args)):
            if all(_exact_zero(b) for b in bases):
                return True
    has_den = lambda x: any(p.exp.is_number and p.exp < 0 for p in x.atoms(sp.Pow))
    pythag = lambda x: sp.expand(x.replace(
        lambda a: a.is_Pow and a.base.func == sp.cos and a.exp.is_Integer and a.exp >= 2,
        lambda a: (1 - sp.sin(a.base.args[0]) ** 2) ** (int(a.exp) // 2) * (a.base if int(a.exp) % 2 else 1)))
    if has_den(e):
        num, den = sp.fraction(sp.together(e))
        if den != 0 and sp.expand(num) == 0:
            return True
    e1 = sp.expand(e)
    if e1 == 0:
        return True
    if has_den(e1):
        num, den = sp.fraction(sp.together(e1))
        if den != 0 and sp.expand(num) == 0:
            return True
    if e1.has(sp.I):                                     # only split into real/imaginary parts when i actually appears
        e1 = sp.expand(sp.expand_complex(e1))
        if e1 == 0:
            return True
    if e1.has(sp.sin, sp.cos, sp.tan, sp.cot, sp.sec, sp.csc):
        if pythag(e1) == 0:
            return True
        e2 = sp.expand(sp.expand_trig(e1))
        if e2 == 0 or pythag(e2) == 0:
            return True
        if has_den(e2):
            num, den = sp.fraction(sp.together(e2))
            if den != 0 and sp.expand(num) == 0:
                return True
        if sp.trigsimp(e2) == 0:
            return True
    return sp.simplify(e) == 0


def zero(expr):
    """Exact check that a sympy expression is identically zero. True / None (not shown)."""
    import sympy as sp
    if _exact_zero(expr):
        return (True, 'simplify -> 0')
    return (None, f'simplify -> {sp.simplify(expr)}')


def ledger():
    return '\n\n'.join(n.line() for n in Node.registry)


def derive(node, steps):
    """Attach a step-by-step derivation to a node. Each step is (latex,) for a definition or a restatement, or
    (latex, lhs, rhs) checked as an exact sympy identity lhs - rhs == 0, or (latex, lhs, rhs, tol) checked numerically to tol.
    A step that does not hold stops the build (NotBuildable): a derivation shown to a reader can never drift from the code.
    Presentation only: not part of the node hash."""
    import sympy as sp
    caller = inspect.stack()[1].filename
    if caller not in _RAW:
        _RAW[caller] = open(caller, encoding='utf-8').read() if os.path.exists(caller) else ''
    raw = _RAW[caller]
    key = hashlib.sha256('\x1f'.join([node.name, node.hash, _fingerprint(caller), raw,
                                       *[str(st[0]) for st in steps]]).encode()).hexdigest()
    hit = _CACHE.get('d:' + key)
    if hit is not None:
        node.derivation = hit; STATS['derive_hit'] += 1
        return node
    t_all = time.time()
    out = []
    for st in steps:
        tex, lhs, rhs, tol = (list(st) + [None, None, None])[:4]
        if lhs is None:
            out.append(dict(tex=tex, ok=None)); continue
        t0 = time.time()
        lhs, rhs = (lhs() if callable(lhs) else lhs), (rhs() if callable(rhs) else rhs)   # callables: evaluated only when checking
        d = sp.sympify(lhs) - sp.sympify(rhs)
        if tol is not None:
            ok = abs(float(sp.N(d, 30))) < tol
        else:
            ok = all(_exact_zero(e) for e in d) if hasattr(d, 'applyfunc') else _exact_zero(d)
        dt = time.time() - t0
        if dt > 5:
            _say(f'  [derive] {node.name} step {len(out) + 1}: {dt:.1f} s')
        if not ok:
            raise NotBuildable(f'{node.name}: derivation step does not hold: {tex}  (lhs - rhs = {sp.simplify(d)})')
        out.append(dict(tex=tex, ok=True, how='exact' if tol is None else f'numeric, |lhs - rhs| < {tol:g}'))
    node.derivation = out
    _CACHE['d:' + key] = out; STATS['derive_run'] += 1; STATS['t_derive'] += time.time() - t_all
    return node


def node_dict(n):
    """Plain-data view of a node for export (graph_site/build.py)."""
    return dict(name=n.name, kind=n.kind, status=n.status, hash=n.hash, statement=n.statement, tex=n.tex, notes=n.notes,
                parents=[p.name for p in n.parents], source=n.source, check=str(n.detail), questions=list(n.questions),
                tuned=n.tuned, fix=[list(x) for x in n.fix], check_name=n.check_name, check_file=n.check_file,
                check_line=n.check_line, check_code=n.check_code, derivation=n.derivation)
