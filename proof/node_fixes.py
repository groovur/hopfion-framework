"""Open (unapplied) paper corrections supported by derivation-graph nodes, keyed by node name.

The graph layers (proof/root.py, proof/layer*.py) do not refer to the papers; the link from a paper line to the node
that justifies its correction lives here. Entries: (paper file, lines, says, should say). proof/fixes.py looks up each
node's status and hash.

All node-backed corrections (Papers I, III, V, XIV-XVII, and the foundational companion — 40 entries total)
have been applied to the TeX sources and retired as of 2026-12-08.
"""

NODE_FIXES = {}
