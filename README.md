# Density-Feedback Faddeev–Niemi Hopfion Framework
## Machine-Verified Derivation Graph & Paper Series Repository

Single measured input: **$T_{\mathrm{CMB}} = 2.7255\,\mathrm{K}$**, combined with
Hopfion topology, binary icosahedral ($2I$) group theory, and $\mathrm{SU}(2)_3$ /
McKay WZW modular data — with explicit separation between machine-verified
mathematical theorems, Physical Identifications (`AUTHOR-DEFINITION`), open
questions, and retired claims.

The density-feedback Hopfion programme sits at the intersection of three
independently established areas — topological quantum computation / anyons
($\varphi$ as the $\mathrm{SU}(2)_3$ Fibonacci quantum dimension and WZW modular
data), modular flavour symmetry ($I \cong A_5 \cong \Gamma_5$ golden-ratio lepton
mixing), and the $\mathbb{Z}_6$ centre structure of the Standard Model gauge group
(fractional charge as a triality quotient). None is novel in isolation; the
programme investigates deriving all three from a single topological origin (the
density-feedback Faddeev–Niemi Hopfion and its $2I$ McKay correspondence) and
coupling that origin to emergent gravity and cosmology.

---

### Repository Structure

```
hopfion-framework/
├── proof/                      # Machine-verified derivation DAG (root + layered modules, 100% paper-free)
│   ├── engine.py               # DAG engine, SymPy/SciPy verification & cryptographic node hashing
│   ├── root.py, layer*.py      # Verified mathematical core (run query_graph.py stats for live counts)
│   ├── query_graph.py          # Zero-dependency CLI: stats, search, node, trace, impact, open, retired, paper, dictionary
│   ├── mcp_server.py           # Optional local MCP wrapper around query_graph.py
│   └── ledger.txt              # Plain-text export of the full verified ledger
│
├── graph_site/                 # Static HTML viewer & machine-readable graph exports
│   ├── build.py                # Rebuilds proof/ledger.txt, paper_fixes/fixes.txt, and graph_site/site/*
│   └── site/
│       ├── index.html          # Interactive DAG browser (root.html, layer*.html, open.html)
│       ├── graph.json          # Full structured DAG export
│       └── llms.txt            # Compact single-file LLM export (100% paper-free)
│
├── paper_map.json              # Authoritative cross-walk: Papers I–XXIII <-> graph nodes + retired-claims registry
├── notes/                      # Master Dictionary (master_dictionary.md) & technical investigation logs
│
├── papers/                     # Source LaTeX manuscripts (main_paper1..23.tex, foundational, reader's guide)
│   └── src_paper*/             # Numerical solvers, verification scripts, and 3D HTML visualisers
│
├── CLAUDE.md                   # Active development & verification discipline
├── CLAUDE-QA.md                # Read-only Q&A / public-mode instructions (supersedes CLAUDE-UI.md)
├── CLAUDE-RESEARCH-ASSISTANT.md# Research-session epistemic & verification principles
└── claude-hopfion.md           # Framework physics glossary, sector map, and recurring test traps
```

---

### Querying the Derivation Graph

No external services or installations are needed beyond Python 3.11 (and SymPy/SciPy
only when rebuilding checks):

```bash
python3.11 proof/query_graph.py stats                  # node counts, statuses, open questions
python3.11 proof/query_graph.py search <keywords>      # search nodes by keyword
python3.11 proof/query_graph.py node <node_name>       # inspect statement, check evidence, parents
python3.11 proof/query_graph.py trace <node_name>      # trace upstream AUTHOR-DEFINITION premises & [open] questions
python3.11 proof/query_graph.py impact <node_name>     # downstream dependents
python3.11 proof/query_graph.py open                   # list distinct root open questions
python3.11 proof/query_graph.py retired [keyword]      # check retracted / superseded claims
python3.11 proof/query_graph.py paper <P1..P23|label>  # cross-walk paper <-> graph nodes
python3.11 proof/query_graph.py dictionary             # print Master McKay/Charge/Energy Dictionary
```

To rebuild the ledger, HTML site, `graph.json`, `llms.txt`, and `paper_fixes/fixes.txt`
after editing any `proof/layer*.py` file:

```bash
python3.11 graph_site/build.py
```

---

### Source Papers

`paper_map.json` is the authoritative machine-readable cross-walk linking every
paper, DOI, graph status, verified node, and retired claim.

| Key | Title | Graph Status | DOI |
|-----|-------|--------------|-----|
| Foundational | The Pentagon Number (Foundational) | formalized | [10.5281/zenodo.20173651](https://doi.org/10.5281/zenodo.20173651) |
| Reader's Guide | Reader's Guide | overview | [10.5281/zenodo.20173714](https://doi.org/10.5281/zenodo.20173714) |
| Paper I | The Density-Feedback Faddeev–Niemi Hopfion | formalized | [10.5281/zenodo.19342027](https://doi.org/10.5281/zenodo.19342027) |
| Paper II | BPS Structure and Fixed-Point Theorem | formalized | [10.5281/zenodo.19363491](https://doi.org/10.5281/zenodo.19363491) |
| Paper III | Two Constants from One Knot | formalized | [10.5281/zenodo.19478629](https://doi.org/10.5281/zenodo.19478629) |
| Paper IV | The Hopf Spoke, WZW Fermion Mass Renormalization, and $\alpha^{-1}$ | formalized | [10.5281/zenodo.19504729](https://doi.org/10.5281/zenodo.19504729) |
| Paper V | Colour Confinement, the QCD Scale, Strong CP, and the $2I$ Orbifold Spectrum | formalized *(retired quark/CKM §§ removed)* | [10.5281/zenodo.19638857](https://doi.org/10.5281/zenodo.19638857) |
| Paper VI | The Golden Tower: Fermion Scale Hierarchy | formalized | [10.5281/zenodo.19646945](https://doi.org/10.5281/zenodo.19646945) |
| Paper VII | Emergent Gravity, Director-Strain Dark Matter, and Cosmological Constraints | formalized | [10.5281/zenodo.19646953](https://doi.org/10.5281/zenodo.19646953) |
| Paper VIII | Geometry-Dependent Bell Violations | formalized | [10.5281/zenodo.18737070](https://doi.org/10.5281/zenodo.18737070) |
| Paper IX | The Born Rule, the Tsirelson Bound, and Hurwitz Algebras | formalized | [10.5281/zenodo.20075227](https://doi.org/10.5281/zenodo.20075227) |
| Paper X | Quantisation of the Hopfion Condensate | formalized | [10.5281/zenodo.20075279](https://doi.org/10.5281/zenodo.20075279) |
| Paper XI | The Golden-Spiral as a Universal Mass Hierarchy Map | partially formalized *(empirical IE/Goldschmidt data)* | [10.5281/zenodo.20173763](https://doi.org/10.5281/zenodo.20173763) |
| Paper XII | The CMB Energy Identity, Pentagon Identities, and Icosahedral Newton Series *(Revised; old profile-normalisation proof retired)* | formalized | [10.5281/zenodo.20210460](https://doi.org/10.5281/zenodo.20210460) |
| Paper XIII | Atomic Quantum Mechanics from the Hopfion Condensate | formalized | [10.5281/zenodo.20471482](https://doi.org/10.5281/zenodo.20471482) |
| Paper XIV | Exact Toroidal Geometry, Polarized Vacuum, and Level-$k$ Higgs Scaling | formalized | [10.5281/zenodo.20479790](https://doi.org/10.5281/zenodo.20479790) |
| Paper XV | The $Q_H=3$ Sector of the Density-Feedback Hopfion | formalized | [10.5281/zenodo.20691001](https://doi.org/10.5281/zenodo.20691001) |
| Paper XVI | Quark Generation Masses & the $Q_H=3$ Gradient-Flow Landscape | formalized | [10.5281/zenodo.21012650](https://doi.org/10.5281/zenodo.21012650) |
| Paper XVII | The $Q_H=1$ Sector: Topology, Group Structure, Colour Exclusion | formalized | [10.5281/zenodo.21013412](https://doi.org/10.5281/zenodo.21013412) |
| Paper XVIII | Preimage Topology and Confinement in $Q_H=3$ | formalized | [10.5281/zenodo.21047750](https://doi.org/10.5281/zenodo.21047750) |
| Paper XIX | Dynamical Origin of Quark Masses | formalized | [10.5281/zenodo.21225452](https://doi.org/10.5281/zenodo.21225452) |
| Paper XX | Dynamical Layer of the Quark Sector ($E_6$-Native Generations) | formalized | [10.5281/zenodo.23047960](https://doi.org/10.5281/zenodo.23047960) |
| Paper XXI | The D-Type Dark Sector ($2D_3$, $2D_5$ and No-$E_7$ Exclusion) | formalized | [10.5281/zenodo.23319530](https://doi.org/10.5281/zenodo.23319530) |
| Paper XXII | First-Order Polyakov Transition and Dark-Matter Co-Genesis | formalized | [10.5281/zenodo.23319779](https://doi.org/10.5281/zenodo.23319779) |
| Paper XXIII | Brieskorn Trefoil Map, Homotopy Singularity, and Feedback Scaling | formalized | [10.5281/zenodo.23427691](https://doi.org/10.5281/zenodo.23427691) |

---

### Viewing Numerical Field Snapshots & 3D Scenes

From Paper XV onward, the numerical construction and gradient-flow scripts in
`papers/src_paperN/` save condensate field snapshots as `.npy` or `.npz` files.
Inspect `.npy` snapshots directly in a browser with
`papers/src_paper16/hopfion_viewer.html` (drag-and-drop; no server needed).
To extract the director array from a `.npz` archive:

```python
import numpy as np
np.save('snapshot.npy', np.load('snapshot.npz')['n'])
```

**Static, self-contained 3D visualisations** (open directly in any browser):

| File | Shows |
|------|-------|
| `papers/src_paper11/phi_spiral_masses.html` | The $\varphi$-spiral fermion mass hierarchy ("The Golden Tower") |
| `papers/src_paper14/hopfion_torus.html` | Illustrative toroidal Hopfion geometry ($Q_H=1$ / $Q_{\mathrm{DFH}}=2$ two-tube level surfaces) |
| `papers/src_paper15/hopfion_trefoil.html` | The $Q_H=3$ trefoil knot ($T_{2,3}$, three quark colour strands) |
| `papers/src_paper18/t22_t23_transition.html` | The $T(2,2)\to T(2,3)$ reconnection ($Q_H=2\to Q_H=3$) channels |

---

### Using AI Assistants with This Repository

- **`CLAUDE-QA.md`** — **Read-only Q&A / public mode.** Enforces three-tier epistemic
  discipline (`PROVEN` vs. `AUTHOR-DEFINITION` Physical Identifications vs. `[open]`
  and `RETIRED`), queries the derivation graph and `paper_map.json` first, and flags
  any external speculation explicitly.
- **`CLAUDE.md`** — **Active development & verification rules** (computational
  verification, anti-double-counting, solver benchmarking, graph hygiene).
- **`CLAUDE-RESEARCH-ASSISTANT.md`** — Working principles for open-ended research
  investigations and error chasing.
- **`claude-hopfion.md`** — Physics glossary, locked sector map, and recurring
  testing traps (e.g., two distinct semi-Dirac easy axes, three orientational
  averaging regimes, $Q_H$ vs. $Q_{\mathrm{DFH}}$).

---

### Current Status

- **Derivation graph (`proof/` & `graph_site/site/`):** Run `python3.11 proof/query_graph.py stats` for live node, layer, and open-question counts (`0 FAIL`, `0` paper references inside `proof/` and `graph_site/site/llms.txt`).
- **Source papers (`paper_map.json`):** Foundational + Reader's Guide + Papers I–XXIII cross-walked against the derivation graph with an active retired-claims guardrail registry (no active papers left unformalized).
- **Paper fixes (`paper_fixes/fixes.txt`):** All node-backed paper corrections have been applied and retired (only the Paper XII superseded/retracted record remains logged).
