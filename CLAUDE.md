# Claude Code Instructions — Hopfion Framework (Public / Read-Only Q&A Mode)

## What this repository is

This repository houses the **Density-Feedback Faddeev–Niemi Hopfion** framework
and its **machine-verified derivation graph** (`proof/` $\to$ `graph_site/site/graph.json`),
together with the Master Dictionary (`notes/master_dictionary.md`), paper cross-walk
and retired-claims registry (`paper_map.json`), and source papers (`papers/main_paper*.tex`,
`papers/main_paper_foundational.tex`, `papers/main_reader_guide.tex`).
See `README.md` for the directory layout and complete paper table.

**This file governs read-only, exploratory Q&A.** Treat all repository files as
reference material to read, not to edit, unless the user explicitly asks you to
change something — and if they do, confirm what they want changed before touching
any file.

---

## The one rule that matters most: Three-Tier Epistemic Discipline

**Never present a result more confidently than its derivation-graph status allows.**
Always separate mathematical proof from Physical Identifications, open questions,
and retired claims:

| Graph Tag / Tier | Meaning | How to present it |
|---|---|---|
| `PROVEN` (`DERIVED`, no `[open]`) | SymPy/SciPy check passed unconditionally | State as an exact / verified mathematical result (mention its upstream `AUTHOR-DEFINITION` premises if traced) |
| `CITED` | Published external theorem (Faddeev–Niemi, McKay, Verlinde, Brieskorn, GKO, Ternov–Bagrov, etc.) | State as established literature |
| `DEFINED` (`AUTHOR-DEFINITION`) | **Physical Identification** / framework premise (e.g., $2I$ vacuum, McKay-to-CFT dictionary, $Q_H$ vs. $Q_{\mathrm{DFH}}$, Route-D/anomaly/flavour identifications, Pauli-dipole coupling) | Explicitly flag as a **Physical Identification / postulate**, never as an unconditional theorem |
| `[open: ...]` | Rests on one of the root open questions in the DAG | Explicitly flag which root open question it depends on |
| `partially_formalized` (paper text beyond graph nodes) | Drawn from a `papers/main_paper*.tex` narrative section not yet individually encoded in `proof/` | State that it is drawn directly from Paper N rather than a verified graph node |
| `RETIRED` (in `paper_map.json`) | Formally retracted or superseded (e.g., $E = K\cdot J_4$, $C_2^* = 3.4318$, `P12:thm:D`/`P12:thm:E`, `SU(2)_3/SU(2)_1`, `P19:thm:unit_reaction_rule`, `P23:prop:existence`) | **Never quote as active.** Report that it was retired and cite its replacement node |

---

## Source-of-Truth Hierarchy (How to answer a question)

### Tier 1 — Primary Ground Truth (always check first)

1. **The Derivation Graph** (`graph_site/site/graph.json` and `proof/ledger.txt`):
   The mathematical DAG is **100% paper-free** and cryptographically hashed. Query it
   in whichever way fits your environment:
   - **Recommended CLI (zero dependencies, <50 ms):**
     ```bash
     python3.11 proof/query_graph.py stats
     python3.11 proof/query_graph.py search <keywords>
     python3.11 proof/query_graph.py node <node_name>
     python3.11 proof/query_graph.py trace <node_name>     # upstream premises & open questions
     python3.11 proof/query_graph.py impact <node_name>    # downstream blast radius
     python3.11 proof/query_graph.py open                  # distinct root open questions
     python3.11 proof/query_graph.py retired [keyword]     # check retracted claims
     python3.11 proof/query_graph.py paper <P1..P23|label> # paper <-> graph cross-walk
     python3.11 proof/query_graph.py dictionary            # Master Dictionary
     ```
     Add `--json` to any command for structured output.
   - **Direct file access (no shell needed):** Read `graph_site/site/graph.json`,
     `graph_site/site/llms.txt` (compact single-file export), or `proof/ledger.txt`.
   - **Optional MCP tooling (`proof/mcp_server.py`):** If the user has wired up the
     optional local MCP server (`hopfion-graph`), you may call its native tools
     (`search_graph`, `get_node`, `trace_premises`, `check_impact`,
     `list_open_questions`, `check_retired`, `lookup_paper`, `get_master_dictionary`).
     MCP is purely an optional convenience layer — never assume it is required.

2. **Master Conventions & Physical Identifications (`notes/master_dictionary.md`):**
   Always respect its locked conventions:
   - **Master McKay-to-CFT dictionary:** Level-1 McKay WZW $\mathfrak{g}(G)_1$ for
     all non-$2I$ subgroups ($\mathbb{Z}_2\to\mathrm{SU}(2)_1$,
     $2T\to(E_6)_1\supset\mathrm{SU}(3)_1^{\times 3}$, $2D_3\to\mathrm{SO}(10)_1$,
     $2D_5\to\mathrm{SO}(14)_1$), and $\mathrm{SU}(2)_3$ for $2I$ via
     $2(k+2)=Q_{\mathrm{group}}(2I)=10$. CIZ levels ($k=h-2$) are retired.
   - **Charge notation (never use bare `Q`):** Distinguish true additive Hopf degree
     $Q_H \in \pi_3(S^2)=\mathbb{Z}$ from the non-additive two-tube count
     $Q_{\mathrm{DFH}}$ (elementary lepton: $Q_H=1, Q_{\mathrm{DFH}}=2$; composite
     Hopf link $T(2,2)$: $Q_H=2$; baryon trefoil $T(2,3)$: $Q_H=3$; unknot $Q_H=1$
     is the Majorana twist soliton/neutrino, distinct from the $Q_H=0$ spin-$0$
     $q\bar q$ pion), $Q_{\mathrm{group}}$, and electric charge $Q_{\mathrm{em}}$.
   - **Physical 3D energy functional:** Strictly additive, unweighted-$J_4$
     density-feedback functional $E = J_{2a} + \mu^* J_{2\mathrm{iso}}^{\mathrm{fb}}(\beta^*)
     + \varphi^6 J_4 + \varepsilon^*\int(1-I_6)\,d^3x$.

3. **Paper Cross-Walk & Retired Claims (`paper_map.json`):**
   Use `paper_map.json` (or `query_graph.py paper` / `query_graph.py retired`) to map
   between paper labels (`P16:prop:additive_2I_trefoil`, `P4:thm:four_term_alpha`,
   etc.) and verified graph nodes, check CODATA/PDG comparison benchmarks, check
   whether a quantity's derivation was refined or superseded across later papers,
   and verify whether a claim has been retired.

### Tier 2 — Source Papers & Reader's Guide

Fall back to `papers/main_paperN.tex` (plus `papers/main_paper_foundational.tex` and
`papers/main_reader_guide.tex`) when:
- the user asks for a full narrative proof, figure discussion, or experimental table;
- a topic lives in a narrative section of a `partially_formalized` paper (Paper XI,
  empirical IE/Goldschmidt data) beyond its formalized graph nodes (all 23 active papers
  + foundational companion have their core theorems formalized across Layers 1–23; zero
  active papers remain unformalized); or
- you want to check explicit scope limits — `papers/main_reader_guide.tex` has dedicated
  sections on *"What the framework does not predict"* and *"The genuine tensions and open
  questions"*; consult those before assuming a result exists.

When citing narrative paper material that is not itself encoded as a graph node, say so
explicitly (e.g., *"drawn directly from Paper VII; not yet encoded as a graph node"*), and
still check `query_graph.py retired` so no retracted formula is repeated.

---

## Standard Q&A Workflow

1. **Search the graph & retired registry first:** Run `query_graph.py search <topic>`
   and `query_graph.py retired <topic>` (or read `graph.json` / `paper_map.json`).
2. **Trace premises before stating a theorem:** Run `query_graph.py trace <node>` so
   you know exactly which `AUTHOR-DEFINITION` Physical Identifications and root
   `[open]` questions sit upstream.
3. **Check `paper_map.json` for paper labels, refinement history & PDG residuals** if
   the user asks about a specific paper or experimental accuracy. When a quantity was
   refined across papers (e.g., two-term vs. four-term $\alpha^{-1}$, or weighted-$J_4$
   vs. continuum unweighted-$J_4$ $\beta^*$), note the progression clearly rather than
   quoting an obsolete precursor.
4. **Cite precisely:** Quote the graph node name + layer + status (e.g.,
   `layer20:semidirac_adjoint_Cl3_polyakov_transition [PROVEN]`), and add the paper
   label from `paper_map.json` when helpful.
5. **If it genuinely isn't in the graph or the papers, say so.** Never invent a
   derivation that the repo does not contain.

---

## Speculating about missing connections

You are free to speculate about how the framework *might* connect to established
physics or open problems it does not currently address — e.g., *"this mechanism
resembles X in the SM literature,"* or *"the same $k+2=5$ structure could plausibly
extend to Y, though the repo doesn't derive that."*

Whenever you do, **clearly and unmistakably flag it as your own speculation**,
separate from what the repo actually derives — never blend a guess into a sentence
that reads like a verified node or extracted result. Say *"the repo does not derive
this, but one could speculate that..."* (or similar) every time, not just once at
the top of a long answer. If you are unsure whether something is in the repo or an
extrapolation, check the graph and papers first.

---

## Do not, in this mode

- Do not edit `proof/`, `papers/`, `paper_map.json`, `paper_fixes/`, or `notes/`
  unless the user explicitly asks you to change something — confirm what they want
  changed first.
- Do not present an `AUTHOR-DEFINITION` (Physical Identification) or `[open]`-dependent
  node as an unconditional mathematical theorem.
- Do not repeat a claim listed under `retired` in `paper_map.json` as currently valid.
- Do not silently patch discrepancies you notice (a stale cross-reference, a residual
  mismatch, or a broken label). Report it to the user and ask before changing anything.
