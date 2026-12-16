#!/usr/bin/env python3.11
"""Zero-dependency query CLI & library for the Hopfion Derivation Graph.

Reads:
  - graph_site/site/graph.json  (Tier 1 verified mathematical DAG; paper-free)
  - notes/master_dictionary.md  (Tier 1 Physical Identifications & notation standard)
  - paper_map.json              (Tier 1 paper cross-walk, PDG benchmarks, and retired claims)

Usage:
  python3.11 proof/query_graph.py stats
  python3.11 proof/query_graph.py search <query>
  python3.11 proof/query_graph.py node <node_name>
  python3.11 proof/query_graph.py trace <node_name>
  python3.11 proof/query_graph.py impact <node_name>
  python3.11 proof/query_graph.py open
  python3.11 proof/query_graph.py retired [query]
  python3.11 proof/query_graph.py paper <P1..P23|F|RG|label>
  python3.11 proof/query_graph.py dictionary
  (Add --json to any command for machine-readable JSON output.)
"""
import argparse
import json
import os
import sys
from collections import deque

PROOF_DIR = os.path.dirname(os.path.abspath(__file__))
ROOT_DIR = os.path.dirname(PROOF_DIR)
GRAPH_PATH = os.path.join(ROOT_DIR, "graph_site", "site", "graph.json")
DICT_PATH = os.path.join(ROOT_DIR, "notes", "master_dictionary.md")
MAP_PATH = os.path.join(ROOT_DIR, "paper_map.json")


class GraphIndex:
    def __init__(self, graph_path=GRAPH_PATH, map_path=MAP_PATH, dict_path=DICT_PATH):
        with open(graph_path, encoding="utf-8") as fh:
            self.raw = json.load(fh)
        self.layers = self.raw["layers"]
        self.nodes = {}
        self.layer_of = {}
        self.children = {}
        for ly in self.layers:
            for nd in ly["nodes"]:
                name = nd["name"]
                self.nodes[name] = nd
                self.layer_of[name] = ly
                self.children.setdefault(name, [])
        for name, nd in self.nodes.items():
            for p in nd.get("parents", []):
                self.children.setdefault(p, []).append(name)
        for k in self.children:
            self.children[k].sort()
        self.paper_map = {}
        if os.path.exists(map_path):
            with open(map_path, encoding="utf-8") as fh:
                self.paper_map = json.load(fh)
        self.dict_path = dict_path

    def stats(self):
        counts = {}
        kinds = {}
        for nd in self.nodes.values():
            counts[nd["status"]] = counts.get(nd["status"], 0) + 1
            kinds[nd["kind"]] = kinds.get(nd["kind"], 0) + 1
        return {
            "total_nodes": len(self.nodes),
            "total_layers": len(self.layers),
            "status_counts": counts,
            "kind_counts": kinds,
            "root_open_questions": len(self.open_questions()),
            "retired_entries": len(self.paper_map.get("retired", [])),
        }

    def resolve_node(self, query):
        if query in self.nodes:
            return query
        ql = query.lower()
        exact_ci = [k for k in self.nodes if k.lower() == ql]
        if len(exact_ci) == 1:
            return exact_ci[0]
        substr = [k for k in self.nodes if ql in k.lower()]
        if len(substr) == 1:
            return substr[0]
        return None

    def get_node(self, name):
        key = self.resolve_node(name)
        if not key:
            return None
        nd = self.nodes[key]
        ly = self.layer_of[key]
        pm = self.paper_map.get("nodes", {}).get(key, {})
        return {
            "name": key,
            "layer": ly["key"],
            "layer_title": ly["title"],
            "kind": nd["kind"],
            "status": nd["status"],
            "hash": nd.get("hash", ""),
            "statement": nd.get("statement", ""),
            "tex": nd.get("tex", ""),
            "detail": nd.get("detail", ""),
            "source": nd.get("source", ""),
            "parents": nd.get("parents", []),
            "children": self.children.get(key, []),
            "questions": nd.get("questions", []),
            "paper_crosswalk": pm,
        }

    def search(self, query, limit=20):
        tokens = [t for t in query.lower().split() if t]
        if not tokens:
            return []
        pm_nodes = self.paper_map.get("nodes", {})
        scored = []
        for name, nd in self.nodes.items():
            pm = pm_nodes.get(name, {})
            hay = " ".join([
                name,
                nd.get("statement", ""),
                nd.get("tex", ""),
                nd.get("detail", "") or "",
                " ".join(pm.get("papers", [])),
                pm.get("notes", ""),
                pm.get("predicted", ""),
            ]).lower()
            if all(t in hay for t in tokens):
                score = 0
                for t in tokens:
                    if t in name.lower():
                        score += 5
                    if t in " ".join(pm.get("papers", [])).lower():
                        score += 4
                    score += hay.count(t)
                scored.append((score, name))
        scored.sort(key=lambda x: (-x[0], x[1]))
        out = []
        for _, name in scored[:limit]:
            nd = self.nodes[name]
            ly = self.layer_of[name]
            out.append({
                "name": name,
                "layer": ly["key"],
                "kind": nd["kind"],
                "status": nd["status"],
                "questions": nd.get("questions", []),
                "statement": nd.get("statement", "")[:220],
                "papers": pm_nodes.get(name, {}).get("papers", []),
            })
        return out

    def trace(self, name):
        key = self.resolve_node(name)
        if not key:
            return None
        visited = set()
        order = []
        q = deque([key])
        while q:
            cur = q.popleft()
            if cur in visited:
                continue
            visited.add(cur)
            order.append(cur)
            for p in self.nodes[cur].get("parents", []):
                if p not in visited:
                    q.append(p)
        ancestors = [n for n in order if n != key]
        cited = [n for n in ancestors if self.nodes[n]["kind"] == "CITED"]
        auth_defs = [n for n in ancestors if self.nodes[n]["kind"] == "AUTHOR-DEFINITION"]
        defs = [n for n in ancestors if self.nodes[n]["kind"] == "DEFINITION"]
        derived = [n for n in ancestors if self.nodes[n]["kind"] == "DERIVED"]
        root_qs = []
        for n in order:
            nd = self.nodes[n]
            p_qs = {qq for p in nd.get("parents", []) for qq in self.nodes[p].get("questions", [])}
            for qq in nd.get("questions", []):
                if qq not in p_qs:
                    root_qs.append({"node": n, "layer": self.layer_of[n]["key"], "question": qq})
        return {
            "target": key,
            "target_kind": self.nodes[key]["kind"],
            "target_status": self.nodes[key]["status"],
            "total_ancestors": len(ancestors),
            "author_definitions": [{"name": n, "layer": self.layer_of[n]["key"], "statement": self.nodes[n]["statement"][:180]} for n in auth_defs],
            "cited_sources": [{"name": n, "layer": self.layer_of[n]["key"], "source": self.nodes[n].get("source", "")} for n in cited],
            "root_open_questions": root_qs,
            "counts": {"DERIVED": len(derived), "AUTHOR-DEFINITION": len(auth_defs), "DEFINITION": len(defs), "CITED": len(cited)},
        }

    def impact(self, name):
        key = self.resolve_node(name)
        if not key:
            return None
        visited = set()
        order = []
        q = deque([key])
        while q:
            cur = q.popleft()
            if cur in visited:
                continue
            visited.add(cur)
            order.append(cur)
            for c in self.children.get(cur, []):
                if c not in visited:
                    q.append(c)
        desc = [n for n in order if n != key]
        return {
            "source": key,
            "source_kind": self.nodes[key]["kind"],
            "direct_children": self.children.get(key, []),
            "total_descendants": len(desc),
            "descendants": [{"name": n, "layer": self.layer_of[n]["key"], "kind": self.nodes[n]["kind"], "status": self.nodes[n]["status"]} for n in desc],
        }

    def open_questions(self):
        roots = []
        for ly in self.layers:
            for nd in ly["nodes"]:
                p_qs = {q for p in nd.get("parents", []) for q in self.nodes[p].get("questions", [])}
                for q in nd.get("questions", []):
                    if q not in p_qs:
                        dep_nodes = [n for n, d in self.nodes.items() if q in d.get("questions", [])]
                        roots.append({
                            "layer": ly["key"],
                            "node": nd["name"],
                            "question": q,
                            "dependent_count": len(dep_nodes),
                            "dependent_nodes": sorted(dep_nodes),
                        })
        return roots

    def retired(self, query=""):
        items = self.paper_map.get("retired", [])
        if not query:
            return items
        tokens = [t for t in query.lower().split() if t]
        out = []
        for it in items:
            hay = " ".join([
                it.get("id", ""),
                " ".join(it.get("former_claims", [])),
                " ".join(it.get("papers", [])),
                it.get("reason", ""),
                it.get("replacement_node", ""),
            ]).lower()
            if all(t in hay for t in tokens):
                out.append(it)
        return out

    def lookup_paper(self, query):
        papers = self.paper_map.get("papers", {})
        q_up = query.upper()
        if q_up in papers:
            info = dict(papers[q_up])
            mapped = [k for k, v in self.paper_map.get("nodes", {}).items()
                      if any(lbl.upper().startswith(q_up + ":") for lbl in v.get("papers", []))]
            ret = [r for r in self.paper_map.get("retired", []) if q_up in r.get("papers", [])]
            return {"paper_id": q_up, **info, "mapped_nodes": sorted(mapped), "retired_in_paper": ret}
        # Otherwise search by paper label (e.g. P16:prop:additive_2I_trefoil)
        ql = query.lower()
        node_hits = [k for k, v in self.paper_map.get("nodes", {}).items()
                     if any(ql in lbl.lower() for lbl in v.get("papers", []))]
        ret_hits = self.retired(query)
        return {"query": query, "mapped_nodes": sorted(node_hits), "retired_matches": ret_hits}

    def dictionary(self):
        if not os.path.exists(self.dict_path):
            return ""
        with open(self.dict_path, encoding="utf-8") as fh:
            return fh.read()


def _print_human(cmd, data):
    if data is None:
        print("Not found.")
        return
    if cmd == "stats":
        print(f"Derivation Graph: {data['total_nodes']} nodes across {data['total_layers']} layers")
        print(f"  Status: {data['status_counts']}")
        print(f"  Kinds:  {data['kind_counts']}")
        print(f"  Root open questions: {data['root_open_questions']} | Retired claims catalogued: {data['retired_entries']}")
    elif cmd == "search":
        if not data:
            print("No matching nodes.")
            return
        for it in data:
            qtag = f"  [open:{len(it['questions'])}]" if it["questions"] else ""
            ptag = f"  papers={it['papers']}" if it["papers"] else ""
            print(f"[{it['status']:7s} | {it['kind']:17s} | {it['layer']}] {it['name']}{qtag}{ptag}")
            print(f"    {it['statement']}")
    elif cmd == "node":
        print(f"{data['name']}  ({data['layer']} — {data['layer_title']})")
        print(f"  kind={data['kind']}  status={data['status']}  hash={data['hash']}")
        print(f"  statement: {data['statement']}")
        if data["detail"]:
            print(f"  check:     {data['detail']}")
        if data["source"]:
            print(f"  source:    {data['source']}")
        print(f"  parents:   {data['parents']}")
        print(f"  children:  {data['children']}")
        if data["questions"]:
            print(f"  open:      {data['questions']}")
        if data["paper_crosswalk"]:
            print(f"  crosswalk: {json.dumps(data['paper_crosswalk'])}")
    elif cmd == "trace":
        print(f"Upstream premise cone of {data['target']} ({data['target_kind']}, {data['target_status']}):")
        print(f"  Ancestors: {data['total_ancestors']} ({data['counts']})")
        print(f"  Physical Identifications / AUTHOR-DEFINITIONs ({len(data['author_definitions'])}):")
        for ad in data["author_definitions"]:
            print(f"    - [{ad['layer']}] {ad['name']}: {ad['statement']}")
        print(f"  Root open questions ({len(data['root_open_questions'])}):")
        for rq in data["root_open_questions"]:
            print(f"    - [{rq['layer']}:{rq['node']}] {rq['question']}")
        if not data["root_open_questions"]:
            print("    (none — mathematically unconditional modulo listed premises)")
        print(f"  Cited external theorems ({len(data['cited_sources'])}): {[c['name'] for c in data['cited_sources']]}")
    elif cmd == "impact":
        print(f"Downstream impact of {data['source']} ({data['source_kind']}): {data['total_descendants']} descendant(s)")
        print(f"  Direct children ({len(data['direct_children'])}): {data['direct_children']}")
        for d in data["descendants"]:
            print(f"    - [{d['layer']} | {d['status']} | {d['kind']}] {d['name']}")
    elif cmd == "open":
        print(f"Root open questions ({len(data)}):")
        for i, rq in enumerate(data, 1):
            print(f"  {i}. [{rq['layer']}:{rq['node']}] ({rq['dependent_count']} dependent node(s))")
            print(f"     {rq['question']}")
    elif cmd == "retired":
        if not data:
            print("No matching retired claims.")
            return
        for r in data:
            print(f"[RETIRED: {r['id']}] papers={r['papers']}")
            print(f"  former:      {', '.join(r['former_claims'])}")
            print(f"  reason:      {r['reason']}")
            print(f"  replacement: {r['replacement_node']}")
    elif cmd == "paper":
        print(json.dumps(data, indent=2, ensure_ascii=False))
    elif cmd == "dictionary":
        print(data)


def main(argv=None):
    common = argparse.ArgumentParser(add_help=False)
    common.add_argument("--json", action="store_true", dest="as_json", default=argparse.SUPPRESS,
                        help="Output raw JSON.")
    p = argparse.ArgumentParser(description="Query the Hopfion Derivation Graph (Tier 1 source of truth).")
    p.add_argument("--json", action="store_true", dest="as_json", default=False, help="Output raw JSON.")
    sub = p.add_subparsers(dest="cmd", required=True)
    sub.add_parser("stats", parents=[common])
    s_search = sub.add_parser("search", parents=[common])
    s_search.add_argument("query", nargs="+")
    s_search.add_argument("--limit", type=int, default=20)
    s_node = sub.add_parser("node", parents=[common])
    s_node.add_argument("name")
    s_trace = sub.add_parser("trace", parents=[common])
    s_trace.add_argument("name")
    s_impact = sub.add_parser("impact", parents=[common])
    s_impact.add_argument("name")
    sub.add_parser("open", parents=[common])
    s_ret = sub.add_parser("retired", parents=[common])
    s_ret.add_argument("query", nargs="*")
    s_pap = sub.add_parser("paper", parents=[common])
    s_pap.add_argument("query")
    sub.add_parser("dictionary", parents=[common])

    args = p.parse_args(argv)
    idx = GraphIndex()
    if args.cmd == "stats":
        res = idx.stats()
    elif args.cmd == "search":
        res = idx.search(" ".join(args.query), limit=args.limit)
    elif args.cmd == "node":
        res = idx.get_node(args.name)
    elif args.cmd == "trace":
        res = idx.trace(args.name)
    elif args.cmd == "impact":
        res = idx.impact(args.name)
    elif args.cmd == "open":
        res = idx.open_questions()
    elif args.cmd == "retired":
        res = idx.retired(" ".join(args.query))
    elif args.cmd == "paper":
        res = idx.lookup_paper(args.query)
    elif args.cmd == "dictionary":
        res = idx.dictionary()
    else:
        res = None

    if args.as_json:
        print(json.dumps(res, indent=2, ensure_ascii=False))
    else:
        _print_human(args.cmd, res)
    if res is None:
        sys.exit(1)


if __name__ == "__main__":
    main()
