#!/usr/bin/env python3.11
"""Optional zero-dependency local MCP server (JSON-RPC 2.0 over stdio) for the Hopfion Derivation Graph.

Provides native MCP tools alongside direct CLI (`proof/query_graph.py`) and file (`graph_site/site/graph.json`)
access — purely optional tooling, never required to query the graph.

Configure in Claude Desktop / Claude Code / MCP client:
  {
    "mcpServers": {
      "hopfion-graph": {
        "command": "python3.11",
        "args": ["<repo>/proof/mcp_server.py"]
      }
    }
  }
"""
import json
import os
import sys

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from query_graph import GraphIndex  # noqa: E402

PROTOCOL_VERSION = "2024-11-05"
SERVER_INFO = {"name": "hopfion-derivation-graph", "version": "1.0.0"}

TOOLS = [
    {
        "name": "graph_stats",
        "description": "Return summary counts of the Hopfion derivation graph (nodes, layers, PROVEN/CITED/DEFINED/FAIL, root open questions, retired claims).",
        "inputSchema": {"type": "object", "properties": {}, "additionalProperties": False},
    },
    {
        "name": "search_graph",
        "description": "Search the verified Hopfion derivation graph nodes by keyword or paper label.",
        "inputSchema": {
            "type": "object",
            "properties": {
                "query": {"type": "string", "description": "Space-separated search keywords."},
                "limit": {"type": "integer", "description": "Max results (default 15).", "default": 15},
            },
            "required": ["query"],
        },
    },
    {
        "name": "get_node",
        "description": "Fetch full details of a derivation graph node (kind, status, hash, statement, verified check detail, parents, children, open questions, and paper crosswalk).",
        "inputSchema": {
            "type": "object",
            "properties": {"name": {"type": "string", "description": "Exact or unique substring node name."}},
            "required": ["name"],
        },
    },
    {
        "name": "trace_premises",
        "description": "Walk upstream from a node to return every AUTHOR-DEFINITION (Physical Identification), CITED source, and root open question it rests on.",
        "inputSchema": {
            "type": "object",
            "properties": {"name": {"type": "string", "description": "Node name to trace upstream."}},
            "required": ["name"],
        },
    },
    {
        "name": "check_impact",
        "description": "Walk downstream from a node to list every node that depends on it.",
        "inputSchema": {
            "type": "object",
            "properties": {"name": {"type": "string", "description": "Node name to trace downstream."}},
            "required": ["name"],
        },
    },
    {
        "name": "list_open_questions",
        "description": "List the distinct root open questions of the derivation graph and their dependent cones.",
        "inputSchema": {"type": "object", "properties": {}, "additionalProperties": False},
    },
    {
        "name": "check_retired",
        "description": "Check whether a claim, constant, or paper label has been formally retracted/superseded, and return its replacement node.",
        "inputSchema": {
            "type": "object",
            "properties": {"query": {"type": "string", "description": "Optional filter keyword (omit to list all retired claims).", "default": ""}},
        },
    },
    {
        "name": "lookup_paper",
        "description": "Look up a paper ID (F, RG, P1..P23) or paper label (e.g. P16:prop:additive_2I_trefoil) in paper_map.json to see its formalization status, mapped graph nodes, and retired claims.",
        "inputSchema": {
            "type": "object",
            "properties": {"query": {"type": "string", "description": "Paper ID (e.g. P19) or label."}},
            "required": ["query"],
        },
    },
    {
        "name": "get_master_dictionary",
        "description": "Return notes/master_dictionary.md (canonical 3-tier epistemic rules, Master McKay-to-CFT dictionary, Q_H vs Q_DFH charge dictionary, and standard energy functional).",
        "inputSchema": {"type": "object", "properties": {}, "additionalProperties": False},
    },
]


TOOL_MAP = {t["name"]: t for t in TOOLS}


class InvalidParamsError(ValueError):
    pass


def _validate_args(name, args):
    if name not in TOOL_MAP:
        raise InvalidParamsError(f"Unknown tool: {name}")
    if args is None:
        args = {}
    if not isinstance(args, dict):
        raise InvalidParamsError(f"Tool '{name}' arguments must be a JSON object.")
    schema = TOOL_MAP[name]["inputSchema"]
    allowed = set(schema.get("properties", {}).keys())
    unknown = sorted(set(args.keys()) - allowed)
    if unknown:
        raise InvalidParamsError(
            f"Unknown argument(s) for '{name}': {unknown}. Allowed: {sorted(allowed)}"
        )
    missing = [k for k in schema.get("required", []) if k not in args or args[k] in (None, "")]
    if missing:
        raise InvalidParamsError(f"Missing required argument(s) for '{name}': {missing}")
    return args


def _call_tool(idx, name, args):
    args = _validate_args(name, args)
    if name == "graph_stats":
        return idx.stats()
    if name == "search_graph":
        return idx.search(args["query"], limit=int(args.get("limit", 15)))
    if name == "get_node":
        res = idx.get_node(args["name"])
        return res if res is not None else {"error": f"Node not found: {args['name']}"}
    if name == "trace_premises":
        res = idx.trace(args["name"])
        return res if res is not None else {"error": f"Node not found: {args['name']}"}
    if name == "check_impact":
        res = idx.impact(args["name"])
        return res if res is not None else {"error": f"Node not found: {args['name']}"}
    if name == "list_open_questions":
        return idx.open_questions()
    if name == "check_retired":
        return idx.retired(args.get("query", ""))
    if name == "lookup_paper":
        return idx.lookup_paper(args["query"])
    if name == "get_master_dictionary":
        return idx.dictionary()
    raise InvalidParamsError(f"Unknown tool: {name}")


def _send(obj):
    sys.stdout.write(json.dumps(obj, ensure_ascii=False) + "\n")
    sys.stdout.flush()


def main():
    idx = GraphIndex()
    for line in sys.stdin:
        line = line.strip()
        if not line:
            continue
        try:
            req = json.loads(line)
        except json.JSONDecodeError as exc:
            _send({"jsonrpc": "2.0", "id": None, "error": {"code": -32700, "message": str(exc)}})
            continue
        req_id = req.get("id")
        method = req.get("method", "")
        params = req.get("params") or {}
        if method == "notifications/initialized" or req_id is None:
            continue
        try:
            if method == "initialize":
                result = {
                    "protocolVersion": PROTOCOL_VERSION,
                    "capabilities": {"tools": {}},
                    "serverInfo": SERVER_INFO,
                }
            elif method == "ping":
                result = {}
            elif method == "tools/list":
                result = {"tools": TOOLS}
            elif method == "tools/call":
                tname = params.get("name", "")
                targs = params.get("arguments", {})
                out = _call_tool(idx, tname, targs)
                text = out if isinstance(out, str) else json.dumps(out, indent=2, ensure_ascii=False)
                result = {"content": [{"type": "text", "text": text}], "isError": False}
            else:
                _send({"jsonrpc": "2.0", "id": req_id, "error": {"code": -32601, "message": f"Method not found: {method}"}})
                continue
            _send({"jsonrpc": "2.0", "id": req_id, "result": result})
        except InvalidParamsError as exc:
            _send({"jsonrpc": "2.0", "id": req_id, "error": {"code": -32602, "message": str(exc)}})
        except Exception as exc:  # noqa: BLE001
            _send({"jsonrpc": "2.0", "id": req_id, "error": {"code": -32603, "message": str(exc)}})


if __name__ == "__main__":
    main()
