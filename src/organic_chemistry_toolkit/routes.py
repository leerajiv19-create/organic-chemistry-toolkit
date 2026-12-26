from rdkit import Chem
from itertools import count
from collections import deque
from IPython.display import display
import heapq
import numpy as np
import networkx as nx
from .planning import _syn_key, _syn_size
from .core import molecule
from .registry import reaction_registry
from .reactions import retrosynthesis

_weights = {
    "shortest": (0, 0, 0, 0, 0),
    "balanced": (0.5, 2, 0.5, 1, 0.25),
    "selective": (2, 4, 0, 0, 0),
    "no_protection": (0, 0, 10, 0, 0),
    "stereospecific": (0, 0, 0, 5, 0),
    "teaching": (0, 0, 0, 0, 2),
}


def _rank_routes(g, strategy, k, depth):
    # Uniform cost traversal keeps different reaction options on the same edge distinct.
    serial = count()
    goals = g.graph.get("matched_targets", {g.graph["target"]} if g.graph["target"] in g else set())
    if not goals:
        g.graph["route_cap"] = False
        return []
    distances = nx.multi_source_dijkstra_path_length(g.reverse(copy=False), goals, weight=None)
    queue = [(0, next(serial), [g.graph["start"]], [], np.zeros(5, dtype=int))]
    routes = []
    limit = 20000
    while queue and len(routes) < k and limit:
        cost, _, path, steps, totals = heapq.heappop(queue)
        if path[-1] in goals:
            routes.append(
                dict(
                    path=path,
                    steps=[label for label, _ in steps],
                    outcomes=[group for _, group in steps],
                    cost=float(cost),
                    **dict(
                        zip(
                            ["ambiguous", "minor", "protection", "unassigned_stereo", "no_mechanism"],
                            map(int, totals),
                        )
                    )
                )
            )
            continue
        if len(steps) >= depth:
            continue
        for dest, edge in g[path[-1]].items():
            if dest in path or distances.get(dest, depth) + len(steps) + 1 > depth:
                continue
            unknown = any(
                str(x.specified) == "Unspecified" for x in Chem.FindPotentialStereo(g.nodes[dest]["mol"])
            )
            for (label, outcome), d in edge["options"].items():
                info = reaction_registry[d["reaction"]]
                flags = np.array(
                    [
                        d["choices"] > 1,
                        d["label"] == "minor",
                        info["category"] == "protection",
                        unknown,
                        not info["mechanism"],
                    ],
                    int,
                )
                heapq.heappush(
                    queue,
                    (
                        cost + 1 + np.dot(flags, _weights[strategy]),
                        next(serial),
                        path + [dest],
                        steps + [(label, outcome)],
                        totals + flags,
                    ),
                )
                limit -= 1
                if not limit:
                    break
            if not limit:
                break
    g.graph["route_cap"] = not limit
    if not limit:
        print("Comparison stopped at 20,000 queued paths; narrow the reaction list.")
    return routes


def retrosynthesis_tree(target, depth=3, max_nodes=50, *, check_forward=True, inventory=(), show=True):
    """Return a bounded NetworkX graph with grouped precursor options and a notebook branch inspector. Inventory items stop expansion."""
    depth = _syn_size(depth, "depth", 0)
    max_nodes = _syn_size(max_nodes, "max_nodes", 1)
    stock = {_syn_key(molecule(x)) for x in inventory}
    root = _syn_key(molecule(target))
    g = nx.DiGraph(root=root, hit_node_cap=False)
    g.add_node(root, level=0, in_stock=root in stock, options=[])
    queue = deque([root])
    while queue:
        s = queue.popleft()
        d = g.nodes[s]
        if d["in_stock"] or d["level"] >= depth:
            continue
        for r in retrosynthesis(
            s, check_forward=check_forward, compatible_only=check_forward, return_details=True
        ):
            xs = set(r["precursors"])
            if any(x in g and nx.has_path(g, x, s) for x in xs):
                continue
            if len(xs - set(g)) + len(g) > max_nodes:
                g.graph["hit_node_cap"] = True
                continue
            d["options"].append(r)
            for x in sorted(xs):
                if x not in g:
                    g.add_node(x, level=d["level"] + 1, in_stock=x in stock, options=[])
                    queue.append(x)
                g.add_edge(s, x)
    if show:
        from IPython.display import HTML
        from html import escape

        def branch(s, seen):
            if s in seen:
                return escape(s) + " (shared)"
            seen.add(s)
            node = g.nodes[s]
            body = "".join(
                "<li>"
                + escape(o["forward_reaction"] + " / " + o["forward_status"])
                + "<ul>"
                + "".join("<li>" + branch(x, seen) + "</li>" for x in o["precursors"])
                + "</ul></li>"
                for o in node["options"]
            )
            return (
                "<details "
                + ("open" if s == root else "")
                + "><summary>"
                + escape(s)
                + (" · in stock" if node["in_stock"] else "")
                + "</summary><ol>"
                + body
                + "</ol></details>"
            )

        display(HTML(branch(root, set())))
        if g.graph["hit_node_cap"]:
            print("Node limit reached; some precursor sets were omitted.")
    return g
