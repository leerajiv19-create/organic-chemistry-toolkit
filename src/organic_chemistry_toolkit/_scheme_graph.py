"""A position-independent DAG of substrate, optional partner and product nodes."""

from copy import deepcopy
import json
from math import isfinite
from types import SimpleNamespace

from rdkit import Chem
from rdkit.Chem.rdMolDescriptors import CalcMolFormula

from .puzzles import _operation, _predict, _structure, _profiles, _partners, coupling_library, _is_profile
from ._route_reagents import _resolve_geometry
from . import _enol_ether


def _example():
    return dict(version=1, nodes=[
        ["CCBr", 20, 25], ["?", 300, 25], ["CC#N", 20, 225],
        ["?", 300, 225], ["CCOC(C)=O", 610, 125]],
        arrows=[[0, None, 1, "?"], [2, None, 3, "nitrile hydrolysis"],
                [3, 1, 4, "esterification"]], choices="NaOH; PCC")


def _linear_example():
    return dict(version=1, nodes=[["CCBr", 20, 25], ["?", 340, 25], ["CC=O", 660, 25]],
                arrows=[[0, None, 1, "NaOH"], [1, None, 2, "?"]], choices="NaBH4; PCC")


def _conditions(edge):
    if edge[3].partition(" | ")[0] in _enol_ether._MODES and " | " in edge[3]:
        salt = edge[3].split(" | ", 1)[1]
        if len(edge) != 4 or not _enol_ether._salt(salt):
            raise ValueError("Supply one primary Na/K alkoxide salt after |. Dry THF is fixed.")
        return dict(alkoxide=salt)
    if len(edge) == 4:
        return {}
    solvent, temperature = edge[4:]
    try:
        value = float(temperature) if temperature else None
        if value is not None and not isfinite(value):
            raise ValueError
    except ValueError:
        raise ValueError("Enter a finite temperature in °C or leave it blank.") from None
    return dict(solvent=solvent, temperature=value)


def _validate(board):
    if (not isinstance(board, dict) or set(board) - {"starts", "layout"} != {"version", "nodes", "arrows", "choices"}
            or board.get("layout", "Freeform") not in ("Linear", "Freeform")
            or not isinstance(board.get("starts", ""), str) or len(board.get("starts", "")) > 2048
            or board["version"] != 1):
        raise ValueError("Select a version 1 synthesis project.")
    nodes, arrows = board["nodes"], board["arrows"]
    if (not isinstance(nodes, list) or not 1 <= len(nodes) <= 50
            or not isinstance(arrows, list) or len(arrows) > 40
            or not isinstance(board["choices"], str) or len(board["choices"]) > 2048):
        raise ValueError("Use 1–50 nodes, at most 40 arrows and up to 2048 characters of choices.")
    for node in nodes:
        if (not isinstance(node, list) or len(node) != 3 or not isinstance(node[0], str)
                or len(node[0]) > 512 or any(type(n) is not int or not 0 <= n <= 4000 for n in node[1:])):
            raise ValueError("Check molecule text and coordinates (0–4000).")
    incoming = {}
    for i, edge in enumerate(arrows):
        if (not isinstance(edge, list) or len(edge) not in (4, 6)
                or any(not isinstance(s, str) or len(s) > 160 for s in edge[3:])):
            raise ValueError("Invalid reaction entry.")
        a, b, c = edge[:3]
        if any(type(j) is not int or not 0 <= j < len(nodes)
               for j in ([a, c] if b is None else [a, b, c])):
            raise ValueError("An arrow refers to an unknown molecule.")
        if c in incoming:
            raise ValueError(f"M{c+1} already has a preparation. Add a separate product for an alternative.")
        incoming[c] = i
    ready = set(range(len(nodes))) - incoming.keys()
    order = []
    while incoming:
        for c, i in incoming.items():
            a, b = arrows[i][:2]
            if a in ready and (b is None or b in ready):
                break
        else:
            raise ValueError("Circular scheme. Represent a regenerated molecule with a fresh node.")
        order.append(i)
        ready.add(c)
        del incoming[c]
    return order


def _read_project(data):
    if len(data) > 150000:
        raise ValueError("Project exceeds 150 kB.")
    try:
        board = json.loads(bytes(data).decode("utf-8-sig"))
    except (ValueError, RecursionError) as exc:
        raise ValueError("Invalid project JSON.") from exc
    _validate(board)
    return board


def _remove(board, index):
    board["nodes"].pop(index)
    board["arrows"] = [[*(v-1 if v is not None and v > index else v for v in edge[:3]), *edge[3:]]
                       for edge in board["arrows"] if index not in edge[:3]]


def _place(board, origin, partner=False):
    """Use free space without moving any existing molecule."""
    _, x, y = board["nodes"][origin]
    left = x if partner else x + 320
    for u in dict.fromkeys([left, *range(20, 4001, 320)]):
        if u > 4000:
            continue
        for v in dict.fromkeys([y + 180 if partner else y, *range(25, 4001, 180)]):
            if v <= 4000 and all(abs(u-a) >= 195 or abs(v-b) >= 160 for _, a, b in board["nodes"]):
                return u, v
    raise ValueError("No room for another molecule.")


def _splice(board, index, insert):
    """Insert before an arrow, or bypass its output without dropping other branches."""
    new = deepcopy(board)
    edges = new["arrows"]
    a, b, c = edges[index][:3]
    if insert:
        # Keep existing node IDs stable (including references from other branches).
        j = len(new["nodes"])
        new["nodes"].append(["?", *_place(new, a)])
        edges[index][0] = j
        edges.insert(index, [a, None, j, "?"])
    else:
        edges.pop(index)
        for edge in edges:
            for slot in (0, 1):
                if edge[slot] == c:
                    edge[slot] = a
        discarded = [c]
        if b not in (None, a) and not any(b in e[:3] for e in edges):
            discarded.append(b)
        for j in sorted(discarded, reverse=True):
            _remove(new, j)
    _validate(new)
    return new


def _portion_steps(steps):
    """Give every consumed batch its own editable preparation and node."""
    from collections import defaultdict, deque

    prepared = defaultdict(deque)
    number = 0
    for step in sorted(steps, key=lambda s: s["step"]):
        if "portion_batches" not in step:
            yield step
            continue
        for slots, _ in step["portion_batches"]:
            number += 1
            parents = []
            for text, slot in zip(step["inputs"],slots,strict=True):
                if slot is None:
                    if not prepared[text]:
                        raise ValueError("Missing prepared portion.")
                    parents.append(prepared[text].popleft())
            prepared[step["product"]].append(number)
            yield dict(step,step=number,depends_on=tuple(parents),input_portions=slots)


def _from_route(steps):
    """Use explicit dependencies, not a guessed left-to-right order."""
    steps = tuple(steps)
    from ._meet import _consistent
    if not _consistent(steps):
        raise ValueError("Inconsistent stock portions or atom origins.")
    if not _enol_ether._continuous(steps):
        raise ValueError("Inconsistent ordered capture: check intermediate, portions and atom origins.")
    nodes, edges, products, stock, heights = [], [], {}, {}, {}

    def add(text, level):
        heights[level] = heights.get(level, -1) + 1
        nodes.append([text, min(level*290+15, 4000), heights[level]*180+20])
        return len(nodes)-1

    for step in _portion_steps(steps):
        structures = step["inputs"]
        operation = step.get("reagent_profile") or step["reaction"]
        if operation == _enol_ether._NAME or (operation == _enol_ether._CARBON and len(structures) == 3):
            if not _enol_ether._checked(step):
                raise ValueError("Transfer requires a verified ketone activation and halide capture.")
            # Keep both coupling nodes editable. Preserve the exact salt on
            # the arrow so saving and reopening cannot silently replace it.
            operation += " | " + structures[2]
            structures = structures[:2]
        if step["check"] != "exact_match" or len(structures) not in (1, 2):
            raise ValueError("Transfer requires exact stereo and one or two inputs at every step.")
        inputs = []
        for slot, s in enumerate(structures):
            j = next((products[d] for d in step["depends_on"] if nodes[products[d]][0] == s
                      and ("input_portions" not in step or products[d] not in inputs)), None)
            if j is None:
                key = (s, step["input_portions"][slot]) if "input_portions" in step else s
                if key not in stock:
                    stock[key] = add(s, 0)
                j = stock[key]
            inputs.append(j)
        if not all(products[d] in inputs for d in step["depends_on"]):
            raise ValueError("A route dependency cannot be mapped to an exact input.")
        out = products[step["step"]] = add(step["forward_product"], step["stage"])
        profile = step.get("reagent_profile")
        edge = [inputs[0], inputs[1] if len(inputs) == 2 else None, out, operation]
        if profile:
            from ._route_reagents import _inputs

            settings = _inputs(step, profile)
            if "solvent" in settings or settings.get("temperature") is not None:
                value = settings.get("temperature")
                edge.extend([settings.get("solvent", ""), "" if value is None else str(value)])
        edges.append(edge)
    board = dict(version=1, nodes=nodes, arrows=edges, choices="")
    _validate(board)
    return board


def _gap(text):
    return text in ("", "?") or text.startswith("formula:")


def _solve(board, *, budget=500, top=10):
    """Share each intermediate across every consuming edge, including partner edges."""
    order = _validate(board)
    edges = board["arrows"]
    if not order:
        raise ValueError("Connect two molecules with an arrow first.")
    used = {j for e in edges for j in e[:3] if j is not None}
    if len(used) != len(board["nodes"]):
        raise ValueError("Connect or remove unused molecules before checking the board.")
    made = {e[2] for e in edges}
    clues, unknown = [], []
    for i, (s, _, _) in enumerate(board["nodes"]):
        s = s.strip()
        if i not in made and _gap(s):
            unknown.append(i)
        clues.append(s if _gap(s) else _structure(s))
    starts = list(dict.fromkeys(_structure(s.strip()) for s in board.get("starts", "").split(";") if s.strip()))
    if unknown and (len(unknown) != 1 or not starts):
        raise ValueError("Supply all starting structures or leave one unknown and enter candidate Starts.")
    if starts and not unknown:
        raise ValueError("Clear Starts or leave one starting molecule unknown.")
    pool = list(dict.fromkeys(_operation(x.strip()) for x in board["choices"].split(";") if x.strip()))
    options = {}
    for i, edge in enumerate(edges):
        partner, op = edge[1], edge[3]
        if "alkoxide" in _conditions(edge):
            op = op.split(" | ", 1)[0]
        names = [_operation(op.strip())] if op.strip() not in ("", "?") else pool or _profiles
        options[i] = [key for key in names if (partner is not None) ==
                      (key in (_partners if key in _profiles else coupling_library))]
        if len(edge) > 4 and any(not _is_profile(key) for key in options[i]):
            raise ValueError(f"A{i+1}: solvent and temperature require reagent profiles, not fixed templates.")
        if not options[i]:
            raise ValueError(f"A{i+1}: check partner and reagent choices.")
    cache, answers = {}, []
    deepest = visits = 0
    stopped = partial = False
    examples, reasons = {}, {}

    def visit(values, path):
        nonlocal stopped, partial, visits, deepest
        visits += 1
        if visits > 5000:
            stopped = True
            return
        if len(path) == len(order):
            if len(answers) == top:
                stopped = True
            else:
                answers.append((values, path))
            return
        deepest = max(deepest, len(path))
        i = order[len(path)]
        a, b, c = edges[i][:3]
        partner = values[b] if b is not None else None
        for op in options[i]:
            settings = _conditions(edges[i])
            if _resolve_geometry(op, clues[c]):
                settings["enumerate_faces"] = True
            key = values[a], op, partner, tuple(settings.items())
            if key not in cache:
                if len(cache) >= budget:
                    stopped = True
                    return
                cache[key] = _predict(*key[:3], **settings)
            rows, incomplete = cache[key]
            if not rows and i not in reasons and edges[i][3].strip() not in ("", "?"):
                if _is_profile(op):
                    from .prediction import predict_reaction
                    reasons[i] = " ".join(predict_reaction(values[a], op, second=partner,
                                                          **settings)["notes"])
                else:
                    from .planning import reaction_outcomes
                    detail = reaction_outcomes(values[a], op, partner, explain=True)
                    reasons[i] = "; ".join(detail["blocked_reasons"]) or detail.get("template_scope")
            if incomplete:
                partial = True
                continue
            seen = set()
            for group, template, rank, reason in rows:
                for s in group:
                    if s in seen:
                        continue
                    seen.add(s)
                    examples.setdefault(i, set()).add(s)
                    if clues[c].startswith("formula:"):
                        if CalcMolFormula(Chem.MolFromSmiles(s), separateIsotopes=True) != clues[c][8:]:
                            continue
                    elif clues[c] not in ("", "?", s):
                        continue
                    step = SimpleNamespace(step=len(path)+1, edge=i, substrate=values[a], partner=partner,
                                           reagent=op, template=template, rank=rank, reason=reason,
                                           products=group, product=s, settings=settings)
                    nxt = values.copy()
                    nxt[c] = s
                    visit(nxt, path + [step])
                    if stopped:
                        return

    if unknown:
        j = unknown[0]
        for seed in starts:
            if clues[j].startswith("formula:") and CalcMolFormula(
                    Chem.MolFromSmiles(seed), separateIsotopes=True) != clues[j][8:]:
                continue
            values = clues.copy()
            values[j] = seed
            visit(values, [])
            if stopped:
                break
        if not visits:
            raise ValueError("No starting candidate fits the formula clue.")
    else:
        visit(clues, [])
    notes = ["Search order is not a preference. Inputs can be reused; quantities are not tracked."]
    if stopped or partial:
        notes.append("Incomplete search: candidate, prediction or expansion limit reached.")
    if not answers:
        i = order[deepest]
        observed = sorted(examples.get(i, ()))[:6]
        target = clues[edges[i][2]]
        if observed and not _gap(target):
            from .reactions import _stereo_check
            checks = {_stereo_check(s, target) for s in examples[i]}
            issue = ("product connectivity differs" if checks == {"connectivity_mismatch"}
                     else "stereochemistry differs or is unspecified")
            notes.append(f"Arrow {i+1}: {issue}.")
        if reasons.get(i):
            notes.append(reasons[i])
        notes.append(f"A{i+1} blocked the deepest path. " +
                     ("Check exact structure and stereo against: " + "; ".join(observed)
                      if observed else "Check compatibility, partner order and available profiles."))
    return dict(answers=answers, checks=len(cache), limited=partial or stopped, notes=notes)


def _fill(board, answer):
    nodes, path = answer
    filled = deepcopy(board)
    filled.pop("starts", None)
    for i, node in enumerate(filled["nodes"]):
        if _gap(node[0].strip()):
            node[0] = nodes[i]
    for step in path:
        edge = filled["arrows"][step.edge]
        if edge[3].strip() in ("", "?"):
            edge[3] = step.reagent
    return filled
