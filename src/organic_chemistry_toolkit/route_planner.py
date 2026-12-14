"""Inventory-aware backward search with forward replay of every transformation."""

from collections import deque
from functools import lru_cache
from html import escape

import pandas as pd
from IPython.display import HTML, display
from rdkit import Chem
from rdkit.Chem import Draw

from .core import molecule
from .planning import _syn_key, _syn_size, reaction_outcomes
from .prediction import predict_reaction
from .reactions import retrosynthesis, _stereo_check
from .registry import reaction_registry


def _step(inputs, reaction, target, reason):
    """Find a reproducing reactant order. Never turn a stereo mismatch into a match."""
    for order in dict.fromkeys((inputs, inputs[::-1])):
        second = order[1] if len(order) == 2 else None
        result = reaction_outcomes(order[0], reaction, second, explain=True)
        if result["blocked"] or result["hit_match_cap"] or result["invalid_outcomes"]:
            continue
        for status in ("exact_match", "stereochemistry_unspecified"):
            for row in result["ranked_outcomes"]:
                actual = next((s for s in row["products"] if _stereo_check(s, target) == status), None)
                if actual is None:
                    continue
                conditions = reaction_registry[reaction]["conditions"] or "Check conditions"
                selectivity = row["label"]
                alternatives = len(result["outcomes"]) - 1
                if reaction in ("dehydrohalogenation", "halide to alcohol", "halide to nitrile"):
                    # A bare template does not test chair accessibility or SN2 competition.
                    choices = []
                    bases = {
                        "dehydrohalogenation": ("NaOEt", "KOtBu"),
                        "halide to alcohol": ("NaOH",),
                        "halide to nitrile": ("NaCN",),
                    }
                    elimination = reaction == "dehydrohalogenation"
                    for base in bases[reaction]:
                        medium = "water" if base == "NaOH" else ""
                        model = predict_reaction(
                            order[0], base, solvent=medium, temperature=80 if elimination else 20
                        )
                        if model["status"] == "incomplete":
                            continue
                        for option in model["candidates"].itertuples():
                            if option.template == reaction and option.products == row["products"]:
                                choices.append(
                                    (
                                        option.rank != "favored",
                                        len(model["candidates"]) - 1,
                                        base,
                                        option.rank,
                                    )
                                )
                    if not choices:
                        continue
                    _, alternatives, base, selectivity = min(choices)
                    conditions = base + (
                        " · heated model (80 °C)"
                        if elimination
                        else " · aqueous model (20 °C)"
                        if base == "NaOH"
                        else " · SN2 model"
                    )
                elif reaction.startswith(("NaBH4 ", "PCC ")):
                    model = predict_reaction(order[0], reaction.split()[0])
                    if model["status"] == "incomplete":
                        continue
                    alternatives = max(alternatives, len(model["candidates"]) - 1)
                    for option in model["candidates"].itertuples():
                        if option.products == row["products"]:
                            selectivity = option.rank
                changes = row["why"]["changes"]
                bonds = [
                    x["atoms"] for k in ("formed_bonds", "changed_bonds") for x in changes.get(k, [])
                ]
                return dict(
                    inputs=order,
                    reaction=reaction,
                    product=target,
                    forward_product=actual,
                    conditions=conditions,
                    check=status,
                    selectivity=selectivity,
                    alternatives=alternatives,
                    rationale=reason,
                    bond_sites=bonds,
                    stereo=result["stereochemistry"],
                )


def _products(inputs, rx):
    report = reaction_outcomes(inputs[0], rx, inputs[1] if len(inputs) > 1 else None)
    if not report["hit_match_cap"] and not report["invalid_outcomes"]:
        for group in report["outcomes"]:
            if len(group) == 1:
                yield group[0]


def _protection(inputs, rx, target):
    """Try a single mask on the carbonyl substrate, never on a preformed metal reagent."""
    if rx == "NaBH4 ketone reduction":
        protect, remove = "cyclic acetal protection", "cyclic acetal deprotection"
        why = "Mask the competing aldehyde before ketone reduction. Check selective acetal formation and acid stability."
    else:
        protect, remove = "TBS alcohol protection", "TBS deprotection"
        why = "Mask a free alcohol to prevent quenching the carbon nucleophile. Check silyl ether stability."
    for x in inputs:
        if not Chem.MolFromSmiles(x).HasSubstructMatch(Chem.MolFromSmarts("[CX3]=O")):
            continue
        partners = list(inputs)
        partners.remove(x)
        for mask in _products((x,), protect):
            if rx == "NaBH4 ketone reduction" and _has_aldehyde(mask):
                continue
            pair = (mask, *partners)
            for intermediate in _products(pair, rx):
                steps = (
                    _step((x,), protect, mask, why),
                    _step(pair, rx, intermediate, why),
                    _step(
                        (intermediate,),
                        remove,
                        target,
                        "Restore the masked group; check other sensitive sites.",
                    ),
                )
                if all(steps):
                    yield steps


def _has_aldehyde(smiles):
    return Chem.MolFromSmiles(smiles).HasSubstructMatch(Chem.MolFromSmarts("[CH](=O)[#6]"))


def _options(target, protection, issues):
    for r in retrosynthesis(target, return_details=True):
        rx = r["forward_reaction"]
        inputs = r["precursors"]
        status = r["forward_status"]
        if r["hit_match_cap"]:
            issues.add("Reverse match cap reached; some precursor sets were omitted.")
        if status == "blocked" and rx in ("Grignard addition", "organolithium addition"):
            issues.add(f"{target}: direct {rx} blocked by a functional group; check protic sites.")
            if protection:
                yield from _protection(inputs, rx, target)
            continue
        if status not in ("exact_match", "stereochemistry_unspecified"):
            if status in ("inconclusive", "error", "unavailable"):
                issues.add(f"{target}: {rx} check {status}.")
            continue
        if rx == "NaBH4 ketone reduction" and _has_aldehyde(inputs[0]):
            issues.add(
                f"{target}: an aldehyde competes for NaBH4; direct selective ketone reduction excluded."
            )
            if protection:
                yield from _protection(inputs, rx, target)
            continue
        reason = r["disconnection"] + ". "
        if len(inputs) == 2:
            reason += "Make the linking bond after preparing both fragments independently."
        else:
            reason += "Trace the changed site back to its precursor and check which groups also react."
        step = _step(inputs, rx, target, reason)
        if step:
            yield (step,)
        else:
            issues.add(f"{target}: {rx} lacked a complete compatible forward replay.")


def _draw_routes(routes):
    panels = []
    for number, (summary, steps) in enumerate(routes, 1):
        body = []
        for i, step in enumerate(steps, 1):
            structures = (*step["inputs"], step["product"])
            picture = Draw.MolsToGridImage(
                [Chem.MolFromSmiles(s) for s in structures],
                legends=[f"Input {j + 1}" for j in range(len(structures) - 1)] + ["Product"],
                molsPerRow=len(structures),
                subImgSize=(225, 145),
                useSVG=True,
            )
            svg = getattr(picture, "data", picture)
            body.append(
                f"<p><b>{i}. {escape(step['reaction'])}</b> · {escape(step['conditions'])}<br>"
                f"{escape(step['rationale'])} · {escape(step['check'])}</p>" + svg[svg.index("<svg") :]
            )
        panels.append(
            f"<details {'open' if number == 1 else ''}><summary>Route {number} · "
            f"{summary['steps']} steps · {summary['missing_count']} missing · {summary['unresolved']} unresolved</summary>"
            + "".join(body)
            + "</details>"
        )
    if panels:
        display(HTML("".join(panels)))


def plan_retrosynthesis(
    target,
    inventory=(),
    max_steps=3,
    max_nodes=50,
    top=5,
    *,
    strict_stereo=True,
    protection=True,
    stock_only=False,
    show=True,
):
    """Compare forward-checked routes to a target. Give inventory as a list of SMILES. max_steps counts all branches together; max_nodes limits structures expanded. Use stock_only to require all starting materials. Disable strict_stereo only to review unresolved proposals."""
    if not isinstance(inventory, (tuple, list, set)):
        raise ValueError("Supply inventory as a list of structures.")
    if not all(type(v) == bool for v in (strict_stereo, protection, stock_only, show)):
        raise ValueError("Use True or False for planner switches.")
    max_steps = _syn_size(max_steps, "max_steps", 1)
    max_nodes = _syn_size(max_nodes, "max_nodes", 1)
    top = _syn_size(top, "top", 1)
    if max_steps > 8 or max_nodes > 500 or top > 30:
        raise ValueError("Use ≤8 steps, ≤500 nodes and ≤30 displayed routes.")
    root = _syn_key(molecule(target))
    stock = {_syn_key(molecule(s)) for s in inventory}
    issues = set()
    expanded = set()
    limited = False

    @lru_cache(None)
    def options(s):
        nonlocal limited
        if len(expanded) >= max_nodes:
            limited = True
            return ()
        expanded.add(s)
        return tuple(_options(s, protection, issues))

    # Each state contains every required leaf, including both halves of a coupling.
    # Expand shared intermediates once. Reversing the recorded order gives a
    # topological synthesis sequence; do not reintroduce a downstream product.
    queue = deque([(frozenset([root]), ())])
    seen = set()
    routes = []
    discarded = 0
    while queue:
        leaves, backward = queue.popleft()
        if len(backward) >= max_steps:
            continue
        made = {s["product"] for s in backward}
        for goal in sorted(leaves - stock):
            for block in options(goal):
                if len(backward) + len(block) > max_steps:
                    continue
                if strict_stereo and any(s["check"] != "exact_match" for s in block):
                    discarded += 1
                    continue
                products = {s["product"] for s in block}
                required = {x for s in block for x in s["inputs"]} - products
                if made & (required | products) or (products - {goal}) & leaves:
                    continue
                available = set(required)
                for step in block:
                    if not set(step["inputs"]) <= available:
                        break
                    available.add(step["product"])
                if len(products) != len(block) or not required or goal not in available:
                    continue
                next_leaves = (leaves - {goal}) | required
                chain = backward + block[::-1]
                signature = tuple(sorted((s["product"], s["reaction"], s["inputs"]) for s in chain))
                if signature in seen:
                    continue
                seen.add(signature)
                missing = next_leaves - stock
                if missing and len(chain) < max_steps:
                    queue.append((next_leaves, chain))
                if not missing or not stock_only:
                    unresolved = sum(s["check"] != "exact_match" for s in chain)
                    minor = sum(s["selectivity"] in ("minor", "alternative") for s in chain)
                    competing = sum(s["alternatives"] > 0 for s in chain)
                    summary = dict(
                        starting_materials=tuple(sorted(next_leaves)),
                        missing=tuple(sorted(missing)),
                        missing_count=len(missing),
                        steps=len(chain),
                        unresolved=unresolved,
                        minor_steps=minor,
                        competing_steps=competing,
                        penalty=len(chain) + 4 * minor + competing,
                    )
                    routes.append((summary, chain[::-1]))
                if len(seen) >= max_nodes * 20:
                    limited = True
                    break
            if len(seen) >= max_nodes * 20:
                break
        if len(seen) >= max_nodes * 20:
            break
    priority = (
        ("unresolved", "missing_count", "penalty", "steps")
        if stock
        else ("unresolved", "penalty", "steps", "missing_count")
    )
    routes.sort(key=lambda pair: tuple(pair[0][k] for k in priority))
    selected = routes[:top]
    if show:
        _draw_routes(selected)
    if discarded:
        issues.add("Strict stereo excluded proposals with unspecified configurations.")
    if any(summary["unresolved"] for summary, _ in selected):
        issues.add("Unresolved steps are conditional: later steps assume the required configuration can be obtained. Compare product and forward_product.")
    if limited:
        issues.add("Search budget reached; increase max_nodes to explore more alternatives.")
    issues.add(
        "Inventory covers structural inputs, not reagents, quantities or availability. A forward match is not a yield or proof of selectivity."
    )
    issues.add(
        "Rank by unresolved steps, then missing materials if inventory supplied, then penalty = steps + 4 per minor step + 1 per step with alternatives."
    )
    return dict(
        target=root,
        status="already in stock"
        if root in stock
        else "no route within limits"
        if not routes
        else "review stereo"
        if selected[0][0]["unresolved"]
        else "materials needed"
        if selected[0][0]["missing_count"]
        else "stock matched",
        expanded=len(expanded),
        limited=limited,
        found=len(routes),
        routes=pd.DataFrame([dict(route=i, **summary) for i, (summary, _) in enumerate(selected, 1)]),
        steps=pd.DataFrame(
            [
                dict(route=i, step=j, **s)
                for i, (_, chain) in enumerate(selected, 1)
                for j, s in enumerate(chain, 1)
            ]
        ),
        notes=sorted(issues),
    )
