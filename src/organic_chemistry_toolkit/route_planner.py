"""Bounded inventory-aware route search with forward replay of every transformation."""

from functools import lru_cache
from heapq import heappop, heappush
from html import escape
from itertools import count

import pandas as pd
from IPython.display import HTML, display
from rdkit import Chem
from rdkit.Chem import Draw

from ._frontier import _cost, _forward_index, _priority_function
from ._skeleton import _compare, _cuts, _skeleton, _trace_route
from .core import molecule
from .planning import _syn_key, _syn_size, reaction_outcomes
from .prediction import predict_reaction
from .reactions import _stereo_check, retrosynthesis
from .registry import reaction_registry


_DIAZONIUM = Chem.MolFromSmarts("c[N+]#N")
_TRANSIENT = (
    (_DIAZONIUM, ("Sandmeyer ", "diazonium ", "Balz-Schiemann ")),
    (Chem.MolFromSmarts("[#6][Mg]"), ("Grignard ", "Kumada ", "Weinreb Grignard ", "aryl boronic acid preparation")),
    (Chem.MolFromSmarts("[#6][Li]"), ("organolithium ", "Weinreb organolithium ")),
    (Chem.MolFromSmarts("[C-][P+]"), ("Wittig reaction",)),
)
_HALOARENE = Chem.MolFromSmarts("c[F,Cl,Br,I]")
_PHENOL = Chem.MolFromSmarts("c[OH]")


def _cautions(reaction, inputs):
    """Qualify a structural match when the simplified template omits competing chemistry."""
    substrate = Chem.MolFromSmiles(inputs[0])
    notes = []
    if reaction == "Friedel-Crafts acryloylation":
        notes.append("Acryloyl compounds can polymerize or undergo conjugate addition.")
    if reaction in ("Friedel-Crafts cyclopentylation", "Friedel-Crafts cyclohexylation"):
        notes.append("The alkylating reagent supplies the ring carbons. Check rearrangement and multiple alkylation.")
    if reaction == "dehydrohalogenation" and substrate.HasSubstructMatch(Chem.MolFromSmarts("[CX4;r5][Cl,Br,I]")):
        notes.append("Five-membered ring: verify the H–C–C–halogen geometry; no chair assignment was made.")
    if reaction == "aromatic nitration":
        if substrate.HasSubstructMatch(Chem.MolFromSmarts("[CX4][OH]")):
            notes.append("Mixed acid can also react with the alcohol; check dehydration or nitrate ester formation.")
    if reaction in ("aromatic nitration", "aromatic sulfonation", "aromatic chlorination",
                    "aromatic bromination") and substrate.HasSubstructMatch(Chem.MolFromSmarts("C=C")):
        notes.append("Electrophilic addition to the alkene can compete with substitution on the aromatic ring.")
    if reaction == "double Friedel-Crafts annulation":
        notes.append("The two tertiary alcohols can eliminate or rearrange instead of closing the ring.")
        if Chem.MolFromSmiles(inputs[1]).HasSubstructMatch(Chem.MolFromSmarts("C=C")):
            notes.append("The alkene may also react under acidic cyclization conditions.")
    if reaction.startswith("phenol acylation with") and substrate.HasSubstructMatch(
        Chem.MolFromSmarts("[NX3;H1,H2;!$(NC=O)]")
    ):
        notes.append("An unprotected amine can compete with phenolic oxygen for acylation.")
    if reaction.startswith(("Friedel-Crafts ", "Gattermann-Koch ")):
        if substrate.HasSubstructMatch(_HALOARENE):
            notes.append("Halogen substitution deactivates the ring; check whether it reacts.")
        if substrate.HasSubstructMatch(_PHENOL):
            notes.append("Phenolic oxygen can bind Lewis acid or react instead of the ring.")
    if reaction in ("Wittig reaction", "Wittig ethylidenation", "alcohol dehydration"):
        notes.append("Check alkene geometry; this template does not select E or Z.")
    if reaction == "terminal alkene isomerization":
        notes.append("Both E and Z are candidates. Further double-bond migration or a mixture is possible.")
    if reaction == "Diels-Alder":
        partner = Chem.MolFromSmiles(inputs[1])
        if not partner.HasSubstructMatch(Chem.MolFromSmarts("C=C-[$(C=O),$(C#N),$([N+](=O)[O-])]")):
            notes.append("No directly conjugated carbonyl, nitrile or nitro group detected on the dienophile. Check activation and steric crowding.")
        if any(
            partner.GetBondBetweenAtoms(i, j).GetStereo() in (Chem.BondStereo.STEREONONE, Chem.BondStereo.STEREOANY)
            for _, i, j, _ in partner.GetSubstructMatches(Chem.MolFromSmarts("[#6][CH]=!@[CH][#6]"))
        ):
            notes.append("Dienophile geometry is unspecified; the relative configuration of its substituents is unresolved.")
        notes.append("The diene must adopt an s-cis conformation. A match does not establish endo/exo preference.")
    if reaction == "Grignard formation" and substrate.HasSubstructMatch(Chem.MolFromSmarts("cCl")):
        notes.append("Aryl chloride insertion can be difficult; check substrate activation.")
    return tuple(notes)


def _carbon_trace(inputs, product, origins):
    """Trace mapped carbons and identify new C-C connections, ignoring bond order."""
    mol = Chem.MolFromSmiles(product)
    sources = [Chem.MolFromSmiles(s) for s in inputs]
    if len(origins) != mol.GetNumAtoms():
        return {}, ()
    carbon = {
        atom.GetIdx(): origins[atom.GetIdx()]
        for atom in mol.GetAtoms() if atom.GetAtomicNum() == 6
    }
    formed = []
    for bond in mol.GetBonds():
        i, j = bond.GetBeginAtomIdx(), bond.GetEndAtomIdx()
        if i not in carbon or j not in carbon:
            continue
        a, b = carbon[i], carbon[j]
        if a is None or b is None:
            continue
        if a[0] != b[0] or not sources[a[0]].GetBondBetweenAtoms(a[1], b[1]):
            formed.append((i, j))
    return carbon, tuple(formed)


def _step(inputs, reaction, target, reason):
    """Find a reproducing reactant order. Never turn a stereo mismatch into a match."""
    if reaction == "NaBH4 ketone reduction" and _has_aldehyde(inputs[0]):
        return None
    for s in inputs:
        mol = Chem.MolFromSmiles(s)
        if any(mol.HasSubstructMatch(pattern) and not reaction.startswith(allowed)
               for pattern, allowed in _TRANSIENT):
            return None
        if any(a.GetNumRadicalElectrons() for a in mol.GetAtoms()):
            return None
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
                traces = changes.get("product_origins")
                origins = traces[row["products"].index(actual)] if traces else ()
                carbon, formed = _carbon_trace(order, actual, origins)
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
                    stereo_scope=_stereo_scope(actual, target, status),
                    selectivity=selectivity,
                    alternatives=alternatives,
                    cautions=_cautions(reaction, order),
                    rationale=reason,
                    site_reason=row["why"].get("site_explanation", ""),
                    ai_supported=False,
                    bond_sites=bonds,
                    carbon_origins=carbon,
                    new_cc_bonds=formed,
                    stereo=result["stereochemistry"],
                )


def _stereo_scope(actual, target, status):
    """Distinguish supplied extra detail from a missing target configuration."""
    if status == "exact_match":
        return "exact"
    product, requested = map(Chem.MolFromSmiles, (actual, target))
    if product.HasSubstructMatch(requested, useChirality=True):
        return "additional product stereo"
    return "missing target stereo"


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


def _masked_ester_routes(start):
    """Build from an actual ester, so the discarded alcohol is never guessed."""
    protect = "cyclic acetal protection"
    reduction = "LiAlH4 ester reduction"
    release = "cyclic acetal deprotection"
    if not _has_aldehyde(start) or not Chem.MolFromSmiles(start).HasSubstructMatch(
        Chem.MolFromSmarts("C(=O)O[#6]")
    ):
        return
    for masked in _products((start,), protect):
        if _has_aldehyde(masked):
            continue
        report = reaction_outcomes(masked, reduction)
        if report["blocked"] or report["invalid_outcomes"] or report["hit_match_cap"]:
            continue
        for group in report["outcomes"]:
            for intermediate in group:
                for product in _products((intermediate,), release):
                    steps = (
                        _step((start,), protect, masked, "Protect the aldehyde before strong hydride reduction."),
                        _step((masked,), reduction, intermediate, "Retain the masked fragment after ester cleavage."),
                        _step((intermediate,), release, product, "Restore the aldehyde after reduction."),
                    )
                    if all(steps):
                        yield steps


def _options(target, protection, issues, incoming=()):
    transient = Chem.MolFromSmiles(target).HasSubstructMatch(_DIAZONIUM)
    # Forward proposals must pass exactly the same restrictions and replay
    # checks as a reverse proposal. Never infer a route from similarity alone.
    for inputs, rx in incoming:
        if transient and rx != "aniline diazotization":
            continue
        step = _step(inputs, rx, target, "Stock-side expansion meets this exact intermediate.")
        if step:
            yield (step,)
    for r in retrosynthesis(target, return_details=True):
        rx = r["forward_reaction"]
        if not protection and r["category"] == "Protection":
            continue
        if transient and rx != "aniline diazotization":
            issues.add("Form aryl diazonium ions immediately before use.")
            continue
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
            if rx == "Diels-Alder" and status == "connectivity_mismatch":
                issues.update(f"{target}: {warning}" for warning in r["warnings"][1:])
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


def _explain_routes(routes, priority):
    """Describe the actual first ranking difference rather than a predicted yield."""
    if not routes:
        return
    best = routes[0][0]
    labels = {"unresolved": "unresolved steps", "target_variants": "target variants", "missing_count": "missing materials",
              "penalty": "penalty points", "steps": "steps", "caution_count": "cautions"}
    for index, (summary, chain) in enumerate(routes):
        if not index:
            reason = "First by the selected ranking." if len(routes) > 1 else "Only route shown."
        else:
            difference = next((k for k in priority if summary[k] != best[k]), None)
            reason = (f"{summary[difference]} {labels[difference]} versus {best[difference]} in route 1."
                      if difference else "Tied with route 1 on all ranking criteria.")
        flags = []
        for i, step in enumerate(chain, 1):
            if step["selectivity"] in ("minor", "alternative"):
                flags.append(f"Step {i}: the model favors another outcome.")
            if step["alternatives"]:
                flags.append(f"Step {i}: {step['alternatives']} competing product set(s).")
            flags.extend(f"Step {i}: {note}" for note in step["cautions"])
        summary["comparison"] = reason
        summary["review"] = tuple(flags)


def _draw_routes(routes):
    panels = []
    for number, (summary, steps) in enumerate(routes, 1):
        body = [f"<p>{escape(summary['comparison'])}</p>"]
        for i, step in enumerate(steps, 1):
            structures = (*step["inputs"], step["forward_product"])
            mols = [Chem.MolFromSmiles(s) for s in structures]
            palette = [(0.55, 0.83, 1.0), (1.0, 0.75, 0.45)]
            colors = [{} for mol in mols]
            for idx, source in step["carbon_origins"].items():
                if source is None:
                    colors[-1][idx] = (0.8, 0.8, 0.8)
                else:
                    slot, atom = source
                    colors[slot][atom] = colors[-1][idx] = palette[slot]
            picture = Draw.MolsToGridImage(
                mols,
                highlightAtomLists=[list(c) for c in colors],
                highlightAtomColors=colors,
                highlightBondLists=[[] for mol in mols],
                legends=[f"Input {j + 1}" for j in range(len(structures) - 1)] + ["Forward product"],
                molsPerRow=len(structures),
                subImgSize=(225, 145),
                useSVG=True,
            )
            svg = getattr(picture, "data", picture)
            body.append(
                f"<p><b>{i}. {escape(step['reaction'])}</b> · {escape(step['conditions'])}<br>"
                f"{escape(step['rationale'])} · {escape(step['check'])}</p>"
                + (f"<p>{escape(step['site_reason'])}</p>" if step.get("site_reason") else "")
                + (f"<p>Model: {escape(step['selectivity'])} · {step['alternatives']} competing product set(s).</p>"
                   if step["alternatives"] else "")
                + "".join(f"<p><i>{escape(note)}</i></p>" for note in step["cautions"])
                + ("<p>Carbon sources: blue = input 1, orange = input 2, grey = template. "
                   f"New C–C connections between traced atoms: {len(step['new_cc_bonds'])}.</p>"
                   if step["carbon_origins"] else "")
                + svg[svg.index("<svg") :]
            )
        panels.append(
            f"<details {'open' if number == 1 else ''}><summary>Route {number} · "
            f"{summary['steps']} steps · {summary['missing_count']} missing · {summary['unresolved']} unresolved"
            + (" · extra final stereochemistry" if summary["target_variants"] else "")
            + "</summary>"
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
    search="guided",
    forward_depth=1,
    carbon_stock=False,
    ai_assist=False,
    allow_target_variants=False,
    show=True,
):
    """Compare forward-checked routes to a target. Give inventory as a list of SMILES.

    max_steps counts all branches together; max_nodes limits structures expanded.
    Use stock_only to require all structural inputs. Disable strict_stereo only to
    review unresolved proposals. Inspect skeletons and disconnections for first-step
    ideas; carbon graph similarity never counts as a stock match. Step route_origins
    trace carbons back through exact intermediates (zero-based atom indices).
    search: 'guided' prioritizes stock and skeleton matches, 'astar' uses a
    remaining-step lower bound, 'breadth' explores by steps. forward_depth (0–2)
    expands a bounded stock frontier within max_nodes. carbon_stock requires
    stock-only routes and a traced stock source for every final carbon.
    ai_assist uses optional local AiZynthFinder proposals. Only exact forward
    replays enter search. ZINC entries are never added to your inventory.
    allow_target_variants permits extra stereochemistry only in the final
    product, preserving every specified configuration. These are not exact hits.
    """
    if not isinstance(inventory, (tuple, list, set)):
        raise ValueError("Supply inventory as a list of structures.")
    if not all(type(v) == bool for v in (strict_stereo, protection, stock_only, carbon_stock, ai_assist, allow_target_variants, show)):
        raise ValueError("Use True or False for planner switches.")
    if search not in ("guided", "astar", "breadth"):
        raise ValueError("Choose guided, astar or breadth.")
    forward_depth = _syn_size(forward_depth, "forward_depth", 0)
    if forward_depth > 2:
        raise ValueError("Use 0, 1 or 2 forward levels.")
    if carbon_stock:
        stock_only = True
    max_steps = _syn_size(max_steps, "max_steps", 1)
    max_nodes = _syn_size(max_nodes, "max_nodes", 1)
    top = _syn_size(top, "top", 1)
    if max_steps > 20 or max_nodes > 500 or top > 30:
        raise ValueError("Use ≤20 steps, ≤500 nodes and ≤30 displayed routes.")
    root = _syn_key(molecule(target))
    stock = {_syn_key(molecule(s)) for s in inventory}
    stock_elements = {a.GetSymbol() for s in stock for a in Chem.MolFromSmiles(s).GetAtoms()}
    issues = set()
    ai_review = pd.DataFrame()
    suggestions = {}
    if ai_assist and root not in stock:
        from ._retro_extras import _ai_routes
        from subprocess import TimeoutExpired

        try:
            ai_review = _ai_routes(root, 10)
        except (OSError, ValueError, RuntimeError, TimeoutExpired) as exc:
            issues.add(f"AI assistance unavailable; used toolkit search alone. {exc}")
        for row in ai_review.itertuples():
            for rx in row.matching_templates:
                if not protection and reaction_registry[rx]["category"] == "protection":
                    continue
                suggestions.setdefault(row.product, set()).add((row.inputs, rx))
        if not ai_review.empty:
            issues.add("AI suggestions use ZINC. Only independently reproduced steps can enter the plan; inventory checks use your list.")
    expanded = set()
    incoming, forward, limited = _forward_index(
        stock, 0 if root in stock else min(max_steps, forward_depth),
        min(24, max_nodes // 4), issues,
    )
    # The exact forward index stays unchanged: a more specific product can
    # satisfy the final request only, never an intermediate or a stock leaf.
    variant_edges = set()
    if allow_target_variants:
        requested = Chem.MolFromSmiles(root)
        for actual, edges in incoming.items():
            if actual == root:
                continue
            mol = Chem.MolFromSmiles(actual)
            if (mol.GetNumAtoms() == requested.GetNumAtoms()
                    and mol.GetNumBonds() == requested.GetNumBonds()
                    and mol.HasSubstructMatch(requested, useChirality=True)
                    and _stereo_check(actual, root) == "stereochemistry_unspecified"):
                variant_edges.update(edges)
    protected = {}
    if protection and max_steps >= 3:
        for s in sorted(stock & forward):
            for block in _masked_ester_routes(s):
                protected.setdefault(block[-1]["product"], []).append(block)
    priority_key = _priority_function(search, stock, incoming)

    @lru_cache(None)
    def options(s):
        nonlocal limited
        if len(expanded) + len(forward) >= max_nodes:
            limited = True
            return ()
        expanded.add(s)
        proposals = {}
        hints = suggestions.get(s, set())
        edges = (*sorted(hints), *incoming.get(s, ()))
        if s == root:
            edges += tuple(sorted(variant_edges))
        for block in _options(s, protection, issues, edges):
            if (block[-1]["reaction"] == "TMS deprotection" and stock_only
                    and "Si" not in stock_elements and not hints):
                continue
            if not protection and any("protection" in step["reaction"] for step in block):
                continue
            for step in block:
                if (allow_target_variants and step["product"] == root
                        and step["stereo_scope"] == "additional product stereo"):
                    step["check"] = "target_variant"
                pair = (tuple(sorted(step["inputs"])), step["reaction"])
                step["ai_supported"] = pair in suggestions.get(step["product"], ()) and step["check"] == "exact_match"
                if step["ai_supported"]:
                    step["rationale"] = "AI proposed these inputs; the toolkit reproduced the product exactly."
            key = tuple((step["reaction"], step["inputs"], step["product"]) for step in block)
            proposals[key] = block
        return (*proposals.values(), *protected.get(s, ()))

    # Each state contains every required leaf, including both halves of a coupling.
    # Expand shared intermediates once. Reversing the recorded order gives a
    # topological synthesis sequence; do not reintroduce a downstream product.
    serial = count()
    queue = [((), next(serial), frozenset([root]), ())]
    seen = set()
    routes = []
    discarded = 0
    excluded_carbon = 0
    while queue:
        _, _, leaves, backward = heappop(queue)
        if len(backward) >= max_steps:
            continue
        made = {s["product"] for s in backward}
        for goal in sorted(leaves - stock):
            for block in options(goal):
                if len(backward) + len(block) > max_steps:
                    continue
                if strict_stereo and any(s["check"] not in ("exact_match", "target_variant") for s in block):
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
                missing = next_leaves - stock
                # The catalog consumes organotin and organozinc partners but
                # cannot introduce those elements from metal-free stock.
                if stock_only and any(
                    metal not in stock_elements and f"[{metal}" in item
                    for metal in ("Sn", "Zn") for item in missing
                ):
                    continue
                if stock_only and len(chain) + len(missing) > max_steps:
                    continue
                signature = tuple(sorted((s["product"], s["reaction"], s["inputs"]) for s in chain))
                if signature in seen:
                    continue
                seen.add(signature)
                if missing and len(chain) < max_steps:
                    heappush(queue, (priority_key(chain, missing), next(serial), next_leaves, chain))
                if not missing or not stock_only:
                    if carbon_stock:
                        origins = list(_trace_route(chain[::-1]))[-1]["route_origins"]
                        if len(origins) != _skeleton(root)[1] or any(
                            not ref or ref[0] != "starting material" or ref[1] not in stock
                            for ref in origins.values()
                        ):
                            excluded_carbon += 1
                            continue
                    unresolved = sum(s["check"] == "stereochemistry_unspecified" for s in chain)
                    minor = sum(s["selectivity"] in ("minor", "alternative") for s in chain)
                    competing = sum(s["alternatives"] > 0 for s in chain)
                    summary = dict(
                        starting_materials=tuple(sorted(next_leaves)),
                        missing=tuple(sorted(missing)),
                        missing_count=len(missing),
                        steps=len(chain),
                        unresolved=unresolved,
                        target_variants=sum(s["check"] == "target_variant" for s in chain),
                        minor_steps=minor,
                        competing_steps=competing,
                        caution_count=sum(len(s["cautions"]) for s in chain),
                        ai_supported_steps=sum(bool(s.get("ai_supported")) for s in chain),
                        penalty=sum(map(_cost, chain)),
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
    priority = ("unresolved", "target_variants", *priority[1:], "caution_count")
    routes.sort(key=lambda pair: tuple(pair[0][k] for k in priority))
    selected = routes[:top]
    _explain_routes(selected, priority)
    if show:
        _draw_routes(selected)
    if discarded:
        issues.add("Strict stereo excluded proposals with unspecified configurations.")
    if any(summary["target_variants"] for summary, _ in selected):
        issues.add("Target variants specify additional stereochemistry. Inspect forward_product; these are not exact matches.")
    if excluded_carbon:
        issues.add(f"Excluded {excluded_carbon} routes with untraced or reagent-supplied target carbon.")
    if any(summary["unresolved"] for summary, _ in selected):
        issues.add("Unresolved steps are conditional: later steps assume the required configuration can be obtained. Compare product and forward_product.")
    if limited:
        issues.add("Search budget reached; increase max_nodes to explore more alternatives.")
    issues.add(
        "Inventory covers structural inputs, not reagents, quantities or availability. A forward match is not a yield or proof of selectivity."
    )
    issues.add(
        "Rank by unresolved steps, then exact targets before variants, then missing materials if inventory supplied, then penalty = steps + 4 per minor step + 1 per step with alternatives. Fewer cautions break otherwise equal ties."
    )
    return dict(
        target=root,
        ai_review=ai_review,
        skeletons=_compare(root, stock),
        disconnections=_cuts(options(root), stock) if root in expanded else pd.DataFrame(),
        status="already in stock"
        if root in stock
        else "no route within limits"
        if not routes
        else "review stereo"
        if selected[0][0]["unresolved"]
        else "materials needed"
        if selected[0][0]["missing_count"]
        else "target variant"
        if selected[0][0]["target_variants"]
        else "stock matched",
        expanded=len(expanded) + len(forward),
        search=search,
        forward_expanded=len(forward),
        reverse_expanded=len(expanded),
        meetings=len(expanded.intersection(incoming)),
        limited=limited,
        found=len(routes),
        routes=pd.DataFrame([dict(route=i, **summary) for i, (summary, _) in enumerate(selected, 1)]),
        steps=pd.DataFrame(
            [
                dict(route=i, step=j, **s)
                for i, (_, chain) in enumerate(selected, 1)
                for j, s in enumerate(_trace_route(chain), 1)
            ]
        ),
        notes=sorted(issues),
    )
