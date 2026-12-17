"""Bounded forward inference for validated linear synthesis puzzles."""

import pandas as pd
from rdkit import Chem
from rdkit.Chem.rdMolDescriptors import CalcMolFormula

from .reactions import _stereo_check


def _gaps(clues, reagents):
    for i, clue in enumerate(clues):
        if i and reagents[i - 1] == "?":
            yield "reagent", i, "?"
        if clue == "?" or clue.startswith("formula:"):
            yield "structure", i + 1, clue


def _status(count, limited):
    if count > 1:
        return "multiple matches"
    if limited:
        return "incomplete"
    return "one match" if count else "no match"


def _inferences(gaps, limited):
    """Positions are one-based within the original structures or reagents list."""
    rows = []
    for (kind, position, clue), values in gaps.items():
        status = _status(len(values), limited)
        rows.append((kind, position, clue, tuple(values), status))
    return pd.DataFrame(
        rows, columns=["kind", "position", "clue", "candidates", "status"]
    )


def _infer(clues, reagents, arrows, partners, seeds, max_checks, top, predict):
    """Keep distinct histories but share predictions and failed suffix searches."""
    gaps = {gap: {} for gap in _gaps(clues, reagents)}
    predictions = {}
    comparisons = {}
    dead = set()
    answers, steps = [], []
    incomplete = deepest = 0
    stopped = overflow = False

    def matches(product, clue):
        if clue == "?" or product == clue:
            return True
        key = product, clue
        if key not in comparisons:
            if clue.startswith("formula:"):
                formula = CalcMolFormula(Chem.MolFromSmiles(product), separateIsotopes=True)
                comparisons[key] = (
                    "exact_match" if formula == clue[8:] else "formula_mismatch"
                )
            else:
                comparisons[key] = _stereo_check(product, clue)
        return comparisons[key] == "exact_match"

    def visit(molecules, path):
        nonlocal incomplete, deepest, stopped, overflow
        i = len(path)
        deepest = max(deepest, i)
        substrate = molecules[-1]
        state = i, substrate
        if state in dead:
            return
        if i == len(arrows):
            # Seeds, operations per arrow and followed products per operation
            # are distinct. Each leaf is therefore a distinct complete chain.
            operations = tuple(step["reagent"] for step in path)
            for (kind, position, _), values in gaps.items():
                sequence = molecules if kind == "structure" else operations
                values[sequence[position - 1]] = None
            if len(answers) == top:
                stopped = overflow = True
                return
            number = len(answers) + 1
            answers.append(
                {"answer": number, "structures": molecules, "reagents": operations}
            )
            steps.extend(dict(answer=number, **step) for step in path)
            return

        before = len(answers)
        partner = partners[i]
        for op in arrows[i]:
            # A later occurrence may have a different clue. Cache raw rows,
            # never a product selection made for a different arrow.
            key = substrate, op, partner
            if key not in predictions:
                if len(predictions) == max_checks:
                    stopped = True
                    return
                predictions[key] = predict(*key)
                incomplete += int(predictions[key][1])
            rows, partial = predictions[key]
            if partial:
                continue
            followed = set()
            for group, template, rank, reason in rows:
                for product in group:
                    if product in followed:
                        continue
                    followed.add(product)
                    if not matches(product, clues[i + 1]):
                        continue
                    step = {
                        "step": i + 1,
                        "substrate": substrate,
                        "reagent": op,
                        "partner": partner,
                        "product": product,
                        "products": group,
                        "template": template,
                        "rank": rank,
                        "reason": reason,
                    }
                    visit((*molecules, product), (*path, step))
                    if stopped:
                        return
        if len(answers) == before:
            dead.add(state)

    eligible = [seed for seed in seeds if matches(seed, clues[0])]
    for seed in eligible:
        visit((seed,), ())
        if stopped:
            break

    limited = stopped or bool(incomplete)
    status = _status(len(answers) + int(overflow), limited)
    notes = [
        "Matches are candidates in this model, not necessarily favored products. Order is search order."
    ]
    if stopped:
        limit = "top" if overflow else "max_checks"
        notes.append(f"Search truncated. Increase {limit} or narrow choices.")
    if overflow:
        notes.append("Inferences include one additional complete chain beyond top.")
    if incomplete:
        notes.append(f"Skipped {incomplete} incomplete predictions.")
    if limited and gaps:
        notes.append("Candidate lists may be incomplete; a single value does not establish uniqueness.")
    for comparison, description in (
        ("stereochemistry_unspecified", "unspecified stereochemistry"),
        ("stereochemistry_mismatch", "conflicting stereochemistry"),
    ):
        count = sum(value == comparison for value in comparisons.values())
        if count:
            notes.append(f"Excluded {count} distinct comparisons with {description}.")
    if not answers and not limited:
        notes.append(
            f"No candidate passed arrow {deepest + 1}."
            if eligible
            else "No starting candidate fits the first clue."
        )
    return {
        "status": status,
        "limited": limited,
        "checks": len(predictions),
        "notes": notes,
        "inferences": _inferences(gaps, limited),
        "answers": pd.DataFrame(answers, columns=["answer", "structures", "reagents"]),
        "steps": pd.DataFrame(
            steps,
            columns=[
                "answer", "step", "substrate", "reagent", "partner", "product",
                "products", "template", "rank", "reason",
            ],
        ),
    }
