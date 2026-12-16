"""Solve linear synthesis clues by following complete forward predictions."""

import pandas as pd
from rdkit import Chem
from rdkit.Chem.rdMolDescriptors import CalcMolFormula

from .planning import _syn_key, _syn_size, reaction_outcomes
from .prediction import _normalize, _partners, _profiles, predict_reaction
from .reactions import _stereo_check, coupling_library
from .registry import reaction_registry


def _structure(value):
    if isinstance(value, str) and value.strip() and not any(c.isspace() for c in value):
        mol = Chem.MolFromSmiles(value)
        if mol is not None:
            return _syn_key(mol)
    raise ValueError(f"Use a SMILES string for each structure, got {value!r}.")


def _operation(value):
    if isinstance(value, str) and _normalize(value):
        for name, profile in _profiles.items():
            if _normalize(value) in map(
                _normalize, [name, *profile.aliases.split("|")]
            ):
                return name
        if value in reaction_registry:
            return value
    raise ValueError(
        f"Unknown reagent or reaction template: {value!r}. See reagent_reference()."
    )


def _predict(substrate, operation, partner):
    if operation in _profiles:
        report = predict_reaction(substrate, operation, second=partner)
        rows = [
            (r.products, r.template, r.rank, report["reasoning"])
            for r in report["candidates"].itertuples()
        ]
        return rows, report["status"] == "incomplete"
    report = reaction_outcomes(substrate, operation, partner)
    rows = [
        (
            r["products"],
            operation,
            r["label"],
            reaction_registry[operation]["conditions"],
        )
        for r in report["ranked_outcomes"]
    ]
    return rows, bool(report["hit_match_cap"] or report["invalid_outcomes"])


def solve_synthesis_puzzle(
    structures, reagents, *, choices=(), partners=(), starts=(), max_checks=500, top=10
):
    """Fill '?' gaps in a chain of SMILES and reagents using forward predictions.

    Supply one more structure than arrow. Use '?' or 'formula:C2H4O' for
    an unknown product. Give starts for a missing first structure. Choices
    restrict unknown arrows; by default try all compatible reagent profiles.
    Named templates are also accepted. For couplings give partners in arrow
    order, with None for single-input steps. Inspect answers and steps together.
    """
    for label, values in (
        ("structures", structures),
        ("reagents", reagents),
        ("choices", choices),
        ("partners", partners),
        ("starts", starts),
    ):
        if not isinstance(values, (list, tuple)):
            raise TypeError(f"{label} must be a list or tuple.")
    n = len(reagents)
    if not 1 <= n <= 20 or len(structures) != n + 1:
        raise ValueError("Use 1–20 arrows and one more structure than arrows.")
    if partners and len(partners) != n:
        raise ValueError("Use one partner per arrow, with None where not needed.")
    if _syn_size(max_checks, "max_checks", 1) > 5000 or _syn_size(top, "top", 1) > 100:
        raise ValueError("Use at most 5000 checks and 100 displayed answers.")
    partners = tuple(
        _structure(p) if p is not None else None for p in (partners or [None] * n)
    )
    clues = []
    for s in structures:
        if s == "?" or (isinstance(s, str) and s.startswith("formula:") and s[8:]):
            clues.append(s)
        else:
            clues.append(_structure(s))

    def matches(product, clue):
        if clue.startswith("formula:"):
            return CalcMolFormula(Chem.MolFromSmiles(product)) == clue[8:]
        return clue == "?" or product == clue

    if clues[0] == "?" or clues[0].startswith("formula:"):
        if not starts:
            raise ValueError("Give candidate starts for an unknown starting structure.")
        seeds = dict.fromkeys(_structure(s) for s in starts)
    else:
        if starts:
            raise ValueError("Use starts only with a missing starting structure.")
        seeds = [clues[0]]
    pool = tuple(dict.fromkeys(map(_operation, choices))) or tuple(_profiles)
    arrows = []
    for i, name in enumerate(reagents):
        options = pool if name == "?" else [_operation(name)]
        valid = [
            op
            for op in options
            if (partners[i] is not None)
            == (op in (_partners if op in _profiles else coupling_library))
        ]
        if not valid:
            raise ValueError(
                f"Check the partner for arrow {i + 1} and the allowed reactions."
            )
        arrows.append(valid)

    answers, steps, seen = [], [], set()
    checks = unresolved = incomplete = deepest = 0
    stopped = False

    def visit(molecules, path):
        nonlocal checks, unresolved, incomplete, deepest, stopped
        i = len(path)
        deepest = max(deepest, i)
        if i == n:
            operations = tuple(step["reagent"] for step in path)
            key = (molecules, operations)
            if key in seen:
                return
            seen.add(key)
            if len(answers) == top:
                stopped = True
                return
            number = len(answers) + 1
            answers.append(
                {"answer": number, "structures": molecules, "reagents": operations}
            )
            steps.extend(dict(answer=number, **step) for step in path)
            return
        clue = clues[i + 1]
        for op in arrows[i]:
            if checks == max_checks:
                stopped = True
                return
            checks += 1
            rows, partial = _predict(molecules[-1], op, partners[i])
            if partial:
                incomplete += 1
                continue
            followed = set()
            for group, template, rank, reason in rows:
                for product in group:
                    if product in followed:
                        continue
                    followed.add(product)
                    if not matches(product, clue):
                        if (
                            not clue.startswith("formula:")
                            and _stereo_check(product, clue)
                            == "stereochemistry_unspecified"
                        ):
                            unresolved += 1
                        continue
                    step = {
                        "step": i + 1,
                        "substrate": molecules[-1],
                        "reagent": op,
                        "partner": partners[i],
                        "product": product,
                        "products": group,
                        "template": template,
                        "rank": rank,
                        "reason": reason,
                    }
                    visit((*molecules, product), (*path, step))
                    if stopped:
                        return

    eligible = [seed for seed in seeds if matches(seed, clues[0])]
    for seed in eligible:
        visit((seed,), ())
        if stopped:
            break
    limited = stopped or bool(incomplete)
    status = (
        "multiple matches"
        if len(seen) > 1
        else "incomplete"
        if limited
        else ("one match" if answers else "no match")
    )
    notes = [
        "Matches are candidates in this model, not necessarily favored products. Order is search order."
    ]
    if stopped:
        notes.append("Search truncated. Increase max_checks or top, or narrow choices.")
    if incomplete:
        notes.append(f"Skipped {incomplete} incomplete predictions.")
    if unresolved:
        notes.append(
            f"Excluded {unresolved} comparisons with unspecified stereochemistry."
        )
    if not answers and not limited:
        notes.append(
            f"No candidate passed arrow {deepest + 1}."
            if eligible
            else "No starting candidate fits the first clue."
        )
    return {
        "status": status,
        "limited": limited,
        "checks": checks,
        "notes": notes,
        "answers": pd.DataFrame(answers, columns=["answer", "structures", "reagents"]),
        "steps": pd.DataFrame(
            steps,
            columns=[
                "answer",
                "step",
                "substrate",
                "reagent",
                "partner",
                "product",
                "products",
                "template",
                "rank",
                "reason",
            ],
        ),
    }
