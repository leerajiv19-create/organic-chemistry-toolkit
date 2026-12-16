"""Replay displayed route steps without conflating product sets and pathways."""

import pandas as pd

from .planning import reaction_outcomes


_COLUMNS = (
    "route", "step", "reaction", "product", "forward_product", "exact_match",
    "conditions", "planner_selectivity", "planner_alternatives", "status",
    "intended_set", "coproducts", "alternative_sets", "alternative_labels",
    "major_sets", "preference", "evidence", "hit_match_cap", "invalid_outcomes",
)


def _review(step, report):
    if isinstance(report, Exception):
        return dict(
            status="unknown", intended_set=(), coproducts=(), alternative_sets=(),
            alternative_labels=(), major_sets=(), preference="unknown",
            evidence=f"Template replay failed: {report}", hit_match_cap=None,
            invalid_outcomes=None,
        )
    rows = report["ranked_outcomes"]
    matches = [row for row in rows if step.forward_product in row["products"]]
    # A shared fragment can recur with different partners. The planner records
    # every other template set, even when its pathway count is different.
    if len(matches) > 1:
        matches = [row for row in matches if row["products"] not in step.other_products]
    selected = matches[0] if len(matches) == 1 else None
    intended = selected["products"] if selected else ()
    partners = list(intended)
    if selected:
        partners.remove(step.forward_product)  # Keep a second identical fragment.
    others = [row for row in rows if row is not selected]
    preference = "unknown"
    if report["blocked"]:
        status = "blocked"
        evidence = " ".join(report["blocked_reasons"]) or "Blocked by the template restrictions."
    elif report["hit_match_cap"]:
        status = "truncated"
        evidence = "Match limit reached; reported sets and labels may be incomplete."
    elif report["invalid_outcomes"]:
        status = "unknown"
        evidence = "Invalid outcomes were discarded; the comparison is incomplete."
    elif not selected:
        status = "unknown"
        evidence = "Could not identify a unique set containing the exact forward product."
    else:
        status = "reproduced"
        preference = {"major": "major", "minor": "disfavored", "unranked": "unranked"}[
            selected["label"]
        ]
        why = selected["why"]
        evidence = " ".join(filter(None, (why["ranking"], why["site_explanation"])))
        if preference != "unranked" and report["selectivity"]:
            evidence += " " + report["selectivity"]
    return dict(
        status=status,
        intended_set=intended, coproducts=tuple(partners),
        alternative_sets=tuple(row["products"] for row in others),
        alternative_labels=tuple(row["label"] for row in others),
        major_sets=tuple(report["major_outcomes"]), preference=preference,
        evidence=evidence, hit_match_cap=report["hit_match_cap"],
        invalid_outcomes=report["invalid_outcomes"],
    )


def _competition(steps):
    """One template comparison per displayed step, in display order.

    Reproduction refers to the recorded forward product; exact_match also
    requires the requested step product, including any specified stereo.
    """
    reports = {}
    records = []
    for step in steps.itertuples(index=False):
        bulky = step.reaction == "dehydrohalogenation" and step.conditions.startswith("KOtBu")
        key = step.inputs, step.reaction, bulky
        if key not in reports:
            first, *second = step.inputs
            try:
                reports[key] = reaction_outcomes(
                    first, step.reaction, *second, explain=True, bulky_base=bulky
                )
            except (ValueError, RuntimeError) as error:
                reports[key] = error
        review = _review(step, reports[key])
        records.append(dict(
            route=step.route, step=step.step, reaction=step.reaction,
            product=step.product, forward_product=step.forward_product,
            exact_match=bool(review["intended_set"] and step.product == step.forward_product),
            conditions=step.conditions, planner_selectivity=step.selectivity,
            planner_alternatives=step.alternatives, **review,
        ))
    return pd.DataFrame(records, columns=_COLUMNS)
