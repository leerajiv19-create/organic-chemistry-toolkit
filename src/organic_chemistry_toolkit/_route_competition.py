"""Replay displayed route steps without conflating product sets and pathways."""

import pandas as pd
from rdkit import Chem
from ._advanced_families import _oxidation_profile
from . import _amidoxime_anhydrides, _aminouracil, _oxalate_routes, _aryl531
from ._site_reasoning import _analyze, _summarize
from .planning import reaction_outcomes
from . import _enol_ether, _salt_joins


_OTHER_SITE = {**_oxalate_routes._OTHER_SITE, **_amidoxime_anhydrides._OTHER_SITE, **_aryl531._OTHER_SITE}


_COLUMNS = (
    "route", "step", "reaction", "product", "forward_product", "exact_match",
    "conditions", "planner_selectivity", "planner_alternatives", "status",
    "intended_set", "coproducts", "alternative_sets", "alternative_labels",
    "major_sets", "preference", "evidence", "hit_match_cap", "invalid_outcomes", "site_competition",
    "condition_review", "condition_alternatives",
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
    others = [row for row in rows if row is not selected and not row.get("replay_only")]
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
        if step.reaction == "alcohol dehydration" and "product_outcomes" in report:
            evidence += " " + report["stereochemistry"]
            if preference == "major":
                preference = "favored position; E/Z unresolved"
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
    profiles = {}
    records = []
    broken = set()
    if "portion_batches" in steps:
        from ._meet import _consistent
        broken.update(number for number, group in steps.groupby("route")
                      if not _consistent(group.to_dict("records")))
    if not steps.empty and ("stock_slots" in steps or "enolate_paths" in steps):
        broken.update(number for number, group in steps.groupby("route")
                      if not _enol_ether._continuous(group.to_dict("records")))
    for step in steps.itertuples(index=False):
        ordered = step.reaction == _enol_ether._NAME or (
            step.reaction == _enol_ether._CARBON and len(step.inputs) == 3)
        bulky = step.reaction == "dehydrohalogenation" and step.conditions.startswith("KOtBu")
        key = step.inputs, step.reaction, bulky
        if key not in reports:
            first, *second = step.inputs
            if ordered:
                second = second[:1]  # Base belongs to the separate ordered replay below.
            try:
                reports[key] = reaction_outcomes(
                    first, step.reaction, *second, explain=True, bulky_base=bulky
                )
            except (ValueError, RuntimeError) as error:
                reports[key] = error
        review = _review(step, reports[key])
        condition_review, alternatives = "not evaluated", ()
        if step.reaction in _salt_joins._RULES:
            loss = "sulfonate elimination" if step.reaction.endswith("sulfonate") else "dehydrohalogenation"
            alternatives = tuple(reaction_outcomes(step.inputs[1], loss)["outcomes"])
            condition_review = _salt_joins._WARNING
            if tuple(step.coproducts) != review["coproducts"]:
                review.update(status="unknown", intended_set=(), evidence="Salt coproducts do not agree.")
        if ordered:
            paths = () if step.route in broken else _enol_ether._checked(step._asdict())
            if paths and review["status"] == "reproduced":
                condition_review = "Ketone activation then halide capture: reproduced, unranked"
                others = tuple(dict.fromkeys((p["product"], *p["coproducts"]) for p in paths
                                             if p["product"] != step.forward_product))
                review.update(intended_set=(step.forward_product,*step.coproducts),
                              coproducts=step.coproducts, alternative_sets=others,
                              alternative_labels=("unranked",)*len(others),
                              major_sets=(), preference="unranked", evidence=_enol_ether._WARNING)
            else:
                review.update(status="unknown", intended_set=(), preference="unknown",
                              evidence="Ordered alkoxide replay did not agree with the recorded step.")
        if step.reaction in _aminouracil._METHYLATIONS:
            alternatives = _aminouracil._rivals(step.reaction, step.inputs)
            if alternatives:
                condition_review = "Competing aminouracil N/O methylations: unranked"
        if step.reaction in _OTHER_SITE:
            # Recompute competing ester attack separately from tautomers.
            rival = _OTHER_SITE[step.reaction]
            other = reaction_outcomes(step.inputs[0], rival, step.inputs[1])
            if not (other["blocked"] or other["hit_match_cap"] or other["invalid_outcomes"]):
                alternatives = tuple(other["outcomes"])
                if alternatives:
                    condition_review = f"{rival}: unranked"
        reagent, _, model = step.conditions.partition(" · ")
        oxidation = _oxidation_profile(step.reaction) if "S" in step.inputs[0] else None
        if oxidation or model in {"heated model (80 °C)", "aqueous model (20 °C)", "SN2 model"}:
            reagent = oxidation or reagent
            from ._route_reagents import _matches, _profiles
            profile_key = key, step.conditions, step.forward_product
            if reagent in _profiles and profile_key not in profiles:
                profiles[profile_key] = next(_matches(step._asdict(), [reagent]), None)
            if match := profiles.get(profile_key):
                _, _, row, alternatives = match
                condition_review = f"{reagent}: reproduced, {row.rank}"
            else:
                condition_review = "not reproduced under recorded conditions"
        choices = tuple(f"Input {number}: {note}" for number, text in enumerate(step.inputs, 1)
                        for note in _summarize(_analyze(Chem.MolFromSmiles(text))))
        if step.route in broken:
            review.update(status="unknown", intended_set=(), preference="unknown",
                          evidence="Check stock portions, intermediate and atom origins.")
        records.append(dict(
            route=step.route, step=step.step, reaction=step.reaction,
            product=step.product, forward_product=step.forward_product,
            exact_match=bool(review["intended_set"] and step.product == step.forward_product),
            conditions=step.conditions, planner_selectivity=step.selectivity,
            planner_alternatives=step.alternatives, site_competition=choices,
            condition_review=condition_review, condition_alternatives=alternatives, **review,
        ))
    return pd.DataFrame(records, columns=_COLUMNS)
