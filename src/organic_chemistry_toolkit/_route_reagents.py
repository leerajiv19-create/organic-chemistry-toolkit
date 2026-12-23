"""Match a route step to an actual prediction, not a reagent substring."""

from .prediction import _profiles, predict_reaction


def _resolve_geometry(reagent, target):
    return reagent in {"H2SO4/heat", "H3PO4/heat"} and any(mark in target for mark in "/\\")


def _inputs(step, reagent):
    args = dict(substrate=step["inputs"][0], reagent=reagent)
    if len(step["inputs"]) == 2:
        args["second"] = step["inputs"][1]
    if "settings" in step:
        args.update(step["settings"])
    elif reagent == "NaOH":
        args.update(solvent="water", temperature=20)
    elif reagent == "NaCN" and step["reaction"] == "halide to nitrile":
        args.update(temperature=20)
    elif step["reaction"] in ("dehydrohalogenation", "sulfonate elimination"):
        args.update(temperature=80)
    if _resolve_geometry(reagent, step["forward_product"]):
        args["enumerate_faces"] = True
    return args


def _matches(step, keys):
    if len(step["inputs"]) > 2:
        return
    for key in keys:
        if step["reaction"] not in _profiles[key].templates:
            continue
        try:
            report = predict_reaction(**_inputs(step, key))
        except ValueError:
            continue
        if report["status"] == "incomplete":
            continue
        rows = list(report["candidates"].itertuples())
        for path, row in enumerate(rows, 1):
            if row.template == step["reaction"] and step["forward_product"] in row.products:
                others = tuple(dict.fromkeys(r.products for r in rows if r.products != row.products))
                yield key, path, row, others


def _restrict(step, keys):
    best = min(_matches(step, keys), default=None,
               key=lambda hit: (hit[2].rank in ("minor", "alternative"),
                                hit[2].rank != "favored", len(hit[3])))
    if best is None:
        return None
    key, _, row, others = best
    args = _inputs(step, key)
    conditions = key
    if "solvent" in args:
        conditions += " in " + args["solvent"]
    if "temperature" in args:
        conditions += f" at {args['temperature']} °C"
    return dict(step, conditions=conditions, reagent_profile=key, selectivity=row.rank,
                alternatives=len(others), profile_alternatives=others)
