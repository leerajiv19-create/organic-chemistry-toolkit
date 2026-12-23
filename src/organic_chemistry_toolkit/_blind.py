"""Separate prediction and grading. No answer key enters the predictor."""

import json
from hashlib import sha256

from rdkit import Chem, rdBase

from . import __version__
from .electron_flow import _donors, generate_mechanism
from .prediction import predict_reaction


def _parse(text):
    options = Chem.SmilesParserParams()
    options.allowCXSMILES = options.parseName = False
    with rdBase.BlockLogs():
        mol = Chem.MolFromSmiles(text.strip(), options)
    if mol is None or not mol.GetNumAtoms():
        raise ValueError(f"Invalid SMILES: {text!r}")
    for atom in mol.GetAtoms():
        atom.SetAtomMapNum(0)
    return mol


def _canonical(text, stereo):
    mol = _parse(text)
    if not stereo:
        Chem.RemoveStereochemistry(mol)  # keep isotopes, including deuterium
    return Chem.MolToSmiles(mol)


def _json(value):
    return json.dumps(value, sort_keys=True, ensure_ascii=False, allow_nan=False, separators=(",", ":"))


def _replays(args, prediction):
    """Check actual matching paths, not the existence of a mechanism label."""
    from ._role_flow import _available
    if (prediction["reagent"] not in _donors and not _available(prediction)) or prediction["candidates"].empty:
        return {}
    try:
        flow = generate_mechanism(**args, show=False)
    except (ValueError, NotImplementedError):
        return {}
    steps = flow["steps"]
    if steps.empty:
        return {}
    paths = {}
    for i, group in steps.groupby("path"):
        expected = prediction["candidates"].iloc[i-1]
        observed = flow["candidates"].iloc[i-1]
        if (group.verified.all() and observed.template == expected.template
                and observed.products == expected.products):
            paths[int(i)] = group.action.tolist()
    return paths


def _lock(source, request, *, stereo=True, major=False):
    """Return immutable serialized bytes, with a digest over the pre-key record."""
    args = dict(request)
    for key in ("substrate", "second"):
        if args.get(key) is not None:
            args[key] = _parse(args[key])
    args["enumerate_faces"] = True
    prediction = predict_reaction(**args)
    replays = _replays(args, prediction)
    rows = []
    for i, candidate in enumerate(prediction["candidates"].itertuples(), 1):
        rows.append({"products": candidate.products, "rank": candidate.rank, "template": candidate.template,
                         "mechanism": candidate.mechanism, "stereo": candidate.stereo,
                         "evidence": candidate.selectivity, "review": candidate.verification,
                         "assessment": candidate.assessment_reason, "arrows": replays.get(i, []),
                         "surface": prediction["surface_paths"].get(i, [])})
    item = {"format": 1, "toolkit": __version__, "rdkit": rdBase.rdkitVersion, "source": source,
                "request": dict(request, enumerate_faces=True), "stereo": stereo, "major": major,
                 "status": prediction["status"], "reagent": prediction["reagent"],
                 "blocked": prediction["reactivity"]["blocked"],
                "notes": prediction["notes"], "reasoning": prediction["reasoning"], "paths": rows,
                "audit": prediction["audit"], "favored": prediction["favored_groups"]}
    return _json({"prediction": item, "sha256": sha256(_json(item).encode()).hexdigest()}).encode()


def _unpack(blob):
    envelope = json.loads(blob)
    item = envelope["prediction"]
    if item["format"] != 1 or sha256(_json(item).encode()).hexdigest() != envelope["sha256"]:
        raise ValueError("Prediction file or digest changed.")
    return item


def _score(blob, reference):
    item = _unpack(blob)
    # One line is one complete outcome, including duplicate co-products.
    keys = [s.strip() for s in reference.splitlines() if s.strip()]
    if not keys:
        raise ValueError("Enter an expected product group on each line.")
    paths = item["paths"]
    result = {"expected": keys}
    for label, exact in (("connectivity", False), ("stereo", True)):
        if exact and not item["stereo"]:
            continue
        wanted = {_canonical(s, exact) for s in keys}
        if exact and any(site.specified != Chem.StereoSpecified.Specified
                         for s in wanted for site in Chem.FindPotentialStereo(_parse(s))):
            raise ValueError("The key has unspecified stereochemistry. Supply all configurations "
                             "or start a connectivity-only assessment.")
        found = {_canonical(".".join(row["products"]), exact) for row in paths}
        favored = {_canonical(".".join(group), exact) for group in item["favored"]}
        result[label] = {"included": wanted <= found, "equal": wanted == found,
                             "missing": sorted(wanted - found), "extra": sorted(found - wanted)}
        if item["major"]:
            result[label]["favored"] = wanted == favored
    if not paths:
        reason = "No supported prediction under these inputs."
    elif not result["connectivity"]["included"]:
        reason = "Missing connectivity, isotope label or co-product. Check the input, scope and key."
    elif item["stereo"] and not result["stereo"]["included"]:
        reason = "Connectivity present, but a requested configuration is missing or unspecified."
    elif item["major"] and not result.get("stereo", result["connectivity"])["favored"]:
        reason = "Candidate present; preference unresolved or different from the key."
    elif not result.get("stereo", result["connectivity"])["equal"]:
        reason = "Additional candidates beyond the key. Review whether the question asks for major products only."
    else:
        reason = "Matches the requested product set."
    result["diagnosis"] = reason
    result["categories"] = _categories(item, result)
    return result


def _categories(item, grade):
    """Describe observed discrepancies, without treating an answer key as a rule."""
    if not item["paths"]:
        return ["compatibility block" if item.get("blocked") else "no candidate"]
    labels = []
    groups = [_parse(".".join(row["products"])) for row in item["paths"]]

    def unlabeled(mol):
        mol = Chem.Mol(mol)
        Chem.RemoveStereochemistry(mol)
        for atom in mol.GetAtoms():
            atom.SetIsotope(0)
        return Chem.MolToSmiles(Chem.RemoveHs(mol))

    for missing in grade["connectivity"]["missing"]:
        expected = _parse(missing)
        if any(unlabeled(expected) == unlabeled(mol) for mol in groups):
            labels.append("isotope mismatch")
        elif all(len(Chem.GetMolFrags(expected)) != len(Chem.GetMolFrags(mol)) for mol in groups):
            labels.append("co-product count mismatch")
        else:
            labels.append("missing connectivity")
    exact = grade.get("stereo", grade["connectivity"])
    if "stereo" in grade and grade["connectivity"]["included"] and not exact["included"]:
        labels.append("missing configuration")
    if item["major"] and exact["included"] and not exact["favored"]:
        labels.append("preference disagreement" if item["favored"] else "preference unresolved")
    if exact["extra"] and not item["major"]:
        labels.append("extra candidates")
    return list(dict.fromkeys(labels))


def _recheck(assessment):
    """Regrade a saved lock, then separately run the same inputs on the current engine."""
    original = _json(assessment["lock"])
    item = _unpack(original)
    request = item["request"]
    allowed = {"substrate", "reagent", "second", "temperature", "solvent", "product_formula", "enumerate_faces"}
    if not isinstance(request, dict) or set(request) - allowed or not {"substrate", "reagent"} <= request.keys():
        raise ValueError("Unexpected prediction fields.")
    key = "\n".join(assessment["grade"]["expected"])
    old = _score(original, key)
    current = _lock(item["source"], request, stereo=item["stereo"], major=item["major"])
    new = _score(current, key)
    changes = {"gained": [], "lost": []}
    for dimension in ("connectivity", "stereo"):
        for metric in ("included", "equal", "favored"):
            if metric in old.get(dimension, {}) and old[dimension][metric] != new[dimension][metric]:
                changes["gained" if new[dimension][metric] else "lost"].append(f"{dimension}.{metric}")
    return dict(source=item["source"], original_sha256=assessment["lock"]["sha256"],
                original_grade=old, development_lock=json.loads(current), development_grade=new, **changes)


def _lines(blob, result=None):
    item = _unpack(blob)
    yield f"Source: {item['source'] or 'Unspecified'} | Toolkit {item['toolkit']} | RDKit {item['rdkit']}"
    yield "Prediction SHA-256: " + json.loads(blob)["sha256"]
    yield "Inputs: " + _json(item["request"])
    yield f"Exact stereo: {item['stereo']} | Major requested: {item['major']} | Status: {item['status']}"
    if result:
        yield "Reference: " + " OR ".join(result["expected"])
        for label in ("connectivity", "stereo"):
            if label in result:
                scores = result[label]
                yield (f"{label.title()} included: {scores['included']} | Equal set: {scores['equal']}"
                       + (f" | Favored set: {scores['favored']}" if "favored" in scores else ""))
                for side in ("missing", "extra"):
                    if scores[side]:
                        yield side.title() + ": " + " OR ".join(scores[side])
        yield result["diagnosis"]
        if result.get("categories"):
            yield "Review: " + "; ".join(result["categories"])
    yield item["reasoning"]
    yield from item["notes"]
    yield from item["audit"]["sites"]
    yield from item["audit"]["stereo"]
    for i, row in enumerate(item["paths"], 1):
        yield f"Path {i}: {' + '.join(row['products'])} | {row['rank']} | {row['mechanism']}"
        yield "Rule: " + row["template"]
        for key in ("evidence", "assessment", "stereo", "review"):
            if row[key]:
                yield row[key]
        yield "Change vs drawn inputs only (workup and other species may be omitted): " + _json(
            item["audit"]["paths"][i-1]["delta"])
        yield ("Verified arrow steps: " + "; ".join(row["arrows"]) if row["arrows"] else
               "Surface model only: " + "; ".join(row["surface"]) if row["surface"] else
               "No verified arrow steps returned.")


def _pdf(blob, result):
    from io import BytesIO
    from textwrap import wrap

    from matplotlib.backends.backend_pdf import PdfPages
    from matplotlib.figure import Figure

    lines = [line for entry in _lines(blob, result) for line in wrap(entry, 86, break_on_hyphens=False)]
    output = BytesIO()
    with PdfPages(output) as pdf:
        for start in range(0, len(lines), 48):
            fig = Figure(figsize=(8.27, 11.69))
            fig.text(.06, .949, f"Blind Test Studio   /   {start//48 + 1}", fontsize=15)
            for i, line in enumerate(lines[start:start+48]):
                fig.text(.06, .91 - .018*i, line, fontsize=9, family="monospace", parse_math=False)
            pdf.savefig(fig)
    return output.getvalue()
