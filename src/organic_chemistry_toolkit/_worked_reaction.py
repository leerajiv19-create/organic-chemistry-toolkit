"""Worked offline answers for the Reactions fields in Problems."""

import pandas as pd
from rdkit import Chem

from .electron_flow import _donors, generate_mechanism
from ._path_assessment import _product_label
from .prediction import predict_reaction
from ._reaction_sites import _site_guide
from ._stereo_analysis import _chiral_centers


def _configurations(smiles):
    mol = Chem.MolFromSmiles(smiles)
    centers = _chiral_centers(mol)
    labels = [f"{mol.GetAtomWithIdx(i).GetSymbol()}[{i}] {label if label != '?' else 'unspecified'}"
              for i, label in centers]
    Chem.AssignCIPLabels(mol)
    for site in Chem.FindPotentialStereo(mol):
        if site.type == Chem.StereoType.Bond_Double:
            bond = mol.GetBondWithIdx(site.centeredOn)
            label = bond.GetProp("_CIPCode") if bond.HasProp("_CIPCode") else "unspecified"
            labels.append(f"bond {bond.GetBeginAtomIdx()}–{bond.GetEndAtomIdx()} {label}")
    return ", ".join(labels)


def _edits(changes):
    """Describe mapped net edits; some profiles supply only site tuples."""
    for kind in ("broken_bonds", "changed_bonds", "formed_bonds"):
        for bond in changes.get(kind, ()):
            if isinstance(bond, dict) and "atoms" in bond:
                yield (" – ".join(bond["atoms"]) +
                       f": {bond['before'] or 'no bond'} → {bond['after'] or 'no bond'}")


def _replay(report, args):
    """Keep availability of arrow replay separate from product ranking."""
    report.update(steps=pd.DataFrame(), mechanism_status="unavailable", mechanism_notes=[])
    from ._role_flow import _available
    if report["candidates"].empty or (report["reagent"] not in _donors and not _available(report)):
        return
    try:
        flow = generate_mechanism(**args, show=False)
    except ValueError as exc:
        report["mechanism_notes"].append(str(exc))
        return
    report["mechanism_notes"] = [s for s in flow["notes"] if s not in report["notes"]]
    steps = flow["steps"]
    if steps.empty:
        return
    if not flow["candidates"].products.equals(report["candidates"].products) or not steps.verified.all():
        report["mechanism_notes"].append("Could not verify the steps against the listed paths.")
        return
    report["steps"] = steps
    complete = flow["status"] != "partial" and steps.path.nunique() == len(report["candidates"])
    report["mechanism_status"] = "complete" if complete else "partial"


def _worked_reaction(data):
    """Return the prediction, worked explanation and labelled structures for parsed inputs."""
    drawings = [(data["substrate"], "Substrate")]
    if "partner" in data:
        drawings.append((data["partner"], "Partner"))
    args = dict(substrate=Chem.MolFromSmiles(data["substrate"]), reagent=data["reagent"],
                second=Chem.MolFromSmiles(data["partner"]) if "partner" in data else None,
                solvent=data.get("solvent", ""), product_formula=data.get("product formula", ""),
                temperature=float(data["temperature"]) if "temperature" in data else None)
    report = predict_reaction(**args)
    _replay(report, args)
    report["worked_steps"] = list(report["steps"].itertuples())
    groups = list(dict.fromkeys(report["candidates"].products))
    favored = list(dict.fromkeys(report["favored_groups"]))
    major = data.get("request", "").lower() == "major product"
    if major:
        report["major_answer"] = favored
    report["displayed_groups"] = (favored if major else []) or groups
    conditions = [data["reagent"]]
    if "printed_reagent" in data:
        conditions = [data["printed_reagent"], data["request"]]
    if args["solvent"]:
        conditions.append(args["solvent"])
    if args["temperature"] is not None:
        conditions.append(f"{data['temperature']} °C")
    lines = [" + ".join(s for s, _ in drawings) + " with " + ", ".join(conditions),
             f"Prediction: {report['status']}"]
    if report.get("named_substrate"):
        drawings = [(report["named_substrate"], "Input 1"), (data["substrate"], "Input 2")]
    elif "partner" not in data and report.get("resolved_partner"):
        drawings.append((report["resolved_partner"], "Partner from reagent"))
    if report["status"] == "no reaction":
        lines.append("No reaction expected under the stated conditions.")
    elif not groups:
        lines.append("No supported product group matches the inputs.")
    elif favored:
        lines.append("Favored by the model: " + " or ".join(" + ".join(g) for g in favored))
        if minors := report["minor_groups"]:
            lines.append("Predicted minor: " + " or ".join(" + ".join(g) for g in minors)
                         + ". No product ratio predicted.")
        if len(favored) > 1:
            lines.append("No preference is established among these groups.")
    elif "printed_reagent" in data:
        lines.append("First intermediate only. Further reaction and workup are not included.")
    else:
        lines.append("Major product unresolved. Candidate inclusion alone does not establish preference.")
    lines.extend(["\nWhy: " + report["reasoning"], *report["notes"]])
    for comparison in report.get("thermal_comparisons", []):
        targets = " or ".join(" + ".join(group) for group in comparison["products"])
        lines.append(f"Separate thermal possibility · {comparison['template']}: "
                     f"{comparison['substrate']} → {targets}. {comparison['reason']}")
    selected = [r for r in report["candidates"].itertuples() if r.products in report["displayed_groups"]]
    if selected and all(r.mechanism in {"SN1", "SN2", "E1", "E2"} for r in selected):
        kinds = list(dict.fromkeys(r.mechanism for r in selected))
        lines.append(("Mechanism choices for displayed products: " if favored or len(kinds) == 1
                      else "Competing mechanisms (no major assignment): ") + ", ".join(kinds) + ".")
        for kind in kinds:
            lines.append({
                "SN1": "SN1: ionization precedes nucleophile capture of the carbocation.",
                "E1": "E1: after ionization, a base removes a beta H to form the alkene.",
                "SN2": "SN2: attack from behind and departure occur together, inverting local geometry.",
                "E2": "E2: a base removes an anti beta H as the leaving group departs and the pi bond forms.",
            }[kind])
    for item in report["excluded"]:
        lines.append(f"Excluded ({item['template']}): {' + '.join(item['products'])}. {item['reason']}")

    if groups:
        lines.append("\nCompare paths. Atom indices start at zero in each structure. "
                     "A change in CIP label alone does not establish spatial inversion.")
    intermediates = []
    for path, row in enumerate(report["candidates"].itertuples(), 1):
        label = f"Path {path}"
        role = _product_label(row, report["minor_groups"])
        lines.append(f"\n{label} · {role} · {row.mechanism} ({row.template})")
        if guide := _site_guide(row):
            lines.append("Reactive sites (input indices): " + guide)
        if stages := report["surface_paths"].get(path):
            lines.append("Surface model: net H2 balance and product stereochemistry checked. "
                         "These stages are not electron-pair arrows.")
            lines.extend(f"{i}. {stage}" for i, stage in enumerate(stages, 1))
        for smiles, formula in zip(row.products, row.formula):
            stereo = _configurations(smiles)
            lines.append(f"{smiles} ({formula})" + (f" · {stereo}" if stereo else ""))
            if row.products in report["displayed_groups"]:
                drawings.append((smiles, f"{label} · {role}"))
        if row.selectivity:
            lines.append(row.selectivity)
        if "net_inputs" in row.changes:
            balance = report["audit"]["independent"][path-1]["net_balance"]
            lines.append(f"Net reaction balance: {balance}. Added: {row.changes['net_inputs'] or 'none'}. "
                         f"Other fragments: {' + '.join(row.changes['coproducts']) or 'none'}. "
                         "Formal atom and charge bookkeeping only.")
        edits = list(_edits(row.changes))
        if edits:
            lines.append("Net bond changes: " + "; ".join(edits))
        lines.extend([f"{row.assessment}: {row.assessment_reason}",
                      "Stereochemistry: " + (row.stereo or "No further assignment."),
                      "Product checks: " + row.verification])
        if row.geometry_options:
            lines.append("Unranked geometries: " + ", ".join(row.geometry_options))
        for i, stage in enumerate(row.changes.get("steps", ()), 1):
            lines.append(f"Stage {i}: {stage['template']} → {stage['product']}")
            if stage["product"] not in row.products and row.products in report["displayed_groups"]:
                intermediates.append((stage["product"], f"{label}, stage {i}"))

    lines.extend(["\nMechanism replay: " + report["mechanism_status"], *report["mechanism_notes"]])
    if report["worked_steps"]:
        lines.append("Verified steps check electron flow and balance, not preference. "
                     "Arrow atom 0 corresponds to map :1, atom 1 to :2, and so on.")
        for step in report["worked_steps"]:
            label = f"Path {step.path}, step {step.step}"
            lines.extend([f"{label}: {step.action}", f"{step.before} → {step.after}",
                          f"Mapped start: {step.mapped_before}",
                          f"Mapped end: {step.mapped_after}",
                          f"Arrows ({step.electrons_per_arrow} e⁻ each): {step.arrow_guide}"])
            if report["candidates"].iloc[step.path - 1].products not in report["displayed_groups"]:
                continue
            if step.step == 1:
                intermediates.append((step.before, f"Path {step.path} start"))
            intermediates.append((step.after, label))
    return report, "\n".join(lines), drawings + intermediates
