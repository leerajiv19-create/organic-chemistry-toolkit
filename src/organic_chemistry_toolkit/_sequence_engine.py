"""Bounded offline replay of isolated product groups and explicit alkoxide states."""

from math import isfinite

from rdkit import Chem
from rdkit.Chem.rdMolDescriptors import CalcMolFormula

from ._reaction_audit import _ledger
from ._reagent_interpreter import _interpret, _ordered, _text
from .prediction import predict_reaction

_ISOLATE = "Isolate and dry"
_EXAMPLES = {
    "Ethanol → secondary alcohol": ("CCO", [
        {"reagent": "PCC", "solvent": "CH2Cl2"},
        {"reagent": "CH3MgBr", "solvent": "dry THF", "equivalents": 1},
        {"reagent": "H3O+", "solvent": "water", "equivalents": 1},
    ]),
    "Compare both carbonyl faces": ("CCC=O", [
        {"reagent": "Grignard", "partner": "C[Mg]Br", "solvent": "ether"},
        {"reagent": "H3O+"},
    ]),
    "Net reduction and oxidation": ("CCC(C)=O", [
        {"reagent": "NaBH4"}, {"reagent": "PCC"},
    ]),
    "Protect OH and extend an alkene": ("C[C@H](O)CCC=C", [
        {"reagent": "TBSCl/imidazole"},
        {"reagent": "mCPBA"},
        {"reagent": "RMgX then aqueous workup (epoxide)", "partner": "C[Mg]Br", "solvent": "THF"},
        {"reagent": "TBAF", "solvent": "THF"},
    ]),
    "Invert an alcohol via acetate": ("C[C@H](O)CCC", [
        {"reagent": "MsCl, Et3N then NaOAc in DMF then NaOH, water, heat"},
    ]),
    "Ester → isolated acid → amide": ("CCOC(=O)CCC", [
        {"reagent": "NaOH then HCl", "solvent": "water"},
        {"reagent": _ISOLATE, "partner": "CCCC(=O)O"},
        {"reagent": "SOCl2/acid", "solvent": "DCM"},
        {"reagent": "acyl chloride + nucleophile", "partner": "CN"},
    ]),
}
_EXPLICIT = ("CH3MgBr", "Grignard", "H3O+")
_NET_GRIGNARD = "Grignard (net, including workup)"


def _mol(text):
    params = Chem.SmilesParserParams()
    params.parseName = params.allowCXSMILES = False
    with Chem.rdBase.BlockLogs():
        mol = Chem.MolFromSmiles(text, params) if 0 < len(text) <= 512 else None
    if (not mol or not 1 <= mol.GetNumAtoms() <= 80 or len(Chem.GetMolFrags(mol)) != 1
            or any(not a.GetAtomicNum() or a.GetNumRadicalElectrons() for a in mol.GetAtoms())):
        raise ValueError("Use one valid, closed-shell SMILES (1–80 atoms, up to 512 characters).")
    return mol


def _number(value, name):
    if value is None or value == "":
        return None
    if isinstance(value, bool):
        raise TypeError(f"Enter a number for {name}.")
    result = float(value)
    if not isfinite(result) or result <= (-273.15 if name == "temperature" else 0):
        raise ValueError(f"Invalid {name}: use positive equivalents and °C above absolute zero.")
    return result


def _step(raw):
    if isinstance(raw, str):
        raw = {"reagent": raw}
    if not isinstance(raw, dict) or set(raw) - {
            "reagent", "partner", "temperature", "solvent", "equivalents"}:
        raise ValueError("Use reagent, partner, temperature, solvent and equivalents only.")
    step = {k: (raw.get(k) or "").strip() for k in ("reagent", "partner", "solvent")}
    if not step["reagent"]:
        raise ValueError("Choose a reagent for each step.")
    for key in ("temperature", "equivalents"):
        step[key] = _number(raw.get(key), key)
    return step


def _addition(mol, partner):
    """Edit only the carbonyl π bond and C–Mg bond; retain remote stereo."""
    carbonyl = mol.GetSubstructMatches(Chem.MolFromSmarts("[CX3;H2,H1,H0]=[O;D1]"))
    from ._site_reasoning import _GRIGNARD
    metal = partner.GetSubstructMatches(_GRIGNARD)
    if (len(carbonyl) != 1 or len(metal) != 1
            or sum(a.GetAtomicNum() == 8 for a in mol.GetAtoms()) != 1
            or any(a.GetAtomicNum() not in (6, 8) for a in mol.GetAtoms())
            or any(a.GetAtomicNum() != 6 and a.GetIdx() not in metal[0][1:] for a in partner.GetAtoms())
            or any(a.GetFormalCharge() or a.GetIsotope() for m in (mol, partner) for a in m.GetAtoms())
            or any(b.GetBondType() not in (Chem.BondType.SINGLE, Chem.BondType.AROMATIC)
                   and 8 not in (b.GetBeginAtom().GetAtomicNum(), b.GetEndAtom().GetAtomicNum())
                   for m in (mol, partner) for b in m.GetBonds())):
        raise ValueError("Explicit addition needs one simple aldehyde or ketone and R[Mg]X "
                         "with hydrocarbon groups only (no acidic OH or other competing functions).")
    c, o = carbonyl[0]
    donor, mg, halogen = metal[0]
    if partner.GetAtomWithIdx(donor).GetChiralTag() != Chem.ChiralType.CHI_UNSPECIFIED:
        raise ValueError("Stereochemical transfer from the organomagnesium carbon is unresolved.")
    # Append the organic group so the carbonyl carbon keeps its original index.
    offset = mol.GetNumAtoms()
    edit = Chem.RWMol(Chem.CombineMols(mol, partner))
    edit.GetBondBetweenAtoms(c, o).SetBondType(Chem.BondType.SINGLE)
    edit.GetAtomWithIdx(o).SetFormalCharge(-1)
    edit.AddBond(c, offset + donor, Chem.BondType.SINGLE)
    for idx in sorted((mg, halogen), reverse=True):
        edit.RemoveAtom(offset + idx)
    Chem.SanitizeMol(edit)
    variants = set()
    for tag in (Chem.ChiralType.CHI_TETRAHEDRAL_CW, Chem.ChiralType.CHI_TETRAHEDRAL_CCW):
        edit.GetAtomWithIdx(c).SetChiralTag(tag)
        Chem.AssignStereochemistry(edit, cleanIt=True, force=True)
        variants.add(Chem.MolToSmiles(edit))
    return sorted(variants)


def _explicit(mol, step, pending, excess):
    key = step["reagent"]
    workup = key == "H3O+"
    medium = step["solvent"].lower().replace(" ", "")
    if step["partner"] and key != "Grignard":
        raise ValueError("Only generic Grignard requires a partner in these explicit steps.")
    eq = step["equivalents"]
    required = 1 + excess if workup else 1
    if eq is not None and eq < required:
        raise ValueError(f"Need {required:g} equivalents for full conversion; mixtures are not modeled.")
    notes = ["Equivalents per reacting molecule; no yield or temperature dependence modeled."]
    if eq is None:
        notes.append("Amount unspecified; assuming sufficient reagent for this event.")
    if workup:
        if not pending or medium not in ("", "water", "aqueous", "h2o"):
            raise ValueError("H3O+ here requires a tracked alkoxide and aqueous workup.")
        edit = Chem.RWMol(mol)
        oxygen, = edit.GetSubstructMatch(Chem.MolFromSmarts("[O-;D1]"))
        atom = edit.GetAtomWithIdx(oxygen)
        atom.SetFormalCharge(0)
        atom.SetNumExplicitHs(1)
        Chem.SanitizeMol(edit)
        products = [Chem.MolToSmiles(edit)]
        incoming, outgoing = "[OH3+]", "O"
        reason = "O− accepts a proton from hydronium to form O–H. Water and salts are omitted."
        if excess:
            notes.append(f"Allow {excess:g} extra proton equivalents to quench excess RMgX; "
                         "quench products are not tracked.")
    else:
        if medium not in ("", "ether", "diethylether", "thf", "dryether", "drythf", "drydiethylether"):
            raise ValueError("Use dry ether or THF; protic media quench the Grignard reagent.")
        if key == "Grignard" and not step["partner"]:
            raise ValueError("Enter the Grignard partner as SMILES, e.g. C[Mg]Br.")
        incoming = step["partner"] or "C[Mg]Br"
        partner = _mol(incoming)
        products = _addition(mol, partner)
        halogen = next(a.GetSymbol() for a in partner.GetAtoms() if a.GetAtomicNum() in (17, 35, 53))
        outgoing = "[Mg+]" + halogen
        reason = ("The C–Mg carbon bonds to carbonyl carbon; the C=O π electrons move to oxygen. "
                  "Only the organic alkoxide is drawn. MgX countercharge and coordination are omitted.")
        notes.append("Dry ether conditions assumed. Face alternatives are unranked.")
        if eq is not None and eq > 1:
            notes.append(f"Carry {eq - 1:g} excess equivalents into workup.")
    for p in products:
        if _ledger([mol, _mol(incoming)], [_mol(p), _mol(outgoing)]):
            raise ValueError("The explicit step failed atom, isotope or charge balance.")
    notes.append(f"Checked reacting unit: {incoming} enters; {outgoing} balances the drawn product. "
                 "This is formal bookkeeping, not a solution speciation model.")
    return [{"products": [p], "kind": "workup" if workup else "alkoxide", "reasoning": reason,
                  "balance": {"incoming": incoming, "omitted": outgoing, "verified": True},
                 "notes": notes, "required_equivalents": required, "favored": False,
                 "excess_equivalents": 0 if workup else (eq or 1) - 1} for p in products]


def _advance(mol, step, pending, excess):
    key = step["reagent"]
    if pending and key != "H3O+":
        raise ValueError("The alkoxide still needs H3O+ workup before another profile.")
    if key in _EXPLICIT:
        return _explicit(mol, step, pending, excess)
    resolved, partner, medium, _ = _interpret(key, step["partner"] or None, step["solvent"])
    # Resolve stage delimiters exactly as Predict does. A solvent slash alone
    # is not a workup, and Roman-numeral stages need no literal "then".
    label = _ordered(_text(key))
    embedded_workup = resolved == "Grignard" and partner is not None and (
        " then " in label or label.endswith(("/h3o+", "/h2o", "/aqueous workup")))
    if resolved == "Grignard" and partner and not embedded_workup:
        return _explicit(mol, dict(step, reagent=resolved, partner=partner, solvent=medium), pending, excess)
    if step["equivalents"] is not None:
        raise ValueError("Numeric equivalents are unsupported for net profiles. Use a named excess "
                         "profile where available or leave the amount blank.")
    partner = _mol(step["partner"]) if step["partner"] else None
    report = predict_reaction(mol, "Grignard" if key == _NET_GRIGNARD else key,
                              solvent=step["solvent"], temperature=step["temperature"],
                              second=partner, enumerate_faces=not embedded_workup and key != _NET_GRIGNARD)
    if report["reagent"] == "Grignard" and key != _NET_GRIGNARD and not embedded_workup:
        raise ValueError("Choose the explicit or net Grignard profile.")
    if report["candidates"].empty:
        raise ValueError("No supported candidate. " + " ".join(report["notes"]))
    return [{"products": list(row.products), "kind": "net", "template": row.template,
             "mechanism": row.mechanism, "stereo": row.stereo, "reasoning": report["reasoning"],
             "changes": row.changes, "assessment": row.assessment, "assessment_reason": row.assessment_reason,
             "notes": [*report["notes"], row.verification], "prediction_status": report["status"],
             "favored": row.products in report["favored_groups"]}
            for row in report["candidates"].itertuples()]


def _isolate(last, step):
    """Select an existing neutral product without changing its molecular graph."""
    if last["kind"] not in {"workup", "net"}:
        raise ValueError("Isolation requires a previous reaction product. Complete any pending workup first.")
    if step["solvent"] or step["temperature"] is not None or step["equivalents"] is not None:
        raise ValueError("For isolation, supply only the product SMILES.")
    if not step["partner"]:
        raise ValueError("Enter the exact SMILES of the product to isolate.")
    mol = _mol(step["partner"])
    selected = Chem.MolToSmiles(mol)
    if Chem.GetFormalCharge(mol) or not any(a.GetAtomicNum() == 6 for a in mol.GetAtoms()):
        raise ValueError("Choose a neutral organic product. Isolation cannot neutralize an ion.")
    products = last["products"]
    if selected not in {Chem.CanonSmiles(p) for p in products}:
        raise ValueError("The selected structure is absent from this branch. Check workup, isotopes and stereochemistry.")
    return dict(kind="isolation", products=[selected], favored=False,
                reasoning="Assume separation and drying of the selected product. No bonds or charges change.",
                notes=["The full product group remains in the preceding step. Recovery and purity are not predicted."],
                source_products=list(products))


def _simulate_sequence(start, steps, *, max_branches=12):
    """Return JSON-ready path histories, including stopped and unfinished branches."""
    if type(max_branches) is not int or not 1 <= max_branches <= 32 or not 1 <= len(steps) <= 12:
        raise ValueError("Use 1–12 steps and a branch limit of 1–32.")
    start = Chem.MolToSmiles(_mol(start.strip()))
    steps = [_step(s) for s in steps]
    paths = [{"history": [], "status": "active"}]
    omitted = 0
    for index, step in enumerate(steps, 1):
        following = []
        for pos, path in enumerate(paths):
            if path["status"] != "active":
                following.append(path)
                continue
            history = path["history"]
            last = history[-1] if history else {"products": [start], "kind": "start"}
            try:
                if step["reagent"] == _ISOLATE:
                    isolated = _isolate(last, step)
                    substrate = isolated["products"][0]
                    outcomes = [isolated]
                else:
                    if len(last["products"]) != 1:
                        raise ValueError("Multiple coproducts: insert Isolate and dry to select one neutral product.")
                    substrate = last["products"][0]
                    outcomes = _advance(_mol(substrate), step, last["kind"] == "alkoxide",
                                        last.get("excess_equivalents", 0))
            except ValueError as exc:
                following.append({"history": history, "status": "stopped", "failed_step": index, "reason": str(exc)})
                continue
            # Reserve at least one slot for each existing path, including stopped branches.
            room = max_branches - len(following) - (len(paths) - pos - 1)
            omitted += max(0, len(outcomes) - room)
            for outcome in outcomes[:room]:
                structures = [Chem.MolFromSmiles(p) for p in outcome["products"]]
                event = dict(index=index, substrate=substrate, conditions=step,
                             formulas=[CalcMolFormula(m) for m in structures],
                             charges=[Chem.GetFormalCharge(m) for m in structures], **outcome)
                following.append({"history": history + [event], "status": "active"})
        paths = following
    for path in paths:
        if path["status"] == "active":
            last = path["history"][-1]
            path["status"] = "needs workup" if last["kind"] == "alkoxide" else "complete"
            path["products"] = last["products"]
    return {"start": start, "steps": steps, "branches": paths, "max_branches": max_branches,
            "truncated": bool(omitted), "omitted_candidates": omitted}
