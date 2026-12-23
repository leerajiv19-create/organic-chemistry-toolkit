"""Compose isolated ketal, organomagnesium and oxidation operations."""

import re

from rdkit import Chem

from ._condition_stages import _ordered, _stages
from ._carbonyl_names import _aldehyde
from ._exam_workups import _row
from ._carbon_substitution import _DRY
from ._reagent_interpreter import _text

_KEY = "ordered magnesium transfer"
_MASK = "cyclic ketal protection"
_INSERT = "Grignard formation"
_ADD = "Grignard addition"
_UNMASK = "cyclic ketal deprotection"
_ACETAL_LOSS = "cyclic acetal deprotection"
_ACETAL = Chem.MolFromSmarts("[CH]1[O][CH2][CH2][O]1")
_PREPARED = Chem.MolFromSmarts("[CH2;!R]-[Mg;D2]-[Br;D1]")
_OX = "secondary alcohol oxidation"
_HALIDE = Chem.MolFromSmarts("[CH2;!R]([Br])-[CX4;!D4]")
_KETONE = Chem.MolFromSmarts("[CX4][CX3](=O)[CX4]")
_KETAL = Chem.MolFromSmarts("[C;H0]1[O][CH2][CH2][O]1")


def _compile(label):
    if not isinstance(label, str):
        return
    text = _ordered(_text(label))
    complete = re.search(r"\s*\((?:assume (?:all )?(?:possible )?reactions? (?:go|goes) to completion|"
                         r"complete (?:acetal )?hydrolysis|strong acid with (?:some )?heat)\)$", text)
    stages = _stages(text[:complete.start()] if complete else text)
    if len(stages) == 2 and len(stages[0]) == 1:
        workup = stages[1]
        if "heat" in workup:
            workup = list(workup)
            workup.remove("heat")
            workup = tuple(workup)
        if ((complete or workup != stages[1]) and workup in {
                ("h2o", "hcl"), ("h3o+",), ("h+", "h2o"), ("h2o", "h2so4"), ("aqueous hcl",)}
                and (aldehyde := _aldehyde(stages[0][0]))):
            return [(_ADD, aldehyde), (_ACETAL_LOSS, "O")]
    if complete:
        return
    if not 3 <= len(stages) <= 6:
        return
    plan = []
    pending = None
    for tokens in stages:
        if not all(tokens):
            return
        text = " ".join(tokens)
        if pending:
            if tokens not in {("h2o", "hcl"), ("h3o+",), ("aqueous workup",), ("h2o",)}:
                return
            plan.append((_ADD, pending))
            pending = None
        elif tokens in {("ethylene glycol", "h+"), ("catalytic acid", "ethylene glycol")} or re.fullmatch(
                r"ethylene glycol (?:h2so4 \(catalytic\)|catalytic acid)", text):
            plan.append((_MASK, "OCCO"))
        elif len(tokens) == 2 and set(tokens) & {"mg", "mg°", "mg⁰", "magnesium"} and set(tokens) & {
                "ether", "dry ether", "thf", "dry thf"}:
            plan.append((_INSERT, "[Mg]"))
        elif len(tokens) == 1 and (aldehyde := _aldehyde(text)):
            pending = aldehyde
        elif re.fullmatch(r"excess (?:h2o|water) (?:h2so4 \(catalytic\)|catalytic acid)", text) or (
                tokens in {("catalytic acid", "excess water"), ("catalytic acid", "excess h2o")}):
            plan.append((_UNMASK, "O"))
        elif tokens in {("h2cro4",), ("chromic acid",), ("pcc",), ("dmp",)}:
            plan.append((_OX, "[O]"))
        else:
            return
    kinds = [kind for kind, _ in plan]
    if (not pending and kinds.count(_INSERT) == kinds.count(_ADD) == 1
            and kinds.index(_ADD) == kinds.index(_INSERT)+1 and len(set(kinds)) == len(kinds)):
        return plan


def _start(m, prepared=False):
    if prepared:
        donors = m.GetSubstructMatches(_PREPARED)
        masks = m.GetSubstructMatches(_ACETAL)
        if (len(donors) != 1 or len(masks) != 1 or len(Chem.GetMolFrags(m)) != 1 or m.GetStereoGroups()
                or sorted(a.GetAtomicNum() for a in m.GetAtoms() if a.GetAtomicNum() != 6) != [8, 8, 12, 35]
                or any(a.GetFormalCharge() or a.GetIsotope() or a.GetAtomMapNum() or a.GetNumRadicalElectrons()
                       for a in m.GetAtoms())
                or any(b.GetBondType() not in (Chem.BondType.SINGLE, Chem.BondType.AROMATIC) for b in m.GetBonds())
                or len(Chem.GetShortestPath(m, donors[0][0], masks[0][0])) < 4):
            return
        return donors[0], False
    if (len(Chem.GetMolFrags(m)) != 1 or m.GetStereoGroups() or any(
            a.GetFormalCharge() or a.GetAtomMapNum() or a.GetIsotope() or a.GetNumRadicalElectrons()
            or a.GetAtomicNum() not in (6, 8, 35) for a in m.GetAtoms())):
        return
    halides = m.GetSubstructMatches(_HALIDE)
    if len(halides) != 1 or sum(a.GetAtomicNum() == 35 for a in m.GetAtoms()) != 1:
        return
    ketones = m.GetSubstructMatches(_KETONE)
    if (len(ketones) > 1 or sum(a.GetAtomicNum() == 8 for a in m.GetAtoms()) != len(ketones)
            or sum(b.GetBondType() != Chem.BondType.SINGLE for b in m.GetBonds()) != len(ketones)):
        return
    return halides[0][:2], bool(ketones)


def _predict(m, label, medium, temperature, notes, enumerate_faces=False):
    from .planning import reaction_outcomes

    plan = _compile(label)
    prepared = bool(plan and plan[0][0] == _ADD)
    start = _start(m, prepared)
    if not plan or not start or medium not in (_DRY if prepared else {""}) or temperature is not None:
        return []
    (carbon, *_), carbonyl = start
    current = Chem.MolToSmiles(m)
    masked, alcohol = prepared, False
    steps = []
    for kind, feed in plan:
        if kind == _MASK and carbonyl and not alcohol:
            masked, carbonyl = True, False
            extras = ("O",)
        elif kind == _INSERT and not carbonyl:
            extras = ()
        elif kind == _ADD:
            alcohol = True
            extras = ("O[Mg]Br",)
        elif kind in {_UNMASK, _ACETAL_LOSS} and masked and alcohol:
            masked, carbonyl = False, True
            extras = ("OCCO",)
        elif kind == _OX and alcohol and not masked:
            alcohol = False
            extras = ("O",)
        else:
            notes.append(f"Incompatible intermediate before {kind}. Check protection and stage order.")
            return []
        first, second = (feed, current) if kind == _ADD else (current, None)
        groups = reaction_outcomes(first, kind, second=second)["outcomes"]
        if len(groups) != 1 or len(groups[0]) != 1:
            return []
        current, = groups[0]
        steps.append(dict(template=kind, product=current, coproducts=extras,
                          feed=feed + ".O" if kind == _ADD else feed))
    changes = dict(metal_sequence=label, steps=steps, net_inputs=".".join(s["feed"] for s in steps),
                   coproducts=tuple(x for s in steps for x in s["coproducts"]))
    if prepared:
        notes.append("Start from the drawn RMgBr. Assume complete acetal hydrolysis after addition and "
                     "quench under the stated completion or heated acid conditions. MgBrOH is formal. "
                     "Alcohol dehydration and cyclic hemiacetal formation can compete and are not modeled.")
    else:
        notes.append("Assume isolation and drying before Mg insertion. The aldehyde and aqueous quench "
                     "are one net operation; [O] and MgBrOH are bookkeeping equivalents. No insertion arrows.")
    if start[1]:
        notes.append("Assume no epimerization next to the ketone during acid exposure. Enolization can alter that center.")
    if masked:
        notes.append("Ketal retention assumes a brief quench. Prolonged aqueous acid may remove it.")
    products = (current,)
    if prepared:
        products += ("OCCO",)
        changes["coproducts"] = ("O[Mg]Br",)
    row = _row(current, _KEY, _KEY, "The carbon bonded to Mg attacks the aldehyde before quenching.",
               "Either addition face is possible. Oxidizing a secondary alcohol erases that new center.", changes)
    row["products"] = products
    row["sites"] = {1: (0, carbon)}
    from types import SimpleNamespace
    target, _, reason = _endpoint(m, SimpleNamespace(**row))
    if target is None or Chem.MolToSmiles(target) != Chem.CanonSmiles(".".join(products)):
        notes.append("Independent intermediate check withheld this sequence. " + reason)
        return []
    if not enumerate_faces or not alcohol:
        return [row]
    # The registry verified the unassigned structures. Follow the same local
    # arrangement through deprotection, even when canonical atom order changes.
    faces = {}
    for face in ("CW", "CCW"):
        branch = dict(row, changes=dict(changes, addition_face=face, steps=[dict(s) for s in steps]))
        product, _, reason = _endpoint(m, SimpleNamespace(**branch), assign=True)
        if product is None:
            notes.append(reason)
            return []
        smiles = branch["changes"]["steps"][-1]["product"]
        branch["products"] = (smiles, *products[1:])
        faces[smiles] = branch
    return list(faces.values()) if len(faces) > 1 else [row]


def _endpoint(m, row, *, assign=False):
    """Rebuild each intermediate by graph edits without the reaction registry."""
    invalid = None, _KEY, "Inconsistent protection, transfer, workup or intermediate."
    plan = _compile(row.changes.get("metal_sequence", ""))
    prepared = bool(plan and plan[0][0] == _ADD)
    start = _start(m, prepared)
    steps = row.changes.get("steps", [])
    face = row.changes.get("addition_face")
    if face is not None and (face not in ("CW", "CCW") or not plan or plan[-1][0] == _OX):
        return invalid
    if not start or not plan or len(plan) != len(steps) or row.template != _KEY:
        return invalid
    if prepared:
        (carbon, mg, br), _ = start
    else:
        (carbon, br), _ = start
    if row.sites != {1: (0, carbon)}:
        return invalid
    g = Chem.RWMol(m)
    alcohol = None
    for (kind, feed), step in zip(plan, steps):
        extras = ()
        if kind == _MASK:
            hit = g.GetSubstructMatch(_KETONE)
            if not hit or alcohol:
                return invalid
            _, c, o, _ = hit
            g.GetBondBetweenAtoms(c, o).SetBondType(Chem.BondType.SINGLE)
            n = g.GetNumAtoms()
            g.InsertMol(Chem.MolFromSmiles("CCO"))
            g.AddBond(o, n, Chem.BondType.SINGLE)
            g.AddBond(n+2, c, Chem.BondType.SINGLE)
            extras = ("O",)
        elif kind == _INSERT:
            if g.HasSubstructMatch(_KETONE):
                return invalid
            mg = g.AddAtom(Chem.Atom(12))
            g.RemoveBond(carbon, br)
            g.AddBond(carbon, mg, Chem.BondType.SINGLE)
            g.AddBond(mg, br, Chem.BondType.SINGLE)
        elif kind == _ADD:
            for idx in sorted((mg, br), reverse=True):
                g.RemoveAtom(idx)
                carbon -= int(idx < carbon)
            n = g.GetNumAtoms()
            g.InsertMol(Chem.MolFromSmiles(feed))
            g.GetBondBetweenAtoms(n, n+1).SetBondType(Chem.BondType.SINGLE)
            g.AddBond(carbon, n+1, Chem.BondType.SINGLE)
            if face:
                # Neighbors: oxygen, aldehyde substituent, incoming carbon, H.
                tag = (Chem.ChiralType.CHI_TETRAHEDRAL_CW if face == "CW"
                       else Chem.ChiralType.CHI_TETRAHEDRAL_CCW)
                g.GetAtomWithIdx(n+1).SetChiralTag(tag)
            alcohol = True
            feed += ".O"
            extras = ("O[Mg]Br",)
        elif kind in {_UNMASK, _ACETAL_LOSS}:
            hit = g.GetSubstructMatch(_ACETAL if prepared else _KETAL)
            if not hit or not alcohol:
                return invalid
            c, o, a, b, other = hit
            g.GetBondBetweenAtoms(c, o).SetBondType(Chem.BondType.DOUBLE)
            for idx in sorted((a, b, other), reverse=True):
                g.RemoveAtom(idx)
            extras = ("OCCO",)
        elif kind == _OX:
            hit = g.GetSubstructMatch(Chem.MolFromSmarts("[CH][OH]"))
            if not hit or g.HasSubstructMatch(_KETAL):
                return invalid
            g.GetBondBetweenAtoms(*hit).SetBondType(Chem.BondType.DOUBLE)
            extras = ("O",)
        Chem.SanitizeMol(g)
        if face and alcohol:
            Chem.AssignStereochemistry(g, cleanIt=True, force=True)
            if assign:
                step["product"] = Chem.MolToSmiles(g)
        if step != dict(template=kind, feed=feed, product=Chem.MolToSmiles(g), coproducts=extras):
            return invalid
    extras = tuple(x for s in steps for x in s["coproducts"])
    if prepared:
        g = Chem.CombineMols(g, Chem.MolFromSmiles(extras[-1]))
        extras = extras[:-1]
    if (row.changes.get("net_inputs") != ".".join(s["feed"] for s in steps)
            or row.changes.get("coproducts") != extras):
        return invalid
    return g, _KEY, "Checked each isolated structure and the new carbon bond; no elementary timing inferred."
