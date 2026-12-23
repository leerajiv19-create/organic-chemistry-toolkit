"""Check each isolated intermediate by graph edits independent of reaction SMARTS."""

from rdkit import Chem

from ._carbon_substitution import _invert
from ._role_engine import _ESTERS, _KEY, _compile, _handle, _plain


def _set(atom, charge, hs):
    atom.SetFormalCharge(charge)
    atom.SetNumExplicitHs(hs)
    atom.SetNoImplicit(True)


def _edit(mol, stage, op, next_id):
    from ._reaction_audit import _ledger

    role, kind = op["role"], stage["kind"]
    if (stage["template"] != role or stage["medium"] != op["medium"]
            or stage["substrate"] != _plain(mol) or stage["mapped_before"] != Chem.MolToSmiles(mol)):
        return None
    feed = op["feed"]
    if role == "reduce nitrogen" and kind == "azide":
        feed = "[H-].[OH3+]"
    if role == "hydrolyze" and kind in _ESTERS:
        feed = "[OH-]"
    if stage["feed"] != feed:
        return None
    indices = {a.GetAtomMapNum(): a.GetIdx() for a in mol.GetAtoms()}
    if not all(i in indices for i in stage["site"]):
        return None
    site = [indices[i] for i in stage["site"]]
    if _handle(mol) != (kind, tuple(site)):
        return None
    first, second = site[:2]
    if not mol.GetBondBetweenAtoms(first, second):
        return None
    parser = Chem.SmilesParserParams()
    parser.removeHs = False
    donor = Chem.MolFromSmiles(feed, parser)
    n = mol.GetNumAtoms()
    waters = []
    if role.startswith("reduce"):
        graph = Chem.RWMol(mol)
        waters = ["O"] * feed.count("[H-]")
        next_id += donor.GetNumAtoms()
    else:
        for atom in donor.GetAtoms():
            atom.SetAtomMapNum(next_id)
            next_id += 1
        graph = Chem.RWMol(Chem.CombineMols(mol, donor))
    atom = graph.GetAtomWithIdx
    single = Chem.BondType.SINGLE
    if role == "activate alcohol" and kind == "alcohol":
        base, = [a for a in graph.GetAtoms() if a.GetAtomicNum() == 7]
        graph.RemoveBond(n, n+1)
        graph.AddBond(second, n+1, single)
        _set(atom(n), -1, 0)
        _set(atom(second), 0, 0)
        _set(base, 1, 1)
    elif role == "displace" and kind in {"halide", "sulfonate"}:
        graph.RemoveBond(first, second)
        graph.AddBond(first, n, single)
        atom(n).SetFormalCharge(0)
        _set(atom(second), -1, 0)
        _invert(mol, graph, first, second)
    elif (role, kind) in {("reduce aldehyde", "aldehyde"), ("reduce nitrogen", "nitrile")}:
        graph.GetBondBetweenAtoms(first, second).SetBondType(single)
        _set(atom(first), 0, 2)
        _set(atom(second), 0, 1 if kind == "aldehyde" else 2)
    elif role == "reduce nitrogen" and kind == "azide":
        _, _, a, b = site
        graph.RemoveBond(second, a)
        graph.GetBondBetweenAtoms(a, b).SetBondType(Chem.BondType.TRIPLE)
        _set(atom(second), 0, 2)
        for i in (a, b):
            _set(atom(i), 0, 0)
    elif role == "hydrolyze" and kind == "nitrile":
        graph.RemoveBond(first, second)
        _set(atom(second), 0, 3)
        graph.AddBond(first, n, Chem.BondType.DOUBLE)
        graph.AddBond(first, n+1, single)
        _set(atom(n), 0, 0)
        _set(atom(n+1), -1, 0)
    elif role == "hydrolyze" and kind in _ESTERS:
        graph.RemoveBond(second, site[2])
        graph.AddBond(site[2], n, single)
        _set(atom(second), 0, 1)
        _set(atom(n), -1, 0)
    elif role == "protonate" and kind == "carboxylate":
        _set(atom(site[2]), 0, 1)
        _set(atom(n), 0, 2)
    else:
        return None
    Chem.SanitizeMol(graph)
    pieces = list(Chem.GetMolFrags(graph, asMols=True))
    target = next(part for part in pieces if any(a.GetAtomMapNum() == stage["site"][0] for a in part.GetAtoms()))
    pieces.remove(target)
    if (stage["product"] != _plain(target) or stage["mapped_after"] != Chem.MolToSmiles(target)
            or sorted(stage["coproducts"]) != sorted([*waters, *map(_plain, pieces)])
            or _ledger([mol, donor], [target, *pieces, *(Chem.MolFromSmiles(w) for w in waters)])):
        return None
    return target, next_id


def _endpoint(mol, row):
    bad = None, "", "Stage, identity, charge, stereo or fragment discrepancy."
    changes = row.changes
    steps = changes.get("steps", [])
    plan = changes.get("role_plan", [])
    label = changes.get("role_label")
    if (not steps or len(steps) != len(plan) or not isinstance(label, str)
            or plan != [vars(op) for op in _compile(label)]):
        return bad
    current = Chem.Mol(mol)
    for i, atom in enumerate(current.GetAtoms(), 1):
        atom.SetAtomMapNum(i)
    next_id = mol.GetNumAtoms() + 1
    try:
        if (changes["net_inputs"] != ".".join(s["feed"] for s in steps)
                or changes["coproducts"] != tuple(p for s in steps for p in s["coproducts"])
                or row.sites != {1: (0, steps[0]["site"][0] - 1)}):
            return bad
        for stage, op in zip(steps, plan):
            result = _edit(current, stage, op, next_id)
            if not result:
                return bad
            current, next_id = result
    except (KeyError, IndexError, TypeError, ValueError, StopIteration):
        return bad
    if row.products != (_plain(current),):
        return bad
    return Chem.MolFromSmiles(_plain(current)), _KEY, "Independent net edits, persistent heavy atoms and stage balances agree."
