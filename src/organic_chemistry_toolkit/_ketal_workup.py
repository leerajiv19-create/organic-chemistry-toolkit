"""Grignard addition before an acidic quench of uncertain duration."""

from rdkit import Chem
from rdkit.Chem import rdChemReactions

from ._carbon_substitution import _DRY
from ._carbonyl_roles import _clean
from ._exam_workups import _row

_KEY = "RMgX then H3O+ (remote ethylene ketal)"
_NAME = "Grignard addition with conditional ketal hydrolysis"
_KETONE = Chem.MolFromSmarts("[CX4]-[CX3](=O)-[CX4]")
_KETAL = Chem.MolFromSmarts("[CX4;H0]1(-[#6])(-[#6])-[OX2]-[CH2]-[CH2]-[OX2]-1")
_DONOR = Chem.MolFromSmarts("[CH3,CH2,c]-[Mg;D2]-[Cl,Br,I;D1]")
_ADDITION = rdChemReactions.ReactionFromSmarts(
    "[C;H0:1]=[O:2].[#6:3]-[Mg]-[Cl,Br,I]>>[C:1]([OH:2])-[#6:3]")
_HYDROLYSIS = rdChemReactions.ReactionFromSmarts(
    "[C;H0:1]1[O:2][CH2:3][CH2:4][O:5]1.[OH2:6]>>[C:1]=[O:6].[OH:2][CH2:3][CH2:4][OH:5]")


def _register(add, partners):
    add(_KEY, _NAME, "Add to the free ketone before aqueous acid can unmask the second ketone.",
        "One isolated aliphatic ketone and a remote ethylene ketal. Enter methyl, primary alkyl "
        "or aryl RMgX as Partner. Workup extent is unspecified.",
        "CC(=O)CCC1(C)OCCO1", _NAME)
    partners[_KEY] = "CC[Mg]Br"


def _sites(m, partner):
    if (m is None or partner is None or not _clean(m) or not _clean(partner)
            or any(a.GetAtomicNum() not in (6, 8) for a in m.GetAtoms())
            or sum(a.GetAtomicNum() == 8 for a in m.GetAtoms()) != 3
            or sum(b.GetBondType() != Chem.BondType.SINGLE for b in m.GetBonds()) != 1):
        return
    free = m.GetSubstructMatch(_KETONE)
    mask = m.GetSubstructMatch(_KETAL)
    donor = partner.GetSubstructMatch(_DONOR)
    if (not free or not mask or not donor or len(Chem.GetShortestPath(m, free[1], mask[0])) < 4
            or any(a.GetAtomicNum() != 6 and a.GetIdx() not in donor[1:] for a in partner.GetAtoms())
            or any(b.GetBondType() not in (Chem.BondType.SINGLE, Chem.BondType.AROMATIC)
                   for b in partner.GetBonds())):
        return
    atoms = (*free[1:3], mask[0], *mask[3:], *donor)
    return {n: (int(n > 7), i) for n, i in enumerate(atoms, 1)}


def _resolve(m, stages, donors):
    if len(stages) != 2 or stages[1] != ("h3o+",):
        return
    solvents = [s for s in stages[0] if s.replace(" ", "") in _DRY]
    labels = [s for s in stages[0] if s not in solvents]
    if len(labels) != 1 or len(solvents) > 1:
        return
    kind, partner = donors.get(labels[0], (None, None))
    if kind == "Grignard" and _sites(m, Chem.MolFromSmiles(partner)):
        return _KEY, partner, next(iter(solvents), "")


def _ledger(partner, sites, role):
    x = partner.GetAtomWithIdx(sites[10][1]).GetSymbol()
    # Protonation returns water. Hydrolysis consumes one additional water.
    extras = ("O", f"[Mg+][{x}]")
    if role == "hydrolyzed":
        return "[OH3+].O", (*extras, "OCCO")
    return "[OH3+]", extras


def _predict(m, partner, medium, temperature, notes):
    sites = _sites(m, partner)
    if not sites or medium not in _DRY:
        notes.append("Require a free aliphatic ketone, a remote ethylene ketal and compatible "
                     "RMgX in dry ether or THF before aqueous acid.")
        return []
    c, o, k, left, a, b, right, donor, mg, x = (sites[i][1] for i in range(1, 11))
    n = m.GetNumAtoms()
    g = Chem.RWMol(Chem.CombineMols(m, partner))
    g.GetBondBetweenAtoms(c, o).SetBondType(Chem.BondType.SINGLE)
    g.GetAtomWithIdx(o).SetNoImplicit(False)
    g.AddBond(c, n+donor, Chem.BondType.SINGLE)
    for i in sorted((mg, x), reverse=True):
        g.RemoveAtom(n+i)
    Chem.SanitizeMol(g)
    notes.append("Assume dry addition to the free ketone, then H3O+ protonation after RMgX is "
                 "consumed or quenched. Acid concentration and contact time are unspecified; "
                 "neither outcome is ranked. Assume the tertiary alcohol survives without "
                 "dehydration. Net products only; MgX+ is formal and glycol is ancillary.")
    rows = []
    for role in ("retained", "hydrolyzed"):
        if role == "hydrolyzed":
            g.AddBond(k, g.AddAtom(Chem.Atom(8)), Chem.BondType.DOUBLE)
            for i in sorted((left, a, b, right), reverse=True):
                g.RemoveAtom(i)
            Chem.SanitizeMol(g)
            condition = (f"With sufficient acid, water and time, ketal C[{k}] returns to C=O "
                         "and releases ethylene glycol.")
        else:
            condition = f"A brief acidic quench may leave ketal C[{k}] intact."
        inputs, extras = _ledger(partner, sites, role)
        row = _row(Chem.MolToSmiles(g), _NAME, _NAME,
                   f"Partner C[{donor}] adds to ketone C[{c}] before workup. " + condition,
                   "New alcohol configuration unspecified; no face preference.",
                   {"ketal_workup": role, "net_inputs": inputs, "coproducts": extras})
        row["sites"] = sites.copy()
        rows.append(row)
    return rows


def _endpoint(m, partner, row):
    """Check the isolated addition and optional hydrolysis by separate reaction SMARTS."""
    sites = _sites(m, partner)
    role = row.changes.get("ketal_workup")
    if (not sites or row.sites != sites or row.template != _NAME
            or role not in ("retained", "hydrolyzed")
            or (row.changes.get("net_inputs"), row.changes.get("coproducts"))
            != _ledger(partner, sites, role)):
        return None, _NAME, "Inconsistent addition site, ketal workup or inventory."
    (graph,), = _ADDITION.RunReactants((m, partner))
    Chem.SanitizeMol(graph)
    if role == "hydrolyzed":
        graph, glycol = _HYDROLYSIS.RunReactants((graph, Chem.MolFromSmiles("O")))[0]
        Chem.SanitizeMol(graph)
        Chem.SanitizeMol(glycol)
        if Chem.MolToSmiles(glycol) != "OCCO":
            return None, _NAME, "Expected ethylene glycol on hydrolysis."
    return graph, _NAME, f"Checked free ketone addition and {role} ketal endpoint."
