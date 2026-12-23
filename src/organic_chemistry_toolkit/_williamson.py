"""Ordered deprotonation and substitution, retaining both carbon skeletons."""

from rdkit import Chem

from ._carbonyl_flow import _Replay
from ._exam_workups import _row

_KEY = "NaH then alkyl halide"
_NAME = "Williamson ether synthesis"


def _sites(m, partner):
    if any(len(Chem.GetMolFrags(g)) != 1 or any(
            a.GetFormalCharge() or a.GetNumRadicalElectrons() or a.GetAtomMapNum()
            for a in g.GetAtoms()) for g in (m, partner)):
        return None
    oxygen = m.GetSubstructMatch(Chem.MolFromSmarts("[OH]-[CX4,c]"))
    halide = partner.GetSubstructMatch(Chem.MolFromSmarts("[CH3,CH2][Br,I]"))
    if (not oxygen or not halide
            or any(a.GetAtomicNum() != 6 and a.GetIdx() != oxygen[0] for a in m.GetAtoms())
            or any(a.GetAtomicNum() != 6 and a.GetIdx() != halide[1] for a in partner.GetAtoms())
            or any(b.GetBondType() != Chem.BondType.SINGLE for b in partner.GetBonds())
            or partner.HasSubstructMatch(Chem.MolFromSmarts("[Br,I]CC([#6])([#6])[#6]"))
            or m.HasSubstructMatch(Chem.MolFromSmarts("[CH]#C"))
            or any(a.GetIsotope() for a in partner.GetAtoms() if a.GetAtomicNum() != 6)):
        return None
    return oxygen[0], *halide


def _flow(m, partner, sites):
    o, c, x = sites
    offset = m.GetNumAtoms()
    graph = Chem.RWMol(Chem.CombineMols(m, partner))
    graph.AddAtom(Chem.MolFromSmiles("[Na+]").GetAtomWithIdx(0))
    hydride = Chem.Atom(1)
    hydride.SetFormalCharge(-1)
    hydride.SetNoImplicit(True)
    base = graph.AddAtom(hydride)
    Chem.SanitizeMol(graph)
    path = _Replay(graph, [o])
    path.proton("Hydride removes the O–H proton and releases hydrogen gas", o, base)
    path.step("After deprotonation, oxygen attacks the alkyl carbon as halide leaves",
              (o, (o, offset+c), .35), ((offset+c, offset+x), offset+x, -.35))
    return path


def _predict(m, partner, medium, notes):
    sites = _sites(m, partner)
    if not sites or medium not in {"", "ether", "thf", "dryether", "drythf"}:
        notes.append("Require dry ether or THF, one alcohol or phenol, then a methyl or accessible "
                     "primary bromide or iodide. Protic solvents consume hydride.")
        return []
    o, c, x = sites
    path = _flow(m, partner, sites)
    ether, = [g for g in Chem.GetMolFrags(Chem.RemoveHs(path.state), asMols=True)
              if any(a.GetAtomicNum() == 8 for a in g.GetAtoms())]
    extras = ("[Na+]", "[H][H]", f"[{partner.GetAtomWithIdx(x).GetSymbol()}-]")
    row = _row(Chem.MolToSmiles(ether), "SN2", _NAME,
               "The alkyl halide is added after alkoxide formation. Elimination can compete "
               "on a primary halide with beta hydrogen.", "No change at the original C–O center.",
               {"williamson": sites, "net_inputs": "[NaH]", "coproducts": extras})
    row["sites"] = {1: (0, o), 2: (1, c), 3: (1, x)}
    return [row]


def _endpoint(m, partner, row):
    sites = _sites(m, partner)
    invalid = None, "SN2", "Incorrect Williamson sites or inventory."
    if not sites or row.changes.get("williamson") != sites:
        return invalid
    o, c, x = sites
    if (row.sites != {1: (0, o), 2: (1, c), 3: (1, x)} or row.template != _NAME
            or row.changes.get("net_inputs") != "[NaH]"
            or row.changes.get("coproducts") != ("[Na+]", "[H][H]", f"[{partner.GetAtomWithIdx(x).GetSymbol()}-]")):
        return invalid
    graph = Chem.RWMol(Chem.CombineMols(m, partner))
    graph.GetAtomWithIdx(o).SetNumExplicitHs(0)
    graph.AddBond(o, m.GetNumAtoms()+c, Chem.BondType.SINGLE)
    graph.RemoveAtom(m.GetNumAtoms()+x)
    Chem.SanitizeMol(graph)
    return graph, "SN2", "Checked both carbon skeletons and the new ether bond."


def _path(m, partner, row):
    target, kind, note = _endpoint(m, partner, row)
    if target is None or row.mechanism != kind or row.products != (Chem.MolToSmiles(target),):
        raise ValueError(note)
    path = _flow(m, partner, row.changes["williamson"])
    if not path.matches(row.products[0], row.changes["coproducts"]):
        raise ValueError("Incomplete Williamson product inventory.")
    return path.steps
