"""Isolated enols and imidic acids equilibrating through a proton shuttle."""

from rdkit import Chem

from ._carbonyl_flow import _Replay
from ._exam_workups import _row

_KEY = "imidic acid tautomerization"
_ENOL = "enol tautomerization"
_ENOL_SITE = Chem.MolFromSmarts("[OH]-[CX3]=[CX3]")
_ENOL_REASON = ("The strong carbonyl bond favors the aldehyde or ketone over this isolated enol. "
                "No conjugation or intramolecular hydrogen bond stabilizes the enol here.")
_SITE = Chem.MolFromSmarts("[OH]-[CX3](=[NX2;H0,H1])-[#6]")
_REASON = ("The amide gains a strong carbonyl bond and resonance stabilization through nitrogen "
           "donation. Favor it over the simple imidic acid under equilibrating conditions.")


def _site(m, key):
    if (len(Chem.GetMolFrags(m)) != 1 or m.GetStereoGroups()
            or any(a.GetFormalCharge() or a.GetIsotope() or a.GetNumRadicalElectrons()
                   or a.GetAtomMapNum() for a in m.GetAtoms())):
        return
    hit = m.GetSubstructMatch(_ENOL_SITE if key == _ENOL else _SITE)
    if hit and key == _ENOL and m.GetAtomWithIdx(hit[1]).IsInRingSize(3):
        return
    if hit and all(a.GetIdx() in hit[:3] or (a.GetAtomicNum() == 6 and
                   a.GetHybridization() == Chem.HybridizationType.SP3) for a in m.GetAtoms()):
        return hit[:3]


def _flow(m, site):
    o, c, n = site
    shuttle = m.GetNumAtoms()
    path = _Replay(Chem.CombineMols(m, Chem.MolFromSmiles("[OH3+]")), [o, shuttle])
    if m.GetAtomWithIdx(n).GetAtomicNum() == 6:
        path.enol_to_carbonyl(o, c, n, shuttle)
        return path
    path.proton("Hydronium protonates imidic nitrogen", shuttle, n)
    h = path.hydrogen(o)
    path.step("Water removes the OH proton; form C=O and return the C=N pair to nitrogen",
              (shuttle, (shuttle, h), .35), ((o, h), (o, c), -.35), ((c, n), n, .35))
    return path


def _predict(m, medium, temperature, notes, key):
    site = _site(m, key)
    if not site or medium or temperature is not None:
        return []
    notes.append("Assume equilibration and neutral isolation. Hydronium illustrates a catalytic "
                 "shuttle, not an uncatalyzed intramolecular H shift or a rate prediction.")
    parts = Chem.MolToSmiles(Chem.RemoveHs(_flow(m, site).state)).split(".")
    parts.remove("[OH3+]")
    product, = parts
    stereo = ("The C=C geometry is lost. No face assigned at a newly protonated center."
              if key == _ENOL else "The C=N geometry is lost. Remote centers retain configuration.")
    row = _row(product, "tautomerization", key, _ENOL_REASON if key == _ENOL else _REASON,
               stereo, dict(net_inputs="[OH3+]", coproducts=("[OH3+]",)))
    row["changes"]["enol_tautomer" if key == _ENOL else "amide_tautomer"] = True
    row["sites"] = {i: (0, atom) for i, atom in enumerate(site, 1)}
    return [row]


def _endpoint(m, row, key):
    invalid = None, "tautomerization", "Incorrect tautomerization site or proton inventory."
    site = _site(m, key)
    if (not site or row.sites != {i: (0, a) for i, a in enumerate(site, 1)}
            or row.template != key or row.changes.get("net_inputs") != "[OH3+]"
            or row.changes.get("coproducts") != ("[OH3+]",)):
        return invalid
    o, c, n = site
    g = Chem.RWMol(m)
    g.GetBondBetweenAtoms(o, c).SetBondType(Chem.BondType.DOUBLE)
    cn = g.GetBondBetweenAtoms(c, n)
    cn.SetBondType(Chem.BondType.SINGLE)
    cn.SetStereo(Chem.BondStereo.STEREONONE)
    for i in (o, n):
        g.GetAtomWithIdx(i).SetNumExplicitHs(0)
        g.GetAtomWithIdx(i).SetNoImplicit(False)
    Chem.SanitizeMol(g)
    Chem.AssignStereochemistry(g, cleanIt=True, force=True)
    return g, "tautomerization", ("Checked C=O, single C–C and the neutral carbonyl."
                                 if key == _ENOL else "Checked C=O, single C–N and the neutral amide.")


def _path(m, row, key):
    target, _, note = _endpoint(m, row, key)
    if target is None or row.products != (Chem.MolToSmiles(target),):
        raise ValueError(note)
    path = _flow(m, _site(m, key))
    if not path.matches(row.products[0], row.changes["coproducts"]):
        raise ValueError("Carbonyl and regenerated hydronium required.")
    return path.steps
