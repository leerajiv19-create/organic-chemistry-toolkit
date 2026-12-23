"""One formal collapse of an explicitly supplied lithium alkoxyaluminate."""

from rdkit import Chem

from ._carbonyl_flow import _Replay
from ._exam_workups import _row

_KEY = "aluminate collapse"
_KIND = "tetrahedral collapse"
_CORE = Chem.MolFromSmarts(
    "[CX4]-[CH;X4;!R](-[O;D2;H0]-[AlH3-;D1])-[$([NH2;D1]),$([O;H0;D2]-[CX4])]"
)


def _register(add):
    add(_KEY + "|tetrahedral aluminate collapse", _KIND,
        "Form C=N or C=O as a C–O bond breaks.",
        "One formal step from an explicit lithium salt, before further reduction or workup.",
        "[Li+].CCCC(N)O[AlH3-]", _KEY)


def _site(m):
    """Return carbon, donating atom, departing oxygen and aluminium."""
    if (len(Chem.GetMolFrags(m)) != 2 or m.GetStereoGroups()
            or any(b.GetBondType() != Chem.BondType.SINGLE for b in m.GetBonds())):
        return None
    hit = m.GetSubstructMatch(_CORE)
    if not hit:
        return None
    _, carbon, oxygen, al, other = hit
    lithium = [a.GetIdx() for a in m.GetAtoms() if a.GetAtomicNum() == 3
               and a.GetFormalCharge() == 1 and not a.GetDegree() and not a.GetTotalNumHs()]
    if len(lithium) != 1:
        return None
    allowed = {oxygen, al, other, lithium[0]}
    if any(a.GetIsotope() or a.GetAtomMapNum() or a.GetNumRadicalElectrons()
           or (a.GetFormalCharge() and a.GetIdx() not in (al, lithium[0]))
           or (a.GetAtomicNum() != 6 and a.GetIdx() not in allowed)
           for a in m.GetAtoms()):
        return None
    if m.GetAtomWithIdx(other).GetAtomicNum() == 7:
        return carbon, other, oxygen, al
    return carbon, oxygen, other, al


def _flow(m, site):
    c, donor, leaving, al = site
    p = _Replay(m, None)
    if m.GetAtomWithIdx(donor).GetAtomicNum() == 7:
        p.step("Nitrogen forms C=N; the C–O pair leaves with the aluminate oxygen",
               (donor, (donor, c), .35), ((c, leaving), leaving, -.35))
    else:
        p.step("Restore C=O and transfer the departing alkoxy group to aluminum",
               ((donor, al), (donor, c), .35), ((c, leaving), (leaving, al), -.35))
    Chem.AssignStereochemistry(p.state, cleanIt=True, force=True)
    return p


def _predict(m, medium, temperature, notes):
    site = _site(m)
    if not site or medium or temperature is not None:
        notes.append("Supply one simple lithium amino or alkoxy aluminate without added conditions.")
        return []
    p = _flow(m, site)
    fragments = Chem.MolToSmiles(p.state).split(".")
    products = tuple(sorted(fragments, key=lambda s: "=" not in s))
    notes.append("Formal ion bookkeeping only: retain Li+. For esters, group alkoxide capture "
                 "by Lewis-acidic aluminum with collapse, without assigning its timing. "
                 "No proton transfer, further hydride delivery, workup or speciation preference inferred.")
    row = _row(products[0], _KIND, _KEY, p.steps[0][0],
               "Both configurations at the collapsing carbon give the same planar center.",
               {"aluminate_event": site})
    row.update(products=products, sites={i: (0, j) for i, j in enumerate(site, 1)})
    return [row]


def _endpoint(m, row):
    """Check the complete salt by direct bond edits independent of arrow replay."""
    invalid = None, "", "Incorrect aluminate site, salt inventory or collapse products."
    site = _site(m)
    if (not site or row.template != _KEY or row.changes != {"aluminate_event": site}
            or row.sites != {i: (0, j) for i, j in enumerate(site, 1)}):
        return invalid
    c, donor, leaving, al = site
    g = Chem.RWMol(m)
    g.RemoveBond(c, leaving)
    g.GetBondBetweenAtoms(c, donor).SetBondType(Chem.BondType.DOUBLE)
    if g.GetAtomWithIdx(donor).GetAtomicNum() == 7:
        g.GetAtomWithIdx(donor).SetFormalCharge(1)
        g.GetAtomWithIdx(leaving).SetFormalCharge(-1)
    else:
        g.RemoveBond(donor, al)
        g.AddBond(leaving, al, Chem.BondType.SINGLE)
    g.GetAtomWithIdx(c).SetChiralTag(Chem.ChiralType.CHI_UNSPECIFIED)
    Chem.SanitizeMol(g)
    Chem.AssignStereochemistry(g, cleanIt=True, force=True)
    if sorted(row.products) != sorted(Chem.MolToSmiles(g).split(".")):
        return invalid
    return g.GetMol(), _KIND, "Checked the collapse and all ionic fragments including Li+."


def _path(m, row):
    target, kind, note = _endpoint(m, row)
    if target is None or row.mechanism != kind:
        raise ValueError(note)
    p = _flow(m, row.changes["aluminate_event"])
    if not p.matches(row.products[0], row.products[1:]):
        raise ValueError("Aluminate collapse replay disagrees with the supplied products.")
    return p.steps
