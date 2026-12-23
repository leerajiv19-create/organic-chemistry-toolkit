"""Initial acid-catalyzed hydrolysis of one ethylene ketal in excess water."""

from rdkit import Chem

from ._acyl_exchange import _fragments
from ._carbonyl_flow import _acetal_cleavage
from ._exam_workups import _row

_KEY = "Excess H2O, catalytic H+"
_KIND = "acid-catalyzed ketal hydrolysis"
_NAME = "ethylene ketal deprotection"
_MASK = Chem.MolFromSmarts("[CX4;H0]1(-[#6])(-[#6])-[OX2]-[CH2]-[CH2]-[OX2]-1")
_INPUTS = "O.[OH3+]"


def _register(add):
    add(_KEY + "|H2O (excess), H+ (cat.)|ethylene ketal hydrolysis", _KIND,
        "Excess water shifts the equilibrium toward ketone and ethylene glycol together.",
        "One ethylene ketal on a hydrocarbon skeleton. Assume brief, mild aqueous acid "
        "and prompt neutralization after cleavage.",
        "C12(OCCO1)CC=CCC2", _NAME)


def _site(m):
    if (m is None or len(Chem.GetMolFrags(m)) != 1 or m.GetStereoGroups()
            or any(a.GetAtomMapNum() or a.GetFormalCharge() or a.GetNumRadicalElectrons()
                   or a.GetAtomicNum() not in (6, 8) for a in m.GetAtoms())
            or sum(a.GetAtomicNum() == 8 for a in m.GetAtoms()) != 2
            or any(a.GetHybridization() == Chem.HybridizationType.SP for a in m.GetAtoms())):
        return
    match = m.GetSubstructMatch(_MASK)
    if match:
        return match[0], *match[3:]


def _flow(m, site):
    c, left, _, _, right = site
    return _acetal_cleavage(m, c, right, left)


def _predict(m, medium, temperature, notes):
    site = _site(m)
    if not site or medium not in {"", "water", "h2o", "aqueous", "aq"}:
        notes.append("Require one ethylene ketal on a hydrocarbon skeleton in excess water with catalytic acid.")
        return []
    notes.append("Assume brief, mild acid catalysis in excess water, then prompt neutralization. "
                 "Only initial cleavage is modeled; no rate or extent is inferred.")
    if any(b.GetBondType() == Chem.BondType.DOUBLE for b in m.GetBonds()):
        notes.append("Initial cleavage retains the alkene. Prolonged acid exposure or heating "
                     "may allow alkene migration, especially toward conjugation with C=O; "
                     "the final alkene position is not ranked.")
    c, left, _, _, right = site
    ketone, extras = _fragments(_flow(m, site), c)
    glycol, acid = extras
    if acid != "[OH3+]":
        raise ValueError("Expected hydronium regeneration.")
    changes = dict(ketal_cleavage=site, net_inputs=_INPUTS, coproducts=(acid,),
                   broken_bonds=[(c, left), (c, right)], formed_bonds=[(c, m.GetNumAtoms())])
    row = _row(ketone, _KIND, _NAME,
               f"Water supplies the ketone oxygen at C[{c}]; both ketal oxygens leave in ethylene glycol.",
               "Preserve remote configuration and alkene geometry assuming no equilibration.", changes)
    row["products"] = (ketone, glycol)
    row["sites"] = {i: (0, j) for i, j in enumerate(site, 1)}
    return [row]


def _endpoint(m, row):
    """Check both displayed fragments by direct graph edits independent of replay."""
    invalid = None, _KIND, "Inconsistent ethylene ketal site, products or water/acid inventory."
    site = _site(m)
    if (not site or row.template != _NAME or row.mechanism != _KIND
            or row.changes.get("ketal_cleavage") != site
            or row.sites != {i: (0, j) for i, j in enumerate(site, 1)}
            or row.changes.get("net_inputs") != _INPUTS
            or row.changes.get("coproducts") != ("[OH3+]",)):
        return invalid
    c, left, _, _, right = site
    if (row.changes.get("broken_bonds") != [(c, left), (c, right)]
            or row.changes.get("formed_bonds") != [(c, m.GetNumAtoms())]):
        return invalid
    g = Chem.RWMol(m)
    for oxygen in (left, right):
        g.RemoveBond(c, oxygen)
        g.GetAtomWithIdx(oxygen).SetNumExplicitHs(1)
    g.AddBond(c, g.AddAtom(Chem.Atom(8)), Chem.BondType.DOUBLE)
    Chem.SanitizeMol(g)
    indices = []
    parts = Chem.GetMolFrags(g, asMols=True, fragsMolAtomMapping=indices)
    expected = tuple(map(Chem.MolToSmiles, parts if c in indices[0] else reversed(parts)))
    if row.products != expected:
        return invalid
    return g.GetMol(), _KIND, "Checked ketone and glycol together, including retained stereochemistry."


def _path(m, row):
    graph, _, note = _endpoint(m, row)
    if graph is None:
        raise ValueError(note)
    p = _flow(m, row.changes["ketal_cleavage"])
    if not p.matches(row.products[0], (*row.products[1:], *row.changes["coproducts"])):
        raise ValueError("Expected ketone, ethylene glycol and regenerated hydronium.")
    return p.steps
