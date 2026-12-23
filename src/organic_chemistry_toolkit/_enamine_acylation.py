"""Bounded net C-acylation of cyclic ketone enamines, then acidic hydrolysis."""

import re

from rdkit import Chem

from ._exam_workups import _row
from ._carbonyl_names import _CHAINS

_KEY = "RCOCl then H3O+ (enamine)"
_KIND = "Enamine C-acylation and acidic hydrolysis"
_LIMIT = ("Require a C5-C7 cycloalkene enamine (optionally benzofused at the iminium end) "
          "of a supported cyclic secondary amine and an alkyl or aralkyl acyl chloride in dry solvent "
          "before aqueous acid.")
_DRY = {"", "ether", "diethylether", "thf", "dcm", "ch2cl2", "dichloromethane", "toluene"}
_DRY |= {"dry" + s for s in _DRY if s}
_ACYLS = {
    **{stem + "anoyl": chain + "(=O)Cl" for stem, chain in _CHAINS.items() if 2 <= len(chain) <= 8},
    "acetyl": "CC(=O)Cl", "propionyl": "CCC(=O)Cl", "butyryl": "CCCC(=O)Cl",
    "2-methylpropanoyl": "CC(C)C(=O)Cl", "isobutyryl": "CC(C)C(=O)Cl",
    "3-methylbutanoyl": "CC(C)CC(=O)Cl", "isovaleryl": "CC(C)CC(=O)Cl",
    "4-methylpentanoyl": "CC(C)CCC(=O)Cl",
    "phenylacetyl": "O=C(Cl)Cc1ccccc1", "2-phenylethanoyl": "O=C(Cl)Cc1ccccc1",
    "3-phenylpropanoyl": "O=C(Cl)CCc1ccccc1",
}
_NAMES = {name + " chloride": s for name, s in _ACYLS.items()}
_NAMES.update({"ch3cocl": "CC(=O)Cl", "ch3ch2cocl": "CCC(=O)Cl"})
_ENAMINES = {}
for _tether in ("CCCC", "CCCCC", "CCCCCC", "CCOCC"):
    for _size in (5, 6, 7):
        for _back in ("C" * (_size - 2), "C" * (_size - 4) + "c2ccccc2"):
            _ENAMINES[Chem.CanonSmiles(f"N1({_tether}1)C1=C{_back}1")] = (_tether, _back)
_ENAMINE = Chem.MolFromSmarts("[N]-[C]=[CH]")
_CHLORIDE = Chem.MolFromSmarts("[C](=[O])-[Cl]")


def _register(add, partners):
    add(_KEY, _KIND, "Acylate the enamine carbon distal to nitrogen, then hydrolyze "
        "the iminium to an alpha-acyl ketone and a protonated cyclic amine.",
        _LIMIT, "C1CCCN1C1=CCCCC1", _KEY)
    partners[_KEY] = _ACYLS["propanoyl"]


def _resolve(stages):
    if len(stages) != 2:
        return None
    first, workup = stages
    labels = [s for s in first if s.replace(" ", "") not in _DRY]
    if len(labels) != 1 or len(first) > 2:
        return None
    acid = re.sub(r"^(?:hot )| (?:and )?(?:heat|reflux|δ)$", "", " ".join(workup), count=1)
    if acid in {"h3o+", "aqueous acid", "aqueous hcl", "aqueous h2so4", "hcl (aq)",
                "h2so4 (aq)", "h+ h2o", "h2o h+", "hcl h2o", "h2so4 h2o", "h3o+ h2o"}:
        return _NAMES.get(labels[0])
    return None


def _sites(m, partner):
    if (m is None or partner is None or m.GetStereoGroups() or partner.GetStereoGroups()
            or Chem.MolToSmiles(m) not in _ENAMINES or Chem.MolToSmiles(partner) not in _ACYLS.values()):
        return None
    return (m.GetSubstructMatch(_ENAMINE), partner.GetSubstructMatch(_CHLORIDE))


def _predict(m, partner, medium, temperature, notes, faces):
    sites = _sites(m, partner)
    if (not sites or medium not in _DRY
            or temperature is not None and not -78 <= temperature <= 40):
        notes.append(_LIMIT)
        return []
    (n, carbon, alpha), (acyl, oxygen, cl) = sites
    offset = m.GetNumAtoms()
    graph = Chem.RWMol(Chem.CombineMols(m, partner))
    graph.GetBondBetweenAtoms(carbon, alpha).SetBondType(Chem.BondType.SINGLE)
    graph.RemoveBond(carbon, n)
    graph.RemoveBond(offset + acyl, offset + cl)
    graph.AddBond(alpha, offset + acyl, Chem.BondType.SINGLE)
    graph.AddBond(carbon, graph.AddAtom(Chem.Atom(8)), Chem.BondType.DOUBLE)
    nitrogen = graph.GetAtomWithIdx(n)
    nitrogen.SetFormalCharge(1)
    nitrogen.SetNumExplicitHs(2)
    graph.RemoveAtom(offset + cl)
    Chem.SanitizeMol(graph)
    notes.append("Assume one equivalent of acid chloride in dry solvent, then complete aqueous "
                 "acid hydrolysis. Net consumption: one water; chloride balances the protonated "
                 "amine. Keto representation only; enolization can erase alpha configuration. "
                 "No elementary replay or ranking against N-acylation or reagent hydrolysis.")
    rows = []
    tags = (Chem.ChiralType.CHI_TETRAHEDRAL_CW, Chem.ChiralType.CHI_TETRAHEDRAL_CCW)
    for tag in tags if faces else (Chem.ChiralType.CHI_UNSPECIFIED,):
        center = graph.GetAtomWithIdx(alpha)
        center.SetChiralTag(tag)
        Chem.AssignStereochemistry(graph, cleanIt=True, force=True)
        configuration = center.GetProp("_CIPCode") if faces else None
        parts = Chem.GetMolFrags(graph, asMols=True)
        amine, = [p for p in parts if Chem.GetFormalCharge(p) == 1]
        ketone, = [p for p in parts if Chem.GetFormalCharge(p) == 0]
        changes = {"enamine_acylation": (*sites, configuration), "net_inputs": "O",
                   "coproducts": ("[Cl-]",)}
        row = _row(Chem.MolToSmiles(ketone), _KIND, _KEY,
                   "Nitrogen donation makes the distal alkene carbon nucleophilic. Acyl "
                   "substitution there followed by iminium hydrolysis gives the 1,3-diketone. "
                   "The drawn enamine fixes the reacting alpha site.",
                   f"Alpha configuration: {configuration or 'unspecified'}. No face preference.",
                   changes)
        row["products"] += (Chem.MolToSmiles(amine),)
        row["sites"] = {1: (0, n), 2: (0, carbon), 3: (0, alpha),
                        4: (1, acyl), 5: (1, oxygen), 6: (1, cl)}
        rows.append(row)
    return rows


def _endpoint(m, partner, row):
    """Reconstruct both products from ring sizes and the intact acyl group."""
    invalid = None, _KIND, "Inconsistent enamine sites, stereo, products or net inventory."
    sites = _sites(m, partner)
    if (not sites or row.template != _KEY or row.mechanism != _KIND
            or row.changes.get("net_inputs") != "O" or row.changes.get("coproducts") != ("[Cl-]",)):
        return invalid
    expected = {i: (int(i > 3), atom) for i, atom in enumerate(sites[0] + sites[1], 1)}
    record = row.changes.get("enamine_acylation")
    if row.sites != expected or record not in [(*sites, label) for label in (None, "R", "S")]:
        return invalid
    tether, back = _ENAMINES[Chem.MolToSmiles(m)]
    amine = Chem.CanonSmiles("[NH2+]1" + tether + "1")
    acyl = Chem.MolToSmiles(partner, rootedAtAtom=sites[1][2]).removeprefix("Cl")
    for atom in ("[C@H]", "[C@@H]") if record[2] else ("C",):
        # Keep the new ring open independently of ring numbers in the acyl group.
        ketone = Chem.MolFromSmiles(atom + "%10(" + acyl + ")" + back + "C%10=O")
        if record[2] and Chem.FindMolChiralCenters(ketone)[0][1] != record[2]:
            continue
        if row.products == (Chem.MolToSmiles(ketone), amine):
            return (Chem.CombineMols(ketone, Chem.MolFromSmiles(amine)), _KIND,
                    "Verified alpha-acyl ketone, configuration, cyclic ammonium and chloride ledger.")
    return invalid
