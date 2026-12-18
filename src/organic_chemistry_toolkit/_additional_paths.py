"""Single-site net transformations. These rows do not imply arrow replay."""

from rdkit import Chem

from ._exam_workups import _row

_OXIDANTS = {
    "DMP": ("Dess-Martin periodinane|Dess Martin periodinane",
            "Alcohol oxygen binds iodine(V); elimination forms the carbonyl."),
    "Swern": ("Swern oxidation|(COCl)2/DMSO then Et3N",
              ("Cold oxalyl chloride activates DMSO. Alcohol capture and base-induced "
               "elimination from the alkoxysulfonium intermediate form the carbonyl.")),
}
_ACIDS = {"H2SO4/heat": "sulfuric acid", "H3PO4/heat": "phosphoric acid"}
_DRY = {"", "dcm", "ch2cl2", "dichloromethane", "drydcm", "drych2cl2", "drydichloromethane"}
_ALCOHOL = Chem.MolFromSmarts("[CX4]-[OH]")
_ACID = Chem.MolFromSmarts("[#6]-[C](=O)-[OH]")
_AMIDE = Chem.MolFromSmarts("[#6]-[C](=O)-[NH2]")


def _register(add, partners):
    for key, (aliases, reason) in _OXIDANTS.items():
        add(f"{key}|{aliases}", "alcohol oxidation", reason,
            "Single primary or secondary alcohol on a hydrocarbon framework. Dry conditions; "
            "Swern denotes cold activation followed by base.", "CCCO", f"{key} alcohol oxidation")
    add("SOCl2|thionyl chloride", "chlorination",
        "An activated chlorosulfite can leave with loss of sulfur dioxide.",
        "One carboxylic acid or simple primary/secondary alcohol. No stereochemical "
        "assignment for alcohols without specified pyridine.", "CCC(=O)O",
        "acid chloride formation", "alcohol to chloride")
    add("SOCl2/pyridine|SOCl2, pyridine|thionyl chloride/pyridine|thionyl chloride, pyridine",
        "alcohol chlorination", "Chloride attacks the chlorosulfite from behind.",
        "Unhindered primary or secondary alcohol. Elimination may compete.",
        "C[C@H](O)CC", "alcohol to chloride")
    add("SOCl2/heat|SOCl2, heat|thionyl chloride/heat", "amide dehydration",
        "Activation at oxygen followed by elimination gives the nitrile.",
        "One primary carboxamide, heated with thionyl chloride; other functions excluded.",
        "CCC(=O)N", "amide dehydration")
    for key, name in _ACIDS.items():
        acid = key.split("/")[0]
        add(f"{key}|{acid}, heat|{name}/heat|{name}, heat|{acid}/Δ",
            "alcohol dehydration", "Protonate OH to make water a leaving group. "
            "Loss of a beta hydrogen forms the alkene.",
            "Heated dehydrating conditions. Simple saturated monoalcohols, acyclic or "
            "one unbridged 5–7 membered ring. Direct elimination only; rearrangement, "
            "ether formation and alkene equilibration can compete. No E/Z preference.",
            "OC1CCCCC1", "alcohol dehydration")


def _smiles(edited):
    Chem.SanitizeMol(edited)
    Chem.AssignStereochemistry(edited, cleanIt=True, force=True)
    return Chem.MolToSmiles(edited)


def _planar(edited, *sites):
    for i in sites:
        atom = edited.GetAtomWithIdx(i)
        atom.SetChiralTag(Chem.ChiralType.CHI_UNSPECIFIED)
        atom.SetNumExplicitHs(0)
        atom.SetNoImplicit(False)


def _tethered_acetal(m):
    """Hydrolyze bicyclic acetals only when both former OR groups stay in the same molecule."""
    sites = m.GetSubstructMatches(Chem.MolFromSmarts(
        "[CX4]-[O;X2;H0]@[CX4;H1,H0](@[O;X2;H0]-[CX4])"))
    if (len(sites) != 1 or len(Chem.GetMolFrags(m)) != 1 or m.GetRingInfo().NumRings() != 2
            or sum(a.GetAtomicNum() == 8 for a in m.GetAtoms()) != 2
            or any(a.GetAtomicNum() not in (6, 8) or a.GetFormalCharge() or a.GetIsotope()
                   or a.GetNumRadicalElectrons() for a in m.GetAtoms())):
        return None
    _, left, center, right, _ = sites[0]
    rings = m.GetRingInfo().AtomRings()
    if not all(5 <= len(ring) <= 7 and center in ring for ring in rings):
        return None
    edited = Chem.RWMol(m)
    _planar(edited, center, left, right)
    for oxygen in (left, right):
        edited.RemoveBond(center, oxygen)
    if len(Chem.GetMolFrags(edited)) != 1:
        return None
    edited.AddBond(center, edited.AddAtom(Chem.Atom(8)), Chem.BondType.DOUBLE)
    Chem.SanitizeMol(edited)
    # The ring paths of a small endocyclic alkene were cis before opening.
    # Transfer those paths, not a guess about the product's CIP priorities.
    for bond in m.GetBonds():
        if not bond.IsInRing() or bond.GetBondType() != Chem.BondType.DOUBLE:
            continue
        i, j = bond.GetBeginAtomIdx(), bond.GetEndAtomIdx()
        containing = [r for r in rings if i in r and j in r]
        if len(containing) != 1:
            continue
        ring = containing[0]
        refs = [next(n.GetIdx() for n in m.GetAtomWithIdx(a).GetNeighbors()
                     if n.GetIdx() in ring and n.GetIdx() != b) for a, b in ((i, j), (j, i))]
        target = edited.GetBondBetweenAtoms(i, j)
        target.SetStereoAtoms(*refs)
        target.SetStereo(Chem.BondStereo.STEREOCIS)
    Chem.SetDoubleBondNeighborDirections(edited)
    row = _row(_smiles(edited), "acetal hydrolysis", "tethered acetal hydrolysis",
               "Water restores the carbonyl and releases both tethered alcohols.",
               "The acetal center becomes planar. Small-ring alkene geometry assumes no isomerization.",
               {"broken_bonds": [(center, left), (center, right)], "carbonyl_at": center})
    row["sites"] = {1: (0, center), 2: (0, left), 3: (0, right)}
    return row


def _eliminate(m, carbon, oxygen, notes):
    alpha = m.GetAtomWithIdx(carbon)
    rings = m.GetRingInfo().AtomRings()
    if (len(rings) > 1 or any(not 5 <= len(r) <= 7 for r in rings)
            or any(b.GetBondType() != Chem.BondType.SINGLE for b in m.GetBonds())):
        return []
    primary = alpha.GetTotalNumHs() == 2
    rows = {}
    for neighbor in alpha.GetNeighbors():
        beta = neighbor.GetIdx()
        if beta == oxygen or not neighbor.GetTotalNumHs():
            continue
        edited = Chem.RWMol(m)
        _planar(edited, carbon, beta)
        edited.GetBondBetweenAtoms(carbon, beta).SetBondType(Chem.BondType.DOUBLE)
        edited.RemoveAtom(oxygen)
        smiles = _smiles(edited)
        rows[smiles] = _row(
            smiles, "concerted dehydration" if primary else "E1", "alcohol dehydration",
            f"Direct loss of water at C[{carbon}] and a proton at C[{beta}]. "
            + ("Avoid a free primary carbocation." if primary else "No carbocation shifts modeled."),
            "The new double bond is shown without assigning E/Z.",
            {"broken_bonds": [(carbon, oxygen)], "bond_order_changes": [(carbon, beta, 1, 2)]})
    if not rows:
        notes.append("No beta hydrogen is available for direct dehydration.")
    return list(rows.values())


def _chloride(m, carbon, oxygen, acid, pyridine):
    edited = Chem.RWMol(m)
    # Replace in the same neighbor slot so local inversion is independent of CIP priority.
    edited.ReplaceAtom(oxygen, Chem.Atom(17))
    center = edited.GetAtomWithIdx(carbon)
    if acid:
        mechanism, label = "acyl substitution", "acid chloride formation"
        stereo = "The acyl carbon remains trigonal."
    elif pyridine:
        mechanism, label = "SN2", "alcohol to chloride"
        center.InvertChirality()
        stereo = "Backside inversion at carbon if specified; CIP priorities must be reassigned."
    else:
        mechanism, label = "chlorosulfite substitution", "alcohol to chloride"
        center.SetChiralTag(Chem.ChiralType.CHI_UNSPECIFIED)
        stereo = "Connectivity only: ion-pair return and external chloride attack can differ."
    return [_row(_smiles(edited), mechanism, label, f"Replace OH at C[{carbon}] by chloride.",
                 stereo, {"broken_bonds": [(carbon, oxygen)], "formed_bonds": [(carbon, "Cl")]})]


def _special(key, m, medium, temperature, notes, partner):
    if key not in _OXIDANTS and key not in _ACIDS and key not in {
            "SOCl2", "SOCl2/pyridine", "SOCl2/heat"}:
        return None
    if partner is not None:
        raise ValueError("This reagent does not take a second partner.")
    heated = key in _ACIDS or key == "SOCl2/heat"
    if heated and temperature is not None and temperature <= 25:
        notes.append("The stated temperature conflicts with heating.")
        return []
    if key == "Swern" and temperature is not None and temperature > -50:
        notes.append("The temperature refers to cold DMSO activation in this profile.")
        return []
    pyridine = key == "SOCl2/pyridine" or medium == "pyridine"
    media = {""} if heated else _DRY
    if key in {"SOCl2", "SOCl2/pyridine"}:
        media = media | {"pyridine", "toluene"}
    if medium not in media:
        notes.append("The stated medium is outside this reagent profile.")
        return []
    if len(Chem.GetMolFrags(m)) != 1 or any(
            a.GetFormalCharge() or a.GetNumRadicalElectrons() or a.GetIsotope() for a in m.GetAtoms()):
        return []
    other = {a.GetIdx() for a in m.GetAtoms() if a.GetAtomicNum() != 6}
    if key == "SOCl2/heat":
        site = m.GetSubstructMatch(_AMIDE)
        if not site or other != set(site[2:]):
            return []
        _, carbon, oxygen, nitrogen = site
        edited = Chem.RWMol(m)
        _planar(edited, nitrogen)
        edited.GetBondBetweenAtoms(carbon, nitrogen).SetBondType(Chem.BondType.TRIPLE)
        edited.RemoveAtom(oxygen)
        return [_row(_smiles(edited), "amide dehydration", "amide dehydration",
                     "Retain the amide nitrogen as nitrile nitrogen.", "Linear nitrile group.",
                     {"broken_bonds": [(carbon, oxygen)],
                      "bond_order_changes": [(carbon, nitrogen, 1, 3)]})]
    acid = m.GetSubstructMatch(_ACID)
    if key == "SOCl2" and acid and other == set(acid[2:]):
        return _chloride(m, acid[1], acid[3], True, pyridine)
    site = m.GetSubstructMatch(_ALCOHOL)
    if not site or other != {site[1]}:
        return []
    carbon, oxygen = site
    if key in _ACIDS:
        return _eliminate(m, carbon, oxygen, notes)
    center = m.GetAtomWithIdx(carbon)
    if center.GetTotalNumHs() not in {1, 2}:
        return []
    if key in _OXIDANTS:
        edited = Chem.RWMol(m)
        _planar(edited, carbon, oxygen)
        edited.GetBondBetweenAtoms(carbon, oxygen).SetBondType(Chem.BondType.DOUBLE)
        return [_row(_smiles(edited), "alcohol oxidation", f"{key} alcohol oxidation",
                     "Oxidize the C–OH site to C=O.", "The carbonyl carbon is planar.",
                     {"bond_order_changes": [(carbon, oxygen, 1, 2)]})]
    if (center.IsInRingSize(3) or center.IsInRingSize(4)
            or any(n.GetDegree() == 4 or (not n.GetIsAromatic() and
                    n.GetHybridization() == Chem.HybridizationType.SP2) for n in center.GetNeighbors())):
        return []
    return _chloride(m, carbon, oxygen, False, pyridine)
