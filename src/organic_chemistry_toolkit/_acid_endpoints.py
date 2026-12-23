"""Net intramolecular esterification and heated acid workup of beta-keto esters."""

from rdkit import Chem
from rdkit.Chem import rdChemReactions

from ._exam_workups import _row

_LACTONE = "H+ (cat)"
_KETO = "H3O+, heat (beta-keto ester)"
_MALONIC = "heat (malonic acid)"
_LOSS = "malonic acid derivative decarboxylation"
_KEYS = {_LACTONE, _KETO, _MALONIC}
_GEM = Chem.MolFromSmarts("[CX4;H1,H2]([CX3](=O)[OH])[CX3](=O)[OH]")
_DECARB = rdChemReactions.ReactionFromSmarts(
    "[CX4:1]([C:2](=[O:3])[OH:4])[C:5](=[O:6])[OH:7]>>[C:1][C:2](=[O:3])[OH:4].[O:6]=[C:5]=[OH0:7]")
_NAMES = {5: "gamma lactonization", 6: "delta lactonization"}
_WORKUP = "beta-keto ester hydrolysis and decarboxylation"

_ACID = Chem.MolFromSmarts("[CX3](=[OX1])-[OH;D1]")
_ALCOHOL = Chem.MolFromSmarts("[OH;D1]-[CX4;H1,H2]")
_ESTER = Chem.MolFromSmarts("[#6]-[CX3](=[OX1])-[CX4]-[CX3](=[OX1])-!@[OX2]-[CX4;!H0]")
_CLOSE = rdChemReactions.ReactionFromSmarts(
    "([OH:1].[CX3:2](=[O:3])[OH])>>[OH0:1][C:2]=[O:3]")
_CLEAVE = rdChemReactions.ReactionFromSmarts(
    "[CX4:1]-[C:2](=[O:3])-[O:4]-[CX4:5]>>[C:1].[O:3]=[C:2]=O.[OH:4]-[C:5]")


def _register(add):
    add(_MALONIC, _LOSS, "A neighboring acid carbonyl accepts a proton as CO2 leaves.",
        "One malonic acid unit under sufficient heat. Stop after one CO2 loss and tautomerization.",
        "CCC(C(=O)O)C(=O)O", _LOSS)
    add(_KETO, _WORKUP,
        "Hydrolysis releases alcohol. The beta-keto acid loses CO2 and the enol gives a ketone.",
        "One simple beta-keto alkyl ester in hot aqueous acid. Ketone and alcohol form together.",
        "CCOC(=O)CC(=O)C", _WORKUP)


def _site(m, key):
    if (len(Chem.GetMolFrags(m)) != 1 or m.GetStereoGroups()
            or any(a.GetAtomicNum() not in (6, 8) or a.GetFormalCharge() or a.GetIsotope()
                   or a.GetAtomMapNum() or a.GetNumRadicalElectrons() for a in m.GetAtoms())
            or (key != _MALONIC and sum(a.GetAtomicNum() == 8 for a in m.GetAtoms()) != 3)
            or any(b.GetBondType() not in (Chem.BondType.SINGLE, Chem.BondType.AROMATIC)
                   and not (b.GetBondType() == Chem.BondType.DOUBLE
                            and 8 in (b.GetBeginAtom().GetAtomicNum(), b.GetEndAtom().GetAtomicNum()))
                   for b in m.GetBonds())):
        return None
    if key == _MALONIC:
        units = m.GetSubstructMatches(_GEM)
        acids = m.GetSubstructMatches(_ACID)
        if (len(units) == 1 and len(acids) in (2, 3) and not m.GetRingInfo().NumRings()
                and sum(a.GetAtomicNum() == 8 for a in m.GetAtoms()) == 2 * len(acids)):
            return units[0]
        return None
    if key == _LACTONE:
        acid, alcohol = m.GetSubstructMatch(_ACID), m.GetSubstructMatch(_ALCOHOL)
        if not acid or not alcohol:
            return None
        chain = Chem.GetShortestPath(m, alcohol[0], acid[0])
        if len(chain) not in _NAMES:
            return None
        # Avoid guessing a fused/bridged closure across a constrained tether.
        ring_atoms = [m.GetAtomWithIdx(i) for i in chain if m.GetAtomWithIdx(i).IsInRing()]
        if len(ring_atoms) > 1 and not (len(ring_atoms) == 2 and all(a.GetIsAromatic() for a in ring_atoms)):
            return None
        return (*chain, *acid[1:])
    if key == _KETO:
        match = m.GetSubstructMatch(_ESTER)
        if not match:
            return None
        _, ketone, _, alpha, _, _, _, alkyl = match
        if (any(m.GetRingInfo().NumAtomRings(i) > 1 or m.GetAtomWithIdx(i).IsInRingSize(3)
                or m.GetAtomWithIdx(i).IsInRingSize(4) for i in (alpha, ketone))
                or any(a.GetIsAromatic() for a in m.GetAtomWithIdx(alkyl).GetNeighbors())):
            return None
        return match
    return None


def _prepare(m, site):
    """Lose facial information at the enol, including other epimerizable alpha sites."""
    source = Chem.Mol(m)
    other, _, _, alpha = site[:4]
    center = source.GetAtomWithIdx(alpha)
    center.SetChiralTag(Chem.ChiralType.CHI_UNSPECIFIED)
    center.SetNumExplicitHs(0)
    center.SetNoImplicit(False)
    neighbor = source.GetAtomWithIdx(other)
    if neighbor.GetTotalNumHs():
        neighbor.SetChiralTag(Chem.ChiralType.CHI_UNSPECIFIED)
    source.UpdatePropertyCache()
    return source


def _smiles(m):
    Chem.SanitizeMol(m)
    Chem.AssignStereochemistry(m, cleanIt=True, force=True)
    return Chem.MolToSmiles(m)


def _sites(site):
    return {i: (0, atom) for i, atom in enumerate(site, 1)}


def _predict(m, key, medium, temperature, notes):
    site = _site(m, key)
    if key == _MALONIC:
        if not site or medium or temperature is not None:
            notes.append("Require one saturated acyclic malonic acid unit and qualitative heating alone.")
            return []
        acid, gas = _DECARB.RunReactants((m,))[0]
        reason = (f"The two acid groups on C[{site[0]}] enable a cyclic proton transfer. "
                  "CO2 escape favors decarboxylation; tautomerization gives the remaining acid.")
        notes.append("Assume sufficient heating and escape of CO2. Further dehydration to an "
                     "anhydride under prolonged heating is outside this net step.")
        row = _row(_smiles(acid), _LOSS, _LOSS, reason, "Retain remote configurations.",
                   dict(acid_endpoint=key, net_inputs="", coproducts=()))
        row["products"] += (_smiles(gas),)
        row["sites"] = _sites(site)
        return [row]
    if not site:
        notes.append("Require one gamma/delta hydroxy acid or one beta-keto alkyl ester, "
                     "respectively, without competing functional groups or constrained sites.")
        return []
    if key == _LACTONE:
        if medium not in {"", "toluene", "benzene", "phh", "dcm", "ch2cl2"} or (
                temperature is not None and temperature < 0):
            notes.append("Lactonization assumes catalytic acid and water removal in a non-nucleophilic medium.")
            return []
        (product,), = _CLOSE.RunReactants((m,))
        size = len(site) - 2
        alcohol, carbon, leaving = site[0], site[-3], site[-1]
        name, mechanism = _NAMES[size], "lactonization"
        reason = f"O[{alcohol}] closes a {size}-membered ester at C[{carbon}]."
        stereo = "Acyl substitution retains the alcohol carbon's spatial arrangement and remote geometry."
        changes = {"net_inputs": "", "coproducts": ("O",), "formed_bonds": [(alcohol, carbon)],
                   "broken_bonds": [(carbon, leaving)], "ring_size": size}
        products = (_smiles(product),)
        notes.append("Assume catalytic acid and water removal. Ring closure is reversible; "
                     "water favors reopening and intermolecular esterification can compete.")
    else:
        if medium not in {"", "water", "h2o", "aqueous"} or (
                temperature is not None and temperature <= 25):
            notes.append("Hydrolysis and decarboxylation require heating in aqueous acid.")
            return []
        (product, gas, alcohol), = _CLEAVE.RunReactants((_prepare(m, site),))
        _, ketone, _, alpha, ester, _, oxygen, _ = site
        name = mechanism = _WORKUP
        reason = (f"Hydrolyze the ester at C[{ester}]. Loss of CO2 breaks its bond to C[{alpha}]; "
                  f"tautomerization restores the ketone at C[{ketone}].")
        stereo = "Enolized alpha configurations are unassigned. Remote geometry is retained."
        detached = _smiles(alcohol)
        products = (_smiles(product), detached)
        changes = {"net_inputs": "O", "coproducts": (_smiles(gas),),
                   "broken_bonds": [(ester, oxygen), (alpha, ester)]}
        notes.append(f"Assume strong aqueous acid, excess water and sufficient heating. The ketone "
                     f"and detached alcohol ({detached}) form together. CO2 is tracked separately. "
                     "One water is consumed; acid is regenerated.")
    changes["acid_endpoint"] = key
    row = _row(products[0], mechanism, name, reason, stereo, changes)
    row["products"] = products
    row["sites"] = _sites(site)
    return [row]


def _endpoint(m, row, key):
    """Rebuild by direct graph edits, independently of the reaction SMARTS products."""
    site = _site(m, key)
    invalid = None, "", "Incorrect acid profile, reaction sites or net inventory."
    if (not site or row.sites != _sites(site) or row.changes.get("acid_endpoint") != key):
        return invalid
    if key == _MALONIC:
        if row.template != _LOSS:
            return invalid
        alpha, *_, carbon, _, hydroxyl = site
        graph = Chem.RWMol(m)
        graph.RemoveBond(alpha, carbon)
        graph.GetAtomWithIdx(alpha).SetNumExplicitHs(m.GetAtomWithIdx(alpha).GetTotalNumHs() + 1)
        graph.GetAtomWithIdx(hydroxyl).SetNumExplicitHs(0)
        graph.GetBondBetweenAtoms(carbon, hydroxyl).SetBondType(Chem.BondType.DOUBLE)
        mechanism, inputs, extras = _LOSS, "", ()
    elif key == _LACTONE:
        size = len(site) - 2
        if row.template != _NAMES[size] or row.changes.get("ring_size") != size:
            return invalid
        graph = Chem.RWMol(m)
        graph.GetAtomWithIdx(site[0]).SetNumExplicitHs(0)
        graph.AddBond(site[0], site[-3], Chem.BondType.SINGLE)
        graph.RemoveAtom(site[-1])
        mechanism, inputs, extras = "lactonization", "", ("O",)
    else:
        if row.template != _WORKUP:
            return invalid
        _, ketone, _, alpha, ester, _, oxygen, _ = site
        cut = Chem.RWMol(_prepare(m, site))
        cut.RemoveBond(ester, oxygen)
        cut.RemoveBond(ester, alpha)
        cut.GetAtomWithIdx(oxygen).SetNoImplicit(False)
        cut.AddBond(ester, cut.AddAtom(Chem.Atom(8)), Chem.BondType.DOUBLE)
        indices = []
        parts = Chem.GetMolFrags(cut, asMols=True, fragsMolAtomMapping=indices)
        fragments = {i: part for ids, part in zip(indices, parts) for i in ids}
        graph = Chem.CombineMols(fragments[ketone], fragments[oxygen])
        mechanism, inputs = _WORKUP, "O"
        extras = (_smiles(fragments[ester]),)
    if row.changes.get("net_inputs") != inputs or row.changes.get("coproducts") != extras:
        return invalid
    Chem.SanitizeMol(graph)
    Chem.AssignStereochemistry(graph, cleanIt=True, force=True)
    return graph, mechanism, "Checked acyl cleavage, carbon connectivity and all coproducts."
