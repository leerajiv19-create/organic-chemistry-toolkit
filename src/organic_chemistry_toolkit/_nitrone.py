"""Suprafacial thermal capture of a disubstituted alkene by a methylene nitrone."""

import re

from rdkit import Chem
from rdkit.Chem import rdChemReactions

from ._carbonyl_flow import _Replay
from ._exam_workups import _row

_KEY = "nitrone [3+2]"
_NAME = "isoxazolidine formation"
_DIPOLE = Chem.MolFromSmarts("[CH2]=[N+](-[O-])-[#6]")
_ALKENE = Chem.MolFromSmarts("[#6]-[CH]=!@[CH]-[#6]")
_RING = rdChemReactions.ReactionFromSmarts(
    "[CH2:1]=[N+:2]-[O-:3].[CH:4]=[CH:5]>>[CH2:1]1[N+0:2][O+0:3][CH:4][CH:5]1")


def _register(add, partners):
    add(_KEY, _KEY, "Both new bonds form on the same face of the alkene; retain its relative geometry.",
        "N-substituted methylene nitrone with one E/Z-defined RCH=CHR′. No regio- or face preference.",
        "C=[N+](C)[O-]", _NAME)
    partners[_KEY] = "C/C=C/C"


def _matches(m):
    return m.HasSubstructMatch(_DIPOLE)


def _named(text):
    # Keep locant commas inside the partner name. Never infer E/Z from an unspecified alkene.
    match = re.fullmatch(r"(?:\(([ez])\)-|(cis|trans)-)"
                         r"((?:1,1,1,4,4,4-hexafluoro)?but-2-ene|(?:1,1,1,4,4,4-hexafluoro-)?2-butene)"
                         r"(?:\s*[,/]\s*(?:heat|thermal|δ))?", text)
    if not match:
        return None
    slash = "/" if match[1] == "e" or match[2] == "trans" else "\\"
    return ("FC(F)(F)/C=C" + slash + "C(F)(F)F" if "fluoro" in match[3] else "C/C=C" + slash + "C")


def _orientations(m, p):
    dipoles = m.GetSubstructMatches(_DIPOLE)
    pairs = p.GetSubstructMatches(_ALKENE)
    if len(dipoles) != 1 or len(pairs) != 1:
        return
    for mol in (m, p):
        if (len(Chem.GetMolFrags(mol)) != 1 or mol.GetStereoGroups()
                or any(a.GetAtomMapNum() or a.GetIsotope() or a.GetNumRadicalElectrons()
                       for a in mol.GetAtoms()) or any(b.GetBondType() == Chem.BondType.TRIPLE
                                                       for b in mol.GetBonds())):
            return
    if (any(a.GetAtomicNum() != 6 and a.GetIdx() not in dipoles[0] for a in m.GetAtoms())
            or any(a.GetAtomicNum() not in {6, 9} or a.GetFormalCharge() for a in p.GetAtoms())
            or sum(abs(a.GetFormalCharge()) for a in m.GetAtoms()) != 2
            or m.HasSubstructMatch(Chem.MolFromSmarts("C=C"))
            or len(p.GetSubstructMatches(Chem.MolFromSmarts("C=C"))) != 1):
        return
    _, a, b, _ = pairs[0]
    stereo = p.GetBondBetweenAtoms(a, b).GetStereo()
    if stereo not in (Chem.BondStereo.STEREOE, Chem.BondStereo.STEREOZ):
        return
    for pair in ((a, b), (b, a)):
        yield {i: (int(i > 3), j) for i, j in enumerate((*dipoles[0][:3], *pair), 1)}


def _flow(m, p, sites, face):
    c, n, o, a, b = (sites[i][0]*m.GetNumAtoms() + sites[i][1] for i in range(1, 6))
    mix = Chem.CombineMols(m, p)
    trans = mix.GetBondBetweenAtoms(a, b).GetStereo() == Chem.BondStereo.STEREOE
    path = _Replay(mix, None)
    path.step("Concerted [3+2]: oxygen attacks, alkene closes to carbon and the iminium pair returns to N",
              (o, (o, a), .35), ((a, b), (b, c), .35), ((c, n), n, .35))
    product = path.state
    product.GetBondBetweenAtoms(a, b).SetStereo(Chem.BondStereo.STEREONONE)
    for i, sign in ((a, face), (b, -face if trans else face)):
        atom = product.GetAtomWithIdx(i)
        external, = [x.GetIdx() for x in atom.GetNeighbors() if x.GetIdx() not in {a, b, o, c}]
        for bond in atom.GetBonds():
            bond.SetBondDir(Chem.BondDir.NONE)
        order = [x.GetIdx() for x in atom.GetNeighbors()]
        reference = [o, b, external] if i == a else [a, c, external]
        if order[(order.index(reference[0])+1) % 3] != reference[1]:
            sign = -sign
        atom.SetChiralTag(Chem.ChiralType.CHI_TETRAHEDRAL_CW if sign > 0 else Chem.ChiralType.CHI_TETRAHEDRAL_CCW)
    Chem.AssignStereochemistry(product, cleanIt=True, force=True)
    return path


def _predict(m, partner, medium, temperature, notes):
    if medium not in {"", "toluene", "benzene", "dcm", "ether", "thf"} or (
            temperature is not None and temperature <= 0):
        return []
    rows = {}
    for sites in _orientations(m, partner):
        for face in (1, -1):
            graph = _flow(m, partner, sites, face).state
            product = Chem.MolToSmiles(graph)
            row = _row(product, _KEY, _NAME, "Consider both orientations where the alkene ends differ.",
                       "E gives trans substituents, Z gives cis. Both faces are modeled.",
                       {"dipolar_capture": True, "net_inputs": "", "coproducts": (), "face": face,
                        "formed_bonds": [(sites[3], sites[4]), (sites[1], sites[5])]})
            row["sites"] = sites
            rows.setdefault(product, row)
    if not rows:
        notes.append("Require a methylene nitrone and one geometrically specified disubstituted alkene.")
    return list(rows.values())


def _endpoint(m, p, row):
    """Independent ring construction and local face test against the input alkene."""
    from .chmc42 import _ring_face

    bad = None, "", "Inconsistent alkene geometry, orientation or ring closure."
    s = row.sites
    if (s not in _orientations(m, p) or row.changes.get("face") not in {-1, 1}
            or row.changes.get("formed_bonds") != [(s[3], s[4]), (s[1], s[5])]
            or row.changes.get("net_inputs") != "" or row.changes.get("coproducts") != ()):
        return bad
    trans = p.GetBondBetweenAtoms(s[4][1], s[5][1]).GetStereo() == Chem.BondStereo.STEREOE
    for graph, in _RING.RunReactants((m, p)):
        atoms = {a.GetIntProp("old_mapno"): a for a in graph.GetAtoms() if a.HasProp("old_mapno")}
        if any(a.GetIntProp("react_atom_idx") != s[i][1] for i, a in atoms.items()):
            continue
        Chem.SanitizeMol(graph)
        ring = [atoms[i].GetIdx() for i in range(1, 6)]
        for i in (4, 5):
            a = atoms[i]
            x, = [n.GetIdx() for n in a.GetNeighbors() if n.GetIdx() not in ring]
            a.SetChiralTag(Chem.ChiralType.CHI_TETRAHEDRAL_CW)
            sign = row.changes["face"] * (-1 if i == 5 and trans else 1)
            if _ring_face(graph, ring, a.GetIdx(), x) != sign:
                a.InvertChirality()
        Chem.AssignStereochemistry(graph, cleanIt=True, force=True)
        return graph, _KEY, "Verified ring connectivity and both face assignments against alkene geometry."
    return bad


def _path(m, partner, row):
    graph, _, note = _endpoint(m, partner, row)
    if graph is None or row.products != (Chem.MolToSmiles(graph),):
        raise ValueError(note)
    return _flow(m, partner, row.sites, row.changes["face"]).steps
