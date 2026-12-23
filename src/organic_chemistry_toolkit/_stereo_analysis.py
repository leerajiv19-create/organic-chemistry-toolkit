"""Bounded stereo exercises. Atom indices refer to the supplied graph."""

from rdkit import Chem
from rdkit.Chem import AllChem, rdMolTransforms


def _equivalent_hydrides(atom):
    """RDKit can flag [AlH3-] as tetrahedral despite three identical ligands."""
    return atom.GetAtomicNum() == 13 and atom.GetTotalNumHs() == 3


def _stereo_sites(mol):
    return [site for site in Chem.FindPotentialStereo(mol)
            if site.type != Chem.StereoType.Atom_Tetrahedral
            or not _equivalent_hydrides(mol.GetAtomWithIdx(site.centeredOn))]


def _chiral_centers(mol):
    centers = Chem.FindMolChiralCenters(mol, includeUnassigned=True, useLegacyImplementation=False)
    return [(i, label) for i, label in centers if not _equivalent_hydrides(mol.GetAtomWithIdx(i))]


def _clean_graph(mol):
    m = Chem.Mol(mol)
    for atom in m.GetAtoms():
        atom.SetAtomMapNum(0)
    Chem.AssignStereochemistry(m, cleanIt=True, force=True)
    return m


def _stereo_issue(m):
    if len(Chem.GetMolFrags(m)) != 1:
        return "Use a single connected molecule."
    if any(g.GetGroupType() != Chem.StereoGroupType.STEREO_ABSOLUTE for g in m.GetStereoGroups()):
        return "Relative or mixed stereo groups need absolute configurations."
    missing = []
    for site in _stereo_sites(m):
        i = site.centeredOn
        if site.type == Chem.StereoType.Atom_Tetrahedral:
            label = f"atom #{i}"
        elif site.type == Chem.StereoType.Bond_Double:
            b = m.GetBondWithIdx(i)
            label = f"bond #{b.GetBeginAtomIdx()}–#{b.GetEndAtomIdx()}"
        else:
            return "Only tetrahedral centers and ordinary double bonds are supported."
        if site.specified != Chem.StereoSpecified.Specified:
            missing.append(label)
    if missing:
        return "Specify stereochemistry at " + ", ".join(missing) + "."
    return None


def _mirror_key(m):
    mirror = Chem.Mol(m)
    for atom in mirror.GetAtoms():
        if atom.GetChiralTag() in (Chem.ChiralType.CHI_TETRAHEDRAL_CW,
                                   Chem.ChiralType.CHI_TETRAHEDRAL_CCW):
            atom.InvertChirality()
    return Chem.MolToSmiles(mirror)


def _meso_report(mol):
    m = _clean_graph(mol)
    issue = _stereo_issue(m)
    if issue:
        return None, "Unresolved. " + issue
    centers = _chiral_centers(m)
    if any(label == "?" for _, label in centers):
        return None, "Unresolved. Some centers lack assignments."
    if sum(label in ("R", "S") for _, label in centers) < 2:
        return False, "Not meso. Fewer than two R/S centers; this alone does not establish chirality."
    same = Chem.MolToSmiles(m) == _mirror_key(m)
    labels = ", ".join(f"#{i} {label}" for i, label in centers)
    result = "Meso. Mirror matches" if same else "Not meso. Mirror differs from"
    return same, f"{result} the whole molecule after tetrahedral inversion (E/Z retained). {labels}."


def _accessibility(mol, path, angle, attempts, tolerance):
    """Compare a validated Newman path with independently relaxed structures."""
    from .stereochemistry import _ensemble

    explicit = Chem.AddHs(mol)
    if AllChem.MMFFHasAllMoleculeParams(explicit):
        method = "MMFF94"
    elif AllChem.UFFHasAllMoleculeParams(explicit):
        method = "UFF"
    else:
        raise ValueError("No complete MMFF94 or UFF parameters.")
    model, energies = _ensemble(mol, attempts)
    samples = []
    for i, energy in energies:
        torsion = rdMolTransforms.GetDihedralDeg(model.GetConformer(i), *path)
        delta = abs((torsion - angle + 180) % 360 - 180)
        samples.append((delta, torsion, energy - energies[0][1]))
    nearest = min(samples)
    match = next((row for row in samples if row[0] <= tolerance), None)
    if match is None:
        result = (f"No sampled minimum within ±{tolerance}°. Nearest: {nearest[1]:.1f}° "
                  f"({nearest[0]:.1f}° away). Absence does not rule out access.")
    else:
        result = (f"Sampled minimum within ±{tolerance}°: lowest match {match[1]:.1f}°, "
                  f"{match[2]:.2f} kcal/mol above the sampled lowest energy.")
    return (f"{result} {method}: {len(samples)} converged of {attempts} attempts. "
            "This checks geometry only, not a barrier, population or reaction rate.")


def _faces(mol, carbon, conditions):
    """Compare net hydride addition followed by protonation at a simple ketone."""
    from ._chair_reduction import _chair_candidates, _chair_sites

    m = _clean_graph(mol)
    issue = _stereo_issue(m)
    if issue:
        return "Unresolved. " + issue
    sites = _chair_sites(m)
    if sites and sites[0][0] == carbon:
        notes = []
        variants = _chair_candidates(m, {"sites": {2: (0, carbon)}},
                                     "meoh" if conditions else "unspecified", None, notes)
        rows = [v["stereo"] + " " + v["products"][0] for v in variants]
        bias = " Qualitative preference: trans-1,4." if any(v["within"] for v in variants) else ""
        return "Diastereotopic faces. " + " ".join(notes + rows) + bias

    ketones = m.GetSubstructMatches(Chem.MolFromSmarts("[#6][CX3](=[O])[#6]"))
    if (len(ketones) != 1 or ketones[0][1] != carbon or m.GetRingInfo().NumRings()
            or any(a.GetFormalCharge() or a.GetIsotope() or a.GetNumRadicalElectrons()
                   or a.GetAtomicNum() not in (6, 8, 9, 17, 35, 53)
                   or (a.GetAtomicNum() == 8 and a.GetIdx() != ketones[0][2])
                   for a in m.GetAtoms())
            or sum(b.GetBondType() != Chem.BondType.SINGLE for b in m.GetBonds()) != 1):
        raise ValueError("Select the carbonyl carbon of a saturated acyclic dialkyl ketone "
                         "or a supported 4-alkylcyclohexanone.")
    left, _, oxygen, right = ketones[0]
    m.GetBondBetweenAtoms(carbon, oxygen).SetBondType(Chem.BondType.SINGLE)
    Chem.SanitizeMol(m)
    center = m.GetAtomWithIdx(carbon)
    center.SetChiralTag(Chem.ChiralType.CHI_TETRAHEDRAL_CW)
    Chem.AssignStereochemistry(m, cleanIt=True, force=True)
    if _stereo_issue(m):
        return "Unresolved. Reduction introduces additional stereochemical choices."
    first = Chem.MolToSmiles(m)
    labels = dict(Chem.FindMolChiralCenters(m, useLegacyImplementation=False))
    other = Chem.Mol(m)
    other.GetAtomWithIdx(carbon).InvertChirality()
    second = Chem.MolToSmiles(other)
    if first == second:
        return f"Homotopic faces. Both approaches give the same alcohol: {first}. No new R/S center."
    ranks = Chem.CanonicalRankAtoms(m, breakTies=False, includeChirality=False)
    if ranks[left] == ranks[right] or labels.get(carbon) not in ("R", "S"):
        return "Unresolved. Stereo-dependent ligand priorities exceed this face model."
    # O stays first and H enters toward the observer as priority 4.
    re, si = (first, second) if labels[carbon] == "S" else (second, first)
    if _mirror_key(m) == second:
        reason = "Enantiotopic faces. Mirror products; no facial preference in an achiral environment."
    else:
        reason = ("Diastereotopic faces. The products differ at the new center but are not mirrors. "
                  "Both are unranked without a supported approach model.")
    return (f"{reason} Incoming H is lowest priority and points toward you: "
            f"Re → S at #{carbon}: {re}; Si → R at #{carbon}: {si}.")
