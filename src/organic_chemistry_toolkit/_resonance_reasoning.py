"""Two local Lewis drawings, indexed in the order of the input molecule."""

from rdkit import Chem


# In each query the single bond comes first, then the pi bond. Accept
# either starting drawing for an amide or enolate.
_PATTERNS = (
    ("amide", "[NX3+0]-[CX3+0]=[OX1+0]"),
    ("amide", "[OX1-]-[CX3+0]=[NX3+]"),
    ("carboxylate", "[OX1-]-[CX3+0]=[OX1+0]"),
    ("nitro", "[OX1-]-[NX3+;$([N+]-[#6])]=[OX1+0]"),
    ("enolate", "[CX3-]-[CX3+0]=[OX1+0]"),
    ("enolate", "[OX1-]-[CX3+0]=[CX3+0]"),
    ("allylic cation", "[CX3+]-[CX3+0]=[CX3+0]"),
    ("allylic anion", "[CX3-]-[CX3+0]=[CX3+0]"),
)


def _same_inventory(first, second):
    """Check each nucleus and its hydrogens, not just the overall formula."""
    def inventory(mol):
        return [(a.GetAtomicNum(), a.GetIsotope(), a.GetTotalNumHs(),
                 a.GetNumRadicalElectrons(), a.GetChiralTag()) for a in mol.GetAtoms()]

    return (Chem.GetFormalCharge(first) == Chem.GetFormalCharge(second)
            and inventory(first) == inventory(second)
            and [b.GetStereo() for b in first.GetBonds()] ==
            [b.GetStereo() for b in second.GetBonds()])


def _unmapped_smiles(mol):
    copy = Chem.Mol(mol)
    for atom in copy.GetAtoms():
        atom.SetAtomMapNum(0)
    return Chem.MolToSmiles(copy)


def _weight(group, mol, other, a, c):
    if group == "amide":
        major = 1 if mol.GetAtomWithIdx(a).GetAtomicNum() == 7 else 2
        return (f"The neutral amide (drawing {major}) is the major contributor: both give "
                "full octets, but only the other separates charge (N+ and O-). "
                "The C-N bond has partial double-bond character and restricted rotation.")
    if group == "enolate":
        major = 1 if mol.GetAtomWithIdx(a).GetAtomicNum() == 8 else 2
        return (f"For this simple enolate the O- form (drawing {major}) is usually the major "
                "contributor: both have full octets, but oxygen is more electronegative "
                "than carbon. This alone does not predict the site of reaction.")
    if group in ("carboxylate", "nitro"):
        return ("The negative charge shifts between the two oxygens. These contributors "
                "are equivalent in the isolated group: either oxygen can carry the same "
                "charge with all octets filled.")
    if _unmapped_smiles(mol) == _unmapped_smiles(other):
        return "The contributors are equivalent: exchanging the allylic ends gives the same structure."
    first, second = (mol.GetAtomWithIdx(i).GetTotalNumHs(includeNeighbors=True) for i in (a, c))
    if first == second:
        return "The charged carbons have equal substitution; that alone cannot rank the contributors."
    positive = group == "allylic cation"
    major = 1 if (first < second) == positive else 2
    effect = ("alkyl donation stabilizes the more substituted positive carbon" if positive else
              "the less substituted negative carbon receives less electron density from alkyl groups")
    return (f"By the simple alkyl substitution rule, drawing {major} is favored because "
            f"{effect}. Alkene substitution can also affect the balance.")


def _resonance_reasoning(mol):
    """Return an explanation and [input copy, shifted copy] for one simple site."""
    if mol is None or len(Chem.GetMolFrags(mol)) != 1 or any(
            atom.GetNumRadicalElectrons() for atom in mol.GetAtoms()):
        return None
    matches = [(group, site) for group, pattern in _PATTERNS
               for site in mol.GetSubstructMatches(Chem.MolFromSmarts(pattern), maxMatches=2)]
    if len(matches) != 1:
        return None
    group, site = matches[0]
    a, b, c = site
    atoms = [mol.GetAtomWithIdx(i) for i in site]
    if any(atom.GetChiralTag() != Chem.ChiralType.CHI_UNSPECIFIED for atom in atoms):
        return None
    if mol.GetBondBetweenAtoms(b, c).GetStereo() != Chem.BondStereo.STEREONONE:
        return None
    # Exclude additional charged sites, competing conjugation, heteroatom
    # substituents (e.g. carbamates) and constrained bridgehead donors.
    if any(atom.GetFormalCharge() for atom in mol.GetAtoms() if atom.GetIdx() not in site):
        return None
    if any(atom.IsInRing() and mol.GetRingInfo().NumAtomRings(atom.GetIdx()) > 1 for atom in atoms):
        return None
    for atom in atoms:
        for neighbor in atom.GetNeighbors():
            if neighbor.GetIdx() in site or neighbor.GetAtomicNum() == 1:
                continue
            if neighbor.GetAtomicNum() != 6:
                return None
            if group in ("enolate", "amide") or group.startswith("allylic"):
                if neighbor.GetHybridization() != Chem.HybridizationType.SP3:
                    return None
    if group.startswith("allylic") and any(atom.GetAtomicNum() not in (1, 6) for atom in mol.GetAtoms()):
        return None
    if group in ("nitro", "carboxylate") and atoms[0].GetIsotope() != atoms[2].GetIsotope():
        return None

    other = Chem.Mol(mol)
    other.GetBondBetweenAtoms(a, b).SetBondType(Chem.BondType.DOUBLE)
    other.GetBondBetweenAtoms(b, c).SetBondType(Chem.BondType.SINGLE)
    cation = group == "allylic cation"
    delta = -1 if cation else 1
    other.GetAtomWithIdx(a).SetFormalCharge(atoms[0].GetFormalCharge() + delta)
    other.GetAtomWithIdx(c).SetFormalCharge(atoms[2].GetFormalCharge() - delta)
    if Chem.SanitizeMol(other, catchErrors=True):
        return None
    Chem.AssignStereochemistry(other, cleanIt=True, force=True)
    if not _same_inventory(mol, other):
        return None

    if cation:
        flow = f"Move the {b}={c} pi pair to form {a}={b}. The positive charge shifts to atom {c}."
    else:
        donor = str(a) if group == "allylic anion" else f"atom {a}"
        flow = (f"Use a lone pair on {donor} to form {a}={b} while moving the {b}={c} "
                f"pi pair onto atom {c} as a lone pair.")
    text = (f"Resonance in the {group}: drawing 1 to drawing 2 (zero-based atom indices). "
            f"{flow} Atoms, including H, and net charge stay fixed. "
            + _weight(group, mol, other, a, c))
    return text, [Chem.Mol(mol), other]
