"""Local ester hypotheses on H-expanded mixtures. No implicit acid or solvent."""

from rdkit import Chem

_AMMONOLYSIS = "ester ammonolysis with explicit ammonia"


def _families():
    yield (
        _AMMONOLYSIS,
        "[#6:1]-[CX3;+0:2](=[O:3])-!@[O;X2;+0:4]-[CH3,CH2,CH;X4:5].[NH3;D0;+0:6]"
        ">>[*:1]-[C:2](=[O:3])-[NH2:6].[OH:4]-[*:5]",
        None,
        "Excess ammonia, warm as needed. One NH3 supplies the amide nitrogen. "
        "Compare ester hydrolysis in water. The checked proton transfer is formal; "
        "solvent or ammonia may relay the proton. With N-Boc protection, "
        "use mild conditions and check that the carbamate survives.",
        ("CC(=O)OCC", "N"), ("CC(N)=O", "CCO"),
    )


def _restrictions():
    acyl = "[C;!$(C([NH][#6])[NH][#6]);!$(C(N)(=O)OC([CH3])([CH3])[CH3])]=O"
    return {_AMMONOLYSIS: {
        # A disubstituted urea is resonance-deactivated at both nitrogens
        # and lacks the ester alkoxide leaving group. Still require replay.
        "competing acyl group or carbonyl": acyl + "." + acyl,
        "free amine or thiol": "[$([NX3;H1,H2;!$([NH]([#6])C(=O)[NH][#6]);"
                               "!$([NH]([#6])C(=O)OC([CH3])([CH3])[CH3])]),$([SH])]",
        "alkyl or sulfonyl halide": "[$([CX4][Cl,Br,I]),$(S(=O)(=O)[Cl,Br])]",
        "epoxide or conjugate acceptor": "[$([O;r3]),$(C=C-C=O)]",
    }}


def _verified_ammonolysis(smiles):
    """Only accept mapped net edits found by independent mixture search and replay."""
    from ._path_review import _review_search

    try:
        report = _review_search(smiles, 3, 80)
    except ValueError:
        return set()
    if report["truncated"]:
        return set()
    return {tuple(sorted(path["smiles"].split("."))) for path in report["paths"]
            if [step["kind"] for step in path["steps"]] == [
                "carbonyl addition", "carbonyl reformation", "proton transfer"]}


def _alkyl(atom):
    return atom.GetAtomicNum() == 6 and atom.GetDegree() == 4 and not atom.GetFormalCharge()


def _amine(atom, center=None):
    # Require a transferable H, excluding tertiary amines and amide-like N.
    others = [a for a in atom.GetNeighbors() if a.GetIdx() != center]
    return (atom.GetAtomicNum() == 7 and atom.GetFormalCharge() == int(center is not None)
            and len(others) == 3 and any(a.GetAtomicNum() == 1 for a in others)
            and all(a.GetAtomicNum() == 1 or _alkyl(a) for a in others))


def _oxygen(atom, charge, hydrogens):
    return (atom.GetAtomicNum() == 8 and atom.GetFormalCharge() == charge
            and sum(a.GetAtomicNum() == 1 for a in atom.GetNeighbors()) == hydrogens)


def _alkoxy(atom, center):
    charge = atom.GetFormalCharge()
    return (charge in (0, 1) and _oxygen(atom, charge, charge)
            and any(_alkyl(a) for a in atom.GetNeighbors() if a.GetIdx() != center))


def _acyl_moves(mol):
    """Add hydroxide, ammonia/alkylamine or water (only to activated C=OH+).

    Base/amine collapse gives the acid or N-protonated amide and alkoxide;
    proton transfer is a separate search edge. In acid the leaving O must
    already carry H and depart as alcohol. No attack-face assignment.
    """
    fragments = {i: f for f, ids in enumerate(Chem.GetMolFrags(mol)) for i in ids}
    for carbon in mol.GetAtoms():
        if (carbon.GetAtomicNum() != 6 or carbon.GetFormalCharge() or carbon.IsInRing()
                or carbon.GetDegree() not in (3, 4)):
            continue
        i = carbon.GetIdx()
        ligands = [a for a in carbon.GetNeighbors() if a.GetAtomicNum() not in (1, 6)]
        if len(ligands) != carbon.GetDegree() - 1:
            continue
        for leaving in ligands:
            x = leaving.GetIdx()
            if not _alkoxy(leaving, i):
                continue
            for oxygen in ligands:
                o = oxygen.GetIdx()
                if o == x or oxygen.GetAtomicNum() != 8:
                    continue
                if len(ligands) == 2:
                    bond = mol.GetBondBetweenAtoms(i, o)
                    if leaving.GetFormalCharge() or bond.GetBondType() != Chem.BondType.DOUBLE:
                        continue
                    for donor in mol.GetAtoms():
                        n = donor.GetIdx()
                        if fragments[i] == fragments[n]:
                            continue
                        if ((_oxygen(oxygen, 0, 0) and (_oxygen(donor, -1, 1) or _amine(donor)))
                                or (_oxygen(oxygen, 1, 1) and _oxygen(donor, 0, 2))):
                            yield "carbonyl addition", [(n, (n, i)), ((i, o), o)]
                else:
                    other, = (a for a in ligands if a.GetIdx() not in (o, x))
                    if leaving.GetFormalCharge():
                        allowed = _oxygen(oxygen, 0, 1) and _oxygen(other, 0, 1)
                    else:
                        allowed = _oxygen(oxygen, -1, 0) and (
                            _oxygen(other, 0, 1) or _amine(other, i))
                    if allowed:
                        yield "carbonyl reformation", [(o, (o, i)), ((i, x), x)]


# Independent review: match the local environment in the indexed snapshot,
# not a regenerated move list. Explicit H includes isotope-labelled protons.
_ESTER = Chem.MolFromSmarts("[C;X3;R0;+0](=[O;+0])(-[O;X2;+0]-[C;X4;+0])-[#6,#1]")
_ACTIVE = Chem.MolFromSmarts("[C;X3;R0;+0](=[O+]-[#1])(-[O;X2;+0]-[C;X4;+0])-[#6,#1]")
_NU = Chem.MolFromSmarts("[$([O-;X1]-[#1]),$([N;X3;+0;!$(*~[!#1;!$([C;X4;+0])])]-[#1])]")
_WATER = Chem.MolFromSmarts("[O;X2;+0](-[#1])-[#1]")
_BASIC = Chem.MolFromSmarts(
    "[C;X4;R0;+0](-[O-;X1])(-[O;X2;+0]-[C;X4;+0])(-[#6,#1])"
    "-[$([O;X2;+0]-[#1]),$([N+;X4;!$(*~[!#1;!$([C;X4;+0])])]-[#1])]")
_ACID = Chem.MolFromSmarts(
    "[C;X4;R0;+0](-[O;X2;+0]-[#1])(-[O+;X3](-[#1])-[C;X4;+0])(-[#6,#1])-[O;X2;+0]-[#1]")


_CHLOROFORMATE = Chem.MolFromSmarts("[CX3;+0](=[O;D1;+0])(-[Cl;D1;+0])-O-[CX4;!H0]")
_PHENOL_O = Chem.MolFromSmarts("[O;X2;+0](-[#1])-c1ccccc1")


def _review_acyl(atoms, kind, first, second):
    """Review both carbonyl labels; leave legacy ketone/halide scope intact."""
    n, i = first["target"]
    x = second["target"]
    if first["source"] != n or second["source"] != [i, x] or len({n, i, x}) != 3:
        raise ValueError("Expected two carbonyl arrows at the same center.")
    center = atoms[i]
    mol = center.GetOwningMol()
    if center.GetAtomicNum() != 6:
        raise ValueError("Expected a carbonyl carbon.")
    if kind == "carbonyl addition":
        if atoms[x].GetAtomicNum() != 8:
            raise ValueError("Expected a carbonyl oxygen.")
        if all(a.GetAtomMapNum()-1 == x or a.GetAtomicNum() in (1, 6, 17, 35)
               for a in center.GetNeighbors()):
            return
        if not Chem.GetShortestPath(mol, center.GetIdx(), atoms[n].GetIdx()):
            for ester, donor in ((_ESTER, _NU), (_ACTIVE, _WATER), (_CHLOROFORMATE, _PHENOL_O)):
                if (any(m[:2] == (center.GetIdx(), atoms[x].GetIdx())
                        for m in mol.GetSubstructMatches(ester))
                        and any(m[0] == atoms[n].GetIdx() for m in mol.GetSubstructMatches(donor))):
                    return
        raise ValueError("Expected an ester and a compatible explicit nucleophile.")
    if atoms[x].GetAtomicNum() in (17, 35, 53):
        if atoms[n].GetAtomicNum() == 8 and atoms[n].GetFormalCharge() == -1:
            return
    else:
        for query, slot in ((_BASIC, 2), (_ACID, 3)):
            for match in mol.GetSubstructMatches(query, uniquify=False):
                if (match[0], match[1], match[slot]) == (
                        center.GetIdx(), atoms[n].GetIdx(), atoms[x].GetIdx()):
                    return
    raise ValueError("Expected a tetrahedral intermediate with a supported leaving group.")
