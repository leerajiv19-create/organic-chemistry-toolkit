"""Alcoholysis of a single O-acetyl group alongside a solvent-matched ester."""

from rdkit import Chem


_MEDIA = {
    "methanolic acetate deprotection": ("methanol", "C", "[0CH3]"),
    "ethanolic acetate deprotection": ("ethanol", "CC", "[0CH2]-[0CH3]"),
}
_ESTER = Chem.MolFromSmarts("[CX3](=O)[OX2H0]")
_ACETATE = Chem.MolFromSmarts("[CH3]-C(=O)-!@[OX2]-[CX4;H1,H2]")
_MATCHING = {
    name: Chem.MolFromSmarts("[#6]-[CX3](=O)-!@[0OX2]-" + arm)
    for name, (_, _, arm) in _MEDIA.items()
}


def _mixed_acetate(mol):
    return mol.HasSubstructMatch(_ACETATE) and len(mol.GetSubstructMatches(_ESTER, maxMatches=2)) == 2


def _compatible(mol, name):
    # Exchange on an ordinary ester is invisible only with the same, unlabelled
    # solvent. Do not silently exchange an isotope or open a lactone.
    acetates = mol.GetSubstructMatches(_ACETATE)
    if len(acetates) != 1:
        return False
    removable = acetates[0][1]
    retained = {c for c, _, _ in mol.GetSubstructMatches(_ESTER)} - {removable}
    if not retained:
        return False
    oxygen = acetates[0][3]
    for carbon in retained:
        path = Chem.GetShortestPath(mol, oxygen, carbon)
        # Include fused lactones (e.g. an ortho hydroxymethyl benzoate).
        # A path around three aromatic atoms would require a short bridge.
        if not path or (len(path) in (5, 6) and sum(
                mol.GetAtomWithIdx(i).GetIsAromatic() for i in path) <= 2):
            return False
    matches = {m[1] for m in mol.GetSubstructMatches(_MATCHING[name])}
    return retained <= matches


def _families():
    for name, (solvent, alkyl, _) in _MEDIA.items():
        yield (
            name,
            "[CX4;H1,H2;+0;!$(C(-O)-[!#6;!#1]):1]-[OX2;+0:2]-!@[CX3:3](=[O:4])-[CH3:5]"
            ">>[C:1]-[OH:2].[C:3](=[O:4])(-[CH3:5])O" + alkyl,
            None,
            f"Catalytic sodium alkoxide in excess dry {solvent} (matching alkoxide), "
            "then neutralize promptly. Acyl exchange releases the alcohol. Solvent "
            "supplies the new alkoxy group of the acetate coproduct. Exchange on the "
            "other ester gives the same structure, not proof of atom retention. Avoid aqueous hydrolysis; check "
            "cyclization and epimerization separately.",
            (alkyl + "OC(=O)c1ccc(COC(C)=O)cc1",),
            (alkyl + "OC(=O)c1ccc(CO)cc1", alkyl + "OC(C)=O"),
        )


def _restrictions():
    return {name: {
        "other nucleophile or acid": "[OH,SH,NH,NH2,nH,O-,S-,N-]",
        "reactive acyl or sulfonyl derivative": "[C,S](=O)[Cl,Br,F,S]",
        "alkyl halide or epoxide": "[$([CX4][Cl,Br,I]),$([O;r3])]",
        "aldehyde or ketone": "[$([CH]=O),$([#6]C(=O)[#6])]",
        "conjugate acceptor": "C=C-C(=O)",
        "substituted enolizable methine": "[CH;X4]-C(=O)",
        "isotopic hydrogen": "[#1;!0*]",
    } for name in _MEDIA}
