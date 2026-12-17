"""Local stereochemistry for terminal alkenol bromocyclizations."""

from rdkit import Chem


_CLOSURES = {
    f"{size}-membered bromoetherification": Chem.MolFromSmarts(
        f"[O;X2;r{size}]@[CH;r{size}]-[CH2;!R]-Br"
    )
    for size in (5, 6)
}


def _variants(rx, products, trace):
    """Assign only the ring CH; the terminal CH2Br is not stereogenic."""
    pattern = _CLOSURES.get(rx)
    if pattern is None or len(products) != 1:
        return []
    mol = Chem.MolFromSmiles(products[0])
    if mol is None:
        return []
    sites = trace.get("template_sites", {})
    if not {1, 2, 7} <= sites.keys() or not trace.get("product_origins"):
        return []
    origins = trace["product_origins"][0]
    if len(origins) != mol.GetNumAtoms():
        return []
    for oxygen, center, terminal, _ in mol.GetSubstructMatches(pattern):
        if (origins[oxygen], origins[center], origins[terminal]) != (sites[1], sites[2], sites[7]):
            continue
        if not any(s.type == Chem.StereoType.Atom_Tetrahedral and s.centeredOn == center
                   and s.specified == Chem.StereoSpecified.Unspecified
                   for s in Chem.FindPotentialStereo(mol)):
            return []
        variants = set()
        for tag in (Chem.ChiralType.CHI_TETRAHEDRAL_CW, Chem.ChiralType.CHI_TETRAHEDRAL_CCW):
            mol.GetAtomWithIdx(center).SetChiralTag(tag)
            variants.add(Chem.MolToSmiles(mol))
        return sorted(variants) if len(variants) == 2 else []
    return []
