"""Electrophilic addition of molecular bromine or chlorine to an alkene."""

from rdkit import Chem

from .planning import _stereospecific_alkene_addition


def _dihalide_path(m, key, row):
    """Build the same-face bridge, then test backside opening against the candidate."""
    from .electron_flow import _donors, _transfer

    templates = {"Br2": "bromination", "Cl2": "alkene chlorination"}
    if (key not in templates or row.mechanism != "halogenation"
            or row.template != templates[key]):
        raise ValueError("Expected Br2 or Cl2 addition to an alkene.")
    (first, a), (second, b) = row.sites[1], row.sites[2]
    if (first != 0 or second != 0 or a == b
            or not all(0 <= i < m.GetNumAtoms() and m.GetAtomWithIdx(i).GetAtomicNum() == 6
                       for i in (a, b))):
        raise ValueError("Both alkene sites must be substrate carbons.")
    bond = m.GetBondBetweenAtoms(a, b)
    if not bond or bond.GetBondType() != Chem.BondType.DOUBLE:
        raise ValueError("The mapped sites must share a C=C bond.")

    x, halide = m.GetNumAtoms(), m.GetNumAtoms() + 1
    symbol = key[:-1]
    ion, nucleophile = ("bromonium", "Bromide") if key == "Br2" else ("chloronium", "Chloride")
    start = Chem.CombineMols(m, Chem.MolFromSmiles(_donors[key]))
    for atom in start.GetAtoms():
        atom.SetNumExplicitHs(atom.GetTotalNumHs())
        atom.SetNoImplicit(True)
    start.UpdatePropertyCache()
    close = (((a, b), (b, x), 0.35), ((x, halide), halide, -0.4), (x, (x, a), 0.35))
    opening = ((halide, (halide, a), 0.35), ((a, x), x, -0.4))
    bridge = _transfer(start, close)
    bridge.GetBondBetweenAtoms(a, b).SetStereo(Chem.BondStereo.STEREONONE)

    # Supply stable origins to the geometry helper. Both new bonds terminate
    # at the same atom, so use syn addition even though the net result is anti.
    mapped = Chem.Mol(bridge)
    for i in range(x):
        atom = mapped.GetAtomWithIdx(i)
        atom.SetIntProp("react_atom_idx", i)
        atom.ClearProp("old_mapno")
    for number, i in enumerate((a, b), 1):
        mapped.GetAtomWithIdx(i).SetIntProp("old_mapno", number)
    faces = _stereospecific_alkene_addition(
        m, mapped, atomic_num=bridge.GetAtomWithIdx(x).GetAtomicNum(), anti=False
    )
    for face in faces:
        for i in (a, b):
            bridge.GetAtomWithIdx(i).SetChiralTag(face.GetAtomWithIdx(i).GetChiralTag())
        product = _transfer(bridge, opening)
        # Both leaving and incoming ligands occupy the last neighbor slot.
        # Invert only the attacked carbon, independently of CIP priorities.
        product.GetAtomWithIdx(a).InvertChirality()
        Chem.AssignStereochemistry(product, cleanIt=True, force=True)
        if (Chem.MolToSmiles(Chem.RemoveHs(product)),) == tuple(row.products):
            return [
                (f"The pi pair attacks {symbol}[{x}]; {symbol}–{symbol} splits as a lone "
                 f"pair on {symbol}[{x}] closes the {ion} bridge", start, close, bridge),
                (f"{nucleophile} attacks C[{a}] opposite the bridge; the C–{symbol} "
                 f"bond returns its pair to {symbol}[{x}], giving anti addition",
                 bridge, opening, product),
            ]
    raise ValueError("Anti opening of the halonium ion does not give the predicted stereoisomer.")
