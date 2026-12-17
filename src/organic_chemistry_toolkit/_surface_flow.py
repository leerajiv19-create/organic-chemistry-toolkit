"""Net surface hydrogenation checks, separate from electron-pair replay."""

from rdkit import Chem

from .planning import _stereospecific_alkene_addition


def _surface_path(m, row):
    """Verify a Pd/C or Pt/C alkene candidate from the substrate and site map."""
    from .electron_flow import _inventory

    if (row.mechanism != "hydrogenation" or row.template != "alkene hydrogenation"
            or set(row.sites) != {1, 2} or len(row.products) != 1):
        raise ValueError("Expected one product of mapped alkene hydrogenation.")
    (first, a), (second, b) = row.sites[1], row.sites[2]
    if (first != 0 or second != 0 or a == b
            or not all(0 <= i < m.GetNumAtoms() and m.GetAtomWithIdx(i).GetAtomicNum() == 6
                       for i in (a, b))):
        raise ValueError("Both mapped sites must be substrate carbons.")
    bond = m.GetBondBetweenAtoms(a, b)
    if not bond or bond.GetBondType() != Chem.BondType.DOUBLE:
        raise ValueError("The mapped carbons must share a C=C bond.")

    # Keep the original atom and neighbor order, including at remote stereocenters.
    net = Chem.Mol(m)
    reduced = net.GetBondBetweenAtoms(a, b)
    reduced.SetBondType(Chem.BondType.SINGLE)
    reduced.SetStereo(Chem.BondStereo.STEREONONE)
    for atom in net.GetAtoms():
        atom.SetIntProp("react_atom_idx", atom.GetIdx())
        atom.ClearProp("old_mapno")
    for number, i in enumerate((a, b), 1):
        atom = net.GetAtomWithIdx(i)
        atom.SetIntProp("old_mapno", number)
        atom.SetNumExplicitHs(m.GetAtomWithIdx(i).GetTotalNumHs() + 1)
        atom.SetNoImplicit(True)
    Chem.SanitizeMol(net)
    if _inventory(net) != _inventory(Chem.CombineMols(m, Chem.MolFromSmiles("[H][H]"))):
        raise ValueError("Substrate plus H2 must balance atoms, charge and electrons.")

    # The helper leaves unresolved pairs unspecified for unknown starting E/Z.
    # Such a fallback cannot establish syn geometry, even for an unspecified target.
    faces = _stereospecific_alkene_addition(m, net, atomic_num=1, anti=False)
    if len(faces) == 1 and any(
        info.type == Chem.StereoType.Atom_Tetrahedral and info.centeredOn in (a, b)
        for info in Chem.FindPotentialStereo(net)
    ):
        raise ValueError("Starting alkene geometry is needed to verify syn addition.")
    expected = {Chem.MolToSmiles(face) for face in faces}
    target = Chem.MolFromSmiles(row.products[0])
    if target is None or Chem.MolToSmiles(target) not in expected:
        raise ValueError("The product does not match syn H2 addition with remote stereo retained.")

    return [
        "H2 adsorbs on the metal surface and splits into two surface-bound H atoms.",
        f"The alkene binds through its pi bond, exposing one face of C[{a}]=C[{b}] to the metal.",
        f"One H adds to C[{a}] and one to C[{b}] from that same face (syn addition).",
        f"The product leaves the surface with a single C[{a}]-C[{b}] bond. "
        "The net reaction consumes one H2 and conserves atoms and charge.",
    ]
