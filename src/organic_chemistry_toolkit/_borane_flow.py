"""Representative three-alkene hydroboration and alkaline peroxide workup."""

from rdkit import Chem

from ._carbonyl_flow import _Replay
from .planning import _stereospecific_alkene_addition


def _borane_path(m, row, face=0):
    labeled = row.template == "alkene hydration with BD3 oxidation"
    if ((not labeled and row.template not in {"terminal alkene hydroboration", "internal alkene hydroboration"})
            or len(row.products) != 1 or len(Chem.GetMolFrags(m)) != 1
            or any(a.GetAtomicNum() != 6 or a.GetFormalCharge() or a.GetNumRadicalElectrons()
                   or a.GetIsotope() for a in m.GetAtoms())
            or sum(b.GetBondType() not in (Chem.BondType.SINGLE, Chem.BondType.AROMATIC)
                   for b in m.GetBonds()) != 1):
        raise ValueError("Requires a single hydrocarbon alkene without other nonaromatic pi bonds.")
    substrate = m
    if labeled:
        a, b, _, _ = row.changes["bond_order_changes"][0]
        # The original H is a different ligand from incoming D. Give it a
        # stable index before adding the new bond, including for internal alkenes.
        m = Chem.AddHs(m, onlyOnAtoms=[b])
    else:
        a, b = (row.sites[i][1] for i in (1, 2))
    bond = m.GetBondBetweenAtoms(a, b)
    if not bond or bond.GetBondType() != Chem.BondType.DOUBLE:
        raise ValueError("Expected a mapped alkene.")
    # Track three identical additions rather than silently replacing the remaining
    # B–H bonds with alkyl groups before oxidation. Workup species enter later.
    n = m.GetNumAtoms()
    boron = 3*n
    donor = "[B]([2H])([2H])[2H]" if labeled else "[BH3]"
    isotope = "D" if labeled else "H"
    extra = Chem.MolFromSmiles(donor + ".[O-]O.[O-]O.[O-]O.O.O.O")
    start = Chem.CombineMols(Chem.CombineMols(m, m), Chem.CombineMols(m, extra))
    peroxide = boron + (4 if labeled else 1)
    waters = list(range(peroxide+6, peroxide+9))
    path = _Replay(start, [boron, *waters])
    for i in range(3):
        carbon, other = a+i*n, b+i*n
        h = path.hydrogen(boron)
        path.step(f"Syn addition {i+1}: the pi bond donates to B as the B–{isotope} pair forms "
                  f"C[{other}]–{isotope} on the same face; no free carbocation",
                  ((other, carbon), (carbon, boron), .35), ((boron, h), (h, other), -.35))
        path.state.GetBondBetweenAtoms(carbon, other).SetStereo(Chem.BondStereo.STEREONONE)
        if not i:
            # Only the first alkene has reacted. Enumerate allowed syn faces
            # before selecting a path; the other copies have identical atom order.
            mapped = Chem.Mol(path.state)
            for j in range(n):
                atom = mapped.GetAtomWithIdx(j)
                atom.ClearProp("old_mapno")
                atom.SetIntProp("react_atom_idx", j)
            for slot, j in enumerate((a, b), 1):
                mapped.GetAtomWithIdx(j).SetIntProp("old_mapno", slot)
            faces = _stereospecific_alkene_addition(m, mapped, atomic_num=(5, 1), anti=False)
        for j in (a, b):
            path.state.GetAtomWithIdx(j+i*n).SetChiralTag(faces[face].GetAtomWithIdx(j).GetChiralTag())

    # The last ligand on each reacting carbon is B. Migrating that bond
    # replaces it with O in the same neighbor slot, hence spatial retention.
    for i in range(3):
        carbon, oxygen = a+i*n, peroxide+2*i
        path.step(f"Oxidation {i+1}: hydroperoxide anion donates a lone pair to electron-poor boron",
                  (oxygen, (oxygen, boron), .35))
        path.step(f"C[{carbon}] migrates from B to O with retention as the O–O bond "
                  "cleaves to expel hydroxide",
                  ((boron, carbon), (carbon, oxygen), .35), ((oxygen, oxygen+1), oxygen+1, -.35))
    for i, water in enumerate(waters):
        h, oxygen = path.hydrogen(water), peroxide+2*i
        path.step(f"Net hydrolysis {i+1}: release the alcohol by cleaving B–O, retaining C–O",
                  (water, (water, boron), .35), ((boron, oxygen), oxygen, -.35),
                  (oxygen, (oxygen, h), .35), ((water, h), water, -.35))

    target, = row.products
    extras = [target, target, "OB(O)O"] + ["[OH-]"]*3
    if not path.matches(target, extras):
        if face == 0 and len(faces) == 2:
            return _borane_path(substrate, row, face=1)
        raise ValueError("Syn addition and retention do not give the selected product.")
    return path.steps
