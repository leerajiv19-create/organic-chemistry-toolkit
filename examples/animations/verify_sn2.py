"""Export a checked, single-step electron ledger for the optional Manim scene."""
import json
from pathlib import Path

from rdkit import Chem
import organic_chemistry_toolkit as octk


def _geometry(product):
    # Map numbers, not serialization order. The viewer is on the positive z side.
    sign = 1 if product else -1
    coords = {1: (sign, 2, 0), 2: (0, 0, 0), 3: (2, 0, 0),
              4: (sign, -1, -1.6), 5: (2*sign, -2, -1.6),
              6: (-2, 0, 0), 7: (-3.5, 0, 0)}
    coords[3 if product else 6] = (4 if product else -4, 0, 0)
    if not product:
        coords[7] = (-5.5, 0, 0)
    return coords


def _verify(mapped, product):
    mol = Chem.MolFromSmiles(mapped)
    expected = Chem.MolToSmiles(mol)
    coords = _geometry(product)
    assert {a.GetAtomMapNum() for a in mol.GetAtoms()} == set(coords)
    conf = Chem.Conformer(mol.GetNumAtoms())
    conf.Set3D(True)
    for a in mol.GetAtoms():
        conf.SetAtomPosition(a.GetIdx(), coords[a.GetAtomMapNum()])
    Chem.RemoveStereochemistry(mol)
    mol.AddConformer(conf)
    Chem.AssignStereochemistryFrom3D(mol)
    assert Chem.MolToSmiles(mol) == expected
    center, = (a.GetIdx() for a in mol.GetAtoms() if a.GetAtomMapNum() == 2)
    for atom in mol.GetAtoms():
        atom.SetAtomMapNum(0)
    assert Chem.FindMolChiralCenters(mol, useLegacyImplementation=False) == [
        (center, "R" if product else "S")]
    return coords


if __name__ == "__main__":
    assert __debug__
    result = octk.generate_mechanism("C[C@H](Br)CC", "NaCN", "DMSO", show=False)
    row, = result["steps"].itertuples()
    assert row.mechanism == "SN2" and row.verified and row.independent_electrons == "pass"
    assert row.transfers == [(5, (5, 1)), ((1, 2), 2)] and row.electrons_per_arrow == 2
    assert row.before == "CC[C@H](C)Br.[C-]#N" and row.after == "CC[C@@H](C)C#N.[Br-]"
    assert octk.check_balance(row.before.split("."), row.after.split("."), isotope_aware=True)["balanced"]
    data = {"start": _verify(row.mapped_before, False), "finish": _verify(row.mapped_after, True),
            "before": row.mapped_before, "after": row.mapped_after, "transfers": row.transfers}
    Path(__file__).with_name("sn2.json").write_text(json.dumps(data, indent=2) + "\n", encoding="utf8")
