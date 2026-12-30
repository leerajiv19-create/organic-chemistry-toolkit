"""Atom maps track identity; they must not determine ligand priority."""

import pandas as pd
import pytest
from rdkit import Chem

from organic_chemistry_toolkit import assign_ez, assign_rs, cip_priority


ACID = "[CH3:99][C@H:2]([OH:1])[C:3](=[O:4])[OH:5]"
ALKENE = r"[CH3:1]/[CH:2]=[C:3](\[CH3:99])[CH2:4][CH3:5]"


@pytest.mark.parametrize("maps", [None, (1, 99, 5, 4, 3, 2), (5, 4, 3, 2, 1, 99)])
def test_map_permutations(maps):
    acid = Chem.MolFromSmiles(ACID)
    alkene = Chem.MolFromSmiles(ALKENE)
    if maps:
        for mol in (acid, alkene):
            for atom, number in zip(mol.GetAtoms(), maps):
                atom.SetAtomMapNum(number)
    originals = [Chem.MolToSmiles(mol) for mol in (acid, alkene)]

    expected = cip_priority("C[C@H](O)C(=O)O", 1)
    assert expected.atom.tolist() == [2, 3, 0, 9]
    pd.testing.assert_frame_equal(cip_priority(acid, 1), expected)
    center = assign_rs(acid)[1]
    assert center["configuration"] == "S"
    pd.testing.assert_frame_equal(center["ligands"], expected)

    row = assign_ez(alkene).iloc[0]
    assert row.bond == (1, 2)
    assert row.high_priority_atoms == [0, 4]
    assert (row.configuration, row.relationship) == ("E", "opposite sides")
    assert [Chem.MolToSmiles(mol) for mol in (acid, alkene)] == originals


def test_reversed_atom_indices_and_mirror():
    acid = Chem.RenumberAtoms(Chem.MolFromSmiles(ACID.replace("@", "@@")), list(reversed(range(6))))
    center = assign_rs(acid)[4]
    assert center["configuration"] == "R"
    assert center["ligands"].atom.tolist()[:3] == [3, 2, 5]
    alkene = Chem.RenumberAtoms(Chem.MolFromSmiles(ALKENE), list(reversed(range(6))))
    row = assign_ez(alkene).iloc[0]
    assert dict(zip(row.bond, row.high_priority_atoms)) == {4: 5, 3: 1}
    assert row.configuration == "E"


def test_real_isotope_breaks_map_only_tie():
    symmetric = "[CH3:99][C@H](O)[CH3:1]"
    assert not assign_rs(symmetric)
    assert cip_priority(symmetric, 1).priority.tolist() == [1, 2, 2, 3]
    labeled = symmetric.replace("[CH3:1]", "[13CH3:1]")
    ligands = assign_rs(labeled)[1]["ligands"]
    assert ligands.atom.tolist()[:3] == [2, 3, 0]
    assert ligands.isotope.tolist() == [0, 13, 0, 0]


def test_planar_carbonyl_also_gets_ligand_ranks():
    plain = cip_priority("CCC=O", 2)
    assert plain.atom.tolist()[:2] == [3, 1]
    pd.testing.assert_frame_equal(cip_priority("[CH3:1][CH2:99][CH:3]=[O:2]", 2), plain)
