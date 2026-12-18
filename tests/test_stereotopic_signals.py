"""Changing an entire arm or the opposite alkene substituents changes signal symmetry."""

import pytest
from rdkit import Chem

from organic_chemistry_toolkit import (
    carbon_nmr,
    hydrogen_nmr,
    predict_c_nmr,
    predict_h_nmr,
)


def test_diagrams_report_same_face_counts_without_false_assignments(capsys):
    hydrogen_nmr("CCC1CCC1")
    text = capsys.readouterr().out
    assert "hydrogen environments: 7" in text and "possible assignments" in text
    carbon_nmr("CCC(CC)=CC")
    text = capsys.readouterr().out
    assert "carbon environments: 7" in text and "possible assignments" in text


@pytest.mark.parametrize("s,integrals,carbons", [
    ("C[C@H](O)CC", [1, 1, 1, 1, 3, 3], 4),
    ("C[C@@H](Cl)CC", [1, 1, 1, 3, 3], 4),
    ("CCC1CCC1", [1, 1, 1, 2, 2, 2, 3], 5),
    ("CC1(C)CCC1", [2, 4, 6], 4),
    ("C[C@H]1[C@@H](C)CC1", [2, 2, 2, 6], 3),
    ("C[C@H]1[C@H](C)CC1", [2, 2, 2, 6], 3),
    ("C[C@H]1C[C@@H](C)CCC1", [1, 1, 1, 1, 2, 2, 2, 6], 5),
    ("C[C@H]1C[C@H](C)CCC1", [2, 2, 2, 2, 2, 6], 5),
    ("C=Cc1ccccc1", [1, 1, 1, 1, 2, 2], 6),
    ("C=CC(=O)OCC", [1, 1, 1, 2, 3], 5),
    ("C=C(C)C", [2, 6], 3),
])
def test_ring_and_vinyl_faces_survive_renumbering(s, integrals, carbons):
    mol = Chem.MolFromSmiles(s)
    for probe in (mol, Chem.RenumberAtoms(mol, list(reversed(range(mol.GetNumAtoms()))))):
        assert sorted(predict_h_nmr(probe).H) == integrals
        assert len(predict_c_nmr(probe)) == carbons


def test_symmetric_vinyl_protons_and_ambiguous_terminal_coupling():
    assert sorted(zip(predict_h_nmr("C/C=C/C").H, predict_h_nmr("C/C=C/C").splitting)) == [(2, "q"), (6, "d")]
    with pytest.raises(ValueError, match="face"):
        predict_h_nmr("C=CC", couplings=[(0, 1, 10)])


@pytest.mark.parametrize("s,expected", [
    ("CCC(CC)=CC", 7), ("C=C(CC)CC", 4), ("CC(C)=C(C)C", 2),
    ("N#CC(C#N)=CC", 5), ("CC(C)[C@H](O)C", 5), ("CC(C)C(O)C", 4),
    ("CC(C)(C)[C@H](O)C", 4), ("CCC(Cl)CC", 3),
])
def test_arm_symmetry_and_conserved_integrals(s, expected):
    mol = Chem.MolFromSmiles(s)
    for smiles in (s, Chem.MolToSmiles(mol, rootedAtAtom=mol.GetNumAtoms()-1)):
        carbons = predict_c_nmr(smiles)
        assert len(carbons) == expected
        assert carbons.C.sum() == sum(a.GetAtomicNum() == 6 for a in mol.GetAtoms())
        assert predict_h_nmr(smiles).H.sum() == sum(a.GetTotalNumHs() for a in mol.GetAtoms())


def test_symmetric_ch2_arms_differ_from_identical_methyl_arms():
    assert sorted(predict_h_nmr("CCC(Br)CC").H) == [1, 2, 2, 6]
    assert sorted(predict_h_nmr("CC(Br)C").H) == [1, 6]
    assert sorted(predict_h_nmr("CCC(CC)(CC)Cl").H) == [6, 9]
