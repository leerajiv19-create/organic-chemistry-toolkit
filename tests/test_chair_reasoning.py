import pytest
from rdkit import Chem

from organic_chemistry_toolkit._chair_reasoning import _chair_reasoning


@pytest.mark.parametrize("smiles, relation, paired", [
    ("C[C@H]1[C@@H](C)CCCC1", "cis-1,2", False),
    ("C[C@H]1[C@H](C)CCCC1", "trans-1,2", True),
    ("C[C@H]1C[C@@H](C)CCC1", "cis-1,3", True),
    ("C[C@H]1C[C@H](C)CCC1", "trans-1,3", False),
    ("C[C@H]1CC[C@@H](C)CC1", "cis-1,4", False),
    ("C[C@H]1CC[C@H](C)CC1", "trans-1,4", True),
])
def test_dimethyl_chair_pairs(smiles, relation, paired):
    mol = Chem.MolFromSmiles(smiles)
    for variant in (mol, Chem.AddHs(mol), Chem.MolFromSmiles(Chem.MolToSmiles(mol))):
        text = _chair_reasoning(variant)
        assert text.startswith(relation)
        if paired:
            assert "both axial" in text and "favor the diequatorial" in text
        else:
            assert "axial and" in text and "equivalent" in text
            assert "diequatorial" not in text


def test_tert_butyl_preference_uses_input_indices_without_mutation():
    mol = Chem.MolFromSmiles("CC(C)(C)[C@H]1CC[C@@H](Br)CC1")
    before = mol.ToBinary()
    text = _chair_reasoning(mol)
    assert mol.ToBinary() == before
    assert "C4 axial and C7 equatorial, or C4 equatorial and C7 axial" in text
    assert "usually favor tert-butyl at C4 equatorial" in text
    reverse = Chem.RenumberAtoms(mol, list(reversed(range(mol.GetNumAtoms()))))
    text = _chair_reasoning(reverse)
    assert "cis-1,4" in text and "Br at C3" in text
    assert "usually favor tert-butyl at C6 equatorial" in text


def test_qualitative_comparison_does_not_force_close_calls():
    text = _chair_reasoning(Chem.MolFromSmiles("CC[C@H]1[C@@H](C)CCCC1"))
    assert "no specific chair" in text and "equivalent" not in text
    text = _chair_reasoning(Chem.MolFromSmiles("O[C@H]1[C@@H](C)CCCC1"))
    assert "usually favor methyl at C2 equatorial" in text


@pytest.mark.parametrize("smiles", [
    "CC1CCC(C)CC1", "C[C@H]1CC(C)CCC1", "CC1(C)CCCCC1", "CC1CCCCC1",
    "C[C@H]1C[C@H](C)CC1", "C[C@H]1C[C@H](C)COC1", "C[C@H]1C[C@H](C)C=CC1",
    "C[C@H]1C[C@H](C)CC(C)C1", "C[C@H]1C[C@H](C)C2CCCC2C1",
    "C[C@H]1C[C@H](C)CCC1.O", "C[C@H]1C[C@H](C)CCC1 |o1:1|",
    "CO[C@H]1C[C@H](C)CCC1",
])
def test_unsupported_or_ambiguous_chairs(smiles):
    mol = Chem.MolFromSmiles(smiles)
    assert mol is not None
    assert _chair_reasoning(mol) is None
