import pytest
from rdkit import Chem

from organic_chemistry_toolkit._ir_evidence import IR_FEATURES, _ir_absences


@pytest.mark.parametrize("key, example, control", [
    ("terminal_alkene", "C=CCCO", "CCCCO"),
    ("terminal_alkene", "CCC=C", "CC=CC"),
    ("terminal_alkene", "C=CC", "C=C(C)C"),  # different out-of-plane pattern
    ("aromatic", "O=CCc1ccccc1", "CCC(C)C=O"),
    ("aromatic", "c1ccccc1", "C1=CC=CCC1"),
    ("carbonyl", "CC(=O)N", "CC(=O)[O-]"),
    ("broad_oh", "Oc1ccccc1", "COC"),
    ("broad_oh", "CC(=O)O", "CC(=O)OC"),
    ("nitrile", "CC#N", "CC#C"),
    ("terminal_alkyne", "CC#C", "CC#CC"),
    ("aldehyde_ch", "CC=O", "OC=O"),
    ("nh", "CNC", "CN(C)C"),
    ("nh", "CC(=O)N", "CC(=O)N(C)C"),
])
def test_diagnostic_scope(key, example, control):
    assert IR_FEATURES[key]
    row = _ir_absences(example, [key]).iloc[0]
    assert row.feature == key and row.atoms and row.reason and "cm⁻¹" in row.region
    assert _ir_absences(control, [key]).empty


def test_only_explicit_absences_and_one_row_per_feature():
    mol = Chem.MolFromSmiles("O=CCC=O")
    blank = _ir_absences(mol, [])
    assert blank.empty and list(blank) == ["feature", "region", "atoms", "reason"]
    rows = _ir_absences(mol, ["carbonyl", "nitrile", "carbonyl"])
    assert rows.feature.tolist() == ["carbonyl"]
    assert rows.at[0, "atoms"] == (0, 1, 3, 4)


@pytest.mark.parametrize("absent", ["carbonyl", ["carbonil"], ["nh", 42]])
def test_invalid_absence_input(absent):
    with pytest.raises(ValueError, match="IR feature"):
        _ir_absences("CCO", absent)
