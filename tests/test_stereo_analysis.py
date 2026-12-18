"""Whole-graph symmetry, periodic torsions and bounded hydride-face comparisons."""

import pytest
from rdkit import Chem

from organic_chemistry_toolkit import _plots, meso_check
from organic_chemistry_toolkit._stereo_analysis import _accessibility, _faces, _meso_report
from organic_chemistry_toolkit._stereo_studio import _stereo_studio


@pytest.mark.parametrize("text, expected", [
    ("O=C(O)[C@H](O)[C@H](O)C(=O)O", True),
    ("C[C@H]1CCC[C@H]1C", True),
    ("C[C@H](O)[C@H](O)[C@H](O)C", True),
    ("C[C@H](O)[C@@H](O)C", False),
    ("C[C@H](O)[C@H](O)CC", False),
    ("C[C@H](O)[C@H](O)[13CH3]", False),
    ("CCCC", False),
    ("C[C@H](O)C(O)C", None),
    ("CC=CC", None),
    ("C/C=C/C", False),
    ("C[C@H](O)[C@H](O)C |&1:1,3|", None),
    ("C[C@H](F)Cl.C[C@@H](F)Cl", None),
])
def test_whole_graph_meso(text, expected):
    assert meso_check(text) is expected


def test_atom_tracking_is_not_asymmetry():
    mol = Chem.MolFromSmiles("C[C@H](O)[C@H](O)C")
    mol.GetAtomWithIdx(0).SetAtomMapNum(17)
    assert meso_check(mol) is True
    assert mol.GetAtomWithIdx(0).GetAtomMapNum() == 17
    assert "bond #1–#2" in _meso_report(Chem.MolFromSmiles("CC=CC"))[1]


def test_butane_minima_and_wraparound():
    def sample(angle):
        return _accessibility(Chem.MolFromSmiles("CCCC"), [0, 1, 2, 3], angle, 32, 15)

    for angle in (-179, 179, 60, -60):
        assert "Sampled minimum" in sample(angle)
    assert "Absence does not rule out access" in sample(0)


def test_face_labels_and_neighbor_configuration():
    mol = Chem.MolFromSmiles("C[C@H](F)C(=O)CC")
    result = _faces(mol, 3, True)
    assert "Diastereotopic" in result and "unranked" in result
    assert "Re → S at #3: CC[C@H](O)[C@H](C)F" in result
    assert "Si → R at #3: CC[C@@H](O)[C@H](C)F" in result
    assert mol.GetBondBetweenAtoms(3, 4).GetBondType() == Chem.BondType.DOUBLE
    assert "Enantiotopic" in _faces(Chem.MolFromSmiles("CCC(C)=O"), 2, False)
    assert "Homotopic" in _faces(Chem.MolFromSmiles("CC(C)=O"), 1, False)
    assert "Unresolved" in _faces(Chem.MolFromSmiles("CC(F)C(=O)CC"), 3, True)


@pytest.mark.parametrize("text, index", [("CC(=O)OC", 1), ("CC(C)=O", 0), ("C=CC(C)=O", 2)])
def test_face_scope(text, index):
    with pytest.raises(ValueError, match="carbonyl carbon"):
        _faces(Chem.MolFromSmiles(text), index, False)


def test_only_supported_chair_bias():
    locked = Chem.MolFromSmiles("O=C1CCC(C(C)(C)C)CC1")
    assert "unranked" in _faces(locked, 1, False)
    assert "unranked" in _faces(Chem.MolFromSmiles("O=C1CCC(C)CC1"), 1, True)
    report = _faces(locked, 1, True)
    assert "Qualitative preference: trans-1,4" in report
    assert "cis-1,4" in report and "equatorial OH" in report


def test_editable_studio(monkeypatch):
    w = pytest.importorskip("ipywidgets")
    images = []
    monkeypatch.setattr(_plots, "display", images.append)
    ui = _stereo_studio(w, {"structure_picker": lambda control: w.HTML()})
    mode, form, run, status, _ = ui.children
    mode.value = "Meso recognition"
    run.click()
    assert "Meso. Mirror matches" in status.value
    form.children[1].value = "CC(O)C(O)C"
    assert not status.value
    run.click()
    assert "Unresolved" in status.value
    mode.value = "Newman accessibility"
    run.click()
    assert "Sampled minimum" in status.value and images
    form.children[-3].value = 0
    assert "No sampled minimum" in status.value
    mode.value = "Carbonyl faces"
    run.click()
    assert "Diastereotopic" in status.value
    form.children[1].value = "O=C1CCC(C(C)(C)C)CC1"
    form.children[-2].value = 1
    form.children[-1].value = True
    assert not status.value
    run.click()
    assert "Qualitative preference: trans-1,4" in status.value
