"""Check Fischer handedness against RDKit perception of actual 3-D coordinates."""

from itertools import permutations

import pytest
from rdkit import Chem

from organic_chemistry_toolkit import _fischer, _plots, fischer_projection


@pytest.fixture
def project(monkeypatch):
    monkeypatch.setattr(_fischer, "_draw", lambda *args: None)
    return fischer_projection


def _check_geometry(mol, result):
    """Recover the tag independently at each cross (not a global conformer)."""
    explicit = Chem.AddHs(mol)
    explicit.RemoveAllConformers()
    for k, row in enumerate(result["rows"]):
        if row["status"] != "specified":
            continue
        center = row["atom"]
        atom = explicit.GetAtomWithIdx(center)
        expected = atom.GetChiralTag()
        conf = Chem.Conformer(explicit.GetNumAtoms())
        upper, _, lower = result["backbone"][k:k + 3]
        conf.SetAtomPosition(upper, (0, 1, -1))
        conf.SetAtomPosition(lower, (0, -1, -1))
        for key, x in (("left_atom", -1), ("right_atom", 1)):
            idx = row[key]
            if idx is None:
                idx, = [n.GetIdx() for n in atom.GetNeighbors() if n.GetIdx() >= mol.GetNumAtoms()]
            conf.SetAtomPosition(idx, (x, 0, 1))
        local = Chem.Mol(explicit)
        local.AddConformer(conf)
        Chem.AssignAtomChiralTagsFromStructure(local, replaceExistingTags=True)
        assert local.GetAtomWithIdx(center).GetChiralTag() == expected


@pytest.mark.parametrize("smiles", [
    "F[C@](Cl)(Br)I", "F[C@@](Cl)(Br)I", "F[C@H](Cl)Br", "[2H][C@](Cl)(Br)I",
    "C[N@+](F)(Cl)Br", "[C@H](F)(Cl)Br",
])
def test_all_top_bottom_choices_and_atom_orders(project, smiles):
    original = Chem.MolFromSmiles(smiles)
    for mol in (original, Chem.AddHs(original),
                Chem.RenumberAtoms(original, list(reversed(range(original.GetNumAtoms()))))):
        center, = [a for a in mol.GetAtoms() if a.GetChiralTag() != Chem.ChiralType.CHI_UNSPECIFIED]
        for top, bottom in permutations([a.GetIdx() for a in center.GetNeighbors()], 2):
            result = project(mol, backbone=[top, center.GetIdx(), bottom])
            assert result["rows"][0]["status"] == "specified"
            _check_geometry(mol, result)
    assert original.GetNumConformers() == 0


@pytest.mark.parametrize("side, bottom, cip", [("C", "CH3", "S"), ("CS", "CH2SH", "R")])
def test_l_amino_acids_have_same_spatial_orientation_despite_cip_change(project, side, bottom, cip):
    mol = Chem.MolFromSmiles(f"N[C@@H]({side})C(=O)O")
    assert Chem.FindMolChiralCenters(mol) == [(1, cip)]
    result = project(mol)
    assert (result["top"], result["bottom"]) == ("COOH", bottom)
    row, = result["rows"]
    assert (row["left"], row["right"]) == ("NH2", "H")
    _check_geometry(mol, result)


def test_multicenter_rotation_and_enantiomer(project):
    mol = Chem.MolFromSmiles("C[C@H](F)[C@@H](Cl)C(=O)O")
    initial = project(mol)
    assert initial["backbone"] == [5, 3, 1, 0]
    rotated = project(mol, backbone=[0, 1, 3, 5])
    mirror = project("C[C@@H](F)[C@H](Cl)C(=O)O")
    for result in (initial, rotated):
        _check_geometry(mol, result)
    for a, b, c in zip(initial["rows"], reversed(rotated["rows"]), mirror["rows"], strict=True):
        assert a["left"] == b["right"] == c["right"]
        assert a["right"] == b["left"] == c["left"]


def test_partial_stereo_and_equivalent_hydrogens(project):
    result = project("CCC(O)[C@H](Cl)C(=O)O")
    known, unknown, methylene = result["rows"]
    assert known["status"] == "specified"
    assert unknown["status"] == "unspecified" and unknown["groups"] == ["H", "OH"]
    assert unknown["left"] is unknown["right"] is None
    assert methylene["left"] == methylene["right"] == "H"


def test_complex_groups_refer_to_structure_and_do_not_flatten_other_centers(project):
    result = project("N[C@@H]([C@H](O)C)C(=O)O", backbone=[5, 1, 2])
    assert result["bottom"] == "C[2]"
    assert result["outside_centers"] == [2]
    assert project("OC[C@@H](N)c1ccccc1")["bottom"] == "Ph"


@pytest.mark.parametrize("backbone", [[1, 2], [0, 1, 0], [-1, 1, 2], [0, 1, 3],
                                     [0, False, 2], [0, 1.5, 2], [1, 0, 2], 1])
def test_invalid_backbone_is_not_silently_replaced(project, backbone):
    with pytest.raises(ValueError, match="backbone"):
        project("CCC", backbone=backbone)


@pytest.mark.parametrize("smiles, path, reason", [
    ("C1CCCCC1", None, "non-ring"),
    ("C1CCCCC1", [0, 1, 2], "non-ring"),
    ("OC[C@H]1OCCC1", None, "outside supported"),
    ("C/C=C/C", [0, 1, 2, 3], "tetrahedral"),
    ("C[C@H](O)F.Cl", None, "connected"),
    ("C[C@H](O)F |&1:1|", None, "absolute"),
    ("C", None, "open chain"),
])
def test_structure_only(project, smiles, path, reason):
    result = project(smiles, backbone=path)
    assert not result["rows"] and reason in result["reason"]


def test_inline_sugar_general_and_structure_only(monkeypatch):
    images = []
    monkeypatch.setattr(_plots, "display", images.append)
    with _plots._inline_plots():
        assert fischer_projection("L-Glucose", False) is None
        result = fischer_projection("O=C[C@H](O)CO", False)
        assert result["rows"][0]["right"] == "OH"  # D-glyceraldehyde
        assert fischer_projection("CC(O)C(=O)O")["rows"][0]["left"] is None
        assert fischer_projection("c1ccccc1")["reason"]
    assert len(images) == 4 and all(image.data.startswith(b"\x89PNG") for image in images)
