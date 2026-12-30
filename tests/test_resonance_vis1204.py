import pytest
from rdkit import Chem

from organic_chemistry_toolkit._resonance_player import _moves
from organic_chemistry_toolkit._resonance_reasoning import _drawing_forms


@pytest.mark.parametrize("start,expected", [
    ("CC=[OH+]", "C[CH+]O"), ("CC=[NH2+]", "C[CH+]N"),
    ("C=CC=O", "[CH2+]C=C[O-]"), ("C=CC#N", "[CH2+]C=C=[N-]"),
    ("CSC=O", "C[S+]=C[O-]"), ("[2H]C=O", "[2H][CH+][O-]"),
])
def test_polar_pi_playback_is_distinct_reversible_and_stationary(start, expected):
    source = Chem.AddHs(Chem.MolFromSmiles(start))
    for i, atom in enumerate(source.GetAtoms(), 1):
        atom.SetAtomMapNum(i)
    forms, capped = _drawing_forms(source, limit=24, playback=True)
    assert not capped
    keys = set()
    for form in forms:
        assert (forms[0].GetConformer().GetPositions() == form.GetConformer().GetPositions()).all()
        copy = Chem.Mol(form)
        for atom in copy.GetAtoms():
            atom.SetAtomMapNum(0)
        keys.add(Chem.MolToSmiles(Chem.RemoveHs(copy)))
        if form is not forms[0]:
            assert _moves(forms[0], form) and _moves(form, forms[0])
    assert Chem.CanonSmiles(expected) in keys and len(keys) == len(forms)
    swapped = Chem.Mol(forms[-1])
    swapped.GetAtomWithIdx(0).SetAtomMapNum(99)
    assert not _moves(forms[0], swapped)


def test_polarization_respects_assigned_imine_geometry():
    mol = Chem.MolFromSmiles("C/C=N/C")
    assert len(_drawing_forms(mol, playback=True)[0]) == 1


def test_explicit_deuterium_and_alkali_spectator_have_fixed_pixel_positions(monkeypatch):
    import ipywidgets as w
    from organic_chemistry_toolkit import _reaction_focus
    from organic_chemistry_toolkit._resonance_player import _explore

    positions = []
    draw = _reaction_focus._draw

    def record(drawer, mol):
        draw(drawer, mol)
        positions.append([(a.GetSymbol(), a.GetIsotope(), tuple(drawer.GetDrawCoords(a.GetIdx())))
                          for a in mol.GetAtoms()])

    monkeypatch.setattr(_reaction_focus, "_draw", record)
    header, choices, pictures, _ = _explore(
        w, "[2H:1][CH:2]=[O:3].[Na+:4].[Cl-:5]").children
    assert len(choices.options) == 1
    assert positions[0] == positions[1] and positions[0][0][:2] == ("H", 2)
    assert positions[0][3][0] == "Na"
    left, _, right = pictures.children
    header.children[1].value = True
    player, = pictures.children
    slider = player.children[0].children[1]
    slider.value = 10
    assert bytes(player.children[-1].value) != bytes(left.value)
    slider.value = slider.max
    assert bytes(player.children[-1].value) == bytes(right.value) != bytes(left.value)
