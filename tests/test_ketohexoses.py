"""Named sugars and open-chain inputs agree; the C2 substituents exchange faces."""

import pytest
from rdkit import Chem

from organic_chemistry_toolkit import _plots, carbohydrates as sugars


@pytest.fixture
def figures(monkeypatch):
    result = []
    monkeypatch.setattr(sugars, "_show", result.append)
    with _plots._inline_plots():
        yield result


@pytest.mark.parametrize("name,sides", [
    ("fructose", "LRR"), ("allulose", "RRR"), ("psicose", "RRR"),
    ("sorbose", "RLR"), ("tagatose", "LLR"),
])
def test_fischer_mirrors(figures, name, sides):
    for series, sign in (("D", 1), ("L", -1)):
        sugars.fischer_projection(f"{series}-{name}")
        ax = figures[-1].axes[0]
        assert [t.get_position()[1] for t in ax.texts if t.get_text() == "CH₂OH"] == [5, 0]
        assert [t.get_position()[1] for t in ax.texts if t.get_text() == "O"] == [4]
        assert [t.get_position()[0] * sign > 0 for t in ax.texts if t.get_text() == "OH"] == [
            side == "R" for side in sides]


@pytest.mark.parametrize("series,sign", [("D", 1), ("L", -1)])
@pytest.mark.parametrize("form", ["furanose", "pyranose"])
def test_fructose_faces_and_closure(figures, series, sign, form):
    sugars.compare_anomers(series + "-fructose", ring=form)
    for fig, anomer in zip(figures, (-1, 1), strict=True):
        ax = fig.axes[0]
        assert "fructo" + form in ax.get_title()
        positions = {t.get_text(): t.get_position() for t in ax.texts}
        assert set(positions) >= {f"C{i}" for i in range(1, 7)}
        def direction(group, carbon):
            x, y = positions[f"C{carbon}"]
            heights = [t.get_position()[1] for t in ax.texts
                       if t.get_text() == group and t.get_position()[0] == x]
            nearest = min(heights, key=lambda h: abs(h-y))
            return 1 if nearest > y else -1
        assert direction("OH", 2) == anomer * sign
        assert direction("CH₂OH", 2) == -anomer * sign
        assert direction("OH", 3) == sign and direction("OH", 4) == -sign
        assert sum(t.get_text() == "CH₂OH" for t in ax.texts) == (2 if form == "furanose" else 1)
        if form == "furanose":
            assert direction("CH₂OH", 5) == sign
        else:
            assert direction("OH", 5) == -sign


def test_open_chain_identity_and_unspecified_stereo(figures):
    mol = Chem.MolFromSmiles("OCC(=O)[C@@H](O)[C@H](O)[C@H](O)CO")
    reverse = Chem.RenumberAtoms(mol, list(reversed(range(12))))
    for value in (mol, reverse, Chem.MolToSmiles(reverse, canonical=False)):
        assert sugars.sugar_configuration(value) == ("fructose", "D", "LRR")
        sugars.haworth_projection(value, numbering=False)
        ax = figures[-1].axes[0]
        assert "α-D-fructofuranose" in ax.get_title()
        assert not any(t.get_text() in {"C1", "C2", "C3", "C4", "C5", "C6"} for t in ax.texts)
    with pytest.raises(ValueError, match="C3"):
        sugars.haworth_projection("OCC(=O)C(O)C(O)C(O)CO")
    with pytest.raises(ValueError, match="cannot close"):
        sugars.haworth_projection("D-erythrulose")


def test_sugar_comparison_uses_carbonyl_position(figures, capsys):
    sugars.compare_sugars("D-fructose", "D-allulose")
    assert "C3 epimers" in capsys.readouterr().out
    sugars.compare_sugars("D-fructose", "D-glucose")
    assert "Constitutional isomers" in capsys.readouterr().out
    sugars.compare_sugars("D-fructose", "D-arabinose")
    assert "Different carbon chain lengths" in capsys.readouterr().out
