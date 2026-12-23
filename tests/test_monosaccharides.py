"""Check Fischer OH sides and the actual substituents left outside a Haworth ring."""

import pytest
from rdkit import Chem

from organic_chemistry_toolkit import _plots, carbohydrates as sugars


@pytest.fixture
def figures(monkeypatch):
    result = []
    monkeypatch.setattr(sugars, "_show", result.append)
    with _plots._inline_plots():
        yield result


@pytest.mark.parametrize("name,sides,ketone", [
    ("glyceraldehyde", "R", False), ("erythrose", "RR", False), ("threose", "LR", False),
    ("ribose", "RRR", False), ("arabinose", "LRR", False),
    ("xylose", "RLR", False), ("lyxose", "LLR", False),
    ("allose", "RRRR", False), ("altrose", "LRRR", False),
    ("glucose", "RLRR", False), ("mannose", "LLRR", False),
    ("gulose", "RRLR", False), ("idose", "LRLR", False),
    ("galactose", "RLLR", False), ("talose", "LLLR", False),
    ("erythrulose", "R", True), ("ribulose", "RR", True), ("xylulose", "LR", True),
    ("psicose", "RRR", True), ("fructose", "LRR", True),
    ("sorbose", "RLR", True), ("tagatose", "LLR", True),
])
def test_numbered_fischer_and_reordered_structure(figures, name, sides, ketone):
    for series, config in (("D", sides), ("L", sides.translate(str.maketrans("LR", "RL")))):
        sugars.fischer_projection(f"{series}-{name}")
        texts = figures[-1].axes[0].texts
        assert "".join("R" if t.get_position()[0] > 0 else "L" for t in texts if t.get_text() == "OH") == config
        positions = {t.get_text(): t.get_position()[1] for t in texts}
        assert positions["O" if ketone else "CHO"] == positions["C2" if ketone else "C1"]
        smiles = ("OCC(=O)" if ketone else "O=C") + "".join(
            "[C@H](O)" if side == "R" else "[C@@H](O)" for side in config) + "CO"
        mol = Chem.MolFromSmiles(smiles)
        reversed_mol = Chem.RenumberAtoms(mol, list(reversed(range(mol.GetNumAtoms()))))
        assert sugars.sugar_configuration(reversed_mol) == (
            "allulose" if name == "psicose" else name, series, config)


def test_achiral_triose(figures):
    assert sugars.sugar_configuration("OCC(=O)CO") == ("dihydroxyacetone", None, "")
    sugars.carbohydrate("dihydroxyacetone")
    fig, = figures
    assert fig.axes[0].get_title().startswith("Dihydroxyacetone")
    assert [t.get_position()[1] for t in fig.axes[0].texts if t.get_text() == "O"] == [1]
    with pytest.raises(ValueError, match="achiral"):
        sugars.sugar_configuration("L-dihydroxyacetone")


@pytest.mark.parametrize("name", ["ribose", "arabinose", "xylose", "lyxose", "ribulose", "xylulose"])
def test_pentose_closures(figures, name):
    keto = name.endswith("ulose")
    sugars.compare_anomers(name)
    for index, fig in enumerate(figures):
        ax = fig.axes[0]
        assert "furanose" in ax.get_title()
        positions = {t.get_text(): t.get_position() for t in ax.texts}
        assert positions["CH₂OH"][0] == positions["C1" if keto else "C5"][0]
        x, y = positions["C2" if keto else "C1"]
        oh, = [t.get_position()[1] for t in ax.texts if t.get_text() == "OH" and t.get_position()[0] == x]
        assert (oh > y) == bool(index)
    if keto:
        with pytest.raises(ValueError, match="furanose"):
            sugars.haworth_projection(name, ring="pyranose")
    else:
        sugars.haworth_projection(name, ring="pyranose")
        assert not any(t.get_text() == "CH₂OH" for t in figures[-1].axes[0].texts)


@pytest.mark.parametrize("sugar,up,cip", [
    ("D-glucose", True, "R"), ("D-galactose", False, "R"),
    ("L-glucose", False, "S"), ("L-galactose", True, "S"),
])
def test_aldohexofuranose_tail_depends_on_c4_not_series(figures, sugar, up, cip):
    sugars.haworth_projection(sugar, ring="furanose")
    positions = {t.get_text(): t.get_position() for t in figures[0].axes[0].texts}
    assert (positions["HOCH₂CH(OH)"][1] > positions["C4"][1]) == up
    assert f"C5: ({cip})" in positions
