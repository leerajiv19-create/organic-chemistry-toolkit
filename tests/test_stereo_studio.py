"""Projection geometry, chemistry checks and dashboard interactions."""

import numpy as np
import pytest
from rdkit import Chem

from organic_chemistry_toolkit import _plots, _stereo_studio as studio, carbohydrates


@pytest.mark.parametrize("angle", [-60, 0, 60, 180])
def test_newman_reconstructs_both_centers_from_screen(angle):
    mol = studio._structure("F[C@H](Cl)[C@@H](Br)I")
    model, vectors = studio._newman_vectors(mol, [0, 1, 3, 4], angle)
    np.testing.assert_allclose(vectors[1, 0], [1, 0], atol=1e-6)
    theta = np.deg2rad(-angle)
    np.testing.assert_allclose(vectors[3, 4], [np.cos(theta), np.sin(theta)], atol=1e-6)
    # Viewer at +z. Recover the input tags using only projected coordinates.
    conf = model.GetConformer()
    conf.SetAtomPosition(1, (0, 0, 1))
    conf.SetAtomPosition(3, (0, 0, -1))
    for (center, atom), (x, y) in vectors.items():
        conf.SetAtomPosition(atom, (x, y, 1.4 if center == 1 else -1.4))
    Chem.AssignAtomChiralTagsFromStructure(model, replaceExistingTags=True)
    assert Chem.MolToSmiles(Chem.RemoveHs(model)) == Chem.MolToSmiles(mol)


def test_unsupported_spatial_assumptions():
    with pytest.raises(ValueError, match="Specify stereo"):
        studio._structure("CC(F)Cl")
    with pytest.raises(ValueError, match="connected"):
        studio._structure("CCCC.O")
    with pytest.raises(ValueError, match="non-ring"):
        studio._newman_vectors(studio._structure("C1CCCCC1"), [0, 1, 2, 3], 60)
    with pytest.raises(ValueError, match="non-ring"):
        studio._newman_vectors(studio._structure("C/C=C/C"), [0, 1, 2, 3], 60)


@pytest.mark.parametrize("name,anomer,faces", [
    ("D-glucose", "beta", [1, -1, 1, -1, 1]),
    ("D-glucose", "alpha", [-1, -1, 1, -1, 1]),
    ("L-glucose", "beta", [-1, 1, -1, 1, -1]),
    ("D-mannose", "beta", [1, 1, 1, -1, 1]),
    ("D-galactose", "beta", [1, -1, 1, 1, 1]),
])
def test_haworth_and_chair_drawings(monkeypatch, name, anomer, faces):
    figures = []
    monkeypatch.setattr(carbohydrates, "_show", figures.append)
    monkeypatch.setattr(studio, "_show", figures.append)
    with _plots._inline_plots():
        carbohydrates.haworth_projection(name, anomer)
        studio._sugar(name, anomer, "4C1")
        studio._sugar(name, anomer, "1C4")
    reference = figures[0].axes[0].lines[6::2]
    assert [np.sign(np.diff(line.get_ydata())[0]) for line in reference] == faces
    for figure, phase in zip(figures[1:], [-1, 1]):
        chain, *rings = figure.axes
        assert [np.sign(t.get_position()[0]) for t in chain.texts if t.get_text() == "OH"] == [
            -faces[1], -faces[2], -faces[3], faces[4]]
        for k, ax in enumerate(rings):
            for i, line in enumerate(ax.lines[6:]):
                dx, dy = np.diff(line.get_xydata(), axis=0)[0]
                assert np.sign(dy) == faces[i]
                assert (dx == 0) == (k == 0 or faces[i] == phase * (-1)**i)
                np.testing.assert_allclose(line.get_xydata()[0], ax.texts[i].get_position())
                np.testing.assert_allclose(line.get_xydata()[1], ax.texts[i+6].get_position())


@pytest.fixture
def controls(monkeypatch):
    w = pytest.importorskip("ipywidgets")
    images = []
    monkeypatch.setattr(_plots, "display", images.append)
    ui = studio._stereo_studio(w, {"structure_picker": lambda control: w.HTML()})
    return (*ui.children[:4], images)


def test_live_transforms_and_inline_output(controls, monkeypatch):
    from organic_chemistry_toolkit import _fischer

    mode, form, run, status, images = controls
    run.click()
    assert "180° · anti" in status.value
    form.children[-1].value = 60
    assert "60° · gauche" in status.value
    mode.value = "Fischer orientation"
    reports = []
    monkeypatch.setattr(_fischer, "_draw", lambda m, report, numbering: reports.append(report))
    run.click()
    form.children[-1].value = True
    assert [r["top"] for r in reports] == ["COOH", "CH3"]
    assert [r["rows"][0]["left"] for r in reports] == ["NH2", "H"]
    assert "2 → 1 → 3" in status.value
    mode.value = "Haworth and chair"
    form.children[-2].value = "beta"
    assert "C1: up equatorial" in status.value
    form.children[-1].value = "1C4"
    assert "C1: up axial" in status.value
    assert len(images) == 4 and all(img.data.startswith(b"\x89PNG") for img in images)
    sugar, anomer, chair = form.children[-3:]
    sugar.value = "D-fructose"
    assert chair.layout.display == "none" and "Anomeric C2: OH up" in status.value
    anomer.value = "alpha"
    assert "Anomeric C2: OH down" in status.value
    sugar.value = "L-fructose"
    assert "Anomeric C2: OH up" in status.value and "RLL" in status.value
    sugar.value = "D-glucose"
    assert chair.layout.display != "none" and "C1: down equatorial" in status.value


def test_sampled_chair_and_butane(controls, monkeypatch):
    mode, form, run, status, images = controls
    frames = []
    monkeypatch.setattr("IPython.display.display", frames.append)
    mode.value = "Chair flip"
    run.click()
    assert "Opposite chairs" in status.value
    pair = frames.pop()
    assert list(pair.substituent) == [0, 0]
    assert list(pair.position) == ["equatorial", "axial"]
    assert pair.face.nunique() == 1
    assert pair.relative_kcal_mol.max() > 0
    mode.value = "Conformation analysis"
    run.click()
    assert "Retained conformers" in status.value
    frame = frames.pop()
    assert frame.relative.min() == 0 < frame.relative.max()
    assert frame.population_pct.sum() == pytest.approx(100, abs=.01)
    assert frame.population_pct.is_monotonic_decreasing
    assert len(images) == 1
