"""Physical perspective controls, with no archived drawings or OCR required."""

import pytest
from PIL import ImageDraw, ImageOps
from rdkit import Chem

from organic_chemistry_toolkit import _bridge_geometry as geometry
from test_bridge_review import _drawing


PLAIN = "BrC1CC2CCC1C2"
STEREO = Chem.CanonSmiles("Br[C@H]1C[C@H]2CC[C@@H]1C2")


def test_external_connectivity_and_lone_bridgehead():
    image = _drawing()
    for reading in (PLAIN, "BrC1C[C@@H]2CCC1C2", "BrC1C[C@H]2CCC1C2", STEREO):
        assert geometry._confirmed_bridge(image, ["CC", reading, "", PLAIN, STEREO]) == STEREO
    for readings in ([], ["CC", "", "", PLAIN, STEREO], ["CC", "ClC1CC2CCC1C2"]):
        assert not geometry._confirmed_bridge(image, readings)


@pytest.mark.parametrize("conflict", [
    "Br[C@@H]1CC2CCC1C2", "Br[C@@H]1C[C@H]2CC[C@@H]1C2",
    "Br[C@@H]1C[C@@H]2CC[C@H]1C2", "BrC1C[C@@H]2CC[C@H]1C2",
])
def test_conflict_vetoes_connectivity_match(conflict):
    assert not geometry._confirmed_bridge(_drawing(), [PLAIN, Chem.CanonSmiles(conflict)])


def test_physical_projection_distinguishes_depth_and_site():
    graph, vertices, _ = geometry._bridge_sketch(_drawing())
    assert geometry._physical_stereo(graph, vertices, [0, 30]) == STEREO
    vertices[:, 0] *= -1
    assert geometry._physical_stereo(graph, vertices, [0, 30]) == Chem.CanonSmiles(
        "Br[C@@H]1C[C@@H]2CC[C@H]1C2")
    vertices[:, 0] *= -1
    assert geometry._physical_stereo(graph, vertices, [43, -14]) == Chem.CanonSmiles(
        "Br[C@@H]1C[C@H]2CC[C@@H]1C2")
    assert not geometry._physical_stereo(graph, vertices, [25, 25])


def test_incomplete_conformer_set_abstains(monkeypatch):
    models = geometry._conformers
    monkeypatch.setattr(geometry, "_conformers", lambda graph: models(graph)[:-1])
    assert not geometry._confirmed_bridge(_drawing(), [PLAIN, STEREO])


def test_corrupted_sketch_vetoes_even_full_agreement():
    branch = _drawing()
    ImageDraw.Draw(branch).line((130, 70, 150, 55), 0, 3)
    wedge = _drawing()
    ImageDraw.Draw(wedge).polygon([(100, 110), (96, 138), (104, 138)], 0)
    for image in (branch, wedge, ImageOps.flip(_drawing()), ImageOps.mirror(_drawing()),
                  _drawing("junction"), _drawing("open B"), _drawing("double")):
        assert not geometry._confirmed_bridge(image, [STEREO, STEREO])
