"""Synthetic perspective sketches; no course material or MolVec needed."""

from PIL import Image, ImageDraw, ImageOps
import pytest
from rdkit import Chem
from rdkit.Chem.rdMolDescriptors import CalcMolFormula

from organic_chemistry_toolkit._bridge_review import (
    _bridge_previews, _bridge_sketch, _bridge_stereo, _project_stereo,
)


def _drawing(change=None):
    image = Image.new("L", (160, 190), 255)
    draw = ImageDraw.Draw(image)
    draw.line([(58, 90), (10, 110), (40, 70), (88, 50), (130, 70),
               (100, 110), (58, 90)], 0, 3)
    if change != "junction":
        draw.rectangle((51, 56, 65, 70), 255)
    if change != "missing bridge":
        draw.line([(58, 90), (58, 10), (88, 50)], 0, 3)
    draw.line((100, 110, 100, 138), 0, 3)
    if change == "double":
        draw.line((99, 97, 117, 73), 0, 3)
    if change != "no label":
        draw.rectangle((94, 145, 107, 165), outline=0, width=3)
        if change != "open B":
            draw.line((94, 155, 107, 155), 0, 3)
        draw.line([(111, 165), (111, 151), (118, 151)], 0, 3)
        if change == "wrong suffix":
            draw.line((118, 151, 118, 165), 0, 3)
    return image


def test_preview_connectivity_only():
    image = ImageOps.expand(_drawing().convert("RGB"), (14, 7), "white")
    preview, = _bridge_previews(image)
    assert preview == Chem.CanonSmiles("BrC1CC2CCC1C2")
    assert CalcMolFormula(Chem.MolFromSmiles(preview)) == "C7H11Br"


@pytest.mark.parametrize("change", [
    "junction", "missing bridge", "double", "no label", "open B", "wrong suffix",
])
def test_ambiguous_bridge_or_label_abstains(change):
    assert _bridge_previews(_drawing(change)) == []
    assert _bridge_stereo(_drawing(change)) == ""


def test_perspective_review_is_separate():
    image = ImageOps.expand(_drawing().convert("RGB"), (14, 7), "white")
    assert _bridge_stereo(image) == Chem.CanonSmiles("Br[C@H]1C[C@H]2CC[C@@H]1C2")
    assert _bridge_previews(image) == [Chem.CanonSmiles("BrC1CC2CCC1C2")]
    assert not _bridge_stereo(ImageOps.mirror(image))
    assert not _bridge_stereo(ImageOps.flip(image))


@pytest.mark.parametrize("change", ["wedge", "slant", "thin"])
def test_unreliable_stroke_preserves_connectivity_only(change):
    image = _drawing()
    draw = ImageDraw.Draw(image)
    if change == "wedge":
        draw.polygon([(100, 110), (96, 138), (104, 138)], 0)
    elif change == "slant":
        draw.rectangle((98, 112, 102, 139), 255)
        draw.line((100, 110, 103, 138), 0, 3)
    else:
        draw.rectangle((99, 120, 100, 130), 255)
    assert _bridge_previews(image)
    assert not _bridge_stereo(image)


def test_projection_controls_independent_of_upright_image_gate():
    graph, vertices, _ = _bridge_sketch(_drawing())
    # The other tetrahedral ray in this view reverses just the substituted site.
    assert _project_stereo(Chem.RWMol(graph), vertices, [40, -25]) == Chem.CanonSmiles(
        "Br[C@@H]1C[C@H]2CC[C@@H]1C2")
    for ray in ([0, 0], [25, 25], [0, -30]):
        assert not _project_stereo(graph, vertices, ray)
    # Mirror coordinates while retaining the same hypothesized front face:
    # the resulting depth order contradicts the observed interruption.
    vertices[:, 0] *= -1
    assert not _project_stereo(graph, vertices, [0, 30])
