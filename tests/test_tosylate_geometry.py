"""Generated drawings only; vary the label and connectivity independently."""

import pytest
from PIL import Image, ImageDraw
from rdkit import Chem

from organic_chemistry_toolkit._tosylate_geometry import _tosylate_geometry


def _drawing(change=""):
    image = Image.new("L", (160, 100), 255)
    pen = ImageDraw.Draw(image)
    ring = [(15, 30), (55, 17), (79, 50), (55, 83), (15, 70)]
    if change == "hexagon":
        ring.insert(2, (79, 32))
        ring[3] = (79, 68)
    pen.line(ring + [ring[0]], fill=0, width=3, joint="curve")
    if change == "allylic":
        pen.line((23, 32, 54, 22), fill=0, width=2)
    elif change != "saturated":
        pen.line((21, 33, 21, 67), fill=0, width=2)
    if change == "branch":
        pen.line((55, 17, 60, 1), fill=0, width=2)
    pen.polygon([(78, 50), (100, 58), (100, 68)], fill=0)
    pen.line((100, 59, 100, 73), fill=0, width=2)
    pen.line((110, 59, 110, 73), fill=0, width=2)
    pen.line((100, 66, 110, 66), fill=0, width=2)
    if change != "detached":
        for i in range(4):
            x, y = 84 + i*5, 44 - i*3
            pen.line((x, y-i, x+2, y+3+i), fill=0, width=2)
    pen.ellipse((100, 19, 112, 32), outline=0, width=2)
    if change == "OMs":
        pen.line([(116, 32), (116, 19), (121, 26), (126, 19), (126, 32)], fill=0, width=2)
    else:
        pen.line((116, 19, 126, 19), fill=0, width=2)
        pen.line((121, 19, 121, 32), fill=0, width=2)
    if change != "OT":
        pen.line([(135, 24), (130, 24), (130, 28), (135, 28),
                  (135, 32), (129, 32)], fill=0, width=2)
    return image


@pytest.mark.parametrize("scale", [1, 2])
def test_equivalent_ring_paths(scale):
    drawing = _drawing().resize((160*scale, 100*scale))
    result = _tosylate_geometry(drawing)
    assert Chem.CanonSmiles(result) == Chem.CanonSmiles("C1=CCC(OS(=O)(=O)c2ccc(C)cc2)C1")


@pytest.mark.parametrize("change", ["hexagon", "allylic", "saturated", "branch",
                                    "detached", "OMs", "OT"])
def test_withhold_ambiguous_or_different_structure(change):
    assert _tosylate_geometry(_drawing(change)) == ""
