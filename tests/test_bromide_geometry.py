"""Printed bond-line drawings made from primitives, without PDF metadata."""

import pytest
from PIL import Image, ImageDraw

from organic_chemistry_toolkit._bromide_geometry import _bromide_geometry


def _label(draw, x, y):
    for offset in (0, 7):
        draw.rounded_rectangle((x, y+offset, x+9, y+offset+7), 3, outline=0, width=2)
    draw.line((x, y, x, y+14), 0, 2)
    draw.line([(x+13, y+14), (x+13, y+6), (x+18, y+6)], 0, 2)


def _chain(n):
    image = Image.new("L", (50+24*n, 60), 255)
    draw = ImageDraw.Draw(image)
    points = [(10+24*i, 43 if i % 2 == 0 else 13) for i in range(n)]
    end = 10+24*n
    draw.line(points+[(end-6, 36 if n % 2 == 0 else 20)], 0, 3)
    _label(draw, end-4, 36 if n % 2 == 0 else 6)
    return image


@pytest.mark.parametrize("n", [2, 3, 4, 5, 6, 8])
def test_carbon_count_excludes_label(n):
    assert _bromide_geometry(_chain(n)) == "C"*n+"Br"


@pytest.mark.parametrize("defect", ["branch", "double", "wedge", "hash", "B", "r", "gap"])
def test_ambiguous_chain(defect):
    image = _chain(5)
    draw = ImageDraw.Draw(image)
    if defect == "branch":
        draw.line((34, 13, 60, 5), 0, 3)
    elif defect == "double":
        draw.line((14, 47, 33, 23), 0, 2)
    elif defect == "wedge":
        draw.polygon([(34, 13), (4, 39), (16, 47)], 0)
    elif defect == "hash":
        draw.line((15, 26, 25, 35), 0, 2)
    elif defect == "B":
        draw.rectangle((126, 4, 135, 23), 255)
    elif defect == "r":
        draw.rectangle((137, 4, 150, 23), 255)
    else:
        draw.rectangle((44, 15, 49, 42), 255)
    assert _bromide_geometry(image) == ""


def test_wedge_requires_equivalent_methyls_and_hashed_bromide():
    image = Image.new("L", (110, 90), 255)
    draw = ImageDraw.Draw(image)
    draw.line([(8, 74), (32, 48), (57, 74), (82, 48)], 0, 3)
    draw.polygon([(31, 49), (12, 23), (21, 17), (34, 48)], 0)
    _label(draw, 55, 7)
    assert _bromide_geometry(image) == ""
    for i in range(6):
        x, y = 36+3*i, 44-4*i
        d = 1+i//2
        draw.line((x-d, y-d, x+d, y+d), 0, 2 if i else 1)
    assert _bromide_geometry(image) == "CCC(C)(C)Br"
    # Extending one methyl destroys the evidence for equivalent substituents.
    draw.line((17, 20, 44, 6), 0, 3)
    assert _bromide_geometry(image) == ""
