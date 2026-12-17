"""Synthetic PDF spans and independent raster evidence for vinyl stereochemistry."""

import numpy as np
import pytest
from PIL import Image, ImageDraw
from rdkit import Chem

from organic_chemistry_toolkit._condensed_chiral import _condensed_rows
from organic_chemistry_toolkit._drawing_reader import _arrows


def _read(*, mirror=False, swap=False, omit="", catalyst="Pd/C", gas="H2"):
    image = Image.new("L", (600, 150), 255)
    draw = ImageDraw.Draw(image)
    spans = []

    def label(x, y, w, text):
        # Glyph identity comes from PDF text. Marks stand in for rendered glyphs.
        spans.append((x, y, x+w, y+16, text))
        draw.rectangle((x+1, y+1, x+w-1, y+15), fill=0)

    label(144, 62, 12, "C")
    label(144, 24, 60, "CH3" if swap else "CH2CH3")
    label(176, 78, 38, "CH2CH3" if swap else "CH3")
    label(126, 103, 12, "H")
    label(28, 68, 40, "H2C")
    label(92, 72, 26, "CH")
    draw.line((150, 46, 150, 58), 0, 2)
    draw.line((162, 76, 171, 80), 0, 2)
    draw.line((72, 71, 88, 71), 0, 2)
    if omit != "double":
        draw.line((72, 79, 88, 79), 0, 2)
    if omit != "hash":
        for x, height in ((126, 7), (132, 4), (138, 2)):
            draw.line((x, 72, x, 71+height), 0, 2)
    if omit != "wedge":
        draw.polygon(((145, 82), (135, 98), (142, 99)), 0)
    else:
        draw.line((145, 82, 138, 99), 0, 2)
    if mirror:
        image.paste(image.crop((0, 0, 300, 150)).transpose(Image.Transpose.FLIP_LEFT_RIGHT))
        spans = [(300-c, b, 300-a, d, s) for a, b, c, d, s in spans]
    if omit != "plus":
        label(314, 72, 12, "+")
    label(338, 73, 22, gas)
    label(388, 61, 41, catalyst)
    draw.line((375, 82, 450, 82), 0, 2)
    draw.polygon(((435, 78), (450, 82), (435, 86)), 0)
    if omit == "blank":
        draw.line((465, 75, 480, 90), 0, 2)
    ink = np.asarray(image) < 150
    arrows = list(_arrows(ink))
    assert len(arrows) == 1
    return list(_condensed_rows(image, ink, spans, arrows))


@pytest.mark.parametrize("mirror, swap, cip", [
    (False, False, "S"), (True, False, "R"), (False, True, "R"), (True, True, "S"),
])
def test_vinyl_center(mirror, swap, cip):
    (_, _, smiles, profile, _), = _read(mirror=mirror, swap=swap)
    mol = Chem.MolFromSmiles(smiles)
    assert Chem.MolToSmiles(mol, isomericSmiles=False) == "C=CC(C)CC"
    assert Chem.FindMolChiralCenters(mol) == [(2, cip)]
    assert profile == ("H2/Pd-C", "", "")


@pytest.mark.parametrize("omit", ["hash", "wedge", "double", "plus", "blank"])
def test_requires_complete_drawing_and_empty_answer(omit):
    assert not _read(omit=omit)


def test_requires_both_conditions():
    assert not _read(catalyst="Pt")
    assert not _read(gas="D2")
