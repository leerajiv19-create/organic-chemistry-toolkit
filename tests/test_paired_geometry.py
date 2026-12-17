"""Independent ink checks with a fixed preview and simulated OCR."""

import pytest
from PIL import Image, ImageDraw

from organic_chemistry_toolkit import _paired_geometry as geometry


PAIR = ("c1ccoc1", "C/C(C#N)=C/C#N")


@pytest.fixture
def drawing(monkeypatch):
    image = Image.new("L", (420, 140), 255)
    pen = ImageDraw.Draw(image)
    pen.line([(92, 58), (77, 38), (39, 50), (39, 90), (77, 102), (92, 82)], 0, 3)
    pen.line((47, 56, 73, 48), 0, 3)
    pen.line((47, 84, 73, 92), 0, 3)
    pen.ellipse((93, 62, 107, 78), outline=0, width=2)
    pen.line((160, 70, 174, 70), 0, 2)
    pen.line((167, 63, 167, 77), 0, 2)
    pen.line([(264, 78), (285, 90), (283, 87), (320, 66), (320, 46)], 0, 3)
    pen.line((289, 92, 323, 72), 0, 3)
    pen.line((320, 66, 320, 70, 354, 90), 0, 3)
    for x, y, text in [(226, 62, "NC"), (313, 22, "CN")]:
        for char in text:
            if char == "N":
                pen.line([(x, y+16), (x, y), (x+12, y+16), (x+12, y)], 0, 2)
            else:
                pen.arc((x, y, x+14, y+16), 35, 325, 0, 2)
            x += 17
    top, bottom = object(), object()
    texts = {top: ["mildheating"], bottom: ["(irreversibleconditions)"]}
    monkeypatch.setattr(geometry.rows, "_texts", lambda crop: texts.get(crop, []))
    monkeypatch.setattr(geometry, "_label", lambda crop, x, y: ["CN" if y.start < 40 else "NC"])
    return image, top, bottom


def test_independent_geometry(drawing):
    assert geometry._confirmed_pair(*drawing, PAIR)
    image, top, bottom = drawing
    assert not geometry._confirmed_pair(image, bottom, top, PAIR)
    assert not geometry._confirmed_pair(image, top, None, PAIR)


@pytest.mark.parametrize("pair", [
    (), PAIR[::-1], ("Cc1ccco1", PAIR[1]), ("c1ccsc1", PAIR[1]),
    (PAIR[0], "C/C(C#N)=C\\C#N"), (PAIR[0], "CC(C#N)=CC#N"),
    (PAIR[0], "N#C/C=C\\C#N"), (PAIR[0], "CC/C(C#N)=C/C#N"),
])
def test_inconsistent_preview(drawing, pair):
    assert not geometry._confirmed_pair(*drawing, pair)


@pytest.mark.parametrize("box", [
    (37, 60, 42, 75), (53, 48, 66, 56), (53, 84, 66, 92), (97, 60, 102, 65),
    (160, 62, 175, 78), (269, 78, 275, 87), (318, 50, 322, 60),
    (294, 76, 307, 81), (335, 76, 360, 95),
])
def test_damaged_bonds_and_symbols(drawing, box):
    ImageDraw.Draw(drawing[0]).rectangle(box, 255)
    assert not geometry._confirmed_pair(*drawing, PAIR)


def test_extra_branch(drawing):
    ImageDraw.Draw(drawing[0]).line((354, 90, 389, 70), 0, 3)
    assert not geometry._confirmed_pair(*drawing, PAIR)


def test_wrong_attachment_despite_ocr(drawing):
    image = drawing[0]
    box = (310, 20, 347, 42)
    label = image.crop(box)
    image.paste(255, box)
    image.paste(label, (293, 20))  # N, rather than C, above the bond
    assert not geometry._confirmed_pair(*drawing, PAIR)


def test_opposite_side_nitrile(drawing):
    image = drawing[0]
    # Replace the upper-left arm by a downward one with the same NC label.
    label = image.crop((225, 61, 259, 80))
    image.paste(255, (224, 60, 281, 89))
    image.paste(label, (260, 114))
    ImageDraw.Draw(image).line((285, 90, 285, 110), 0, 3)
    assert not geometry._confirmed_pair(*drawing, PAIR)


def test_conflicting_conditions(drawing, monkeypatch):
    _, top, bottom = drawing
    texts = {top: ["mildheating", "light"], bottom: ["(irreversibleconditions)"]}
    monkeypatch.setattr(geometry.rows, "_texts", texts.get)
    assert not geometry._confirmed_pair(*drawing, PAIR)


def test_reversed_label_ocr(drawing, monkeypatch):
    monkeypatch.setattr(geometry, "_label", lambda *args: ["CN"])
    assert not geometry._confirmed_pair(*drawing, PAIR)
