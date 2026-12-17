"""Original print layouts; mock only the optional OCR and MolVec engines."""

import numpy as np
import pytest
from PIL import Image, ImageDraw

from organic_chemistry_toolkit import _paired_drawing as paired
from organic_chemistry_toolkit import _reaction_rows as rows


@pytest.fixture
def layout(monkeypatch):
    page = Image.new("RGB", (720, 260), "white")
    pen = ImageDraw.Draw(page)
    pen.line([(125, 115), (105, 95), (70, 110), (70, 150), (105, 165), (125, 145)], 0, 3)
    pen.line((78, 115, 103, 104), 0, 2)
    pen.line((78, 145, 103, 156), 0, 2)
    pen.ellipse((121, 122, 134, 138), outline=0, width=2)
    pen.line((170, 130, 182, 130), 0, 2)
    pen.line((176, 124, 176, 136), 0, 2)
    pen.line([(236, 116), (257, 142), (295, 120), (295, 98)], 0, 3)
    pen.line((261, 147, 300, 126), 0, 2)
    pen.line((295, 120, 316, 146), 0, 3)
    for x, y, text in [(209, 100, "NC"), (290, 78, "CN")]:
        for letter in text:
            if letter == "N":
                pen.line([(x, y+12), (x, y), (x+8, y+12), (x+8, y)], 0, 2)
            else:
                pen.arc((x, y, x+9, y+12), 40, 320, 0, 2)
            x += 12
    pen.line((365, 130, 600, 130), 0, 3)
    pen.polygon([(600, 130), (577, 123), (577, 137)], 0)
    pen.text((405, 108), "mild heating", fill=0)
    pen.text((400, 148), "(irreversible conditions)", fill=0)
    (_, image, top, bottom), = rows._rows(page)
    texts = {id(top): ["mildheating"], id(bottom): ["(irreversibleconditions)"]}
    monkeypatch.setattr(rows, "_texts", lambda crop: texts.get(id(crop), ["CN"]))
    return image, top, bottom


@pytest.mark.parametrize("partner", ["C/C(C#N)=C/C#N", "C/C(C#N)=C\\C#N"])
def test_preserve_agreed_geometry(layout, monkeypatch, partner):
    def read(image):
        assert image.width < layout[0].width*.6
        return ["c1ccoc1" if image.width < 145 else partner]*2

    monkeypatch.setattr(paired.reader, "_printed_readings", read)
    assert paired._paired_preview(*layout) == ("c1ccoc1", partner)


def test_pixel_and_condition_gates_precede_recognition(layout, monkeypatch):
    image, top, bottom = layout
    monkeypatch.setattr(paired.reader, "_printed_readings", lambda _: pytest.fail("unexpected MolVec"))
    assert not paired._paired_preview(image, top, None)
    assert not paired._paired_preview(image, bottom, top)
    plus = paired._separator(np.asarray(image.convert("L")) < 155)
    for left, right in [(plus.start, plus.stop), (plus.stop+12, plus.stop+42)]:
        damaged = image.copy()
        ImageDraw.Draw(damaged).rectangle((left, 0, right, image.height), "white")
        assert not paired._paired_preview(damaged, top, bottom)


@pytest.mark.parametrize("ring, readings", [
    ("c1ccoc1", ["C/C(C#N)=C/C#N", "C/C(C#N)=C\\C#N"]),
    ("c1ccoc1", ["CC(C#N)=CC#N"]*2),
    ("c1ccoc1", ["C/C=C/C#N"]*2),
    ("c1ccoc1", ["", ""]),
    ("c1ccsc1", ["C/C(C#N)=C/C#N"]*2),
])
def test_disagreement_and_wrong_graphs(layout, monkeypatch, ring, readings):
    values = iter([[ring]*2, readings])
    monkeypatch.setattr(paired.reader, "_printed_readings", lambda _: next(values))
    assert not paired._paired_preview(*layout)
