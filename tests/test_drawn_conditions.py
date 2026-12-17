"""Synthetic condition crops and layout controls; no exam assets required."""

import pytest
from PIL import Image, ImageDraw

from organic_chemistry_toolkit import _reaction_rows as rows


@pytest.mark.parametrize("above,below,profile,medium", [
    ("H2,Pt/C", "", "H2/Pt-C", ""),
    ("H2,Pd/C", "", "H2/Pd-C", ""),
    ("H2O", "catH2SO4", "H2O/H+", "water"),
    ("N=N=NNa", "DMSO", "NaN3", "DMSO"),
    ("NaN3,DMF", "", "NaN3", "DMF"),
    ("1equNaOEt,EtOH", "", "NaOEt", "EtOH"),
    ("1equiv.NaOEt", "EtOH", "NaOEt", "EtOH"),
    ("ICH2ZnI", "ether", "ICH2ZnI/ether", "ether"),
])
def test_complete_lines(above, below, profile, medium):
    assert rows._condition(above, below) == (profile, medium, "")


@pytest.mark.parametrize("above,below", [
    ("Pt/C", ""), ("H2,Pt/C", "heat"), ("H2O", ""), ("H2O", "concH2SO4"),
    ("N=N=N", "DMSO"), ("N=N=NK", "DMSO"), ("NaN3", "unknown"),
    ("NaOEt,EtOH", "H3O+"), ("NaOEt,", "EtOH"), ("ICH2ZnI", ""),
    ("ICH2ZnI", "water"), ("Na", "OH"),
])
def test_incomplete_or_conflicting_lines(above, below):
    assert rows._condition(above, below) is None


def test_drawn_alkoxide_requires_counterion_and_two_agreements(monkeypatch):
    top, bottom, salt = [Image.new("L", (120, 50)) for _ in range(3)]
    text = {id(top): ["XNa"], id(bottom): ["OH"], id(salt): ["Na"]}
    readings = {id(top): ["CC(C)(C)[O-]"] * 2, id(bottom): ["CC(C)(C)O"] * 2}
    monkeypatch.setattr(rows, "_texts", lambda image: text[id(image)])
    monkeypatch.setattr(rows, "_parts", lambda image, horizontal: [top] if horizontal else [top, salt])
    monkeypatch.setattr(rows.reader, "_review_readings", lambda image, _: readings[id(image)])
    assert rows._conditions(top, bottom)[1] == ("NaOtBu", "tBuOH", "")
    text[id(salt)].append("K")
    assert rows._conditions(top, bottom)[1] is None
    text[id(salt)] = ["Na"]
    readings[id(bottom)][1] = "CCO"
    assert rows._conditions(top, bottom)[1] is None
    readings[id(bottom)][1] = "CC(C)(C)O"
    readings[id(top)][1] = ""
    assert rows._conditions(top, bottom)[1] is None


def test_formula_hint_requires_rule_and_clear_product_area(monkeypatch):
    image = Image.new("RGB", (800, 300), "white")
    pen = ImageDraw.Draw(image)
    pen.line([(110, 148), (150, 103), (190, 148)], "black", 3)
    pen.line((260, 110, 510, 110), "black", 3)
    pen.polygon([(510, 110), (488, 103), (488, 117)], "black")
    pen.text((320, 85), "NaOEt", fill="black")
    pen.text((570, 160), "C4H8", fill="black")
    monkeypatch.setattr(rows, "_texts", lambda image: ["C4H8"])
    assert not list(rows._rows(image))
    pen.line((60, 179, 750, 179), "black", 2)
    (preview, _, top, bottom), = rows._rows(image)
    assert preview.width == image.width and top and bottom is None
    monkeypatch.setattr(rows, "_texts", lambda image: ["C4H8", "C4H6"])
    assert not list(rows._rows(image))
    def unavailable(image):
        raise RuntimeError("OCR unavailable")

    monkeypatch.setattr(rows, "_texts", unavailable)
    assert not list(rows._rows(image))
    monkeypatch.setattr(rows, "_texts", lambda image: ["C4H8"])
    pen.line([(570, 110), (615, 85), (660, 110)], "black", 3)
    assert not list(rows._rows(image))
