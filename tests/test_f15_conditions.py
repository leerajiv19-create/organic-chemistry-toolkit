"""Synthetic controls for compact reagent drawings and blank answer areas."""

import pytest
from PIL import Image, ImageDraw

from organic_chemistry_toolkit import _reaction_rows as rows


@pytest.mark.parametrize("above,below,expected", [
    ("Br2,CH3OH", "", ("Br2", "MeOH", "")),
    ("HCl", "CH2Cl2", ("HCl", "CH2Cl2", "")),
    ("CH2I2,Zn-Cu", "ether", ("ICH2ZnI/ether", "ether", "")),
    ("CH3ONa", "CH3OH", ("NaOMe", "MeOH", "")),
    ("1)Mg,ether", "2)H2O", ("Mg then water", "ether", "")),
    ("Me2NH", "", ("dimethylamine", "", "")),
    ("Me2NH", "TsOH(cat)", ("secondary amine/H+", "", "CNC")),
])
def test_condition_spellings(above, below, expected):
    assert rows._condition(above, below) == expected


@pytest.mark.parametrize("above,below", [
    ("CH2I2,Zn", "ether"), ("CH2I2,Zn-Cu", "water"), ("CH22,Zn-Cu", "ether"),
    ("HBr", "cat."), ("CH3OK", "CH3OH"), ("NaOCH3,MeOH", "CH3OH"),
    ("a)Mg,ether", ""), ("Mg,ether", "H2O"), ("a)H2O", "b)Mg,ether"),
    ("a)Mg,ether", "b)D2O"), ("a)Mg,ether", "b)CO2"), ("Me2NH", "heat"),
])
def test_do_not_guess_missing_or_incompatible_steps(above, below):
    assert rows._condition(above, below) is None


def test_stacked_operations_require_unambiguous_order(monkeypatch):
    top = Image.new("L", (100, 60), 255)
    pen = ImageDraw.Draw(top)
    pen.rectangle((5, 5, 90, 19), 0)
    pen.rectangle((5, 35, 60, 50), 0)
    first, last = ["a)Mg,ether"], ["b)H2O"]
    monkeypatch.setattr(rows, "_texts", lambda t: [""] if t is None else ["?"] if t is top
                        else first if t.getpixel((80, 5)) == 0 else last)
    assert rows._conditions(top, None)[1] == ("Mg then water", "ether", "")
    last.append("b)D2O")
    assert rows._conditions(top, None)[1] is None


def test_catalyst_requires_peroxide_without_conflicting_graph(monkeypatch):
    top = Image.new("L", (80, 32), 255)
    bottom = Image.new("L", (180, 80), 255)
    pen = ImageDraw.Draw(bottom)
    pen.rectangle((4, 30, 35, 45), 0)
    pen.rectangle((55, 5, 175, 70), 0)
    graphs = ["", "CC(C)(C)OOC(C)(C)C"]
    monkeypatch.setattr(rows, "_texts", lambda t: ["HBr"] if t is top else ["cat."] if t.width < 50 else ["?"])
    monkeypatch.setattr(rows.reader, "_review_readings", lambda *_: graphs)
    assert rows._conditions(top, bottom)[1] == ("HBr/ROOR", "", "")
    graphs[0] = "CC(C)(C)OC(C)(C)C"
    assert rows._conditions(top, bottom)[1] is None
    graphs.clear()
    assert rows._conditions(top, bottom)[1] is None
    monkeypatch.setattr(rows, "_texts", lambda t: ["HBr"] if t is top else [""])
    assert rows._conditions(top, bottom)[1] is None


def test_dimethylamine_requires_both_bonds(monkeypatch):
    top = Image.new("L", (120, 96), 255)
    pen = ImageDraw.Draw(top)
    monkeypatch.setattr(rows, "_texts", lambda t: [""] if t is None else ["H3C"] if t.width < 60 else ["N-H"])
    pen.line((49, 25, 61, 37), 0, 2)
    assert rows._conditions(top, None)[1] is None
    pen.line((49, 70, 61, 58), 0, 2)
    assert rows._conditions(top, None)[1] == ("dimethylamine", "", "")


def test_drawn_potassium_requires_cation_and_matching_solvent(monkeypatch):
    top, bottom = Image.new("L", (140, 84), 255), Image.new("L", (75, 60), 255)
    for image in (top, bottom):
        pen = ImageDraw.Draw(image)
        y = image.height - 44
        pen.line([(6, y), (28, y+22), (52, y+38)], 0, 3)
        pen.line([(4, y+38), (28, y+22), (41, y+9)], 0, 3)
        pen.ellipse((44, y-6, 55, y+6), outline=0)
    ImageDraw.Draw(top).ellipse((44, 12, 55, 24), outline=0)
    ImageDraw.Draw(top).line((47, 18, 52, 18), 0)
    ImageDraw.Draw(top).rectangle((95, 25, 115, 42), 0)
    ImageDraw.Draw(bottom).rectangle((60, 9, 70, 22), 0)
    ions = ["K"]
    monkeypatch.setattr(rows, "_texts", lambda t: ["XOH"] if t is bottom else ions)
    monkeypatch.setattr(rows.reader, "_readings", lambda *_: ["", "CC(C)(C)[O-]"])
    assert rows._drawn_alkoxide(top, bottom, ["XK"]) == ("KOtBu", "tBuOH", "")
    ions.append("Na")
    assert rows._drawn_alkoxide(top, bottom, ["XK"]) is None
    ions.pop()
    ImageDraw.Draw(bottom).rectangle((0, 15, 26, 59), 255)
    assert rows._drawn_alkoxide(top, bottom, ["XK"]) is None


@pytest.mark.parametrize("frame", [True, False])
def test_blank_answer_rejects_even_small_shown_products(monkeypatch, frame):
    image = Image.new("RGB", (880, 350), "white")
    pen = ImageDraw.Draw(image)
    pen.line([(100, 170), (146, 134), (192, 170)], "black", 3)
    pen.line((270, 154, 540, 154), "black", 3)
    pen.polygon([(540, 154), (519, 148), (519, 160)], "black")
    pen.text((350, 131), "HBr", fill="black")
    if frame:
        pen.rectangle((580, 63, 845, 221), outline="black", width=3)
    for x in (146, 712):
        pen.rectangle((x, 192, x+7, 207), "black")
    monkeypatch.setattr(rows, "_texts", lambda _: ["9"])
    assert len(list(rows._rows(image))) == 1
    monkeypatch.setattr(rows, "_texts", lambda _: ["Br"])
    assert not list(rows._rows(image))
    monkeypatch.setattr(rows, "_texts", lambda _: ["9"])
    pen.line([(651, 154), (681, 131), (711, 154)], "black", 3)
    assert not list(rows._rows(image))
