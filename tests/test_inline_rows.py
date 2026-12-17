"""Synthetic blank rows; colored ink stands in for isolated OCR labels."""

import pytest
from PIL import Image, ImageDraw

from organic_chemistry_toolkit import _reaction_rows as rows


@pytest.fixture
def page(monkeypatch):
    image = Image.new("RGB", (600, 200), "white")
    pen = ImageDraw.Draw(image)
    pen.line([(70, 95), (100, 65), (130, 95), (100, 132), (70, 95)], "black", 3)
    labels = {}

    def label(x, y, *texts):
        color = (30 + len(labels), 0, 0)
        labels[color] = list(texts)
        pen.rectangle((x, y, x+32, y+12), fill=color)

    def read(crop):
        if crop is None:
            return [""]
        colors = {color for _, color in crop.getcolors()}
        keys = colors.intersection(labels)
        return labels[keys.pop()] if len(keys) == 1 and (0, 0, 0) not in colors else []

    def arrow(x):
        pen.line((x, 100, x+51, 100), "black", 2)
        pen.polygon([(x+51, 100), (x+38, 96), (x+38, 104)], "black")

    monkeypatch.setattr(rows, "_texts", read)
    arrow(213)
    return image, label, arrow


@pytest.mark.parametrize("inline,above,expected", [
    ("+Br2", "", ("Br2", "", "")),
    ("+Cl2+H2O", "", ("Cl2", "water", "")),
    ("+H2O", "1MHNO3", ("H2O/H+", "water", "")),
    ("+H2O", "H3O+", ("H2O/H+", "water", "")),
])
def test_short_arrow_separates_inline_labels(page, inline, above, expected):
    image, label, _ = page
    label(161, 94, inline)
    if above:
        label(223, 77, above)
    (_, substrate, top, bottom, hint), = rows._rows(image, with_hints=True)
    assert not hint and substrate.convert("L").getextrema() == (0, 255)
    assert all(r == g == b for _, (r, g, b) in substrate.getcolors())
    assert rows._conditions(top, bottom)[1] == expected


@pytest.mark.parametrize("text", ["Br2", "+Br2+unknown", "+H2O"])
def test_no_inferred_inline_reagent(page, text):
    image, label, _ = page
    label(161, 94, text)
    assert not list(rows._rows(image))


def test_only_adjacent_ordered_ozone_steps_share_a_blank(page):
    image, label, arrow = page
    arrow(281)
    label(223, 77, "O3")
    label(291, 77, "H2O2")
    (_, _, top, bottom), = rows._rows(image)
    assert rows._conditions(top, bottom)[1] == ("O3/H2O2", "", "")
    label(291, 77, "H2O")
    assert not list(rows._rows(image))
    label(291, 77, "H2O2")
    label(365, 94, "product")
    assert not list(rows._rows(image))


@pytest.mark.parametrize("first,second,name", [
    ("1)BD3,THF", "2)H2O2,OH", "BD3"),
    ("1)Hg(OAc)2,H2O,THF", "2)NaBH4,-OH", "Hg(OAc)2 then NaBH4"),
])
def test_numbered_lines_require_matching_workup(page, first, second, name):
    image, label, _ = page
    label(223, 58, first)
    label(223, 77, "unreadable", second)
    top = image.crop((213, 54, 265, 94))
    assert rows._conditions(top, None)[1] == (name, "THF", "")
    assert rows._condition(first, "") is None
    assert rows._condition(first, "2)H2O") is None
    assert rows._condition(second, first) is None
