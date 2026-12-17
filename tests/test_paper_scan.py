from io import BytesIO

import pytest
from PIL import Image, ImageDraw

from organic_chemistry_toolkit import _paper_scan as scan
from organic_chemistry_toolkit._problem import _parse_problem
from test_exam_questions import _pdf


def test_page_forms_keep_unsupported_prompts_and_explicit_structures():
    data = _pdf((60, 730, "1. Explain the function of this catalyst."),
                (60, 675, "2. Rank the alcohols by acidity in water."),
                (60, 640, "CH3OH CH3CH2OH (CH3)2CHOH (CH3)3COH"),
                (60, 560, "3. Give the mechanism for this reaction."),
                (60, 470, "4. Show the synthesis of this compound."))
    assert scan._scan(data, 1) == []
    other, alcohols, mechanism, synthesis = scan._scan(data, 2)
    assert other == ("1 · other", "Explain the function of this catalyst.", "", b"")
    assert _parse_problem(alcohols[2]) == ("Exam", {
        "task": "acidity", "structures": "CO; CCO; CC(C)O; CC(C)(C)O"})
    assert mechanism[2].splitlines() == ["Task: mechanism", "Substrate: ", "Reagent: "]
    assert synthesis[2].splitlines() == ["Task: synthesis", "Structures: ", "Reagents: "]
    for page in (0, True, 1.5, 3):
        with pytest.raises(ValueError):
            scan._scan(data, page)


def test_reaction_crops_and_partial_drafts_without_external_models(monkeypatch):
    page = Image.new("RGB", (810, 580), "white")
    page.info["major_product"] = True
    pen = ImageDraw.Draw(page)
    for y in (110, 270):
        pen.line([(100, y), (142, y-25), (184, y)], "black", 3)
        pen.line([(100, y+6), (142, y-19)], "black", 2)
        pen.line((255, y, 510, y), "black", 3)
        pen.polygon([(510, y), (488, y-7), (488, y+7)], "black")
        pen.text((320, y-23), "Br2", fill="black")
    pen.text((301, 281), "unknown", fill="black")

    def conditions(top, bottom):
        if bottom is not None:
            raise ValueError("Label model unavailable")
        return "Br2", ("Br2", "", "")

    monkeypatch.setattr(scan, "_page", lambda *a, **kw: page)
    monkeypatch.setattr(scan, "_questions", lambda *a: [])
    monkeypatch.setattr(scan, "_conditions", conditions)
    monkeypatch.setattr(scan, "_printed_readings", lambda image: ["C=CC", "C=CC"])
    first, second = scan._scan(b"%PDF-", 1)
    assert _parse_problem(first[2]) == ("Reactions", {
        "substrate": "C=CC", "reagent": "Br2", "request": "major product"})
    assert "Label model unavailable" in second[1]
    assert "Substrate: C=CC\nReagent: \n" in second[2]
    with Image.open(BytesIO(first[3])) as crop:
        assert crop.format == "PNG" and crop.height < page.height // 2

    monkeypatch.setattr(scan, "_printed_readings", lambda image: ["C=CC", "CCC", "C=CC"])
    uncertain = scan._scan(b"%PDF-", 1)[0]
    assert "disagree" in uncertain[1]
    assert uncertain[2].startswith("Substrate: \nReagent: Br2")


def test_unverified_box_base_cannot_supply_profile(monkeypatch):
    page = Image.new("RGB", (500, 220), "white")
    monkeypatch.setattr(scan, "_page", lambda *a, **kw: page)
    monkeypatch.setattr(scan, "_questions", lambda *a: [])
    monkeypatch.setattr(scan, "_boxed_rows", lambda image: [
        (image, image, "CCO", ("MsCl/base", "", ""), "verify base")])
    monkeypatch.setattr(scan, "_base", lambda view: False)
    row, = scan._scan(b"%PDF-", 1)
    assert row[2] == "Substrate: CCO\nReagent: "
