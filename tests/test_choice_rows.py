"""Checks for choice menus that are not chemical products."""

import pytest
from PIL import Image, ImageDraw
from rdkit import Chem

from organic_chemistry_toolkit import predict_reaction
from organic_chemistry_toolkit import _choice_rows as choice
from organic_chemistry_toolkit._answer_key import _Part
from organic_chemistry_toolkit._paper_scan import _reaction
from organic_chemistry_toolkit._reaction_rows import _major_prompt
from organic_chemistry_toolkit._worked_reaction import _worked_reaction


def test_menu_requires_repeated_blank_boxes_and_complete_labels(monkeypatch):
    image = Image.new("RGB", (940, 490), "white")
    pen = ImageDraw.Draw(image)
    for y in (130, 310):
        pen.text((85, y-7), "(B)", fill="black")
        pen.text((160, y-7), "CH3I", fill="black")
        pen.line((260, y, 420, y), "black", width=3)
        pen.polygon([(420, y), (397, y-6), (397, y+6)], "black")
        pen.text((295, y-29), "KOC(CH3)3", fill="black")
        pen.text((295, y+15), "(CH3)3COH", fill="black")
        pen.rectangle((445, y-60, 675, y+60), outline="black", width=2)
        pen.text((710, y-9), "E1   E2   SN1   SN2", fill="black")

    def read(crop):
        x, y = crop.info["row_origin"]
        if x > 675:
            return {"E1E2SN1SN2"}
        if x < 120:
            return {"(B)"}
        if x < 240:
            return {"CH3I"}
        return {"KOC(CH3)3" if y % 180 < 130 else "(CH3)3COH"}

    monkeypatch.setattr(choice, "_labels", read)
    rows = list(choice._choice_rows(image))
    assert len(rows) == 2
    assert all(r[2:4] == ("CI", ("KOtBu", "tBuOH", "")) for r in rows)
    pen.line((492, 130, 516, 140), fill="black", width=3)
    assert not list(choice._choice_rows(image))


def test_ocr_disagreement_is_not_a_temperature_or_substrate():
    assert choice._conditions({"C2H5OH"}, {"25°C", "75°C"}) == ("", "", "")
    assert choice._conditions({"NaOC2H5"}, {"C2H5OH,55°C"}) == ("NaOEt", "EtOH", "55")
    assert not choice._condensed({"CH3Cl2", "C2H5Br", "ClCH3I"})
    view = Image.new("L", (200, 100))
    view.info.update(choice_row=True, row_temperature="25")
    _, draft, _ = _reaction((view, view, None, None, "", "", ("EtOH", "EtOH", ""), ""), True, None)
    assert draft.startswith("Substrate: \n") and "Temperature: 25" in draft
    prompt = "Draw the structure(s) of the major product(s) of each reaction."
    assert _major_prompt(prompt)
    assert not _major_prompt("1. (5 pts) " + prompt + " 2. (8 pts) Rank these acids.")


@pytest.mark.parametrize("smiles,expected", [
    ("CI", {"SN2": "COC(C)(C)C"}),
    ("CCCCBr", {"SN2": "CCCCOC(C)(C)C", "E2": "C=CCC"}),
])
def test_tert_butoxide_sn2_and_competition(smiles, expected):
    report, text, _ = _worked_reaction(dict(substrate=smiles, reagent="KOtBu", solvent="tBuOH",
                                            request="major product"))
    assert {r.mechanism: r.products[0] for r in report["candidates"].itertuples()} == expected
    assert report["mechanism_status"] == "complete"
    assert all(step.verified for step in report["worked_steps"])
    if smiles == "CI":
        assert "No beta carbon" in text and report["major_answer"] == [("COC(C)(C)C",)]
    else:
        assert "Competing mechanisms" in text and not report["major_answer"]


@pytest.mark.parametrize("s", ["CC(C)Br", "CC(C)(C)CBr", "CCCl", "C=CCBr", "OCCBr"])
def test_no_unsupported_bulky_substitution(s):
    assert "SN2" not in set(predict_reaction(s, "KOtBu", "tBuOH")["candidates"].mechanism)


def test_cyanide_salt_and_inversion():
    part = _Part(0, "substitution", "", "Substrate: C[C@H](Br)CC\nReagent: KCN\nSolvent: ethanol-water")
    part.review()
    part.run()
    assert part.state == "Calculated" and "KCN supplies cyanide" in part.explanation
    assert Chem.CanonSmiles("C[C@@H](C#N)CC") in part.explanation


def test_boxed_dashboard_review_transfer_and_pdf(monkeypatch):
    from organic_chemistry_toolkit import _boxed_rows, _reaction_rows, dashboard
    from organic_chemistry_toolkit._answer_key import _pdf
    from test_answer_key import _widgets, _text

    ui = dashboard("Problems")

    def field(label):
        return next(w for w in _widgets(ui) if getattr(w, "description", None) == label)

    def boxes(image):
        view = image.copy()
        view.info.update(choice_row=True, row_temperature="25")
        yield view, image, "CCBr", ("KCN", "ethanol-water", ""), ""
        blank = image.copy()
        blank.info.update(choice_row=True)
        yield blank, image, "", ("KOtBu", "tBuOH", ""), ""

    monkeypatch.setattr(_reaction_rows, "_rows", lambda *a, **kw: [])
    monkeypatch.setattr(_boxed_rows, "_boxed_rows", boxes)
    for action in ("Try arrow example", "Find reaction rows", "Read selected row"):
        field(action).click()
    assert field("Row temperature (°C)").value == "25"
    field("Row temperature (°C)").value = "30"
    field("Use reviewed drawing").click()
    draft = field("Problem text").value
    assert "Reagent: KCN" in draft and "Temperature: 30" in draft
    part = _Part(1, "Substitution", "", draft)
    part.review()
    part.run()
    assert part.figures and "KCN supplies cyanide" in _text(_pdf([part]))
    field("Reaction row").value = 1
    field("Read selected row").click()
    assert not field("Drawing SMILES").value and not field("Row temperature (°C)").value
    field("Use reviewed drawing").click()
    assert field("Problem text").value == draft
