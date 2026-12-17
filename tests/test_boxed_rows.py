import pytest
from PIL import Image, ImageDraw

from organic_chemistry_toolkit import predict_reaction
from organic_chemistry_toolkit._boxed_rows import _alkyl_label, _boxed_rows


def test_condensed_chain_ends_and_abstentions():
    assert _alkyl_label("(CH3)2CHCH2CH2MgCl") == "CC(C)CC[Mg]Cl"
    assert _alkyl_label("CH3CH2OH") == "CCO"
    assert _alkyl_label("CH3(CH2)3CH2OH") == "CCCCCO"
    assert _alkyl_label("CH3(CH2)4OH") == "CCCCCO"
    assert not _alkyl_label("CH3(CH2)3CHO")
    for label in ("CH3CH2", "CH3CHMgBr", "CH3CH2OMgBr", "CH3CH2MgBrOH", "CH3CH2MgBr+H2O"):
        assert not _alkyl_label(label)


@pytest.mark.parametrize("chain,above,below,expected", [
    ("CH3CH2CH2Br", "Mg", "ether", ("CCCBr", ("Mg/ether", "ether", ""))),
    ("(CH3)3CCl", "CH3CH2ONa", "CH3CH2OH", ("CC(C)(C)Cl", ("NaOEt", "EtOH", ""))),
    ("CH3(CH2)4OH", "PCC", "CH2Cl2", ("CCCCCO", ("PCC", "CH2Cl2", ""))),
])
def test_boxed_chain_requires_complete_medium(chain, above, below, expected):
    page = Image.new("RGB", (600, 250), "white")
    pen = ImageDraw.Draw(page)
    pen.rectangle((365, 70, 525, 180), outline="black", width=2)
    pen.line((215, 125, 351, 125), fill="black", width=2)
    pen.polygon([(335, 120), (335, 130), (352, 125)], fill="black")
    page.info["reaction_spans"] = [(60, 112, 199, 134, chain), (240, 90, 320, 110, above),
                                    (240, 140, 320, 160, below)]
    row, = _boxed_rows(page)
    assert row[2:4] == expected
    page.info["reaction_spans"].pop()
    assert not list(_boxed_rows(page))


def test_short_halogen_arrow_rejects_products_and_incomplete_labels():
    page = Image.new("RGB", (1200, 250), "white")
    pen = ImageDraw.Draw(page)
    pen.line([(95, 125), (133, 94), (170, 125)], "black", 3)
    pen.line((390, 125, 440, 125), "black", 2)
    pen.polygon([(425, 121), (440, 125), (425, 129)], "black")
    page.info["reaction_spans"] = [(225, 116, 350, 135, "Br2+H2O")]
    assert not list(_boxed_rows(page))
    page.info["reaction_spans"].insert(0, (203, 116, 216, 135, "+"))
    row, = _boxed_rows(page)
    assert row[3] == ("Br2", "water", "")
    pen.line([(550, 125), (588, 94), (625, 125)], "black", 3)
    assert not list(_boxed_rows(page))


def test_vertical_quench_needs_an_empty_box_and_matching_label():
    page = Image.new("RGB", (500, 400), "white")
    pen = ImageDraw.Draw(page)
    pen.rectangle((100, 230, 370, 355), outline="black", width=2)
    pen.line((230, 165, 230, 220), fill="black", width=2)
    pen.polygon([(225, 207), (235, 207), (230, 222)], fill="black")
    chain = (140, 135, 310, 150, "CH3CH2MgBr")
    page.info["reaction_spans"] = [chain, (245, 175, 280, 190, "H2O")]
    assert not list(_boxed_rows(page))
    page.info["reaction_spans"][1] = (245, 175, 280, 190, "D2O")
    row, = _boxed_rows(page)
    assert row[2:4] == ("CC[Mg]Br", ("D2O", "", ""))
    pen.line((130, 260, 210, 290), fill="black")
    assert not list(_boxed_rows(page))


def test_hydroboration_then_pcc_tracks_intermediate():
    report = predict_reaction("C=CCC", "BH3 then PCC", solvent="THF")
    row, = report["candidates"].itertuples()
    first, second = row.changes["steps"]
    assert first["product"] == "CCCCO" and second["inputs"] == ("CCCCO",)
    assert row.products == (second["product"],) == ("CCCC=O",)
    assert "skeleton retained" in row.verification


@pytest.mark.parametrize("s,medium", [
    ("C=C(C)CC", ""), ("CC=CC", ""), ("C=CC=C", ""), ("C=CCO", ""), ("C=CCC", "water"),
])
def test_no_silent_choice_of_intermediate(s, medium):
    assert predict_reaction(s, "BH3 then PCC", solvent=medium)["candidates"].empty
