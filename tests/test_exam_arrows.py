import pytest
from PIL import Image, ImageDraw
from rdkit import Chem

from organic_chemistry_toolkit._exam_arrows import _curved_rows
from organic_chemistry_toolkit._exam_sheet import _solve
from organic_chemistry_toolkit._problem import _parse_problem


@pytest.mark.parametrize("donor,alcohol", [("[OH-]", "O"), ("C[O-]", "CO"), ("CC[O-]", "CCO")])
@pytest.mark.parametrize("halide", ["Cl", "Br", "I"])
def test_elimination_accounts_for_all_three_fragments(donor, alcohol, halide):
    report, text, _ = _solve(dict(task="arrows", move="elimination", structures=f"{donor}; {halide}C(C)C"))
    assert sorted(report["products"]) == sorted([alcohol, "C=CC", f"[{halide}-]"])
    assert len(report["arrows"]) == 3 and report["charge"] == -1 and "together" in text


@pytest.mark.parametrize("move,inputs", [
    ("elimination", "CO; CC(Br)C"), ("elimination", "C[O-]; CCC(Br)C"),
    ("elimination", "[OH-]; CC(I)C.O"), ("addition", "C[O-]; B(O)O"),
    ("addition", "[OH-]; [13CH3]B(C)C"), ("addition", "C[O-]; CC(Br)C"),
])
def test_reject_unspecified_sites_and_wrong_charge(move, inputs):
    with pytest.raises(ValueError):
        _solve(dict(task="arrows", move=move, structures=inputs))


def test_oxygen_donates_to_boron_with_charge_transfer():
    report, _, _ = _solve(dict(task="arrows", move="addition", structures="CC[O-]; CCB(CC)CC"))
    product, = report["products"]
    assert product == Chem.CanonSmiles("CCO[B-](CC)(CC)CC")
    assert len(report["arrows"]) == 1


def test_addition_requires_arch_direction_charge_and_blank():
    page = Image.new("RGB", (760, 300), "white")
    pen = ImageDraw.Draw(page)
    pen.line((415, 150, 517, 150), "black", 2)
    pen.polygon([(500, 144), (518, 150), (500, 156)], "black")
    page.info["reaction_spans"] = [(70, 136, 115, 160, "HO"), (158, 140, 173, 160, "+"),
                                   (207, 136, 316, 160, "B(CH3)3")]
    pen.arc((100, 90, 215, 168), 180, 355, "black", 2)
    pen.polygon([(209, 113), (219, 113), (215, 135)], "black")
    assert not list(_curved_rows(page))
    pen.line((118, 129, 129, 129), "black", 2)
    (_, draft), = _curved_rows(page)
    assert _solve(_parse_problem(draft)[1])[0]["products"] == [Chem.CanonSmiles("O[B-](C)(C)C")]
    wrong = page.copy()
    box = (97, 85, 220, 136)
    wrong.paste(page.crop(box).transpose(Image.Transpose.FLIP_LEFT_RIGHT), box)
    assert not list(_curved_rows(wrong))
    pen.line((559, 140, 588, 164), "black", 2)
    assert not list(_curved_rows(page))


def test_ring_carbon_neighbors_count_once():
    _, text, _ = _solve({"task": "carbon classes", "structures": "CC1(C)CCC1"})
    assert "primary: 2" in text and "secondary: 3" in text and "quaternary: 1" in text
