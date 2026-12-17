from random import Random

from PIL import Image, ImageDraw
import pytest

from organic_chemistry_toolkit._exam_sheet import _solve
from organic_chemistry_toolkit._problem import _parse_problem, _SAMPLES
from organic_chemistry_toolkit._reaction_rows import _rows


def test_seeded_two_column_pages():
    rng = Random(4114)
    for _ in range(16):
        width = rng.randrange(550, 790)
        count = rng.randrange(2, 6)
        page = Image.new("RGB", (2*width, count*180), "white")
        pen = ImageDraw.Draw(page)
        for x in (0, width):
            for j in range(count):
                y = j*180 + 90 + rng.randint(-6, 6)
                a = x + rng.randint(55, 90)
                tip = x + rng.randint(385, 435)
                pen.line([(a, y), (a+35, y-25), (a+70, y)], "black", 3)
                pen.line((x+200, y, tip, y), "black", 3)
                pen.polygon([(tip, y), (tip-18, y-7), (tip-18, y+7)], "black")
                pen.text((x+240, y-22), rng.choice(["HBr", "Cl2", "PCC"]), fill="black")
        found = list(_rows(page))
        assert len(found) == 2*count
        assert all(70 <= m.width <= 140 and top and not bottom for _, m, top, bottom in found)
        # Printed products invalidate the repeated blank-column interpretation.
        for j in range(count):
            pen.rectangle((width+450, 80+j*180, width+490, 100+j*180), fill="black")
        assert not list(_rows(page))


def test_seeded_missing_reagents_and_intermediates():
    rng = Random(471)
    for n in rng.sample(range(3, 11), 6):
        target = "C"*n + "=O"
        options = ["BH3", "HBr", "H2/Pd-C"]
        rng.shuffle(options)
        _, data = _parse_problem(f"Task: synthesis\nStructures: C={'C'*(n-1)}; ?; {target}\n"
                                 "Reagents: ?; PCC\nChoices: " + "; ".join(options))
        result, explanation, structures = _solve(data)
        assert result["answers"].reagents.tolist() == [("BH3", "PCC")]
        assert structures[1][0] == "C"*n+"O" and "Route 1, step 2" in explanation


def test_mechanism_keeps_number_and_verified_steps():
    result, text, drawings = _solve(_parse_problem(_SAMPLES["Mechanism steps"])[1])
    assert result["steps"].verified.all() and len(drawings) == 3
    assert "Path 1, step 2" in text and "Path 2," not in text


def test_deuterium_in_puzzle_formula():
    data = dict(task="synthesis", structures="CC[Mg]Br; formula:C2H5D", reagents="D2O")
    assert _solve(data)[0]["status"] == "one match"
    data["structures"] = "CC[Mg]Br; formula:C2H6"
    assert _solve(data)[0]["status"] == "no match"


@pytest.mark.parametrize("task", ["synthesis", "mechanism", "hybridization"])
def test_never_discard_conflicting_fields(task):
    with pytest.raises(ValueError):
        _solve(dict(task=task, unexpected="CCO"))
