"""Perturb the printed branches without changing any archived paper or answer key."""
from hashlib import sha256
from pathlib import Path
import json

from PIL import ImageDraw
from rdkit import Chem

from organic_chemistry_toolkit import check_balance, generate_mechanism
from organic_chemistry_toolkit._boxed_rows import _boxed_rows
from organic_chemistry_toolkit._spectrum_image import _page


HERE = Path(__file__).resolve().parent


def pairs(page):
    return [row for row in _boxed_rows(page) if row[3][0] == "alkoxide/OTs"]


def page_controls():
    record = json.loads((HERE / "f14_first.json").read_bytes())["exams"][2]
    data = (HERE.parents[1] / "test problems + data/Exams/CU3451/Papers/51ZTF14ex3.pdf").read_bytes()
    assert sha256(data).hexdigest() == record["sha256"]
    page = _page(data, 4, reaction_prompt=True)
    assert page.size == (1224, 1584)
    row, = pairs(page)
    assert row[2:4] == ("CCOS(=O)(=O)c1ccc(C)cc1", ("alkoxide/OTs", "", "[O-]CCc1ccccc1"))
    assert "NaH" in row[4] and "TsCl" in row[4]
    erase = {
        "minus": (603, 668, 619, 685), "plus": (635, 670, 655, 687),
        "final arrowhead": (756, 760, 780, 780), "O–S": (490, 841, 498, 860),
        "sulfonyl O": (500, 812, 516, 831), "ring pi bond": (553, 830, 576, 834),
        "methyl subscript": (640, 840, 660, 870), "chain subscript": (555, 695, 567, 709),
        "upper hook": (663, 694, 683, 701), "incoming arrow": (300, 851, 371, 857),
    }
    for name, region in erase.items():
        copy = page.copy()
        ImageDraw.Draw(copy).rectangle(region, "white")
        assert not pairs(copy), name
    filled = page.copy()
    ImageDraw.Draw(filled).rectangle((800, 720, 830, 750), "black")
    assert not pairs(filled)
    for label in ("PhCH", "ONa", "S", "OH"):
        copy = page.copy()
        copy.info["reaction_spans"] = [s for s in page.info["reaction_spans"]
                                       if not (s[-1] == label and 650 < s[1] < 880)]
        if label == "OH":
            # Losing the precursors still leaves the two printed intermediates.
            remaining, = pairs(copy)
            assert remaining[2:4] == row[2:4] and "NaH" not in remaining[4] and "TsCl" not in remaining[4]
        else:
            assert not pairs(copy), label
    print("Original pair, 10 erasures, occupied box and 4 label controls passed")


def chemistry_controls():
    for n in range(1, 8):
        for j in range(1, 7):
            ester = "C"*n + "OS(=O)(=O)c1ccc(C)cc1"
            alkoxide = "c1ccccc1" + "C"*j + "[O-]"
            expected = Chem.CanonSmiles("C"*n + "O" + "C"*j + "c1ccccc1")
            flow = generate_mechanism(ester, "alkoxide/OTs", second=alkoxide, show=False)
            step, = flow["steps"].itertuples()
            assert flow["candidates"].products.tolist() == [(expected,)]
            assert step.verified and check_balance([step.before], [step.after])["balanced"]
            assert set(step.after.split(".")) == {expected, "Cc1ccc(S(=O)(=O)[O-])cc1"}
    print("42 supplied chain combinations passed; these are not additional exam questions")


if __name__ == "__main__":
    page_controls()
    chemistry_controls()
