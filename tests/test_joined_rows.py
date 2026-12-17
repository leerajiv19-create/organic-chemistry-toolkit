"""A joined pair requires both branches, a charged donor and an intact leaving group."""
import pytest
from PIL import Image, ImageDraw
from rdkit import Chem

from organic_chemistry_toolkit import check_balance, generate_mechanism, predict_reaction
from organic_chemistry_toolkit._boxed_rows import _boxed_rows


def _page():
    page = Image.new("RGB", (760, 340), "white")
    pen = ImageDraw.Draw(page)
    spans = page.info["reaction_spans"] = []

    def label(x, y, width, text):
        spans.append((x, y-7, x+width, y+7, text))
        pen.rectangle((x+1, y-5, x+width-1, y+5), fill="black")

    for y in (90, 240):
        pen.line((105, y, 200, y), "black", 2)
        pen.polygon([(185, y-5), (185, y+5), (200, y)], "black")
    label(5, 90, 70, "PhCH2OH")
    label(5, 240, 70, "CH3CH2CH2OH")
    label(300, 90, 60, "PhCH2")
    label(362, 90, 40, "ONa")
    for x in (368, 403):
        pen.ellipse((x-7, 63, x+7, 77), outline="black")
        pen.line((x-3, 70, x+3, 70), "black")
    pen.line((403, 67, 403, 73), "black")
    label(210, 240, 87, "CH3CH2CH2O")
    label(314, 240, 12, "S")
    for sign in (-1, 1):
        label(314, 240+29*sign, 12, "O")
        for x in (317, 323):
            pen.line((x, 240+10*sign, x, 240+18*sign), "black", 2)
    pen.line((301, 240, 311, 240), "black", 2)
    pen.line((331, 240, 350, 240), "black", 2)
    pen.polygon([(350, 240), (365, 214), (395, 214), (410, 240), (395, 266), (365, 266)],
                outline="black")
    for line in [(368, 219, 392, 219), (356, 240, 368, 261), (392, 261, 404, 240)]:
        pen.line(line, "black", 2)
    pen.line((410, 240, 428, 240), "black", 2)
    label(430, 240, 20, "CH")
    label(452, 245, 7, "3")
    pen.line([(475, 90), (485, 90), (485, 240), (475, 240)], "black", 2)
    pen.line((485, 165, 580, 165), "black", 2)
    pen.polygon([(565, 160), (565, 170), (580, 165)], "black")
    pen.rectangle((590, 100, 740, 230), outline="black", width=2)
    return page


def test_bracket_reads_different_chain_lengths():
    row, = _boxed_rows(_page())
    assert row[2:4] == ("CCCOS(=O)(=O)c1ccc(C)cc1", ("alkoxide/OTs", "", "[O-]Cc1ccccc1"))
    assert "TsCl" in row[4] and "NaH" in row[4]


@pytest.mark.parametrize("erase", [(360, 60, 376, 79), (395, 60, 411, 79), (480, 146, 490, 150),
                                   (564, 158, 582, 172), (312, 219, 327, 231), (366, 218, 394, 222),
                                   (452, 238, 460, 252), (175, 80, 201, 100)])
def test_missing_evidence_blocks_transfer(erase):
    page = _page()
    ImageDraw.Draw(page).rectangle(erase, fill="white")
    assert not list(_boxed_rows(page))


@pytest.mark.parametrize("partner", ["[O-]CCc1ccccc1", "c1ccccc1CC[O-]"])
def test_ether_oxygen_comes_from_partner(partner):
    report = generate_mechanism("CCOS(=O)(=O)c1ccc(C)cc1", "alkoxide/OTs", second=partner, show=False)
    step, = report["steps"].itertuples()
    assert step.verified and check_balance([step.before], [step.after])["balanced"]
    assert set(step.after.split(".")) == {"CCOCCc1ccccc1", "Cc1ccc(S(=O)(=O)[O-])cc1"}
    donor = {a.GetAtomMapNum()-1: a for a in Chem.MolFromSmiles(step.mapped_before).GetAtoms()}
    attack, departure = step.transfers
    assert donor[attack[0]].GetFormalCharge() == -1
    assert departure[1] != attack[0] and donor[departure[1]].GetSymbol() == "O"
    assert report["status"] == "unranked"


@pytest.mark.parametrize("chain,partner,solvent", [
    ("CC(C)", "C[O-]", ""), ("CC(C)(C)C", "C[O-]", ""), ("CC", "CCO", ""),
    ("CC", "CC(C)(C)[O-]", ""), ("CC", "C[O-]", "water"), ("CC", "[O-]c1ccccc1", ""),
])
def test_no_unjustified_ether(chain, partner, solvent):
    report = predict_reaction(chain+"OS(=O)(=O)c1ccc(C)cc1", "alkoxide/OTs", solvent, second=partner)
    assert report["candidates"].empty
