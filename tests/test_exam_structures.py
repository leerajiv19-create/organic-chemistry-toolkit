import pytest
from rdkit import Chem

from organic_chemistry_toolkit._answer_key import _Part
from organic_chemistry_toolkit._exam_names import _from_name
from organic_chemistry_toolkit._exam_sheet import _answer_images, _solve
from organic_chemistry_toolkit._paper_scan import _scan
from organic_chemistry_toolkit._problem import _SAMPLES
from test_exam_questions import _pdf


@pytest.mark.parametrize("name,smiles", [
    ("(E)-3-methyl-2-pentene", "C/C=C(/CC)C"),
    ("(Z)-4-methylhexa-1,3-diene", r"C=C/C=C(\CC)C"),
    ("(R)-3-methylpent-1-ene", "C=C[C@H](C)CC"),
    ("(3S, 4S)-3,4-dimethylhexane", "CC[C@H](C)[C@@H](C)CC"),
    ("2,2-dimethyloxirane", "O1CC1(C)C"),
    ("2-ethoxy-5-methylhexane", "CC(OCC)CCC(C)C"),
    ("pentane-2,3-diol", "CC(O)C(O)CC"),
])
def test_name_graph_after_serialization(name, smiles):
    assert _from_name(name)[0] == Chem.CanonSmiles(smiles)


@pytest.mark.parametrize("name", ["(E)-1-pentene", "(R)-3,4-dimethylhexane",
                                   "(2R,2S)-2-fluoropentane", "9-methylhexane",
                                   "2,2,2-trimethylbutane", "hexene", "3-methylpentane or hexane"])
def test_reject_ambiguous_and_invalid(name):
    with pytest.raises(ValueError):
        _from_name(name)


def test_numbered_questions_and_subpart_names():
    raw = _pdf((50, 700, "1. Draw the structures of the following compounds."),
               (50, 670, "A) (S)-2-bromobutane"), (50, 640, "B) 2,3-dimethylbutane"),
               (50, 530, "2 (12 pts) a) Give the configuration of each stereocenter."),
               (50, 480, "b) Describe the relationship between these structures."))
    rows = _scan(raw, 2)
    assert [r[0] for r in rows] == ["1A · draw name", "1B · draw name", "2A · configuration", "2B · relationship"]
    for row in rows[:2]:
        part = _Part(2, *row)
        part.review()
        part.run()
        assert part.state == "Calculated" and part.figures
    assert all(row[2].endswith("Structures: ") for row in rows[2:])


@pytest.mark.parametrize("pair,answer", [
    ("C[C@H](F)CC; C[C@@H](F)CC", "Enantiomers"),
    (r"C/C=C/C; C/C=C\C", "Diastereomers"),
    ("C[C@H](O)[C@H](O)C; C[C@@H](O)[C@@H](O)C", "Identical"),
    ("CC(F)CC; CC(F)CC", "Cannot assign"),
    ("CCO; COC", "Constitutional"),
    ("CCO; CO", "Not isomers"),
])
def test_isomer_scope(pair, answer):
    report, text, _ = _solve(dict(task="relationship", structures=pair))
    assert answer in text and report["limited"] == (answer == "Cannot assign")


def test_chair_and_resonance_figures():
    part = _Part(1, "chair", "", _SAMPLES["Chair flip"])
    part.review()
    part.run()
    assert "chair flip" in part.explanation and part.figures
    _, text, drawings = _solve(dict(task="resonance", structures="CC(=O)N"))
    first, second = _answer_images(drawings, "resonance")
    assert "neutral amide" in text
    assert [m.GetAtomWithIdx(3).GetFormalCharge() for m, _ in (first, second)] == [0, 1]


def test_repeated_ozone_label_does_not_copy_workup(monkeypatch):
    from PIL import Image, ImageDraw
    from organic_chemistry_toolkit import _paper_scan as scan

    label = Image.new("L", (160, 24), "white")
    ImageDraw.Draw(label).text((0, 0), "1) O3, CH2Cl2", fill="black", font_size=20)
    repeat, different = label.copy(), label.copy()
    ImageDraw.Draw(different).rectangle((80, 0, 159, 23), fill="black")
    lower = Image.new("L", (90, 24))
    def read(image):
        if image is lower:
            return ["2)H2O(+H2O2)"]
        return ["1)O3,CH2Cl2" if image is label else "1)O3,CH2Ch"]

    monkeypatch.setattr(scan, "_texts", read)
    monkeypatch.setattr(scan, "_conditions", lambda *args: ("", None))
    rows = [(label, label, x, lower, "", "CC=C(C)C", None, "") for x in (label, repeat, different)]
    assert not scan._ozone_labels(rows[1:])
    assert scan._ozone_labels(rows) == {id(repeat)}
    _, draft, _ = scan._reaction(rows[1], False, None, repeated=True)
    assert "Reagent: O3/H2O2\nSolvent: CH2Cl2" in draft


def test_mirror_argument_requires_equivalent_faces():
    from organic_chemistry_toolkit import predict_reaction
    for substrate, equivalent in [("CC=C1CCCC1", True), ("CC=C", False),
                                  ("C=C(C)[C@H](C)CC", False), ("C=C(C)C(C)CC", False)]:
        text = " ".join(predict_reaction(substrate, "BH3")["notes"])
        assert ("equal amounts" in text) == equivalent
