"""Printed row substrates: no private papers or embedded structure metadata."""

from io import BytesIO

from PIL import Image
import pytest
from rdkit import Chem
from rdkit.Chem import Draw

from organic_chemistry_toolkit import _drawing_reader as reader


def _print(smiles):
    drawer = Draw.MolDraw2DCairo(260, 150)
    drawer.drawOptions().useBWAtomPalette()
    drawer.DrawMolecule(Chem.MolFromSmiles(smiles))
    drawer.FinishDrawing()
    return Image.open(BytesIO(drawer.GetDrawingText())).convert("RGB")


@pytest.mark.parametrize("smiles", [
    "Br[C@H]1C=CCC1",
    "C[C@H](C(=O)O)[C@@H](C)C(=O)O",
    "O=[N+]([O-])c1ccc(F)cc1",
])
def test_printed_stereo_and_labels_from_pixels(smiles):
    if not reader._jar().is_file():
        pytest.skip("Optional MolVec installation unavailable")
    try:
        reader._java()
    except ValueError:
        pytest.skip("Optional Java runtime unavailable")
    assert reader._printed_readings(_print(smiles)) == [Chem.CanonSmiles(smiles)] * 2


@pytest.mark.parametrize("second", ["C[C@@H](O)CC", "CC(O)CC", ""])
def test_printed_review_never_votes_away_disagreement(monkeypatch, second):
    first = "C[C@H](O)CC"
    answers = iter([first, second, first])
    images = []

    def recognize(image):
        images.append(image)
        value = next(answers)
        if not value:
            raise reader._Unreadable()
        return value

    monkeypatch.setattr(reader, "_run_molvec", recognize)
    assert reader._printed_readings(_print(first)) == [first, second]
    assert images[0].size != images[1].size
    assert all(not image.info and len(image.getcolors()) > 2 for image in images)


def test_small_bromide_requires_both_glyph_and_hashes(monkeypatch):
    from PIL import ImageDraw
    image = Image.new("L", (150, 110), 255)
    pen = ImageDraw.Draw(image)
    pen.line([(10, 90), (40, 70), (70, 90), (100, 70), (130, 90)], 0, 2)
    for y in range(45, 65, 6):
        pen.rectangle((96, y, 103, y+1), fill=0)
    assert not reader._fine_bromide(image)
    pen.rectangle((94, 20, 107, 40), outline=0, width=3)
    pen.line((94, 30, 107, 30), 0, 3)
    pen.line([(111, 40), (111, 26), (118, 26)], 0, 3)
    assert reader._fine_bromide(image)
    for wrong in ("CCCC(C)Br", "CCC[C@@H](C)O"):
        monkeypatch.setattr(reader, "_run_molvec", lambda _: wrong)
        assert len(set(reader._printed_readings(image))) > 1
    answers = iter(["CCC[C@@H](C)Br", "CCC[C@H](C)Br", "CCC[C@@H](C)Br"])
    monkeypatch.setattr(reader, "_run_molvec", lambda _: next(answers))
    assert len(set(reader._printed_readings(image))) > 1


def test_alternate_charge_reading_remains_review_only(monkeypatch):
    answers = ["CC[NH3+]", "CCN", "CC[NH-]"]
    values = iter(answers)
    monkeypatch.setattr(reader, "_run_molvec", lambda image: next(values))
    assert reader._printed_readings(_print(answers[0])) == answers


def test_small_print_requires_visible_labels_and_complete_stereo(monkeypatch):
    from PIL import ImageDraw
    image = Image.new("L", (250, 100), 255)
    pen = ImageDraw.Draw(image)
    pen.line([(42, 45), (80, 65), (115, 45), (150, 65), (187, 45)], 0, 2)
    for x in (10, 195):
        pen.rectangle((x, 28, x+13, 48), outline=0, width=3)
        pen.line((x, 38, x+13, 38), 0, 3)
        pen.line([(x+17, 48), (x+17, 34), (x+24, 34)], 0, 3)
    assert reader._small_print(image) == "dibromide"
    monkeypatch.setattr(reader, "_run_molvec", lambda _: "CCCCCCBr")
    assert len(set(reader._printed_readings(image))) > 1
    pen.rectangle((0, 0, 38, 99), fill=255)
    assert reader._small_print(image) is None

    image = Image.new("L", (150, 120), 255)
    pen = ImageDraw.Draw(image)
    pen.polygon([(40, 30), (75, 10), (110, 30), (110, 60), (75, 80), (40, 60)], outline=0, width=2)
    for y in range(85, 115, 6):
        pen.rectangle((71, y, 78, y+2), fill=0)
    assert reader._small_print(image) == "ring hashes"
    monkeypatch.setattr(reader, "_run_molvec", lambda _: "C=C1CCC[C@@H](C)C1")
    assert len(set(reader._printed_readings(image))) > 1
    pen.ellipse((120, 10, 130, 25), outline=0, width=2)
    assert reader._small_print(image) is None


def test_tapered_diagonal_hashes_need_agreement_and_two_centers(monkeypatch):
    from PIL import ImageDraw
    image = Image.new("L", (120, 125), 255)
    pen = ImageDraw.Draw(image)
    pen.polygon([(60, 24), (92, 47), (79, 81), (41, 81), (28, 47)], outline=0, width=2)
    pen.polygon([(60, 24), (57, 4), (63, 4)], fill=0)
    for i in range(5):
        x, y = 38-4*i, 85+4*i
        pen.line((x, y, x+i//2, y+i//2), fill=0)
    assert reader._small_print(image) == "tapered hashes"
    smi = "C[C@H]1CC[C@H](C)C1"
    for second in (smi, "C[C@@H]1CC[C@H](C)C1"):
        answers = iter((smi, second, smi))
        monkeypatch.setattr(reader, "_run_molvec", lambda _: next(answers))
        assert (len(set(reader._printed_readings(image))) == 1) == (second == smi)
    monkeypatch.setattr(reader, "_run_molvec", lambda _: "CC1CCCC1")
    assert len(set(reader._printed_readings(image))) > 1


def test_phenyl_reading_requires_isolated_label_and_hash_direction(monkeypatch):
    from PIL import ImageDraw
    from organic_chemistry_toolkit import _reaction_rows as rows
    image = Image.new("L", (180, 150), 255)
    pen = ImageDraw.Draw(image)
    pen.line([(10, 55), (48, 33), (87, 55), (124, 33)], 0, 2)
    for j in range(7):
        x, y = 112-3*j, 95-5*j
        pen.line((x-3, y+2, x+3, y-2), 0, 2)
    pen.rectangle((115, 100, 126, 108), outline=0, width=2)
    pen.line((115, 100, 115, 115), 0, 2)
    pen.line([(129, 100), (129, 115), (129, 106), (139, 106), (139, 115)], 0, 2)
    label = ["Ph"]
    monkeypatch.setattr(rows, "_texts", lambda _: label)
    assert reader._terminal_phenyl(image) is not None
    label.append("PH")
    assert reader._terminal_phenyl(image) is None
    label.pop()
    pen.line((155, 110, 170, 130), 0, 3)
    assert reader._terminal_phenyl(image) is None


def test_phenyl_expansion_requires_an_independent_ring_reading(monkeypatch):
    image = _print("CC[C@@H](Br)c1ccccc1")
    monkeypatch.setattr(reader, "_fine_bromide", lambda _: True)
    monkeypatch.setattr(reader, "_terminal_phenyl", lambda _: "hashed phenyl")
    first = "CC[C@H](P)Br"
    expected = Chem.CanonSmiles("CC[C@@H](Br)c1ccccc1")
    for second in (first, expected, Chem.CanonSmiles("CC[C@H](Br)c1ccccc1")):
        answers = iter([first, second, first])
        monkeypatch.setattr(reader, "_run_molvec", lambda _: next(answers))
        readings = reader._printed_readings(image)
        assert (len(set(readings)) == 1) == (second == expected)
    for unrelated in ("CP", "CC[C@H](P(C)C)Br", "PCC[C@@H](Br)P"):
        assert reader._phenyl_reading(unrelated) == unrelated
