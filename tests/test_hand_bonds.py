from PIL import Image, ImageDraw, ImageOps
import pytest

from organic_chemistry_toolkit._hand_bonds import _labeled_ring, _suggest


def test_aromatic_circle_and_detached_label_need_unambiguous_reading():
    im = Image.new("L", (240, 300), 255)
    pen = ImageDraw.Draw(im)
    pen.line([(120, 90), (190, 130), (190, 210), (120, 250), (50, 210),
              (50, 130), (120, 90), (120, 45)], 0, 4)
    pen.ellipse((92, 142, 148, 198), outline=0, width=4)
    pen.line([(89, 32), (89, 10), (104, 32), (104, 10)], 0, 3)
    pen.line((117, 10, 117, 32), 0, 3)
    pen.line((130, 10, 130, 32), 0, 3)
    pen.line((117, 20, 130, 20), 0, 3)
    pen.line([(137, 24), (145, 24), (137, 35), (145, 35)], 0, 3)
    assert _labeled_ring(im, lambda _: ["NH2"]) == ["Nc1ccccc1"]
    assert not _labeled_ring(im, lambda _: ["NH2", "OH"])
    pen.rectangle((90, 140, 150, 200), fill=255)
    assert not _labeled_ring(im, lambda _: ["NH2"])


@pytest.mark.parametrize("bottom, expected", [
    ([], "O=C1CCCC1"),
    ([(93, 215)], "O=C1CCCCC1"),
])
def test_distorted_carbonyl_ring_needs_two_strokes(bottom, expected):
    im = Image.new("L", (190, 240), 255)
    pen = ImageDraw.Draw(im)
    poly = [(92, 79), (153, 119), (144, 180), *bottom, (44, 181), (31, 113)]
    pen.line(poly + [poly[0]], 0, 4)
    pen.ellipse((82, 10, 102, 32), outline=0, width=3)
    pen.line((86, 40, 86, 84), 0, 4)
    assert not _suggest(im)
    pen.line((98, 40, 98, 84), 0, 4)
    assert _suggest(im) == [expected]
    assert _suggest(ImageOps.flip(im)) == [expected]


def test_collect_branches_at_alkene_ends():
    im = Image.new("L", (205, 140), 255)
    pen = ImageDraw.Draw(im)
    pen.line([(35, 12), (70, 70), (32, 124)], 0, 4)
    pen.line((70, 70, 139, 70), 0, 4)
    assert not _suggest(im)
    pen.line((80, 81, 137, 81), 0, 4)
    assert _suggest(im) == ["C=C(C)C"]
    pen.line((139, 70, 175, 25), 0, 4)
    assert _suggest(im) == ["CC=C(C)C"]


def test_no_guess_from_metadata_or_isolated_symbol():
    im = Image.new("RGB", (130, 120), "white")
    im.info["SMILES"] = "CCO"
    assert not _suggest(im)
    ImageDraw.Draw(im).ellipse((27, 36, 86, 96), outline="black", width=5)
    assert not _suggest(im)
