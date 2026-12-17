"""Original paired wedge/hash drawings with independent expected configurations."""
from PIL import Image, ImageDraw
import pytest
from rdkit import Chem

from organic_chemistry_toolkit._diaryl_reader import _diaryl


def _draw(left, right):
    image = Image.new("RGB", (180, 130), "white")
    image.info["row_origin"] = (0, 0)
    pen = ImageDraw.Draw(image)
    pen.line((70, 60, 110, 60), "black", 2)
    spans = []
    for atom, sign, top in [(70, -1, left), (110, 1, right)]:
        pen.line((atom, 60, atom+sign*13, 35), "black", 2)
        pen.polygon([(atom, 60), (atom+sign*12, 92), (atom+sign*19, 90)], "black")
        for n in range(1, 6):
            x = atom+sign*6*n
            pen.line((x, 60+n*2, x, 60+n*3), "black")
        for dx, y, label in [(16, 24, top), (48, 75, "Ph"), (32, 105, "CH3")]:
            x = atom+sign*dx
            spans.append((x-8, y-6, x+8, y+6, label))
    return image, spans


@pytest.mark.parametrize("left,right,codes", [("H", "Br", ["R", "S"]), ("Br", "H", ["S", "R"])])
def test_upper_label_swap_mirrors_both_centers(left, right, codes):
    image, spans = _draw(left, right)
    mol = Chem.MolFromSmiles(_diaryl(image, spans))
    assert [s for _, s in Chem.FindMolChiralCenters(mol, useLegacyImplementation=False)] == codes
    assert not _diaryl(image, spans[:-1])
    ImageDraw.Draw(image).rectangle((34, 62, 53, 80), "white")
    assert not _diaryl(image, spans)
