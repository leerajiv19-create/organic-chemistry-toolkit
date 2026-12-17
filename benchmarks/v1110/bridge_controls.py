"""Local F16 Q2e: render the original problem, then perturb only in memory."""

from pathlib import Path

from PIL import ImageDraw, ImageOps
from rdkit import Chem

from organic_chemistry_toolkit._bridge_geometry import _confirmed_bridge
from organic_chemistry_toolkit._drawing_reader import _printed_readings
from organic_chemistry_toolkit._reaction_rows import _rows
from organic_chemistry_toolkit._spectrum_image import _page


def page_controls():
    root = Path(__file__).resolve().parents[2]
    paper = root / "test problems + data/Exams/CU3451/Papers/51DWF16ex3.pdf"
    image = list(_rows(_page(paper.read_bytes(), 4)))[-1][1]
    assert image.size == (146, 163)
    readings = _printed_readings(image)
    expected = Chem.CanonSmiles("Br[C@H]1C[C@H]2CC[C@@H]1C2")
    assert _confirmed_bridge(image, readings) == expected, readings
    assert not _confirmed_bridge(image, ["", "", *readings[2:]])
    # Retain even the original OCR evidence to isolate the pixel veto.
    for transform in (ImageOps.flip, ImageOps.mirror):
        assert not _confirmed_bridge(transform(image), readings)
    for name, line, color in (
        ("joined crossing", (53, 62, 74, 57), "black"),
        ("broken bridge", (58, 46, 68, 46), "white"),
        ("extra branch", (116, 64, 134, 49), "black"),
        ("parallel stroke", (99, 84, 110, 65), "black"),
        ("damaged label", (92, 126, 107, 126), "white"),
        ("interrupted Br bond", (94, 106, 103, 106), "white"),
    ):
        damaged = image.copy()
        ImageDraw.Draw(damaged).line(line, color, width=3)
        assert not _confirmed_bridge(damaged, readings), name
    print("F16 Q2e:", readings, "->", expected)
    print("Missing corroboration, two reflections and six stroke controls passed.")


if __name__ == "__main__":
    page_controls()
