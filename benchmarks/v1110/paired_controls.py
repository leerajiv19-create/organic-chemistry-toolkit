"""Local paired drawing controls. Run with the drawing extras and local 9.pdf."""

from pathlib import Path

from PIL import ImageDraw, ImageOps

from organic_chemistry_toolkit._paired_drawing import _paired_preview
from organic_chemistry_toolkit._paired_geometry import _confirmed_pair
from organic_chemistry_toolkit._reaction_rows import _rows
from organic_chemistry_toolkit._spectrum_image import _page


def controls():
    paper = Path("test problems + data/Exams/9.pdf")
    rows = list(_rows(_page(paper.read_bytes(), 3), with_hints=True))
    if len(rows) != 5:
        raise ValueError("Check row detection")
    _, image, top, bottom, _ = rows[-1]
    pair = _paired_preview(image, top, bottom)
    print("Original preview:", pair)
    yield "original", True, _confirmed_pair(image, top, bottom, pair)
    padded = ImageOps.expand(image, (21, 8, 5, 17), "white")
    yield "translated", True, _confirmed_pair(padded, top, bottom, pair)
    for factor in (.9, 1.1, 1.5):
        scaled = image.resize(tuple(round(n*factor) for n in image.size))
        yield f"scaled {factor}", True, _confirmed_pair(scaled, top, bottom, pair)
    # Pixel edits refer only to this benchmark's unscaled, extracted crop.
    # Hold the actual preview fixed to isolate the independent geometry veto.
    if image.size != (329, 94):
        raise ValueError("Check edit alignment")
    for name, box in {
        "outer ring": (64, 38, 69, 48),
        "upper ring pi": (77, 25, 88, 31),
        "lower ring pi": (76, 55, 89, 62),
        "oxygen": (114, 34, 124, 39),
        "plus": (161, 25, 175, 38),
        "NC": (193, 48, 208, 63),
        "CN": (271, 13, 285, 28),
        "left attachment": (230, 61, 237, 68),
        "upper attachment": (275, 37, 280, 45),
        "methyl": (290, 60, 310, 75),
        "alkene pi": (256, 66, 267, 74),
    }.items():
        damaged = image.copy()
        ImageDraw.Draw(damaged).rectangle(box, "white")
        yield name, False, _confirmed_pair(damaged, top, bottom, pair)
    yield "conditions reversed", False, _confirmed_pair(image, bottom, top, pair)
    for i, (_, other, _, _, _) in enumerate(rows[:-1]):
        yield f"other drawing {i+1}", False, _confirmed_pair(other, top, bottom, pair)


if __name__ == "__main__":
    failures = []
    for name, expected, result in controls():
        print(name, "accepted" if result else "rejected")
        if result != expected:
            failures.append(name)
    if failures:
        raise SystemExit(f"Unexpected decisions: {failures}")
