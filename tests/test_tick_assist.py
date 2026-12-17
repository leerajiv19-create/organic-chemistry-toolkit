"""Synthetic printed axes; no course PDFs required."""

from PIL import Image, ImageDraw
import pytest

from organic_chemistry_toolkit._spectrum_image import _digitize
from organic_chemistry_toolkit._tick_assist import _assist


BOX = (30, 10, 430, 130)
MARKS = (30, 85, 139, 191, 242, 291, 339, 385, 430)


def _plot(marks=MARKS, rules=(144,)):
    image = Image.new("RGB", (460, 205), "white")
    draw = ImageDraw.Draw(image)
    draw.line((242, 20, 242, 110), "black")
    for y in rules:
        def row(x):
            return y + round(4 * ((x - 230) / 200) ** 2)

        draw.line([(x, row(x)) for x in range(30, 431)], "black")
        for x in marks:
            draw.line((x, row(x), x, row(x) + 7), "black")
    return image


def test_corrects_warp_with_approximate_endpoints_and_no_labels():
    image = _plot()
    ticks = _assist(image, BOX, 3.98, 0.02)
    assert ticks[0] == (30, 3.98) and ticks[-1] == (430, 0.02)
    table, _, _ = _digitize(image, box=BOX, x_left=3.98, x_right=0.02, ticks=ticks)
    assert table.position.tolist() == pytest.approx([2.0])


def test_negative_decimal_grid_and_transparent_background():
    image = _plot().convert("RGBA")
    image.putalpha(image.convert("L").point(lambda v: 255 - v))
    ticks = _assist(image, BOX, 0.6, -0.2)
    assert ticks[-3:] == [(339, 0.0), (385, -0.1), (430, -0.2)]


@pytest.mark.parametrize("marks,rules", [
    (MARKS, ()), ((), (145,)), (MARKS, (142, 168)),
    (MARKS[1:], (145,)), (MARKS[:4] + MARKS[5:], (145,)),
    (MARKS[:4] + (220,) + MARKS[5:], (145,)),
])
def test_declines_missing_or_competing_evidence(marks, rules):
    with pytest.raises(ValueError):
        _assist(_plot(marks, rules), BOX, 4, 0)


@pytest.mark.parametrize("left,right", [
    (0, 4), (4, 4), (float("nan"), 0), (4, float("-inf")), (3, 0), (4.2, 0.2),
])
def test_declines_invalid_or_inconsistent_scale(left, right):
    with pytest.raises(ValueError):
        _assist(_plot(), BOX, left, right)


@pytest.mark.parametrize("box", [(-5, 10, 430, 130), (30, 10, 430, 204), (10, 20)])
def test_declines_invalid_box(box):
    with pytest.raises(ValueError):
        _assist(_plot(), box, 4, 0)
