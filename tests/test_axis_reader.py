"""Check automatic calibration against printed labels, not inferred peak positions."""

from pathlib import Path

from matplotlib import get_data_path
from PIL import Image, ImageDraw, ImageFilter, ImageFont
import pytest

from organic_chemistry_toolkit._axis_reader import _axis, _crop_axis


def test_crop_extension_retains_calibration_and_rejects_distortion():
    axis = dict(left=60, right=660, x_left=8, x_right=2, note="")
    adjusted = _crop_axis(axis, (10, 680))
    assert (adjusted["x_left"], adjusted["x_right"]) == pytest.approx((8.5, 1.8))
    with pytest.raises(ValueError):
        _crop_axis(axis, (10, 800))
    with pytest.raises(ValueError):
        _crop_axis(dict(axis, ticks=((60, 8), (364, 5), (660, 2))), (10, 680))


def _plot(values, ticks=True):
    image = Image.new("RGB", (720, 280), "white")
    draw = ImageDraw.Draw(image)
    font = ImageFont.truetype(str(Path(get_data_path()) / "fonts/ttf/DejaVuSans.ttf"), 20)
    draw.line((60, 211, 660, 211), fill="navy")
    draw.line((60, 220, 660, 220), fill="black")
    for i, value in enumerate(values):
        x = 60 + round(600 * i / (len(values) - 1))
        if ticks:
            draw.line((x, 220, x, 228), fill="black")
        draw.text((x, 235), str(value), anchor="mt", font=font, fill="black")
    return image


@pytest.mark.parametrize("kind,values", [
    ("1H", [2.5, 2.0, 1.5, 1.0, 0.5, 0.0, -0.5]),
    ("1H", [-0.5, 0.0, 0.5, 1.0, 1.5, 2.0, 2.5]),
    ("13C", [200, 160, 120, 80, 40, 0]),
    ("EI", [0, 25, 50, 75, 100]),
    ("IR", [600, 1200, 1800, 2400, 3000]),
])
def test_direction_and_range_come_from_labels(kind, values):
    result = _axis(_plot(values), kind)
    assert (result["left"], result["right"]) == (60, 660)
    assert (result["x_left"], result["x_right"]) == (values[0], values[-1])
    assert "ticks" in result["note"]


@pytest.mark.parametrize("values", [
    [1, 2], [1, 1, 1, 1, 1], [0, 1, 4, 9, 16], [4, 3, 2, 3, 0], [0, 1, 2, 4, 5],
])
def test_reject_sparse_flat_or_inconsistent_labels(values):
    with pytest.raises(ValueError, match="linear axis"):
        _axis(_plot(values), "1H")


def test_require_tick_marks_and_one_scale():
    with pytest.raises(ValueError):
        _axis(_plot(range(6), ticks=False), "1H")
    page = Image.new("RGB", (720, 560), "white")
    page.paste(_plot(range(6)))
    page.paste(_plot(range(10, 4, -1)), (0, 280))
    with pytest.raises(ValueError):
        _axis(page, "1H")


def test_thumbnail_decimals_require_consistent_printed_values():
    font = ImageFont.truetype(str(Path(get_data_path()) / "fonts/ttf/DejaVuSans.ttf"), 20)
    for conflict in (False, True):
        image = Image.new("L", (1440, 220), 255)
        draw = ImageDraw.Draw(image)
        draw.line((60, 120, 1380, 120), fill=0, width=3)
        for i in range(12):
            x = 60 + 120 * i
            value = 9.1 if conflict and i == 5 else (22 + 3 * i) / 10
            draw.line((x, 120, x, 129), fill=0, width=3)
            draw.text((x, 138), str(value), font=font, fill=0, anchor="mt")
        image = image.resize((720, 110)).filter(ImageFilter.GaussianBlur(0.75))
        if conflict:
            with pytest.raises(ValueError, match="linear axis"):
                _axis(image, "1H")
        else:
            result = _axis(image, "1H")
            assert (result["x_left"], result["x_right"]) == (2.2, 5.5)


@pytest.mark.parametrize("length", [-7, 4])
def test_short_or_inward_ticks_need_a_consistent_scale(length):
    for values in ([12, 9, 6, 3], [12, 9, 6, 4]):
        image = _plot(values, ticks=False)
        draw = ImageDraw.Draw(image)
        for x in range(60, 661, 200):
            draw.line((x, 220, x, 220 + length), fill="black")
        if values[-1] == 3:
            result = _axis(image, "IR")
            assert (result["x_left"], result["x_right"]) == (12, 3)
        else:
            with pytest.raises(ValueError, match="linear axis"):
                _axis(image, "IR")


@pytest.mark.parametrize("name,kind,pixels,values", [
    ("nmr.jpg", "1H", (94, 3182), (11, -1)),
    ("IR.jpg", "IR", (211, 901), (3500, 500)),
    ("1-H-NMR-spectrum-of-JO-3756773571.png", "1H", (9, 779), (6, 0.5)),
    ("1-H-NMR-spectrum-of-SSIPA-1141383022.jpg", "1H", (62, 817), (8.5, 3.5)),
    ("1-H-NMR-spectrum-of-the-3-7-dibromo-10H-phenoxazin-10-yl4-hexylphenylmethanone-153203144.png",
     "1H", (42, 792), (8, 0)),
    ("Structure-and-1-H-NMR-spectrum-of-diflunisal_Q320-1350993496.jpg", "1H", (30, 284), (7.8, 6.8)),
    ("Dichloromethane_near_IR_spectrum-1570888817.png", "IR", (358, 3251), (860, 1660)),
    ("cbook-2103385189.png", "IR", (57, 493), (16, 4)),
])
def test_local_original_scans(name, kind, pixels, values):
    path = Path(__file__).resolve().parents[1] / "test problems + data" / "Spectra" / name
    if not path.exists():
        pytest.skip("Private development scan is not distributed")
    with Image.open(path) as image:
        result = _axis(image, kind)
    assert (result["left"], result["right"]) == pytest.approx(pixels, abs=1)
    assert (result["x_left"], result["x_right"]) == values
    if name == "IR.jpg":
        assert result["ticks"][0] == (211, 3500)
        assert result["ticks"][-1] == (901, 500)


@pytest.mark.parametrize("name", [
    "Infrared-Spectrum-of-Purified-ANB-2287099770.png",
    "ir-spectrum-of-co-2-l-2081266911.jpg",
])
def test_local_nonlinear_or_sparse_ir(name):
    path = Path(__file__).resolve().parents[1] / "test problems + data" / "Spectra" / name
    if not path.exists():
        pytest.skip("Private development scan is not distributed")
    with Image.open(path) as image, pytest.raises(ValueError, match="linear axis"):
        _axis(image, "IR")
