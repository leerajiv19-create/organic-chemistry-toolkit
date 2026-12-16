"""Printed areas must be supported by both brackets and readable labels."""

from pathlib import Path

import pytest
from matplotlib import get_data_path
from PIL import Image, ImageDraw, ImageFont

from organic_chemistry_toolkit._integral_reader import _integrals


def test_private_original():
    path = Path(__file__).resolve().parents[1] / "test problems + data" / "Spectra" / "nmr.jpg"
    if not path.is_file():
        pytest.skip("Private original spectrum is not distributed")
    with Image.open(path) as image:
        assert _integrals(image, (94, 1480, 3183, 2115)) == [
            (564, 643, .96), (992, 1110, 1.97), (1166, 1284, 1.77), (2392, 2471, 2.30),
        ]


def _example(text, vertical=False, caps=True):
    image = Image.new("RGB", (600, 600), "white")
    draw = ImageDraw.Draw(image)
    draw.line([(70, 420), (276, 420), (280, 50), (284, 420), (530, 420)], "red")
    draw.line((210, 465, 350, 465), "green", 2)
    if caps:
        for x in (210, 350):
            draw.line((x, 457, x, 473), "green", 2)
    font = ImageFont.truetype(str(Path(get_data_path()) / "fonts/ttf/DejaVuSans.ttf"), 28)
    label = Image.new("L", (150, 40))
    ImageDraw.Draw(label).text((0, 0), text, fill=255, font=font, anchor="lt")
    if label.getbbox():
        label = label.crop(label.getbbox())
        if vertical:
            label = label.transpose(Image.Transpose.ROTATE_90)
        image.paste("navy", (280 - label.width // 2, 480), label)
    return image


@pytest.mark.parametrize("text,vertical", [("3.45", True), ("8.12", False), ("12.5", False)])
def test_printed_value_and_absolute_span(text, vertical):
    image = _example(text, vertical)
    assert _integrals(image, (70, 20, 530, 450)) == [(210, 351, float(text))]
    assert _integrals(image, (70, 20, 530, 599)) == []


@pytest.mark.parametrize("text", ["", "0.00", "125", "?.27", "1.2.3", "-1.25"])
def test_missing_or_invalid_number(text):
    assert _integrals(_example(text), (70, 20, 530, 450)) == []


def test_no_area_from_axis_or_peak_height():
    assert _integrals(_example("2.45", caps=False), (70, 20, 530, 450)) == []
