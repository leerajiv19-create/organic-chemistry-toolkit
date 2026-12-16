"""Raster peak picking against known stick positions and analytic bands."""

from io import BytesIO
import sys

import numpy as np
from PIL import Image, ImageDraw
import pytest

from organic_chemistry_toolkit._spectrum_image import _digitize, _page


def _encode(image, fmt, **kwargs):
    data = BytesIO()
    image.save(data, format=fmt, **kwargs)
    return data.getvalue()


def test_transparent_sticks_with_dark_grid_labels_and_reversed_axis():
    image = Image.new("RGBA", (501, 221))
    draw = ImageDraw.Draw(image)
    for x in range(50, 451, 50):
        draw.line((x, 10, x, 190), fill="black")
    for y in range(20, 181, 40):
        draw.line((50, y, 450, y), fill="black")
    draw.text((215, 50), "solvent", fill="black")
    draw.line((217, 61, 163, 83), fill="black")
    for x, y in [(130, 40), (254, 155), (340, 172), (370, 110), (480, 25)]:
        draw.line((x, y, x, 180), fill="navy")
    source = _page(_encode(image, "PNG"))
    opts = dict(box=(50, 10, 450, 190), x_left=10, x_right=0)
    table, overlay, warnings = _digitize(source, **opts)
    assert list(table.columns) == ["position", "height", "pixel"]
    assert list(table.pixel) == [130, 254, 370]
    assert list(table.position) == pytest.approx([8, 4.9, 2])
    assert list(table.height) == pytest.approx([1, 25 / 140, 0.5], abs=0.02)
    assert any("integral" in w for w in warnings)
    assert overlay.size == image.size
    assert overlay.getpixel((130, 36)) != source.getpixel((130, 36))
    assert list(_digitize(source, prominence=0.3, **opts)[0].pixel) == [130, 370]
    assert list(_digitize(source, prominence=0.04, **opts)[0].pixel) == [130, 254, 340, 370]


@pytest.mark.parametrize("downward", [False, True])
def test_noisy_compressed_bands(downward):
    image = Image.new("RGB", (641, 241), "white")
    draw = ImageDraw.Draw(image)
    for x in range(0, 641, 40):
        draw.line((x, 0, x, 240), fill="lightgray")
    x = np.arange(641)
    excursion = 160 * np.exp(-((x - 142) / 25)**2) + 80 * np.exp(-((x - 501) / 7)**2)
    y = 25 + excursion if downward else 215 - excursion
    draw.line(list(zip(x.tolist(), y.round().astype(int).tolist())), fill="#802000", width=2)
    draw.text((320, 100), "A = 0.21", fill="black")
    noise = np.random.default_rng(9).normal(0, 9, (241, 641, 1))
    noisy = Image.fromarray(np.clip(np.asarray(image) + noise, 0, 255).astype("uint8"))
    source = _page(_encode(noisy, "JPEG", quality=65))
    table, _, _ = _digitize(source, box=(0, 0, 640, 240), x_left=400, x_right=3600, downward=downward)
    assert list(table.position) == pytest.approx([1110, 2905], abs=10)
    assert list(table.height) == pytest.approx([1, 0.5], abs=0.03)


def test_scan_bridges_printing_gaps_and_suppresses_isolated_dust():
    x = np.arange(501)
    y = 30 + 110*np.exp(-((x-120)/30)**2) + 70*np.exp(-((x-410)/13)**2)
    pixels = np.full((180, len(x)), 250, dtype=np.uint8)
    pixels[y.round().astype(int), x] = 155
    pixels[:, ::5] = 250
    pixels[165, 300] = 0
    table, _, _ = _digitize(Image.fromarray(pixels), box=(0, 0, 500, 179),
                            x_left=3500, x_right=500, downward=True, scan=True)
    assert table.position.tolist() == pytest.approx([2780, 1040], abs=6)


def test_scan_tick_interpolation_and_stale_calibration():
    image = Image.new("L", (601, 101), 255)
    draw = ImageDraw.Draw(image)
    for x in (149, 298, 449):
        draw.line((x, 10, x, 90), fill=0)
    options = dict(box=(0, 0, 600, 100), x_left=3500, x_right=500,
                   ticks=((0, 3500), (298, 2000), (600, 500)))
    table, _, _ = _digitize(image, **options)
    assert table.position.tolist() == pytest.approx([2750, 2000, 1250])
    with pytest.raises(ValueError, match="endpoints"):
        _digitize(image, **(options | {"x_left": 3400}))


@pytest.mark.parametrize("unit,factor", [("µm", 1), ("nm", 1000)])
def test_wavelength_conversion_after_pixel_calibration(unit, factor):
    image = Image.new("L", (201, 100), 255)
    ImageDraw.Draw(image).line((100, 5, 100, 95), fill=200)
    opts = dict(box=(0, 0, 200, 99), x_left=15*factor, x_right=5*factor,
                contrast=45, wavelength=unit, downward=True)
    table, _, _ = _digitize(image, **opts)
    assert table.position.tolist() == pytest.approx([1000])
    with pytest.raises(ValueError, match="positive"):
        _digitize(image, **(opts | {"x_right": 0}))


def test_empty_and_bad_calibration():
    image = Image.new("L", (200, 200), 255)
    opts = dict(box=(0, 0, 199, 199), x_left=0, x_right=1)
    table, _, warnings = _digitize(image, **opts)
    assert table.empty and any("No peaks" in w for w in warnings)
    for change in [dict(x_left=1), dict(x_right=np.inf), dict(prominence=-1),
                   dict(box=(10, 0, 200, 199)), dict(box=(20, 0, 10, 199))]:
        with pytest.raises(ValueError):
            _digitize(image, **(opts | change))


def test_format_errors_and_optional_pdf(monkeypatch):
    with pytest.raises(ValueError):
        _page(b"not an image")
    with pytest.raises(ValueError):
        _page(b"", page=0)
    monkeypatch.setitem(sys.modules, "pypdfium2", None)
    with pytest.raises(ImportError, match="pypdfium2"):
        _page(b"%PDF-1.4")


def test_pdf_one_based_render():
    pytest.importorskip("pypdfium2")
    first = Image.new("RGB", (100, 100), "white")
    second = Image.new("RGB", (300, 200), "white")
    ImageDraw.Draw(second).line((120, 35, 120, 180), fill="black", width=2)
    data = _encode(first, "PDF", save_all=True, append_images=[second], resolution=144)
    assert _page(data).size == first.size
    image = _page(data, page=2)
    assert image.size == second.size
    peaks, _, _ = _digitize(image, box=(0, 0, 299, 199), x_left=0, x_right=299)
    assert list(peaks.position) == pytest.approx([120], abs=1)
    with pytest.raises(ValueError):
        _page(data, page=3)
