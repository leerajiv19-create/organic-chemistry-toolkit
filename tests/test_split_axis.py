"""Piecewise calibration must be supported by both the marks and the labels."""

from pathlib import Path

from matplotlib import get_data_path
from PIL import Image, ImageDraw, ImageFont, ImageOps
import pytest

from organic_chemistry_toolkit._spectrum_image import _digitize
from organic_chemistry_toolkit._split_axis import _split_axis


VALUES = (500, 750, 1000, 1250, 1750, 2250, 2750)


def _plot(values=VALUES, missing=None):
    image = Image.new("L", (840, 260), 255)
    draw = ImageDraw.Draw(image)
    font = ImageFont.truetype(str(Path(get_data_path()) / "fonts/ttf/DejaVuSans.ttf"), 20)
    draw.line((60, 200, 780, 200), fill=0)
    for i, value in enumerate(values):
        x = 60 + round(720 * i / (len(values) - 1))
        if i != missing:
            draw.line((x, 200, x, 209), fill=0)
        draw.text((x, 215), str(value), anchor="mt", font=font, fill=0)
    return image


def test_split_interpolation_both_sides():
    image = _plot()
    draw = ImageDraw.Draw(image)
    for x in (120, 600):
        draw.line((x, 40, x, 150), fill=0)
    axis = _split_axis(ImageOps.invert(image))
    assert axis["ticks"] == tuple(zip(range(60, 781, 120), VALUES))
    table, _, _ = _digitize(image, box=(axis["left"], 10, axis["right"], 160),
                            x_left=axis["x_left"], x_right=axis["x_right"], ticks=axis["ticks"])
    assert table.position.tolist() == pytest.approx([625, 2000])


def test_dashboard_does_not_silently_revert_to_linear_after_crop():
    from datetime import datetime, timezone
    from io import BytesIO
    from organic_chemistry_toolkit import dashboard

    def walk(widget):
        yield widget
        for child in getattr(widget, "children", ()):
            yield from walk(child)

    ui = dashboard("Problems")
    image = _plot()
    for x in (120, 600):
        ImageDraw.Draw(image).line((x, 40, x, 150), fill=0)
    buf = BytesIO()
    image.save(buf, format="PNG")
    upload = next(w for w in walk(ui) if getattr(w, "description", "") == "Import problem")
    upload.value = (dict(name="plot.png", type="image/png", content=buf.getbuffer(), size=buf.tell(),
                         last_modified=datetime.now(timezone.utc)),)
    f = {w.description: w for w in walk(ui) if hasattr(w, "description")}
    f["Image type"].value = "IR"
    f["Downward peaks (%T)"].value = False
    f["Read split IR scale (cm⁻¹)"].value = True
    f["Read horizontal axis"].click()
    f["Top / bottom pixels"].value = (10, 160)
    f["Extract peaks"].click()
    assert list(map(float, f["Reviewed peaks"].value.split())) == pytest.approx([625, 2000])
    f["Left / right pixels"].value = (61, 780)
    f["Extract peaks"].click()
    assert not f["Reviewed peaks"].value and f["Send to unknowns"].disabled


@pytest.mark.parametrize("values", [
    (1000, 2000, 3000),  # sparse
    (500, 750, 1000, 1250, 1500, 1750, 2000),  # straight
    (500, 750, 1100, 1250, 1750, 2250, 2750),  # inconsistent
    (500, 750, 1000, 1250, 1000, 750, 500),  # reversal
    (500, 750, 1000, 1250, 1750, 2250, 2750, 3000),  # second break
])
def test_reject_unverified_split(values):
    with pytest.raises(ValueError):
        _split_axis(_plot(values))


def test_require_printed_junction_and_one_panel():
    with pytest.raises(ValueError):
        _split_axis(_plot(missing=3))
    page = Image.new("L", (840, 520), 255)
    page.paste(_plot())
    page.paste(_plot(VALUES[::-1]), (0, 260))
    with pytest.raises(ValueError):
        _split_axis(page)


def _scan(name):
    path = Path(__file__).resolve().parents[1] / "test problems + data" / "Spectra" / name
    if not path.exists():
        pytest.skip("Private development scan is not distributed")
    return Image.open(path)


def test_local_split_ir():
    with _scan("Infrared-Spectrum-of-Purified-ANB-2287099770.png") as image:
        axis = _split_axis(image)
    pixels, values = zip(*axis["ticks"])
    assert pixels == pytest.approx((40, 117, 194, 272, 350, 427, 504, 582, 659, 736, 813), abs=1)
    assert values == (4000, 3500, 3000, 2500, 2000, 1750, 1500, 1250, 1000, 750, 500)


@pytest.mark.parametrize("name", ["ir-spectrum-of-co-2-l-2081266911.jpg", "IR.jpg"])
def test_local_sparse_and_straight_ir(name):
    with _scan(name) as image, pytest.raises(ValueError):
        _split_axis(image)
