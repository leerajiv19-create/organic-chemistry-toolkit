"""Read printed relative areas below a 1H plot, independently of its trace."""

from functools import lru_cache
from pathlib import Path
import re

import numpy as np
from PIL import Image, ImageFont
from scipy import ndimage


def _normalize(mask):
    glyph = Image.fromarray(mask.astype("float32"))
    return np.asarray(glyph.crop(glyph.getbbox()).resize((10, 14)))


@lru_cache(maxsize=1)
def _templates():
    """Render digits with bundled fonts only; no system fonts or OCR service."""
    from matplotlib import get_data_path

    path = Path(get_data_path()) / "fonts" / "ttf" / "DejaVuSans.ttf"
    fonts = [ImageFont.truetype(str(path), 40)]
    try:
        fonts.append(ImageFont.load_default(size=40))
    except TypeError:  # Pillow 10.0 has no scalable default font.
        pass
    templates = []
    for font in fonts:
        for digit in "0123456789":
            mask = font.getmask(digit, mode="L")
            templates.append(_normalize(np.asarray(mask).reshape(mask.size[::-1]) >= 128))
    return np.stack(templates).reshape(len(fonts), 10, 14, 10)


def _number(ink):
    """Require separated digits, a baseline decimal point and clear glyph matches."""
    height, width = ink.shape
    if height < 10 or not 1.2 * height < width < 6 * height:
        return None
    spans = ndimage.find_objects(ndimage.label(ink.any(axis=0))[0])
    if not 3 <= len(spans) <= 7:
        return None
    text = ""
    for (xs,) in spans:
        mask = ink[:, xs]
        rows = np.flatnonzero(mask.any(axis=1))
        h = rows[-1] - rows[0] + 1
        w = mask.shape[1]
        if rows[0] >= .65 * height and rows[-1] >= .85 * height and max(h, w) <= .32 * height:
            text += "."
        elif h >= .83 * height and .24 * height <= w <= .92 * height:
            errors = np.mean((_templates() - _normalize(mask)) ** 2, axis=(2, 3)).min(axis=0)
            best, second = np.argsort(errors)[:2]
            if errors[best] > .12 or errors[second] - errors[best] < .045:
                return None
            text += str(best)
        else:
            return None
    if re.fullmatch(r"(?:0|[1-9]\d{0,2})\.\d{1,3}", text) and float(text) > 0:
        return float(text)
    return None


def _bracket(mark):
    """A continuous horizontal bar with symmetric upright end caps."""
    height, width = mark.shape
    if width < 14 or height < 5 or height > width:
        return None
    bar = np.flatnonzero(mark.mean(axis=1) >= .95)
    if not bar.size or bar[-1] - bar[0] > width * .1:
        return None
    above = bar[0]
    if above < 2 or bar[-1] + above >= height + 2:
        return None
    edge = max(2, width // 12)
    caps = mark[:bar[-1] + above, :]
    if not (caps[:, :edge].any(axis=1).all() and caps[:, -edge:].any(axis=1).all()):
        return None
    # Only a central leader may extend below the caps.
    middle = width // 2
    outside = np.abs(np.arange(width) - middle) > edge
    if mark[:above - 1, edge:-edge].any() or mark[bar[-1] + above + 2:, outside].any():
        return None
    return int(2 * above + len(bar))


def _label(below, center, cap):
    # Read an isolated block immediately under the bracket. A gap wider
    # than typical inter-character spacing terminates the block.
    radius = 3 * cap
    strip = below[:9 * cap, max(0, center - radius):center + radius + 1]
    rows = np.flatnonzero(strip.any(axis=1))
    if not rows.size or rows[0] > cap:
        return None
    gaps = np.flatnonzero(np.diff(rows) > .55 * cap)
    last = rows[gaps[0]] if gaps.size else rows[-1]
    if last >= len(strip) - 1:
        return None
    block = strip[rows[0]:last + 1]
    columns = np.flatnonzero(block.any(axis=0))
    left, right = columns[0], columns[-1]
    if left == 0 or right == strip.shape[1] - 1:
        return None
    if abs((left + right) / 2 - min(center, radius)) > .4 * cap:
        return None
    block = block[:, left:right + 1]
    if block.shape[0] > block.shape[1]:
        block = np.rot90(block, -1)
    return _number(block)


def _integrals(image, box):
    """Return (inclusive absolute left x, right x, printed area) in reading order.

    Inspect only the margin below the inclusive plot crop. Skip unclear labels;
    no normalization to proton counts or inference from heights or curve steps.
    """
    left, _, right, bottom = map(int, box)
    start = bottom + 1
    stop = min(image.height, start + image.height // 4)
    if start >= stop or right <= left:
        return []
    margin = image.crop((left, start, right + 1, stop)).convert("L")
    ink = np.asarray(margin) < 145
    labels, count = ndimage.label(ink, np.ones((3, 3), bool))
    if count > 50000:
        return []
    result = []
    for index, (ys, xs) in enumerate(ndimage.find_objects(labels), 1):
        if xs.start == 0 or xs.stop == margin.width or xs.stop - xs.start < 14:
            continue
        cap = _bracket(labels[ys, xs] == index)
        if cap is None:
            continue
        area = _label(ink[ys.stop:], (xs.start + xs.stop) // 2, cap)
        if area is not None:
            result.append((left + xs.start, left + xs.stop - 1, area))
    return sorted(result)
