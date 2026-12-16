"""Conservative offline calibration for a single horizontal spectrum axis."""

from functools import lru_cache
from pathlib import Path
import re

import numpy as np
from PIL import Image, ImageDraw, ImageFont
from scipy import ndimage

from ._spectrum_image import _check_size, _rgb


def _runs(mask):
    edges = np.flatnonzero(np.diff(np.r_[False, mask, False]))
    return zip(edges[::2].tolist(), edges[1::2].tolist())


def _vector(glyph):
    pixels = np.asarray(glyph.resize((16, 24), Image.Resampling.BILINEAR), dtype=float).ravel()
    pixels -= pixels.mean()
    return pixels / max(1, np.linalg.norm(pixels))


@lru_cache(maxsize=1)
def _digits():
    """Normalized digit shapes from fonts shipped with Matplotlib and Pillow."""
    from matplotlib import get_data_path

    root = Path(get_data_path()) / "fonts" / "ttf"
    fonts = [
        ImageFont.truetype(str(root / f"{face}.ttf"), 40)
        for face in ("DejaVuSans", "DejaVuSerif", "STIXGeneral")
    ]
    fonts.extend(ImageFont.truetype(str(root / "DejaVuSans.ttf"), size) for size in (14, 16, 18))
    fonts.append(ImageFont.load_default())
    samples = []
    for font in fonts:
        for digit in "0123456789":
            image = Image.new("L", (64, 64))
            ImageDraw.Draw(image).text((1, 1), digit, font=font, fill=255)
            samples.append(_vector(image.crop(image.getbbox())))
    return np.stack(samples)


def _label(ink, height):
    text = ""
    for a, b in _runs((ink > 100).any(axis=0)):
        rows = np.flatnonzero((ink[:, a:b] > 100).any(axis=1))
        top, bottom = rows[0], rows[-1] + 1
        h, w = bottom - top, b - a
        if h < height * 0.35:
            if w <= 0.35 * height and bottom >= ink.shape[0] - height * 0.32:
                text += "."
            elif w >= h * 1.5 and not text:
                text += "-"
            else:
                return None
        elif 0.68 * height <= h <= 1.35 * height and w <= h:
            sample = _vector(Image.fromarray(ink[top:bottom, a:b]))
            scores = (_digits() @ sample).reshape(-1, 10).max(axis=0)
            second, first = scores.argsort()[-2:]
            if scores[first] < 0.50 or scores[first] - scores[second] < 0.04:
                return None
            text += str(first)
        else:
            return None
    if re.fullmatch(r"-?\d{1,6}(?:\.\d{1,5})?", text):
        return float(text)
    return None


@lru_cache(maxsize=1)
def _decimal_samples():
    """Keep the dot and digit spacing when blur joins individual glyphs."""
    from matplotlib import get_data_path

    samples = []
    for face in ("DejaVuSans", "DejaVuSans-Bold", "STIXGeneral"):
        font = ImageFont.truetype(str(Path(get_data_path()) / "fonts/ttf" / f"{face}.ttf"), 40)
        for i in range(100):
            image = Image.new("L", (112, 64))
            ImageDraw.Draw(image).text((56, 32), f"{i // 10}.{i % 10}", anchor="mm", font=font, fill=255)
            _, top, _, bottom = image.getbbox()
            half = round(font.getlength("0.0") / 2)
            glyph = image.crop((56 - half, top, 56 + half, bottom))
            samples.append(np.asarray(glyph.resize((48, 24), Image.Resampling.BICUBIC)))
    return np.array(samples, dtype=float)


@lru_cache(maxsize=2)
def _decimal_vectors(height):
    samples = np.pad(_decimal_samples(), ((0, 0), (4, 4), (6, 6)))
    blurred = ndimage.gaussian_filter(samples, (0, 24 * 0.85 / height, 24 * 0.85 / height))
    vectors = blurred[:, 4:-4, 6:-6].reshape(len(samples), -1).copy()
    vectors -= vectors.mean(axis=1, keepdims=True)
    return vectors / np.linalg.norm(vectors, axis=1, keepdims=True)


def _decimal_scores(strip, groups):
    samples = []
    for a, b in groups:
        # At thumbnail resolution a one-pixel difference can shift a whole stroke.
        for left in (a - 1, a, a + 1):
            for right in (b - 1, b, b + 1):
                image = Image.fromarray(strip[:, left:right])
                samples.append(np.asarray(image.resize((48, 24), Image.Resampling.BICUBIC), dtype=float))
    vectors = np.array(samples).reshape(len(samples), -1)
    vectors -= vectors.mean(axis=1, keepdims=True)
    vectors /= np.maximum(1, np.linalg.norm(vectors, axis=1, keepdims=True))
    scores = vectors @ _decimal_vectors(len(strip)).T
    return scores.reshape(len(groups), -1, 100).max(axis=1)


def _decimal_sequence(scores):
    """Resolve near ties only when one evenly spaced sequence has clear support."""
    n = len(scores)
    index = np.arange(n)
    steps = np.arange(1, 99 // (n - 1) + 1)
    sequences = np.arange(100)[:, None, None] + np.r_[-steps, steps][None, :, None] * index
    sequences = sequences[((sequences >= 0) & (sequences < 100)).all(axis=2)]
    matches = scores[index, sequences]
    means = matches.mean(axis=1)
    second, best = means.argsort()[-2:]
    if means[best] < 0.82 or means[best] - means[second] < 0.035:
        return
    loss = scores.max(axis=1) - matches[best]
    if matches[best].min() < 0.75 or loss.max() > 0.055 or (loss == 0).sum() <= n / 2:
        return
    return sequences[best] / 10


def _tiny_row(ink, rule, stop):
    """Read blurred, single-decimal NMR labels with distinct printed dots."""
    window = ink[rule + 1:min(stop, rule + 1 + 64)]
    for start, end in _runs((window > 32).mean(axis=1) > 0.07):
        h = end - start
        if not (7 <= h <= 18 and 0.25 * h <= start <= 2.8 * h):
            continue
        strip = window[start:end]
        groups = _groups(strip, 32, h * 0.42)
        # Exclude the plot frame only if its stroke continues through the labels.
        groups = [(a, b) for a, b in groups if not (window[:end, a:b] > 100).all(axis=0).any()]
        if not 8 <= len(groups) <= 80:
            continue
        ticks = _ticks(window[:start], h)
        positions = []
        for a, b in groups:
            if not (0 < a < b < ink.shape[1] and 1.4 * h <= b - a <= 2.4 * h):
                break
            mid = (a + b) // 2
            dot = strip[:, mid - 2:mid + 2].astype(int)
            if (dot[-3:].max(axis=0) - dot[:h // 2].max(axis=0)).max() < 25:
                break
            nearby = [x for x in ticks if abs(x - (a + b - 1) / 2) <= max(3, h * 0.4)]
            if len(nearby) != 1:
                break
            positions.append(nearby[0])
        if len(positions) != len(groups) or np.ptp(np.diff(positions)) > 3:
            continue
        values = _decimal_sequence(_decimal_scores(strip, groups))
        if values is not None:
            return list(zip(positions, values.tolist())), len(groups)


def _groups(strip, threshold, gap):
    groups = []
    for a, b in _runs((strip > threshold).any(axis=0)):
        if groups and a - groups[-1][1] <= gap:
            groups[-1][1] = b
        else:
            groups.append([a, b])
    return groups


def _ticks(marks, height, fraction=0.32):
    columns = (marks > 48).sum(axis=0) >= max(2, len(marks) * fraction)
    return [(a + b - 1) // 2 for a, b in _runs(columns) if b - a < height * 0.45]


def _read_row(ink, rule, top, bottom, height):
    # Group adjacent glyphs, keeping signs and decimal points with their digits.
    strip = ink[top:bottom]
    groups = _groups(strip, 100, height * 0.45)
    if not 4 <= len(groups) <= 80:
        return [], 0
    # Locate the printed ticks themselves, not the potentially offset text centers.
    marks = ink[rule + 1:top]
    if len(marks) < 2:
        return [], 0
    ticks = _ticks(marks, height)
    if not ticks:
        # Short or inward ticks: require continuous ink from the rule and a
        # verified tick for every label. Never combine two sets of marks.
        for region in (marks, ink[max(0, rule - height):rule][::-1]):
            connected = np.minimum.accumulate(region, axis=0)
            points = _match(strip, groups, _ticks(connected, height, 0.25), height)
            if len(points) == len(groups):
                return points, len(groups)
    return _match(strip, groups, ticks, height), len(groups)


def _match(strip, groups, ticks, height):
    points = []
    for a, b in groups:
        center = (a + b - 1) / 2
        nearby = [x for x in ticks if abs(x - center) <= max(3, height * 0.4)]
        if len(nearby) == 1:
            value = _label(strip[:, a:b], height)
            if value is not None:
                points.append((nearby[0], value))
    return points


def _row(ink, rule, stop):
    """Find a cluster of similar-height characters sharing a baseline below the rule."""
    width = ink.shape[1]
    window = ink[rule + 1:min(stop, rule + 1 + min(512, max(64, width // 4)))]
    if not window.size:
        return
    labels, count = ndimage.label(window > 100, np.ones((3, 3)))
    if count > 10000:
        return
    boxes = [
        (y.start, y.stop) for y, x in ndimage.find_objects(labels)
        if 7 <= y.stop - y.start <= 160 and 2 <= x.stop - x.start <= y.stop - y.start
    ]
    if not 4 <= len(boxes) <= 1000:
        return
    bounds = np.array(boxes)
    heights = bounds[:, 1] - bounds[:, 0]
    seen = set()
    for start, end in sorted(set(boxes)):
        h = end - start
        if not 0.25 * h <= start <= 2.8 * h:
            continue
        same = bounds[(abs(bounds[:, 1] - end) <= 0.22 * h) & (abs(heights - h) <= 0.23 * h)]
        if len(same) >= 4:
            top = rule + 1 + int(same[:, 0].min())
            bottom = rule + 1 + int(same[:, 1].max())
            if (top, bottom) in seen:
                continue
            seen.add((top, bottom))
            points, total = _read_row(ink, rule, top, bottom, h)
            if len(points) >= max(4, 0.8 * total):
                return points, total


def _crop_axis(axis, bounds):
    """Extend a verified straight scale to a user-selected plot region."""
    left, right = bounds
    start, end = axis["left"], axis["right"]
    span = end - start
    if axis.get("ticks") or right - left < 15 or max(start - left, right - end) > .2 * span:
        raise ValueError("Use a straight scale and stay within 20% of its span beyond either end.")
    step = (axis["x_right"] - axis["x_left"]) / span
    return dict(axis, left=left, right=right,
                x_left=axis["x_left"] + (left - start) * step,
                x_right=axis["x_right"] + (right - end) * step,
                note=axis["note"] + " Using your crop; positions beyond numbered ticks are extrapolated.")


def _axis(image, kind):
    """Read labeled ticks; fail closed on sparse, conflicting or nonlinear scales."""
    _check_size(*image.size)
    if kind not in ("1H", "13C", "IR", "EI"):
        raise ValueError("Choose 1H, 13C, IR or EI.")
    gray = np.asarray(_rgb(image).convert("L"))
    ink = 255 - gray if np.median(gray) > 127 else gray
    results = []
    rules = list(_runs((ink > 70).mean(axis=1) > 0.35))
    if len(rules) > 100:
        raise ValueError("Too many horizontal lines. Crop more tightly around one spectrum.")
    # A trace baseline and a nearby axis rule must not claim the same labels twice.
    for index, (_, end) in enumerate(rules):
        stop = rules[index + 1][0] if index + 1 < len(rules) else image.height
        row = _tiny_row(ink, end - 1, stop) if kind in ("1H", "13C") else None
        tiny = row is not None
        if not row:
            row = _row(ink, end - 1, stop)
        if not row:
            continue
        points, total = row
        left, x_left = points[0]
        right, x_right = points[-1]
        if right - left < 0.55 * image.width or x_left == x_right:
            continue
        if kind in ("IR", "EI") and min(x_left, x_right) < 0:
            continue
        xs, values = np.array(points).T
        projected = left + (values - x_left) * (right - left) / (x_right - x_left)
        error = np.max(abs(xs - projected))
        if np.any(np.diff(xs) <= 0) or np.any(np.diff(projected) <= 0):
            continue
        if error > max(2, 0.006 * (right - left)):
            continue
        note = (f"Read {len(points)} of {total} labeled ticks; maximum deviation from a linear "
                f"axis {error:.1f} px. Verify before use.")
        if tiny:
            note += " Matched blurred decimal labels jointly using equal tick spacing."
        if kind == "IR":
            note += " Check printed units; wavelength and wavenumber are not interchangeable."
        result = dict(left=left, right=right, x_left=x_left, x_right=x_right, note=note)
        if error > 1:
            result["ticks"] = tuple(points)
            result["note"] += " Interpolating between recognized ticks to account for scan distortion."
        results.append(result)
    if len(results) != 1:
        raise ValueError("Cannot confirm one linear axis. Crop to one plot or enter calibration manually.")
    return results[0]
