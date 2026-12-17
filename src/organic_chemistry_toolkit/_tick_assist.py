"""Reviewable NMR scale correction from a printed rule below a trace box."""

from math import isfinite
from numbers import Integral, Real

import numpy as np
from scipy import ndimage, signal

from ._spectrum_image import _check_size, _rgb


def _marks(strip, pad, width):
    """Follow a gently curved rule locally, then project just its downward ticks."""
    ink = np.maximum(0, np.percentile(strip, 85, axis=0) - strip)
    smooth = ndimage.uniform_filter1d(ink, 23, axis=1)
    core = slice(pad + 7, pad + width - 6)
    # A rule may span several rows, but must cross almost the entire plot.
    rows = (smooth[:-6, core] >= 70).mean(axis=1) >= 0.05
    edges = np.flatnonzero(np.diff(np.r_[False, rows, False]))
    bands = [(a, b) for a, b in edges.reshape(-1, 2)
             if (smooth[a:b, core].max(axis=0) >= 70).mean() >= 0.94]
    if len(bands) != 1 or bands[0][1] - bands[0][0] > 14:
        raise ValueError("Need one clear horizontal axis just below the trace box.")
    a, b = bands[0]
    y = a + smooth[a:b, core].argmax(axis=0)
    y = np.pad(y, pad + 7, mode="edge")
    profile = ink[y + np.arange(2, 7)[:, None], np.arange(len(y))].mean(axis=0)
    peaks, _ = signal.find_peaks(profile, distance=6, height=36, prominence=32)
    xs = peaks - pad
    if not 5 <= len(xs) <= 101:
        raise ValueError("Need 5–101 distinct printed ticks including both ends.")
    gaps = np.diff(xs)
    pitch = np.median(gaps)
    if (pitch < 12 or max(abs(xs[0]), abs(xs[-1] - width)) > 0.18 * pitch
            or np.max(abs(gaps - pitch)) > 0.18 * pitch):
        raise ValueError("Missing or irregular ticks. Align the box edges with the end ticks.")
    return xs


def _assist(image, box, left, right):
    """Suggest absolute (pixel, ppm) anchors; supplied edge values stay exact.

    Assumes descending NMR values, a zero-based decimal grid and a trace box
    ending just above the axis. Does not recognize digits or inspect peaks.
    """
    _check_size(*image.size)
    if (not isinstance(box, (tuple, list)) or len(box) != 4
            or not all(isinstance(v, Integral) and not isinstance(v, bool) for v in box)):
        raise ValueError("Use four integer trace box coordinates.")
    x0, top, x1, bottom = map(int, box)
    width = x1 - x0
    if not (0 <= x0 < x1 < image.width and width >= 64
            and 0 <= top <= bottom - 15 and bottom + 8 < image.height):
        raise ValueError("Select the trace within the image, leaving the printed axis below.")
    if (not all(isinstance(v, Real) and not isinstance(v, bool) and isfinite(v)
                and abs(v) <= 10000 for v in (left, right)) or left <= right):
        raise ValueError("Use finite NMR endpoints with higher ppm on the left.")

    pad = min(24, max(10, width // 50))
    start, stop = max(0, x0 - pad), min(image.width, x1 + pad + 1)
    region = image.crop((start, bottom, stop, min(image.height, bottom + 64)))
    strip = np.asarray(_rgb(region).convert("L"), dtype=float)
    strip = np.pad(strip, ((0, 0), (start - x0 + pad, x1 + pad + 1 - stop)),
                   constant_values=255)
    xs = _marks(strip, pad, width)

    # Require both edge readings to support the same number of intervals.
    # Round the interior labels only, including for a box just inside a frame.
    grids = []
    for power in range(-4, 4):
        for factor in (1, 2, 5):
            step = factor * 10.0 ** power
            first, last = round(left / step), round(right / step)
            if (first - last == len(xs) - 1
                    and max(abs(left / step - first), abs(right / step - last)) <= 0.15):
                grids.append([(x0 + int(x), round((first - i) * step, 4))
                              for i, x in enumerate(xs[1:-1], 1)])
    if len(grids) != 1:
        raise ValueError("Printed tick count does not identify a unique standard ppm scale.")
    return [(x0, left), *grids[0], (x1, right)]
