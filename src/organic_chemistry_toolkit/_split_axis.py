"""Offline recognition of a single IR axis with a labeled change in scale."""

import numpy as np

from ._axis_reader import _row, _runs
from ._spectrum_image import _check_size, _rgb


def _junction(points):
    """Require two independently straight sections meeting at one observed tick."""
    xs, values = np.asarray(points).T
    if np.any(values < 100) or np.any(values > 10000) or np.any(values % 1):
        return None
    if np.any(np.diff(xs) <= 0) or np.any(np.diff(values) * (values[-1] - values[0]) <= 0):
        return None
    candidates = []
    # Three intervals per side, so neither slope depends on one label pair.
    for i in range(3, len(points) - 3):
        slopes = np.diff(values[[0, i, -1]]) / np.diff(xs[[0, i, -1]])
        if max(abs(slopes)) < 1.25 * min(abs(slopes)):
            continue
        projected = xs[i] + (values - values[i]) / np.where(xs < xs[i], slopes[0], slopes[1])
        error = np.max(abs(xs - projected))
        if error <= max(2, .006 * min(xs[i] - xs[0], xs[-1] - xs[i])):
            candidates.append((i, error))
    return candidates[0] if len(candidates) == 1 else None


def _split_axis(image):
    """Interpolate only between printed labels, never out to the frame."""
    _check_size(*image.size)
    gray = np.asarray(_rgb(image).convert("L"))
    ink = 255 - gray if np.median(gray) > 127 else gray
    rules = list(_runs((ink > 48).mean(axis=1) > .4))
    if len(rules) > 100:
        raise ValueError("Too many horizontal lines. Crop to one spectrum.")

    # _row uses >48 for marks and >100 for glyphs. On a faded scan,
    # strengthen light ticks while separating digits joined by grey ink.
    levels = np.arange(256)
    contrast = np.where(levels > 140, levels, np.minimum(2 * levels, 100)).astype("uint8")
    enhanced = contrast[ink]
    rows = []
    for index, (_, end) in enumerate(rules):
        stop = rules[index + 1][0] if index + 1 < len(rules) else image.height
        readings = []
        for source in (ink, enhanced):
            row = _row(source, end - 1, stop)
            if row and row[0][-1][0] - row[0][0][0] >= .55 * image.width:
                readings.append(row)
        if readings:
            rows.append(readings)

    failure = "Cannot confirm one split IR axis. Crop to one plot or enter calibration manually."
    if len(rows) != 1:
        raise ValueError(failure)
    points, total = max(rows[0], key=lambda row: len(row[0]))
    if len(points) != total or len(points) < 7:
        raise ValueError(failure)
    # A second pass can recover a missing label but cannot override a conflicting one.
    positions = {value: x for x, value in points}
    for other, count in rows[0]:
        if count != total or any(v not in positions or abs(x - positions[v]) > 2 for x, v in other):
            raise ValueError(failure)
    junction = _junction(points)
    if not junction:
        raise ValueError(failure)
    i, error = junction
    left, x_left = points[0]
    right, x_right = points[-1]
    note = (f"Read {total} labeled ticks on a split IR axis. Scale changes at {points[i][1]:g} "
            f"(pixel {points[i][0]}); maximum section deviation {error:.1f} px. "
            "Interpolating between printed ticks. Verify the labels and units before use.")
    return dict(left=left, right=right, x_left=x_left, x_right=x_right,
                ticks=tuple(points), note=note)
