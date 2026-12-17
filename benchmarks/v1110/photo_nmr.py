"""Offline checks of visible 1H landmarks in five local scans; see photo_nmr.md."""

from pathlib import Path
import sys

import numpy as np
from scipy.optimize import linear_sum_assignment

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / "src"))

from organic_chemistry_toolkit._axis_reader import _axis
from organic_chemistry_toolkit._spectrum_image import _digitize, _page

PHOTO = ROOT / "test problems + data/Spectra/Photo"
TOL = 0.05
# Lab, page, panel, PIL panel including labels, inclusive trace box, left ppm,
# right ppm, visual landmarks (ppm) chosen before peak picking.
CASES = (
    (2, 4, "left", (0, 680, 570, 1090), (20, 710, 532, 1004), 11, 0,
     (7.25, 6.95, 5.35)),
    (2, 4, "right", (575, 680, 1150, 1090), (597, 710, 1107, 1007), 11, 0,
     (7.05, 6.78, 5.45)),
    (2, 4, "lower", (265, 1100, 890, 1510), (290, 1124, 845, 1427), 11, 0,
     (7.40, 7.28, 6.78, 6.68, 5.12)),
    (5, 4, "single", (120, 850, 1040, 1260), (154, 880, 1011, 1195), 4.98, 0.02,
     (4.20, 3.40, 3.20, 2.96, 1.21)),
    (5, 5, "single", (120, 220, 1010, 640), (151, 250, 978, 568), 4.98, 0.02,
     (4.20, 2.89, 2.50, 2.38, 2.27, 2.06, 1.97, 1.21)),
)


# Intermediate integer ticks read by eye from the page, not from peak locations.
TICK_X = (
    (70, 117, 164, 211, 258, 304, 350, 396, 441, 487),
    (642, 688, 733, 779, 825, 871, 918, 965, 1013, 1060),
    (341, 390, 440, 492, 541, 591, 642, 693, 743, 794),
    (328, 503, 674, 844),
    (318, 486, 654, 819),
)


def compare(expected, positions):
    """Maximize distinct matches within tolerance, then minimize total error."""
    errors = abs(np.subtract.outer(expected, positions))
    valid = errors <= TOL + 1e-12
    rows, cols = linear_sum_assignment(np.where(valid, errors, len(expected) + 1))
    hits = [(i, j) for i, j in zip(rows, cols) if valid[i, j]]
    missed = [x for i, x in enumerate(expected) if all(i != r for r, _ in hits)]
    extra = [round(x, 3) for j, x in enumerate(positions) if all(j != c for _, c in hits)]
    return len(hits), missed, extra


def main():
    total = sum(len(case[-1]) for case in CASES)
    modes = ("manual", "ticks", "scan", "auto")
    counts = {mode: [0, 0, 0] for mode in modes}
    for case, xs in zip(CASES, TICK_X, strict=True):
        lab, page, name, panel, box, left, right, expected = case
        image = _page((PHOTO / f"Lab {lab}.pdf").read_bytes(), page)
        print(f"Lab {lab} p{page} {name}: {expected}")
        for mode in modes:
            source = image
            options = dict(box=box, x_left=left, x_right=right, scan=mode == "scan")
            if mode == "ticks":
                inner = zip(xs, range(len(xs), 0, -1))
                options["ticks"] = [(box[0], left), *inner, (box[2], right)]
            if mode == "auto":
                source = image.crop(panel)
                try:
                    axis = _axis(source, "1H")
                except ValueError as exc:
                    print(f"  auto declined: {exc}")
                    continue
                print("  axis:", axis["note"])
                options.update(box=(axis["left"], box[1] - panel[1],
                                    axis["right"], box[3] - panel[1]),
                               x_left=axis["x_left"], x_right=axis["x_right"],
                               ticks=axis.get("ticks"))
            table, _, warnings = _digitize(source, **options)
            positions = table.position.tolist()
            hits, missed, extra = compare(expected, positions)
            print(f"  {mode}: {hits}/{len(expected)} {table.position.round(3).tolist()}"
                  f" missed={missed} extra={extra}")
            for warning in warnings:
                if "clipped" in warning:
                    print("   ", warning)
            counts[mode][0] += 1
            counts[mode][1] += hits
            counts[mode][2] += len(extra)
    for mode, (read, hits, extra) in counts.items():
        print(f"{mode}: {read}/{len(CASES)} read, {hits}/{total} hits, {extra} unmatched picks")


if __name__ == "__main__":
    main()
