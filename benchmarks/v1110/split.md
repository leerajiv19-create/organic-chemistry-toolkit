# Split IR calibration — local development checks

Run `python -m pytest -q tests/test_split_axis.py tests/test_axis_reader.py -o pythonpath=src`.
The private image cases skip when the originals are absent. The scans were
used during development; these results do not estimate held-out accuracy.

The split reader requires a single recognized row spanning at least 55% of
the image, a tick for every label and a unique printed junction with at least
three intervals per side. It supports monotone integer labels from 100 to
10000, with a slope ratio of at least 1.25. Section deviations must be within
2 pixels or 0.6% of the shorter section, whichever is larger. The second
contrast pass targets faint marks and touching digits. No values are inferred
from peaks, and the reader neither identifies units nor extrapolates.

## Original scans

- Purified ANB: **11/11** printed labels verified visually. Left to right,
  pixel → label: 39 → 4000, 116 → 3500, 193 → 3000, 271 → 2500,
  **349 → 2000**, 426 → 1750, 503 → 1500, 581 → 1250, 659 → 1000,
  736 → 750, 813 → 500. Maximum deviation from the two endpoint lines:
  1.0 px. The printed unit is 1/cm. All ticks, including both ends, go to
  `_digitize` for interpolation.
- CO₂: only 1000, 2000 and 3000 are numbered. Rejected; use manual calibration.
- The split reader also rejected the eight other original PNG/JPEG scans in
  the [V1.9 axis panel](../v190/axis_extra.md), including the straight IR scan
  and both wavelength plots. The original linear reader still rejects ANB.

## Trace check

Using the ANB tick sequence with inclusive box `(39, 19, 813, 420)`, downward
peaks, contrast 80, prominence 0.04 and scan mode off gave 14 detections.
One-to-one `_match` against both ANB label lists in
[`additional_images.py`](../v190/additional_images.py) gave **12/19 within
±25 cm⁻¹**, with two unmatched detections (3974 and 799 cm⁻¹ rounded).
The earlier two manually cropped sections gave 11/19 with no extras.
The vertical window and peak settings here were manually selected; the
different crop and extra detections preclude claiming better peak accuracy.
