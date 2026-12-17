# Printed tick assistance on five scanned ¹H NMR panels

From the checkout, with the private PDFs described in [photo_nmr.md](photo_nmr.md):

```powershell
& $HOME/.venv-synthesis/Scripts/python.exe -B benchmarks/v1110/tick_assist.py
& $HOME/.venv-synthesis/Scripts/python.exe -B -m pytest -q tests/test_tick_assist.py
```

The script reuses the five trace boxes, approximate endpoint readings and
one-to-one visual landmark scoring from `photo_nmr.py`. `_assist` gets only
the rendered page, inclusive trace box and two endpoint values. It uses
neither the hand-read interior coordinates nor peak positions. The ordinary
upward peak picker runs with the proposed anchors at 0.10 prominence.
Declined panels count as zero matches. No scans are written.

| Lab/page, panel | Anchors incl. edges | Linear matches | Assisted matches (±0.05 ppm) | Extra picks |
|---|---:|---:|---:|---:|
| 2/4 upper left | 23 | 0/3 | 3/3 | 0 |
| 2/4 upper right | 23 | 0/3 | 3/3 | 0 |
| 2/4 lower | 23 | 4/5 | 5/5 | 0 |
| 5/4 | 11 | 5/5 | 5/5 | 1 |
| 5/5 | 11 | 8/8 | 8/8 | 0 |
| **Total** | | **17/24** | **24/24** | **1** |

All five panels were accepted. On Lab 5 page 4 the 3.192 ppm pick matched
3.20; 3.209 remained unmatched. Both upper panels and Lab 5 page 4 retained
possible clipping warnings. These are development scans and approximate
visual targets, not independent instrument measurements or assignments.

The helper follows a gently curved dark rule in the first 64 rows starting at
the trace bottom. It measures downward strokes, requires a regular sequence
with both ends present, and infers a zero-aligned 1, 2 or 5 × 10ⁿ ppm grid
from the count and descending endpoints. All five panels gave 0.5 ppm steps.
It preserves the supplied edge values for piecewise interpolation, even for
the 4.98→0.02 boxes just inside the 5→0 frames. It does not read numbers.
Review the proposed values against the print: plausible but incorrect
endpoints, uniformly missing subdivisions or a broken scale can be misleading.
Faint, tightly spaced, heavily warped or cropped axes may be declined.
