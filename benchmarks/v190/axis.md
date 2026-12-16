# V1.9 offline horizontal-axis calibration

Run `python -m pytest -q tests/test_axis_reader.py -o pythonpath=src` from
the checkout. All 13 cases passed locally on Python 3.14, including the two
original JPEGs in `test problems + data/Spectra`. The two scan checks skip
when private inputs are absent. These are development examples, not a
held-out accuracy estimate.

| Original, uncropped | Left tick (pixel → value) | Right tick | Labels read | Largest horizontal residual |
| --- | --- | --- | --- | --- |
| `nmr.jpg` | 94 → 11 ppm | 3182 → −1 ppm | 25/25 | 0.3 px |
| `IR.jpg` | 211 → 3500 cm⁻¹ | 901 → 500 cm⁻¹ | 6/7 | 4.0 px |

Checked the printed scales visually. The IR digit matcher abstained on the
2500 label. The scan departs slightly from a straight scale: 4 px corresponds
to about 17.4 cm⁻¹. Residuals measure agreement with the line through the
outer accepted ticks, not peak accuracy. No peak annotations were used.

Run `python benchmarks/v190/assisted.py` for the combined workflow. If
the accepted axis deviates by more than one pixel, interpolate between
recognized ticks rather than just the two endpoints. On the IR development
scan the automatic endpoints alone matched 9/16 within ±25 cm⁻¹ and 2/16
within ±10. With local interpolation those counts were 16/16 and 7/16,
respectively, with 18 detections. The earlier manual right edge was one
pixel farther left. NMR recovered all 10 labelled lines within ±0.015 ppm
plus two extra detections. Using DMSO-d6 and water review omitted the four
labelled contaminant lines and a clipped extra tip near water. The weak
9.55 feature stayed unassigned. All four labelled group centres and their
printed areas matched, including both doublet suggestions. The user still
sets vertical bounds, selects solvent and checks counts and peak identities.

The synthetic checks cover both directions, negative and fractional shifts,
13C, IR and EI scales, too few labels, equal values, uneven or nonmonotonic
calibration, missing ticks and competing axes.

The reader uses Pillow, NumPy, SciPy and fonts bundled with Matplotlib; no
extra OCR package, downloads or model files are required. It expects a
horizontal rule with downward ticks and separated upright decimal numbers
below it. At least four ticks and 80% of detected label groups must agree
over at least 55% of the width. The linearity tolerance is the larger of
2 px and 0.6% of the accepted span. Crowded or faint digits, skew, irregular
fonts, scale multipliers and broken scales can defeat recognition. Verify
the identified endpoints and units; a consistently missing decimal point
can still produce a linear scale. Crop to one plot or calibrate manually
when uncertain. The reader does not determine the vertical trace crop.
