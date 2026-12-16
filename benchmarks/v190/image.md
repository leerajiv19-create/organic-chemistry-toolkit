# Offline spectrum image checks — V1.9.0

## Two supplied JPEGs (development panel)

Run `python benchmarks/v190/read_scans.py` from the checkout. Private inputs
and derived CSV/marked PNG files stay under `test problems + data/Spectra`.
Box coordinates are inclusive, in original pixels. Prominence 0.10.

* `nmr.jpg`: (94,1480)–(3183,2115), 11 to −1 ppm. All six labelled
  sample lines and four labelled water/DMSO lines within ±0.015 ppm.
  Two additional detections: 9.547 and 3.250 ppm. The low crop excludes
  handwriting but clips tall peaks; do not infer areas. No automatic
  solvent rejection, grouping or assignment. See `paracetamol.py` for
  assumptions in the separate four-candidate ranking.
* `IR.jpg`: (211,75)–(900,460), 3500 to 500 cm⁻¹, downward. Standard
  3/16 matches, 9 extras; thin scan 16/16, 2 extras (±25 cm⁻¹). Both
  match just 2/16 at ±10. The scan's positive median offset is about
  21 cm⁻¹. Counts use one-to-one matching independently at each tolerance.
  The tick calibration was not corrected from the reference labels. The
  new mode was developed on this scan, not validated on independent scans.

`python -m pytest -q tests/test_spectrum_image.py` passed all six cases
locally on Python 3.14 with pypdfium2 5.15.2. The PDF round trip skips when
that optional renderer is absent. PNG/JPEG uses Pillow; peak picking uses
NumPy and SciPy and returns a pandas table. No network or OCR is involved.

## Executable checks

- Transparent PNG, dark grid, text and callout, reversed 10 → 0 scale:
  three sticks at 8, 4.9 and 2 at prominence 0.1. Lowering it to 0.04
  recovered a fourth weak stick; raising it to 0.3 retained two.
  A stick outside the crop was excluded. Also checked relative heights
  and that the overlay marked a tip without modifying the source.
- JPEG quality 65 with seeded noise, pale grid and text: two Gaussian
  bands at 1110 and 2905 within two pixels in both directions. Relative
  heights 1 and 0.5 within 0.03.
- Blank input, invalid coordinates/calibration, malformed data, missing
  PDF renderer, and one-based page selection on a two-page PDF with a
  known second-page stick.

## Independent visual checks

These were separate local checks against the labels on pre-existing
illustrative PNGs, not experimental spectra. The images are not required
for the tests. With upward peaks and default prominence:

| Local example (overview only) | Inclusive crop | Left → right (ppm) | Observed vs labeled (ppm) |
| --- | --- | --- | --- |
| `examples/ethanol-h-nmr.png` | `(87,30,950,300)` | `4 → 4 - 863/310.5` | Quartet mean 3.851 vs 3.85; OH 3.752 vs 3.75; triplet mean 1.302 vs 1.30 |
| `examples/dibenzodioxin-h-nmr.png` | `(128,30,907,260)` | `6.925 → 6.75` | 6.86008 vs 6.86 and 6.80998 vs 6.81 |

The ethanol scale used the tick spacing from 4 to 2 ppm. An initial
pass picked the OH label leader as a ninth stick. Filtering detached
components against the inferred baseline left eight sticks in ethanol
and two centers in dibenzodioxin, with no extra detections.

## Reading results and limitations

Use `_page(data, page=1)` first (PDF: 144 dpi), then `_digitize(image,
box=(left, top, right, bottom), x_left=..., x_right=..., downward=False,
prominence=0.1)`. Select a single high-contrast trace with room around
its peaks, excluding axes, captions and insets. Use `downward=True` for
transmittance dips. Enter the units at the crop edges, even when decreasing.
Split a broken or nonlinear scale into separately calibrated linear regions.

The teal box shows the crop; orange circles mark candidate tips. Rows run
left to right. `pixel` is the zero-based **full-image x**; `position` is
linearly interpolated. `height` is the vertical pixel excursion from an
estimated flat baseline divided by the tallest excursion. Prominence uses
that same scale (0–1). Heights are **not integrals** or proton counts.
No automatic integration, multiplet grouping or chemical assignment.

Check every mark. Baseline drift, overlaid spectra, connected annotations,
low contrast, heavy noise, grid intersections and unresolved peaks can
shift, hide or introduce detections. Full-height strokes can be treated
as grid lines; edge maxima are excluded. Use a cleaner or wider crop if
necessary. Images are limited to 16 megapixels and 32,000 pixels per side.
