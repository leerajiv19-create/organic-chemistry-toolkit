# V1.9 additional axis checks

Run `python -m pytest -q tests/test_axis_reader.py -o pythonpath=src` from
the checkout. The ten local image checks skip when their private files in
`test problems + data/Spectra` are absent. All images were read uncropped.
The initial pass accepted only diflunisal among the eight additions. After
development on these examples, six were calibrated and two rejected. This
is a regression panel, not a held-out accuracy estimate.

| Image | Left pixel → printed value | Right pixel → printed value | Matched labels | Max residual |
| --- | --- | --- | --- | --- |
| JO | 8 → 6.0 ppm | 778 → 0.5 ppm | 12/12 | 1.0 px |
| SSIPA | 61 → 8.5 ppm | 817 → 3.5 ppm | 11/11 | 0.6 px |
| Dibromo monomer, main plot | 41 → 8.0 ppm | 791 → 0.0 ppm | 17/17 | 0.9 px |
| Diflunisal | 30 → 7.8 ppm | 284 → 6.8 ppm | 5/6 | 0.4 px |
| Dichloromethane | 357 → 860 nm | 3251 → 1660 nm | 9/9 | 0.8 px |
| Ferrocene (`cbook`) | 56 → 16 µm | 493 → 4 µm | 4/4 | 0.3 px |
| Original `nmr.jpg` | 94 → 11 ppm | 3182 → −1 ppm | 25/25 | 0.3 px |
| Original `IR.jpg` | 211 → 3500 cm⁻¹ | 901 → 500 cm⁻¹ | 6/7 | 4.0 px |

ANB changes tick spacing near 2000 cm⁻¹ and needs separate calibrations.
CO₂ has only three numbered ticks; at least four are required. Neither
returned an axis. The original IR scan still returns its six interpolation
ticks. Residuals measure distance from the line through the outer accepted
ticks, not peak accuracy.

JO, SSIPA and dibromo use **joint** recognition: at least eight equally
spaced ticks, visible decimal points and one digit on each side. A majority
of labels must individually favor the same sequence, with only close ties
allowed for the others. The dibromo inset is too narrow to qualify as a
full-width axis. Short or inward marks require every label to match a tick.
The numbers come from printed axes, without peak annotations. Units in the
table were checked visually; the reader does not identify or convert them.
SSIPA and diflunisal have signals left of their first numbered ticks.
Calibration alone does not extend the trace crop to include them.
