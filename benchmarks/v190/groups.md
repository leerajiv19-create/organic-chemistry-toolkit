# Offline ¹H grouping — V1.9 development panel

Run `python -m pytest -q tests/test_proton_groups.py` with `src` on
`PYTHONPATH`. Four tests passed locally, including the private scan (skips
when absent). This panel informed the heuristics; it is not blind validation.

## Supplied paracetamol JPEG

`test problems + data/Spectra/nmr.jpg`, inclusive crop `(94,1480,3183,2115)`,
11 to −1 ppm, prominence 0.10. Selected DMSO-d6 and enabled water based on
the printed annotations. Checked the original diagram and manually supplied
the four printed relative areas with approximate absolute x windows. No OCR
is tested here. Repeating without windows gave the same seven centers,
splitting suggestions and exclusion choices, with every area unknown.

| Detected tips (ppm) | Mean | Suggestion | Window (px) / area | Review |
| --- | ---: | --- | --- | --- |
| 9.547 | 9.547 | ? | — | Extra weak feature, retained unassigned |
| 9.023 | 9.023 | ? | 565–642 / 0.96 | Printed 9.02 |
| 7.356, 7.205 | 7.280 | d | 994–1110 / 1.97 | Printed 7.36, 7.20 |
| 6.680, 6.533 | 6.606 | d | 1168–1284 / 1.77 | Printed 6.68, 6.53 |
| 3.250, 3.223 | 3.236 | ? | — | Possible water; extra tip beside 3.23, both at crop maximum |
| 2.481, 2.450, 2.419 | 2.450 | ? | — | Possible DMSO; printed 2.48, 2.45, 2.42 |
| 1.921 | 1.921 | ? | 2392–2470 / 2.30 | Printed 1.92 |

All 12 tips remain available. Water and DMSO start unchecked; either can
hide sample signal. The two apparent doublets have similar line separations
and are consistent with the drawn para-substituted ring. A single picked tip
does not prove a singlet, and peak heights do not measure proton counts.

## Controls and limits

* Synthetic controls cover reversed order, a close quartet and isolated
  line, triplet, uneven spacing, unequal heights, a mixed bracket, a tighter
  gap, invalid windows, water opt-in and CDCl3/sample overlap. A separate
  run on the illustrative ethanol overview (`image.md` crop) returned
  3.851 q, 3.752 ? and 1.302 t without brackets.
* Outside brackets, a gap above the chosen maximum or over three times
  an adjacent spacing separates groups. A printed bracket stays together,
  even if it spans multiple signals. Centers are unweighted tip means.
  Height and spacing checks suggest simple d/t/q patterns; low resolution,
  clipping, roofing or missing lines can defeat them. No coupling constants
  or assignments are inferred.
* The helper accepts blank/unknown (no flags), CDCl3, DMSO-d6, CD3OD,
  acetone-d6, C6D6, CD3CN and D2O. Approximate residual windows are ±0.09
  ppm; optional water windows are ±0.15 ppm. D2O's residual is HOD itself.
  These are review tolerances, not chemical boundaries. Reference shifts,
  concentration and temperature matter. A bracketed match, partial window
  overlap or clear sample pattern is flagged and kept. Check even isolated
  matches before omitting them.
