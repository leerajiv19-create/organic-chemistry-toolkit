# Apparent proton splittings from raster tips

`_groups(..., frequency=0)` keeps the downfield-first groups and adds
`couplings`, a tuple of apparent |J| values in Hz, largest first. Zero means
the proton observation frequency is unknown: every tuple is empty. With a
known frequency, multiply the spacing in ppm by MHz. The parser accepts the
splitting labels in `(ppm, splitting, H)`; the estimates are separate.

## Controls

`tests/test_coupling_readout.py` uses synthetic line positions, not broadened
traces. Seven binomial patterns (d through oct) at 400 MHz recover 7 Hz.
Four lines generated as sums of two independent offsets recover (8, 2),
(9, 6) and (9, 3) Hz. For gaps a, b, c the smaller spacing is (a+c)/2 and
the larger is b+(a+c)/2. A one-pixel perturbation at 4 pixels/Hz shifts
(9, 3) to (9.125, 3.125) Hz. These digits illustrate arithmetic, not accuracy.

The dd suggestion requires similar heights, matching outer gaps and a
distinct central gap. A 2:1 dd can look equally spaced; that case stays
unknown. Two doublets can mimic a dd. The existing cluster break above
three times a neighbouring spacing keeps the (12, 2) control as two pairs
unless explicitly bracketed together. Tied maximum heights warn about
clipping and prevent a dd call. Weak outer lines may be missing entirely.

Require at least four pixels between adjacent tips; for dd the gap contrast
must also exceed two pixels of rounding uncertainty. These tests do not
measure linewidth. Solvent/water overlap, unknown patterns and estimates
above 25 Hz suppress J. The last is a conservative ordinary H–H screen,
not a physical bound; heteronuclear or unusually large couplings need review.

## Original supplied `nmr.jpg`

Local check with the [assisted settings](../v190/assisted.py): automatic
¹H axis, rows 1480–2115, printed brackets, DMSO-d6 and water selected.
All 12 tips retained across seven groups. Printed areas 0.96, 1.97, 1.77,
2.30 correspond to 9.0220, 7.2791, 6.6049, 1.9184 ppm. The extra 9.5466
tip remains uncertain; water and solvent groups are flagged for omission.
Only the middle two bracketed groups suggest doublets. No frequency assumed,
so no experimental J reported. As a conversion check only, hypothetical
60 MHz gives 9.09 and 8.86 Hz; hypothetical 400 MHz triggers the large-gap
guard twice. Neither setting establishes the instrument field.

Focused local run: **86 passed**, including the private scan.

```text
python -m pytest -q tests/test_coupling_readout.py tests/test_proton_groups.py tests/test_spectrum_image.py tests/test_image_investigation.py tests/test_axis_reader.py tests/test_integral_reader.py tests/test_overlay.py
```
