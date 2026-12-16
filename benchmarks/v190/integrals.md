# Printed ¹H relative areas — local V1.9 check

Run `python -m pytest -q tests/test_integral_reader.py` with `src` on
`PYTHONPATH`. The private original is skipped when unavailable. Local result:
11 passed, including the original. No extra OCR dependency or network service.

On `test problems + data/Spectra/nmr.jpg` (3507 × 2478), using the same
inclusive plot box `(94, 1480, 3183, 2115)` as `read_scans.py`, the reader
matched all four manually transcribed bottom labels and their capped spans.
Coordinates include both outermost ink pixels, measured from the image left.

| Printed span (px) | Printed relative area | Read area |
|---|---:|---:|
| 564–643 | 0.96 | 0.96 |
| 992–1110 | 1.97 | 1.97 |
| 1166–1284 | 1.77 | 1.77 |
| 2392–2471 | 2.30 | 2.30 |

Each area belongs to the whole bracket, even where it covers multiple peaks.
No area was assigned to the unbracketed water or solvent peaks. These values
are neither proton counts nor estimates from peak heights or integral curves.

Synthetic checks vary printed values and orientation with the same trace,
and reject missing caps, missing labels, zero, signs and malformed numbers.
An exploratory negative check on `IR.jpg` with `(211, 75, 900, 460)` returned
no areas. Resizing the NMR image and crop to 75% and 150% retained all four
readings; at 50% only 0.96 and 1.77 were recovered.

This is one local spectrum, not a general OCR accuracy estimate. The reader
looks in the next quarter-image height below the box for dark, horizontal,
end-capped bars and isolated horizontal or bottom-to-top positive decimals.
It compares separated glyphs against locally rendered sans-serif digits.
Other fonts or layouts, faint ink, touching characters and nearby grid lines
can cause omissions or mistakes. Check returned spans and labels visually;
an empty result means no supported reading, not zero integration.
