# Lab scans: molecular drawings

The four local PDFs in `test problems + data/Spectra/Photo` contain 21
pages. I selected 22 drawings from six pages, assigned the expected
structures visually and checked the redraws **before** running recognition.
RDKit and the chemistry skill's SMILES verifier agreed on formulas and
heavy-atom counts. The two depictions of diethyl adipate count separately
(21 distinct structures). No reference specifies stereochemistry. These
are tests of reader performance on manual crops, not full-page detection.

Run from the checkout with the optional drawing reader installed:

```sh
python benchmarks/v1110/photo_drawings.py --output review-new.csv
python benchmarks/v1110/photo_drawings.py --single --output default-new.csv
```

[Source coordinates](photo_drawings.py) are exclusive-right/bottom boxes
at 144 dpi. `L2p3-12` means Lab 2, PDF page 3, crop 12. Exact means
canonical isomeric SMILES equality. No correction or template was used
to select the OCR answer. See also [NMR landmarks](photo_nmr.md).

## Updated dashboard

[Current results](photo-improved.csv) on the same 22 crops: **19 exact
automatic fills, zero wrong fills and three requiring a choice**. All 22
included an exact preview. No original exact fill was lost. The resulting
changes were developed on these scans; this is a regression check, not an
estimate for unseen documents.

- An isolated frame fragment no longer blocks the paracetamol crop (15).
- In 18–20 a merged `tO` immediately after the leftmost `E` is recognized
  by letter geometry. Redrawing the ethyl bonds while preserving the
  oxygen enabled both readings to match all three esters. Both passes
  share this preprocessing. Check the redraw against the printed label.
- For 08 and 22 the high-contrast preview is correct. For 12 a separate
  enlarged thin-stroke pass supplies the correct third preview. The field
  stays blank on disagreement, even if two of three passes match.

**Uneven lighting** is now enabled by default. Run with `--single` to
disable it. The Lab 1 scheme still passed exact stock replay.

## Initial results before tuning

| PDF | Crops | Two-pass fields filled | Exact among filled | Exact in either reading |
| --- | ---: | ---: | ---: | ---: |
| Lab 1 | 2 | 2 | 2 | 2 |
| Lab 2 | 10 | 8 | 8 | 9 |
| Lab 4 | 5 | 4 | 4 | 4 |
| Lab 5 | 5 | 1 | 1 | 2 |
| Total | 22 | 15 | 15 | 17 |

The [original single reading](photo-default.csv) filled 21 fields: 14 exact,
seven incorrect (08, 12, 13, 18–20, 22). It returned no proposal for 15.
On these scans use **Uneven lighting** even if the paper looks evenly lit.

[Uneven lighting](photo-original.csv) left six disagreements and one
unreadable crop blank. High contrast recovered 08 and 22. Neither reading
matched 12 (brominated aldehyde), 15 (paracetamol), or 18–20 (ester
drawings with EtO/OEt abbreviations). Incorrect proposals included lost
oxygens and changed bond orders. Inspect labels and connectivity before
accepting a preview.

**Resolution diagnostic:** rendering only the seven blank cases at 288 dpi
(PDFium scale 4, doubled box coordinates) yielded an exact pair for 08
and one correct candidate for 12. Both readings agreed on a **wrong**
structure for 18 and 22. One invalid oxygen valence was rejected for 20.
Higher resolution alone is not a reliable fallback. These retries do not
change the 144 dpi scores.

**End-to-end example:** in Problems → Read molecular drawings, choose
Lab 1, page 1, set horizontal pixels 400–820 and vertical pixels 557–701,
enable Uneven lighting and click Read arrow scheme. Both passes recovered
methyl benzoate and methyl 3-nitrobenzoate. Use reviewed drawing → Open
problem → Compare routes reproduced the target by aromatic nitration
with a major preference. This uses the first two structures again. The
planner inferred the transformation; the reader did not transcribe reagents.
