# Handwriting in the B41 and B42 lectures

We selected 24 hand-drawn structures, seven handwritten labels and four
printed controls from the local lecture PDFs. Expected structures and
coordinates were recorded before recognition, using [B41](hand_b41.py)
and [B42](hand_b42.py) visual assignments. They were checked against
RDKit redraws and the chemistry skill's formula verifier. No course pages
are distributed. Only manually cropped pixels go to MolVec, with no
source text, filename, template or answer supplied to it.

From the checkout, with the original files under `test problems + data/CHMB41`
and `test problems + data/CHMB42`, run:

```sh
python benchmarks/v1110/handwriting.py B41 --output new41.csv
python benchmarks/v1110/handwriting.py B42 --output new42.csv
```

Add `--single` and use a fresh output path to turn off **Uneven lighting**.
The coordinates use one-based PDF pages and exclusive right/bottom bounds
at 144 dpi. A `filled` result is a proposed redraw, not a user confirmation.
`exact` requires canonical isomeric SMILES equality, including when stereo
is unspecified. `included` counts any matching preview, including an exact
fill. A blank may indicate unreadable ink or a disagreement.

These selected examples include broken strokes, neighboring ink, ring
sketches, condensed groups and repeat drawings. Counts describe crops,
not distinct molecules, whole-page interpretation or course coverage.

## Handwriting review results

Install the drawings extra, download MolVec and the label model in Problems,
then run `python benchmarks/v1110/hand_review.py --output new-review.csv`.
The operator selects **Read hand drawing** for structures or **Read chemical
label** for isolated text. Both leave the editable structure blank until
the operator chooses a preview or enters a correction.

| Crops | Photo mode included | Handwriting review included |
| --- | ---: | ---: |
| B41 drawings | 3/12 | 9/12 |
| B42 drawings | 2/12 | 10/12 |
| Handwritten labels | 0/7 | 7/7 |
| Printed controls | 0/4 | 4/4 |

The [combined run](hand-rings.csv) offered 39 drawing previews, 19 exact
and 20 incorrect. Five crops had only an exact preview, 14 had alternatives
and five had none (B41-05/10/12 and B42-10/11). On B42-04, for example,
the first ring was too small; the second had the correct six vertices.
The dashboard transfer was checked with this second option and with
handwritten methanol on B42 Lecture 6 p33.

The [geometry reader](hand_bonds.md) alone matched 10/24. [Adding MolVec
and reprinted lettering](hand-reviewed.csv) reached 14/24 before combining
ring geometry with attached groups. These are development-set comparisons
on the same manually selected examples, not accuracy on unseen handwriting.

The label model (RapidOCR PP-OCRv6 small, CPU) reads several crop margins.
Ten labels had a matching transcription after normalizing subscripts.
B42-14 needed an explicit `CHsCH2OH` → `CH3CH2OH` correction. Each label
had one correct structure choice, with no competing structures. These
counts do not imply all raw transcriptions agreed.

## Original photo and single-pass baselines

| Mode and cases | Exact fill | Wrong fill | Blank | Exact in previews |
| --- | ---: | ---: | ---: | ---: |
| [B41 photo](hand-b41.csv), drawings | 1 | 3 | 8 | 3/12 |
| [B42 photo](hand-b42.csv), drawings | 0 | 2 | 10 | 2/12 |
| Photo, handwritten labels | 0 | 1 | 6 | 0/7 |
| Photo, printed controls | 0 | 0 | 4 | 0/4 |
| [B41 single](hand-b41-single.csv), drawings | 3 | 5 | 4 | 3/12 |
| [B42 single](hand-b42-single.csv), drawings | 1 | 5 | 6 | 1/12 |
| Single, handwritten labels | 0 | 2 | 5 | 0/7 |
| Single, printed controls | 0 | 0 | 4 | 0/4 |

Only B41-03, an internal alkene, filled correctly in photo mode. B41-01
and 07 and B42-06 and 08 offered a correct preview. Agreement did not
prevent ring-size errors (B42-07), reading Br as N (B41-11) or turning
NH₃ into a propanol structure (B41-15). RDKit rejected invalid valences
in several B42 readings. A manual redraw is preferable for these examples.

## Methanol and other standalone labels

The literal `MeOH` controls are printed on B41 Chapter 3 p71 and Chapter 9
p29. Handwritten `CH₃OH` occurs on B41 Chapter 9 p103 and B42 Lecture 6 p33.
Both mean methanol. The original reader expects a connected bond drawing with at
least two bonds. Methanol has just one heavy-atom bond. Even inspecting
the raw engine output before that check revealed no methanol: the printed
abbreviations gave empty structures and handwritten strokes gave fragments.

For manual use, enter `MeOH` or `CO` as the structure in Problems, or `MeOH` in
the reagent field of a supported reaction. These input paths were checked
separately and are **not** image recognition.
