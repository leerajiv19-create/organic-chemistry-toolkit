# Printed bridge review — CU3451 Fall 2016

**Geometry follow-up.** `_confirmed_bridge` uses the earlier preview below
as one hypothesis. A separate projection of all four stereoisomers after
MMFF relaxation must select the same structure from the crossing depth and
held-out Br direction. At least one of the first two recognition passes
must support the connectivity. In Q2e the native pass missed Br; the
corrected pass found the cage but assigned a lone bridgehead tag that would
put the interrupted bond in front. The dashboard now explicitly discloses
the disagreement and uses the upright convention. A Br-bearing center
conflict or contradictory multi-center cage reading vetoes the fill.
`python benchmarks/v1110/bridge_controls.py` checks this crop, missing
corroboration, two reflections and six damaged drawings. This is still
one known positive diagram, not evidence for arbitrary cage projections.

## Original preview

Development example: `51DWF16ex3`, page 4, Q2e. Used the last substrate
from `_rows(_page(data, 4))` at the default rendering, without a manual crop.
The vertical stroke passes between the two interrupted rear-bond segments.
The perimeter, apex and front junction give three paths between the two
bridgeheads with 2, 2 and 1 intervening carbons. A downward bond from a
non-bridgehead ends above a two-counter B and a shorter r.

`_bridge_previews(image)` offers `BrC1CC2CCC1C2` for review. The bundled
SMILES verifier gave C7H11Br, eight heavy atoms and zero formal charge.
This preview remains connectivity only.

`_bridge_stereo(image)` separately returned `Br[C@H]1C[C@H]2CC[C@@H]1C2`
on the 146 × 163 crop, equal by RDKit canonicalization to the `3e` input
in `f16_key.csv`. This is a **review suggestion** under a perspective
convention, not an automatic fill, agreement vote or product prediction.

The model fits a parallel projection of an idealized cage to seven estimated
carbon positions. It checks that the uninterrupted apex bond is nearer the
viewer at the crossing (intersection fractions 0.469 and 0.451 along the
two segments). The Br ray is held out. Two tetrahedral directions on
opposite sides of the local carbon-bond plane give projected direction
cosines 1.000 and −0.410 with the downward stroke. RDKit reads all three
centers from the selected 3D geometry. As a separate check on the cage
assumption, RDKit embedding (seed 1) and MMFF relaxation of both epimers
followed by a carbon-only affine fit to rounded diagram vertices gave
approximate Br vectors (+3, +64) and (+34, −9) in image axes. Direction,
not drawn bond length, distinguishes them.

`python -m pytest -q tests/test_bridge_review.py`: 12 passed. Controls
include a joined crossing, missing bridge, extra parallel bond, damaged
labels, reflected views, wedge, tilted and thinned strokes. At the projection
level, reversing depth or supplying an ambiguous ray gives no reading;
the opposite tetrahedral ray changes only the Br-bearing center.

Scope: isolated upright prints with separated Br glyphs, one interrupted
crossing and a lower-right substituent. This is a geometric check, not
general OCR. A flat drawing alone cannot establish that the author intended
this perspective convention. Similar glyphs or fine extra strokes can be
misread; inspect the original before accepting. Only Q2e was evaluated.
