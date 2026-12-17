# Two-drawing preview — local development check

**Geometry follow-up.** `_confirmed_pair` checks the preview below against
the pentagon, O loop, two ring pi strokes, double bond, both oriented
nitrile labels and their attachment axes, and methyl branch. It checks
the two condition lines again. A complete match with Uneven lighting
enabled fills both structures and the profile; a preview alone still
requires a click. `python benchmarks/v1110/paired_controls.py` checks the
original, a translation and three scales, eleven erasures, reversed
conditions and four other drawings. The perturbations hold the original
preview fixed to test the geometry check. They are not extra questions.

## Original preview

Only `test problems + data/Exams/9.pdf`, page 3, was rendered (`_page`,
144 dpi). Passed each `_rows` substrate and its two condition crops directly
to `_paired_preview`. No coordinates, question number, formula hint or
answer key enter recognition.

Q2e: the 329 × 94 substrate crop shows a separate question letter, a
five-membered O ring with two inner strokes, a 12 × 12 plus and an alkene.
The two cyano groups are on the same side of the double bond; the unlabeled
short branch is methyl. OCR read `NC` and `CN`, mild heating and irreversible
conditions. Native and corrected MolVec readings agreed on both crops:
`c1ccoc1` and `C/C(C#N)=C/C#N`. RDKit gave Z and the same canonical structure
as `N#C/C=C(\C#N)C`. The bundled SMILES verifier gave C4H4O and C5H4N2.
Removing just the question letter preserved the pair.

The other four rows returned `()`. Five in-memory erasures on Q2e also
abstained: plus, either nitrile label individually, ring O, or one inner ring
stroke. Before requiring two nitrile labels, erasing `NC` gave a misleading
two-pass agreement on a methyl terminus. These are development controls,
not independent accuracy estimates. Eight focused tests use an original
page layout with simulated OCR and MolVec, including opposite geometries,
conflicts, unspecified stereo and missing pixels.

Scope: upright, separated furan-family and vicinal dicyanoalkene drawings
with the two recognized condition lines. Touching labels, disconnected
alkene strokes, different typography or missing optional readers can cause
abstention. OCR checks the labels; MolVec supplies connectivity and stereo.
Both passes can share mistakes. Review both drawings before use. No
product, mechanism, favored outcome or resolution of the disputed bridge
is scored here.
