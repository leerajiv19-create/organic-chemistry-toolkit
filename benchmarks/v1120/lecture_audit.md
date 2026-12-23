# CHMB41 and CHMB42 lecture checks

Run from the checkout with `src` on `PYTHONPATH` and the drawing, notebook
and PDF dependencies installed:

```powershell
$env:PYTHONPATH = "src"
python -m pytest -q tests/test_lecture_products.py tests/test_lecture_mechanisms.py
python benchmarks/v1120/lecture_audit.py --render --local-pages
```

Omit `--local-pages` outside the course workspace. It checks the PDF
references against the lengths of the 16 local documents. It neither
copies the documents nor grades examples by matching slide text.

| Source collection | Interactive | Paths | Steps | Curved arrows | Illustrated | Branches | Structures |
|---|---:|---:|---:|---:|---:|---:|---:|
| CHMB41 | 46 | 84 | 227 | 455 | 18 | 21 | 75 |
| CHMB42 | 52 | 73 | 230 | 486 | 64 | 69 | 300 |

The [endpoint regression](../../tests/test_lecture_products.py) covers
the selected teaching products and every illustrated branch, including
shown coproducts. These are reviewed expectations, not a blind score.
Some examples simplify or vary the original substrates. Flipping a chiral
center, losing a fragment, or changing a branch order can break this
check even if a molecule still parses.

The [audit](lecture_audit.py) also checks every selectable path. Compare
mapped states across steps, atom and isotope identities, molecular formula,
charge, independent electron checks, and arrow tails and heads. For a
new bond the head must point to the atom outside the electron source.
For a migration, require the original group to change neighbors and the
positive charge to move to the donor. `--render` checks image generation,
gold pixels on both sides of the overall reaction, and charge colors in
the step panels. Inspect placement visually as well: pixel counts do not
establish that the correct atom is highlighted.

For illustrated sequences, check that the marked bonds exist, that
resonance contributors conserve the atom order, hydrogen counts and
connectivity, and that the mass-spectrometry examples conserve the
formula and show one unpaired electron after ionization. Snapshots can
omit spectators or summarize several operations. Do not count them as
mapped electron paths.

## Review notes

- Chapter 6: follow the migrating ring H separately from the incoming
  acid H. The ring-expansion slide switches halides; the example retains
  bromide from HBr. The methyl shift involves a C–C pair, not a proton.
- Chapter 9: distinguish allylic resonance from water capture and from
  the methanol E1 example. The double-headed arrow does not represent a
  second ionization.
- Chapter 10: ethyl tert-butyl ether releases ethanol despite the slide
  caption. Distinguish methyl propyl ether with HI from the excess-HI
  comparison. The migration lesson includes direct and rearranged capture
  and elimination; the lecture’s preference is specific to its example.
- Lectures 7–8: contrast two methyl transfers to ethyl acetate with two
  phenyl transfers to methyl acetate. Acid workup comes after both transfers.
- Lecture 9: distinguish repeated bromination of a cyclic ketone from
  haloform cleavage of a methyl ketone. Include the haloform in the
  overall drawing as well as in the last step.
- Lecture 11: cyanide contributes the ninth carbon when 1-bromooctane
  becomes nonanenitrile. The phase-transfer carrier is not a carbon source.
