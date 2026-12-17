# Hand-drawn bond suggestions (local development)

`_hand_bonds._suggest` takes only the cropped image. It returns zero or one
canonical isomeric SMILES for **manual review**. These results measure the
geometric reader by itself, with no automatic fills.

| 144 dpi drawings | Exact included | Incorrect suggestions | No suggestion |
| --- | ---: | ---: | ---: |
| [B41](hand_b41.py) | 5/12 | 0 | 7 |
| [B42](hand_b42.py) | 5/12 | 0 | 7 |

- B41 matched 03, 04, 06, 07 and 08: two acyclic alkenes and three
  substituted cyclohexene drawings, including one repeated structure.
- B42 matched 06, 07, 08, 09 and 12: five- and six-membered cyclic ketones,
  including methylated rings and an enone.
- All seven handwritten labels and four printed controls returned empty.
- The [frozen photo results](handwriting.md) include five exact drawing
  references. The union with these suggestions covers 11/24: additional
  B41-04/06/08 and B42-07/09/12. This is a set comparison, not a dashboard
  test. In particular, B41-04/06 and B42-07 disagree with wrong photo fills.

These are **development crops**, used to inspect and tune geometry. Zero
false suggestions on this panel is not an independent accuracy estimate.
The reader simplifies a ring cavity, counts parallel strokes across edges,
and checks for an external fork or a paired bond pointing to a small loop.
An open C and neighboring glyph positions can suggest a methyl label, not
general character recognition. Short acyclic readings require a parallel
pair with traceable branches. No wedges or E/Z assignments are inferred.
Misses include bromides, a diene, an alkyne, aromatic rings, other condensed
labels and complex chains. Gaps, clipped ink, lettering and distorted corners
can change the inferred graph. Check each redraw.

## Reproduce from the checkout

With `src` on `PYTHONPATH` and the original local PDFs, run this Python
from the repository root. The existing reference tables supply one-based
pages and exclusive crop boxes; scoring compares RDKit canonical isomeric
SMILES after recognition.

```python
from pathlib import Path
from runpy import run_path
from rdkit import Chem
from organic_chemistry_toolkit._spectrum_image import _page
from organic_chemistry_toolkit._hand_bonds import _suggest

for course in ("B41", "B42"):
    cases = run_path(f"benchmarks/v1110/hand_{course.lower()}.py")["CASES"]
    folder = Path("test problems + data") / ("CHM" + course)
    for i, (file, page, box, kind, expected, _) in enumerate(cases, 1):
        image = _page((folder / file).read_bytes(), page)
        got = _suggest(image.crop(box))
        target = Chem.CanonSmiles(expected)
        print(course, i, kind, target in got, set(got) - {target})
```
