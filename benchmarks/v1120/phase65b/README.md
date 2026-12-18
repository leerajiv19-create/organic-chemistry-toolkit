# Two synthesis books · phase 65b

Local originals under `test problems + data/`; page references below
are printed page numbers. No pages or extracted text are included.

## Carruthers & Coldham, Modern Methods of Organic Synthesis, 4th ed.

506 PDF pages. Chapter 7, pp. 462–465: four hidden forward products.
The other eight questions request explanations, reagents or resonance
structures. `freeze.py` records the hand-entered inputs and the scope
before inspecting the key. Phase 65 final wheel, 579 benchmark and test
files screened by the phase 62b connectivity matcher, zero detected
overlaps. This screen is not a guarantee of novelty. All four locked
requests reproduced. Use `python freeze.py` for local wheel replay or
`python score.py` for the offline frozen score. Do not regenerate the lock.

Checked the answers on pp. 484–486 after freezing. Frozen inclusion and
equal sets 0/4, stereo inclusion 0/2, sole favored enantiomer 0/1.
These are single principal-product questions. Compare neutral structures;
do not supply an extra deprotection or replace a catalyst with a generic
hydrogenation. No yield or mechanism credit.

| ID | Diagram check and discrepancy |
|---|---|
| 7.1 | Alkene reduced but N-Cbz retained. Key also requires hydrogenolysis and loss of CO₂; methyl ester and pyridine survive. |
| 7.3 | Unsupported Wilkinson catalyst. Terminal alkene reduced, enone retained; preserve both wedged methyls and the unspecified site. |
| 7.5 | Unsupported Zn in AcOH. Replace only the alpha bromine with H. Connectivity only for the bridged drawing. |
| 7.11 | Unsupported chiral CBS/borane system. Key shows dashed OH; retain conjugated double bond. |

Checked molecular formulas and reconstructed wedge signs from local
coordinates with RDKit (7.3 indices 5 R and 7 S; 7.11 alcohol index 1 R).
Chapter 6 answers 9–10 share p. 484 and were visible during review;
exclude both from future blind samples. Chapters 1–6 remain unscored.

## Warren & Wyatt, Organic Synthesis: The Disconnection Approach, 2nd ed.

342 PDF pages, SHA-256 `cb8d478b39d25d7ba2ea020fad9d1373cab2674aad8a67b078240d760b12be46`.
Use diagrams rather than the noisy OCR. Chapter 18, pp. 130–131:
`python disconnections.py` substitutes methyl for both generic groups
and supplies exact starting stock. Both one-step searches recovered the
intended disconnection and replayed to the target. No stereochemistry
specified, no experimental selectivity inferred. These are two generated
teaching checks, **zero** additional blind questions. Chapters 19–21
and 28 are useful follow-ups for carbonyl planning.
