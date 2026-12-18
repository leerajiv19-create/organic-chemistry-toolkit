# Levy chapter 6: blind forward products

**Nine screened subparts, no hits.** The phase 66 wheel and initial
post-key source replay each had 0/9 with any keyed connectivity, 0/9
including all keyed connectivities, 0/9 equal sets and 0/5 exact E/Z.
The 17 connectivity targets are counted within their respective questions,
not as 17 exercises. Nine inputs span six distinct substrate connectivities.
There is no major-product, mechanism, arrow or planning score.

## Provenance and replay

Daniel E. Levy, *Arrow Pushing in Organic Chemistry*, chapter 6
(elimination), printed pp. 110–112. Read diagrams locally using pypdfium2.
Questions 1, 2 and 7 are explanatory or rate comparisons. Locked all 13
requests from 3–6 and reproduced the wheel predictions before consulting
Appendix 2 (scored diagrams on printed pp. 236–241).

SHA-256:

| File | Digest |
| --- | --- |
| Local PDF | `11915dc0b5a90d5e62590d400e3afb79c90868d354e867d2c6af4e614cbe2d90` |
| `build/phase66-dist` wheel | `70d2a7e60c6cb441c6d41e40720d2937f3486341cb6eb2faa09b2ad2cd4d6cde` |
| `first.json` | `819b08508ed11d948d5dd521cd4adda26398fa8c4b1232aad677e9fd715efce7` |
| `lock.json` | `e8d426654ff181a3b1f2aea980b07a97a98d6c89444bda29937c4ae1f903bbc5` |

From this directory, using the synthesis environment:

```powershell
& $HOME/.venv-synthesis/Scripts/python.exe -B score.py
& $HOME/.venv-synthesis/Scripts/python.exe -B freeze.py
& $HOME/.venv-synthesis/Scripts/python.exe -B development.py
```

`score.py` verifies frozen inputs, screen and outputs, then scores without
the book or wheel. `freeze.py` replays the verified wheel; the one-time
`freeze` argument was used for initial capture only. `development.py` runs
the current source after key inspection. RDKit 2026.09.2 at capture.

The screen matched canonical substrate graphs ignoring stereo against
SMILES-like tokens of length 2–199 in 594 prior benchmark and test files.
It excluded **3a, 3b, 3c and 4c**. An overlap excludes every stereoisomer
of that substrate. This lexical screen can miss computed, mapped or
non-SMILES representations. It does not guarantee novel reaction types.

## Scoring decisions

Compare sets of carbon-containing endpoints, retaining formal charges and
ignoring inorganic fragments. Alternative products are separate entries.
All keyed endpoints are neutral; `score.py` checks formulas, charges and
the five requested alkene geometries. Exact stereo is scored only for 5–6.
No experimental selectivity is implied.

| Item | Diagram interpretation and result |
| --- | --- |
| 3d | Four dehydration dienes, including hydride- and methyl-shift paths. The three returned brominated structures miss this elimination-only request. HBr in acetic acid was supplied. |
| 4a | The dashed unlabeled bond ends in methyl. Acetate capture and diene formation; the capture center is unspecified in the key. Acetic acid as reagent was unsupported. |
| 4b | Two amine connectivities and a conjugated dienone. Preserve both shifted amine geometries and all four diene geometries in the key. No candidates. |
| 4d | Two central-alkene geometries of hexatriene, plus the illustrated rearranged vinyl bromide and cyclic diene. The latter ring closure is a six-electron electrocyclization; the book's common rearrangement label is questionable. AgNO3 unsupported. |
| 5, 6a–d | NaNH2 specified in 5, carried forward as the concrete base for 6. No candidates. The products in order are E, Z, E, Z, E. |

For 5–6, the drawn centers in order from the Br-bearing carbon toward
the carbonyl were checked as RR, SR, RR, RS, SS. With Br and the
carbonyl-adjacent H aligned anti in RDKit conformers, the remaining
alkyl and acetyl substituents had absolute torsions about 173°, 67°,
171°, 62°, 179°, consistent with the keyed sides on planarization.
Acetyl outranks methyl; the same-side methyls in 5 give **E**. These
checks concern the stipulated anti pathway, not competing enolate
chemistry or a claim that sodium amide gives only this product.
