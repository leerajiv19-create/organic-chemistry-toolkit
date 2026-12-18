# Phase 62b — Minnesota State University Moorhead, CHEM 360

2026-12-18. **23 screened forward-product subparts**, 5/23 feature-product
connectivity included, 1/4 exact stereo included, 0/9 sole correct favorites.
All five hits were unranked. These are overlapping metrics, not exam grades.
Of 18 misses, seven rejected the reagent string, nine returned no prediction,
and two returned other products. The unsupported strings are failures of
these requests, not evidence that every alternative toolkit workflow fails.

## Provenance and freeze order

Craig Jasperse, Organic Chemistry II, [practice test index](https://web.mnstate.edu/jasperse/Chem360/Practice%20Tests/Chem360PracticeTests.html).
No Jasperse, mnstate or Moorhead reference found in benchmarks, tests or
DEVELOPMENT.md. Discovery snippets included CHEM 350 key material; excluded
that course entirely. Used no MIT material. Only links, hashes, structured
chemical interpretations and toolkit outputs are recorded here.

1. Read the [CHEM 360 question collection](https://web.mnstate.edu/jasperse/Online/PracticeTests-All-Chem360.pdf)
   (`2a49f0bc68492b97b32ec188e676ca291289d77d473335d0409fd805f2836837`).
   Hand-selected 43 distinct substrates from direct forward questions in
   tests 1, 3, 4 and the final. Convenience sample emphasizing substituted
   cyclic systems, carbonyl chemistry and functional-group competition.
   No claim of exhaustive coverage. IDs are PDF page + row letter, assigning
   letters top to bottom within the question when absent, continuing across
   pages. [Manifest](freeze.py) contains all inputs, profile choices and
   grading strata, including rejected requests.
2. Applied the Phase 53b token screen to 562 benchmark/test files. Held
   **10f, 16b, 22b, 22d, 62c, 62f, 62g, 63l, 68g, 78e, 82i, 87g, 88h,
   94a, 94c, 101a, 101b, 101d, 102j, 102n**. [Matches](screen.json)
   ignore stereochemistry and reaction role. No scoring even for a
   different task. In particular, the 9-BBN proxy for disiamylborane in
   62c and the supplied cold temperature in 101d earn no credit.
   This screens literal primary substrate graphs only; it can miss names,
   graphics, generated molecules, partner overlaps, unusual syntax and
   undocumented exposure. It cannot establish training-set independence.
3. Extracted the local Phase 61 wheel privately, checked its SHA-256 and
   compared every extracted wheel file byte-for-byte. Ran with isolated
   Python, `enumerate_faces=True`, no formula hints. [Lock](lock.json)
   covers the manifest, screen and [first responses](first.json) with
   LF-normalized SHA-256. Recorded lock hash
   `e2c1c1e5c755193edec194536572c60b1b95152ef4a0a0e6b087d940192bb15b`
   and reproduced all 43 responses **before requesting the key**. Local
   integrity record, not an independently authenticated timestamp.
4. Downloaded the separate [instructor answers](https://web.mnstate.edu/jasperse/Online/PracticeTests-Answers-All-Chem360.pdf)
   (`d7e8ec89fe9db5a8f3fd78bfd9a9480faded612964cef68c07042302e71aa66b`).
   Compared question and key drawings on the same PDF pages. No post-key
   exclusions, profile retries or intermediate substitutions. The same
   reviewer transcribed both documents; the published key is independent
   of the toolkit. RDKit and the skill's `smiles_verifier.py` agreed on
   heavy atom counts for all 43 substrate and 23 expected structures.

## Reading and scoring the diagrams

Each [expected answer](score.py) is one organic feature product. Require
a matching singleton group; ignore stereo for the connectivity column.
Do not require liberated protecting groups, counterions or other byproducts.
Exact isomeric comparison separately on the four retained inputs with
explicit stereocenters. Sole favored requires the matching group alone in
`favored_groups`, including explicit stereo when applicable. The major
questions are pages 3, 10, 16 and 101–102. For 88i, 94b and 101c, supplied
reagent order and propagated candidates automatically; all three stopped
at step one (0/3 sequences, 5/20 other requests). No mechanism, image
recognition, autonomous search or complete coproduct-set credit.

| ID | Diagram interpretation and assumptions | Frozen outcome |
|---|---|---|
| 3e, 10c | Hydride then aqueous workup opens six- and five-membered lactones to 3-methylpentane-1,5-diol and pentane-1,4-diol respectively. | Both empty |
| 16a | Explicit excess borohydride in methanol; only ring ketone reduced, methyl ester retained. Excess profile has restricted scope. | Empty |
| 16d | Excess ethylmagnesium bromide, acidic workup; two ethyl groups on carbinol carbon directly attached to cyclopentyl. | Included |
| 16e | Chromic acid mapped to Jones; primary alcohol to 3-methylbutanoic acid. | Included |
| 16g | Both initial substituents solid wedges. Keep methyl forward; bromide dashed at the former alcohol center, spatial inversion. RDKit centers in input traversal order R,S → R,R. | Exact |
| 62e, 78c | Dimethyl acetals hydrolyzed to butanal and pentanal respectively; methanol omitted. | Both empty |
| 68c | Spiro ketal gives cyclopentanone; glycol excluded as released auxiliary. | Included |
| 78b | Excess bromine in basic methanol; gem-dimethyl blocks one alpha site, opposite methylene becomes dibrominated. | Unsupported |
| 78g | Ethylene glycol masks cyclohexanone as spiro dioxolane, adjacent methyl ester intact. | Included |
| 81b | N-phenyl five-membered lactam; read terminal handwritten group as NHPh, neutral amino acid as drawn after acid workup. | Unsupported |
| 81g | Hydroxy acid closes to six-membered lactone, methyl at each end of carbon chain. | Unsupported |
| 87c, 87f | Six-membered lactone opening and closure, respectively, with phenyl-bearing center retained. Solid Ph in 87c, dashed Ph and forward H in reversed traversal of 87f; both R by RDKit. | Both unsupported |
| 88i, 94b | Ester → dimethylamide and dimethylamide → benzyl benzoate via hydrolysis and acid chloride. No extra isolation, protonation or drying step inserted beyond stated profiles. | Both empty |
| 88k | Hot basic permanganate then acid; key cleaves ring alkene to 3-phenylpentanedioic acid. Ph-bearing carbon has equivalent ring paths. Competing benzylic oxidation is plausible; score literal key, not experimental selectivity. | Benzoic acid instead; profile models benzylic oxidation |
| 95a | Five-membered lactone; alpha methyl forward, H behind, S retained. | Unsupported |
| 95b | Excess ethyl bromide; two N-ethyl groups on isoindolinium, positive charge retained. | Unsupported |
| 101c | Key assumes selective aldehyde protection, ketone reduction and aldehyde recovery on a meta-disubstituted ring. | Empty |
| 101g | Self-Claisen, neutral beta-keto ester as drawn despite implicit workup. | Empty |
| 102m | Fused acetal opening restores aldehyde and two OH groups. Ring alkene geometry shown as Z, connectivity scored. | Ranked alkene hydration instead |

## Reproduction from repository root

```powershell
$py = "$HOME/.venv-synthesis/Scripts/python.exe"
& $py -B benchmarks/v1120/phase62b/score.py  # locked, offline, RDKit only
& $py -B benchmarks/v1120/phase62b/development.py  # post-key, current source
# Optional replay with the original local wheel and a private extraction:
& $py -B -m zipfile -e build/phase61-dist/organic_chemistry_toolkit-1.11.0-py3-none-any.whl build/phase62b/lib
& $py -B -I benchmarks/v1120/phase62b/freeze.py
```

The phase 62 post-key rerun included 17/23 feature products and 4/4
specified stereo products. Only 3e and 10c earned sole-favorite credit
(2/9). The six remaining connectivity misses are 78b, 88i, 88k, 94b,
95b and 101g. See [validation](../validation.md) for limitations.
