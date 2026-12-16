# Textbook validation · V1.5.8

The [paired results](results.csv) improved from **163 to 181 matches out of
185 checks**. All 163 previous matches were retained. The [extension](extension.csv)
matched **37/41** on a separate set added after the changes. These are checks
of specific capabilities. A row may be one part of an exercise or one example
from a table, and a single exercise can supply multiple rows.

| Source (one-based PDF pages) | Before | After | Separate extension |
| --- | ---: | ---: | ---: |
| B · Bruice, Organic Chemistry, 8th ed., CHMB41/42, 1,340 pages | 97/106 | 105/106 | 27/27 |
| C · Clayden et al., Organic Chemistry, 2nd ed., CHMC42, 1,265 pages | 23/27 | 26/27 | — |
| S · Clayden solutions manual, 2nd ed., 519 pages | 43/52 | 50/52 | 10/14 |

The [manual index](manual-index.csv) locates 444 numbered problems across
chapters 2–42. **25 problems have selected checks; 419 are untested.**
The CHMC42 textbook is scanned. Structures were transcribed by hand; the
toolkit was not asked to read PDF images. This selection is for development,
not a held-out estimate of exam performance or an answer key.

## Read the evidence

- `S18-19 3.7b` means manual PDF pages 18–19, chapter 3 problem 7b.
  The manual contains both prompts and suggested answers. The index gives
  the **start** of the problem, which can precede the solution page.
  `C` references are worked diagrams or explanations in the textbook itself.
- Bruice has selected answers on PDF pages 1296–1305. `key` marks specific
  answer-page comparisons. Other checks use text examples, tables or
  independently derived expectations. For example, B608 verifies supplied
  formulas against nominal masses, not the inverse problem. Appendix VI
  names use modern locants. The alkane counts use the search pool size,
  not the spectral ranking. The 15 sugar rows test a lookup table.
- `candidate` tests inclusion, `unique favored` requires exactly one favored
  product, and `connectivity` ignores stereo. A path endpoint requires verified
  electron transfers and the target fragment in the final state. It does not
  assess the completeness of a written explanation. The derived missing-reagent
  puzzle has three supplied choices.
- Guided steps have their operations supplied. Stock plans have the starting
  materials supplied but search for their own steps, with a limit of three
  steps and 100 nodes. The first route must replay from inventory to the
  exact target. An alternative route can pass; the test does not require
  selecting the book's particular disconnection.
- Automatic spectral searches use formula and peaks. Shortlists in S3.7
  contain all four answers; S40.9 uses supplied formulas and hand-built
  alternatives. A sole leader can still have conflicting assignments.
  The S40.9 checks do not solve the full reaction sequence.

## What changed

The new search considers two degrees of unsaturation in small C/H/O molecules.
Each S3.7 spectrum now selects its own structure from 167 graphs without a
shortlist. The search includes alkynes, two double bonds, and one ring plus a
double bond. It omits bicyclics, peroxides and stereo. IR estimates distinguish
strained cyclic carbonyls; carbon shifts distinguish several oxygenated sites.

Other improvements include aldehyde/ketone hydride arrow replay, single HBr
addition to alkynes, secondary alcohol substitution candidates, a benzylic
tie-break for simple aryl alkenes, haloacetic acid comparisons and an expanded
895-structure offline naming library. The paired checks include 48 names,
8 verified mechanism endpoints, 5 exact stock replays, and 8 separate unique
preference checks (5 matched). The 12 Molfile checks test the naming backend,
not interactive mouse drawing.

## Coverage and remaining gaps

Bruice chapters 1–10 cover valence, acidity, structure, stereochemistry,
unsaturation, addition, aromaticity and substitution. Chapters 11–19 cover
organometallics, radicals, spectra, carbonyls, naming and heterocycles.
Chapters 20–28 include Fischer projections, amino acid pI, ester hydrolysis,
nicotinamide, carbon count, lipids, bases, monomers and electrocyclic rules.
The biological and polymer examples are fragment, formula or accounting
checks, not simulations of pathways or polymerization.

| CHMC42 topic | Selected evidence | Limitation |
| --- | --- | --- |
| Retrosynthesis | C722–723, S28.1 | Five targets; explicit stock |
| Chemoselectivity/protection | C556, S23.1–2 | Guided acetal sequence; R chosen as methyl |
| Polar and radical selectivity | C590, C998, S19.1 | Peroxide HBr gives the expected candidate but no unique rank. For 3-methyl-1-butene + HCl the model flags rearrangement risk. |
| Cyclic stereochemistry | S17.8, S32.8, C877 | E2 geometry correct; sampled bromocyclohexane energy order reversed by about 0.009 kcal/mol. C877 checks connectivity only. |
| Acyclic stereochemistry | S33.1, S33.7 | Diol sets and both faces, not a favored Felkin–Anh product |
| Pericyclic reactions | C905, C937, S34.1, S34.9, S35.2 | Diels–Alder connectivity present but no unique regioselection; Claisen geometry unspecified |
| Organometallics | C1098, S40.9 | Formal electron counting and assisted spectral ranking; vinyl doublets unresolved |

Two other paired checks remain open: secondary alcohol + HBr (B498) is
unranked, and the explanatory ring model abstains on fused caffeine (S42.1).
The extension intentionally preserves all four misses independently.

## Reproduce

From the repository root, using the editable development install:

```sh
python -X utf8 benchmarks/textbooks/run.py
python -X utf8 benchmarks/textbooks/extension.py
python -m pytest -q
```

Both runners work offline without PDFs. Compare [baseline.csv](baseline.csv)
with [results.csv](results.csv) by reference, metric and input. `--baseline`
uses exclusive creation; the snapshot is the local preview immediately
before these textbook changes, not the published package. To rebuild only
the coverage index, run `python benchmarks/textbooks/index_manual.py` with
Poppler's `pdftotext` installed and the supplied manual in `test problems + data/`,
or append its path. Neither the books nor extracted pages are distributed here.
