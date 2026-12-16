# CHMB41: ten chapters and final review

The same 47 checks ran against the local 1.6.0 preview immediately before
and after the CHMB41 work. These are targeted development checks, not an
exam score or a test on unseen molecules.

| Source | [Before](baseline.csv) | [After](results.csv) |
|---|---:|---:|
| Chapter examples | 18/24 | 24/24 |
| Final review | 10/23 | 23/23 |
| Total | 28/47 | 47/47 |

The [separate review](review.csv) found **13/13 target mechanism paths**
and **2/5 unique favored products**. A product can be present even when
several alternatives are reasonable. Do not add these numbers to the 47.

## What was checked

Page numbers refer to the PDFs under `test problems + data/CHMB41`.
The inputs were transcribed by hand. The final-review file contains some
explicit products and worked steps, but several multiple-choice slides
have no visible selection. Expected answers on those slides are independent
interpretations. No PDF or network is needed for replay.

- **Chapters 1–5:** acetic acid valence electrons, haloacid induction with
  distance and substituent count, sp/sp²/sp³ C–H acidity, C5–C7 graph counts,
  cis/trans dimethylcyclohexane chairs, R/S, meso tartaric acid and E/Z.
  The graph counts use the bounded spectral enumerator with a C–H band.
  The acidity checks compare estimated class midpoints, not exact pKa values.
- **Chapters 5–10:** propene addition, full and partial alkyne reductions,
  acetylide coupling, a Diels–Alder adduct, competing substitution and
  elimination, controlled hypochlorite oxidation, and epoxide opening.
  Chapter 10 uses simple representative alcohols and propylene oxide for
  the generic rules on pages 40 and 54.
- **Final review:** printed targets or pathways appear on pp. 8–9, 16,
  18, 23, 26 and 28–29. The remaining tested expectations are inferred.
  Page 5 checks inversion of the relative ring configuration; p. 14 checks
  exact azide stereochemistry. The p. 8 check splits the two hydroborations
  into formal events, not a prediction of one-pot selectivity. Page 12
  uses the bulky-borane profile as a proxy for the aldehyde branch.
  Page 16 counts the two connectivities, not stereoisomer ratios.
  For p. 18, the planner received phenylacetylene plus bromomethylcyclohexane
  or styrene plus bromoethane. It had three steps and 100 nodes. The
  first exact route was replayed against the forward templates.
  The coupling partners were supplied by the reviewer. Page 26 covers B–D.
- **Scope:** `connectivity` asks whether the target appears, ignoring
  stereo. `exact` preserves specified configurations. `favored` requires
  just one favored connectivity. The main panel does not score every
  possible side product, rate comparisons, written explanations, complete
  stereoisomer sets, experimental yields or the conceptual ranking slides
  on pp. 3–4, 6, 10–11, 17 and 21.

## Mechanisms and preferences

The supplemental runner checks the last structure, a characteristic
electron-transfer step, continuity and atom/charge balance for each selected
path. For pp. 28–29 the requested cyclizations replay, but other candidates
such as ordinary dibromination or epoxide hydrolysis lack arrow sequences.
The result for the whole set of alternatives is therefore `partial`.

The model favors displacement at the primary site on p. 22 and Markovnikov
hydration on p. 27b. It withholds unique rankings for the rearrangements
on pp. 7 and 27a. On p. 13 the working target is IV; the explicit equilibrium
profile also finds another trisubstituted alkene and cannot distinguish
them by substitution alone. The profile assumes reversible addition to a
simple hydrocarbon diene and does not supply a product ratio.

## Reproduce

From the repository root with the preview installed editable, or with
`PYTHONPATH` set to the absolute `src` directory:

```sh
python -X utf8 benchmarks/chmb41/run.py
python -X utf8 benchmarks/chmb41/review.py
```

The first script writes `results.csv`; the second writes `review.csv`.
The saved baseline is protected against overwrite. The [examples](../../README.md#chmb41-examples)
also work through editable dashboard forms.
