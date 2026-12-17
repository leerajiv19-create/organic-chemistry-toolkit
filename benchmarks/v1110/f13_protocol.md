# Second unseen panel: Fall 2013

Before inspecting contents, select the earliest remaining complete
three-paper term, 51ZTF13 (the 2010 term has four papers). Keep the other
seven papers reserved. Run the existing dashboard on all 21 pages without
manual crops, preview choices, typed inputs, tuning or key access. Freeze
the widget fields, candidate groups, rankings and visible options before
key review. Preserve first-pass data even if later development improves it.

As in Fall 2015, count independent blank forward product prompts given
reactants and conditions, including unsupported transformations, missed
rows and no-reaction tasks. Inventory the other tasks separately. Measure
detection, spurious rows, correct and wrong substrate fills, conditions,
key inclusion with stereo, exact full sets, favored sets and exact picker
sets separately. A missing answer is a miss. Require a correct substrate
for product credit. Canonicalize with RDKit, preserve coproduct multiplicity,
expand explicit racemates and retain unspecified stereo as printed.
No credit for later manual inputs. These are subpart counts, not exam grades.

## Frozen results

[Paper-only dashboard run](f13_first.json) SHA-256
`48c46087b0749670ced4dc6e0b45185bffdbed53e624ef8d001568358bddf80e`.
All six local PDFs matched the archive inventory. The scanner finished
before key inspection. The exam covers read CHEM 3351. Seven pairs
remain unseen (Fall 2014 and Fall 2010).

| Exam | Independent prompts | Detected | Correct fills | Conditions | Automatic inclusions | Supplied inclusions | Supplied exact sets |
|---|---:|---:|---:|---:|---:|---:|---:|
| 1 | 0 | — | — | — | — | — | — |
| 2 | 6 | 3 | 2 | 0 | 0 | 4 | 2 |
| 3 | 3 | 0 | 0 | 0 | 0 | 1 | 1 |
| Total | 9 | 3 | 2 | 0 | 0 | 5 | 3 |

No spurious rows or incorrect automatic fills. Row previews independently
identify 2-5C and D on p5, then F on p6. C and F had the right structures;
D was blank. No row reached prediction, so full-set, picker and favored
matches are all 0/9 with no rankings. No major-product request was made.
These papers do not measure the accuracy of filtering ranked answers.

## Inventory and transcription

- Exam 1: Lewis structures, resonance, acidity/basicity, carbon types,
  conformations, orbital diagrams, hybridization, isomers, naming and
  arrows with products given. No qualifying blank.
- Exam 2: Q5 A–F count. Exclude naming, conformations, stereochemical
  relationships, reverse synthesis Q4 and mechanisms with products Q6.
  A and E put reactants before short arrows, B has two arrows, D mixes
  inline water with acid above the arrow. C and F have numbered workups.
  Checked the [reference structures](f13_key.csv) with RDKit CIP labels:
  B S/R (direct acid substituent first), C S/S and R/R with explicit D,
  E R/R/R/R and R/S/S/R walking from the wedged methyl-bearing carbon
  through the two brominated sites, F both configurations. A and D are
  achiral. Separate written R/S responses are not scored.
- Exam 3: count Q4A's downward D₂O arrow from the given organomagnesium
  compound, D's first box, and E's first box. E's second blank depends
  on the first. The dashboard missed both; supplying the alcohol to PCC
  separately gave the keyed aldehyde `O=CCC1CCCC1`. Counting dependent
  blanks too gives 0/10 automatic. Exclude blanks requiring unknown
  reagents, naming, acid ranking, hydrogen bonding, redox classification,
  synthesis and mechanism tasks.

## Diagnostic after key review

[Scores](f13_scores.csv) use manually supplied structures and equivalent
profiles only in `manual_*`. For 2-5D model aqueous nitric acid as acid
hydration. A and D had matching favored groups but extra alternatives.
B, E and 3-4E had exact sets. No matching profiles for BD₃ oxidation,
aqueous alkene oxymercuration followed by reduction, or D₂O quench of a
preformed Grignard. Substitution of ordinary hydrogen would lose isotope
identity. In 3-4D the key draws C–S directly. Preserve the literal sulfone
as a miss: mesylation retains the alcohol oxygen, forming C–O–S, which
also provides a leaving group for the following iodide displacement.

```sh
python benchmarks/v1110/f13_score.py
python benchmarks/v1110/f13_score.py --supplied --output new-scores.csv
```

The first command verifies the frozen run and scores it without importing
the toolkit. The second recomputes supplied results with the current solver.
Use `blind_f13.py` with a fresh JSON path for a development replay.

## Post-key development retest

The [widget replay](f13_workups.json) and [scored rows](f13_workups_scores.csv)
cover all 21 pages without manual crops, preview clicks or typed corrections.
The [original scan](f13_first.json) still scores zero automatic inclusions.
The following results are on examples used during development.

| Metric | Frozen first pass | Development retest |
|---|---:|---:|
| Independent blanks detected | 3 | 9 |
| Correct substrate including stereo | 2 | 9 |
| Incorrect automatic substrates | 0 | 0 |
| Correct profile, solvent and partner fields | 0 | 9 |
| Every keyed structure included | 0 | 8 |
| Exact full sets / exact displayed sets | 0 / 0 | 6 / 6 |
| Favored exact / ranked | 0 / 0 | 2 / 2 |
| Supplied inclusion / exact | 5 / 3 | 8 / 6 |

The fields encode chemistry profiles, not verbatim transcription: 1 M
nitric acid with water is modeled as aqueous acid hydration. Both
rankings (2-5A and D) match the key, but these questions request products
without specifying major only, so alternatives remain visible. 3-4D
remains a literal mismatch. All nine dashboard candidate sets agreed
with the supplied run. The dependent aldehyde box was also correct and
is excluded from the nine. No other detections.

Review row ordering before using `--retest`: 2-5A, B/C/D, E/F on
pages 4–6 respectively, then 3-4A on p3 and D/E/alcohol-to-aldehyde
on p4. This differs from the frozen mapping. The boxed reader needs a
full upright page with a usable PDF text layer. It checks arrow/box
alignment and supported labels; it is not a general scheme solver.

```sh
python benchmarks/v1110/blind_f13.py new-scan.json
python benchmarks/v1110/f13_score.py --retest new-scan.json --supplied --output new-workups.csv
```
