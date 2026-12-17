# What appears in the product picker?

Replayed 54 known product subparts on 15 pages through Problems → Reactions.
All 54 requested major products. The runner selected the inventoried page
and row, made no manual corrections or preview selections, and collected
the widget options before loading references. This measures known prompts,
not independent exam accuracy or a grade. Ten other papers remain reserved.

| Panel | Prompts | Key included | Full set exact | Explicit ranking | Favored exact | Picker exact |
|---|---:|---:|---:|---:|---:|---:|
| [Fall 2015](major-f15.csv) | 15 | 15 | 9 | 9 | 9 | 14 |
| [Fall 2016](major-f16.csv) | 14 | 12 | 8 | 5 | 4 | 11 |
| [3371](major-spring.csv) | 15 | 13 | 9 | 2 | 2 | 11 |
| [Spring 2018](major-spring.csv) | 10 | 9 | 6 | 2 | 2 | 8 |
| Total | 54 | 49 | 32 | 18 | 17 | 44 |

The picker shows favored groups when ranked and otherwise all candidates.
An exact display need not imply a preference: **27 of 44 exact displays
were unranked**. A single group can contain repeated coproducts; retain
their multiplicity. Count duplicate routes to the same group only once.
Compare stereochemistry as printed. All 32 exact full lists remained
exact when displayed. Twelve additional displays matched after filtering.
This is a comparison of two views of the same run, not a 12-question
improvement to the chemistry engine. Per-row structure, inclusion and
full-set metrics reproduced the [previous retest](README.md).

## Ten mismatches

- Five include the key among alternatives: Fall 2015 2-2c and Fall 2016
  1b lack solvent information for ranking migration against direct capture;
  3371 9d lacks explicit equilibrium control, 10e has substitution versus
  elimination, and Spring 2018 14b has [two imine geometries](aldimine_evidence.md).
- Fall 2016 3e and 3371 9e need manual review. The latter also has a
  disputed bridge atom in the [printed answer](exam_extended_notes.md).
- The Fall 2016 3a azide and 3371 10d alcohol differ in carbon count
  from the literal keys. The azide is the only ranked mismatch. Spring
  2018 13b uses aqueous HCl but the key shows a chlorohydrin. No credit
  was awarded for these differences.

## Replay

Use fresh output names with the local optional drawing and OCR tools:

```sh
python benchmarks/v1110/major_picker.py f15 f16 3371 s18 --output picker-retest.csv
```

The kinetic diene example has eight paths to six distinct stereostructures.
For each of the kinetic, cold and iron-catalyst profiles, tests check both
transfers per path, continuity, charge and atom balance, attack sites and
the exact product. The iron profile shows net addition, not a catalytic cycle.
The methyl-migration heuristic requires equivalent arms, a simple isolated
terminal alkene, HCl or HBr in CHCl₃ or CH₂Cl₂ and no explicit temperature.
It does not assume those conditions on the papers.
