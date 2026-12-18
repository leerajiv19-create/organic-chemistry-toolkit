# McMurry 10e — first-pass assessment, 2026-12-17

**350 requests executed; 306 screened subparts from 102 numbered problems
retained, including 16 negative controls. Shortfall: 44 subparts.** This is a
selected sample from one external textbook. It does not establish 350 unseen
questions, independent exam performance, or a single accuracy figure.

## Reproduce from the repository root

Use an environment with the local toolkit dependencies and RDKit. The first
command needs only RDKit and the standard library. Choose unused filenames
for the other commands; the runner and CSV writer refuse to overwrite files.

```powershell
python -B benchmarks/v1120/blind350/score.py
python -B benchmarks/v1120/blind350/run.py --rerun "$env:TEMP/opencode/b350-after.json"
python -B benchmarks/v1120/blind350/score.py "$env:TEMP/opencode/b350-after.json" --save "$env:TEMP/opencode/b350-after.csv"
```

The comparison prints each changed check (`+` now true, `-` now false;
**positive negative_emission is undesirable**). Cohorts and template/profile
classification use the first run. Inspect `source` and `changed_during_run`
in each JSON. Local `src` takes precedence over an installed package.
I tested a second run: all 350 answer records were identical, even though
eight package file hashes had changed between runs. No source changes were
detected during either run. Noninteractive plot warnings are expected.

## Source, blinding and overlap

John McMurry, [Organic Chemistry: A Tenth Edition](https://openstax.org/details/books/organic-chemistry),
OpenStax, ISBN 978-1-951693-98-5, **Additional Problems**. Identifiers in
[requests350.py](requests350.py) are chapter-problem and subpart, including
substance index for 19-57. The `.a`/`.b` or trailing letters on unlettered
comparisons follow the order of appearance. For example, 9-30a/b are A/B.
Manual diagram and name conversion supplied structures; no page reading,
name parsing, drawing recognition, or independent molecule lookup is tested.

1. I inspected the problem pages of the [book PDF](https://assets.openstax.org/oscms-prodcms/media/documents/organic-chemistry_-_WEB.pdf)
   (SHA-256 `d57b7da43589eaf94de53a06bb17b20a856bbde57020e7a0ee4be312085001c4`).
   The book contains an appendix; I did not consult its answers. I downloaded
   the separate [student solutions archive](https://assets.openstax.org/oscms-prodcms/media/documents/Student_Solutions_Manual-OrganicChemistry10e.zip)
   (`7231c2d53c09d5bef41efe745f7279c466cb7716a9920396e72b39e5348e64e0`)
   before freezing but first opened it **after** the freeze. No source pages,
   extracted text, figures or manuals are included. The external source had
   one prior benchmark citation to §7.11, outside these exercises.
2. `run.py --freeze` first screened 345 existing benchmark text files
   (`.csv`, `.py`, `.json`, `.md`, `.tsv`, `.txt`), using canonical structure
   tokens and same-line operation/reagent cues, and compared exact request
   signatures within this set. [screen.json](screen.json) records prior file
   hashes and 17 possible overlaps, including four permutations of identical
   rank-surrogate molecules. These were run for audit only. The runner froze
   requests, outputs, failures and local Python source hashes in
   [first.json](first.json) with Python 3.14.7 and RDKit 2026.09.3.
   [lock.json](lock.json) uses SHA-256 with LF normalization; the first JSON
   digest is `d92aac0135f5845d2745e3724e981db8455c1228480bf1f32be92116a11096d7`.
   This provides integrity checks, not a trusted timestamp or a pristine
   pre-development version. The working tree was already under development.
3. I consulted selected chapter solution diagrams and explanations, encoded
   [reference checks](key.txt), and wrote the scoring rules **after** freezing.
   These are reviewer translations, not an author-supplied machine key.
   The same reviewer selected and encoded both sides. All 225 distinct keyed
   SMILES components parsed with RDKit and the skill's SMILES verifier.
   Heavy atom counts agreed except for the two deuterium examples (RDKit
   excludes hydrogen isotopes from heavy atom counts; scoring retains D).
4. [overlap.py](overlap.py) then screened same-line input and answer structures
   without stereochemistry, including possible precursors. It flagged
   [another 16](additional_flags.json). All 33 flags are withheld, even
   possible false positives such as a shared byproduct or reverse reaction.
   Both scans are heuristics: different encodings, line breaks, named inputs,
   long lines over 20,000 characters, images and source-only/test-only examples
   may evade them. Scalar inputs have no cross-file molecular screen. A novel
   source locator does not guarantee novel chemistry or absence from training.
   Do not rerun the one-time screen to change the cohort after development.

## Results

[Per-row evidence](first_scores.csv). `Direct` covers the specific calculation
or classification requested below. `Products` is all keyed connectivities
included / identical connectivity set / positive rows. `Reverse` counts
at least one keyed precursor set among forward-verified disconnections.
`Search` checks autonomous routes to given targets. `Neg` counts separate
no-reaction controls, **without granting credit for silence**.

| Area | Run | Retained | Direct | Products | Reverse | Search | Neg |
|---|---:|---:|---:|---:|---:|---:|---:|
| Acid/base | 20 | 19 | 8/19 | | | | |
| Substitution/elimination | 40 | 27 | | 14/11/26 | | | 1 |
| Alkene/alkyne | 35 | 31 | | 22/21/31 | | | |
| Stereo | 35 | 27 | 25/27 | | | | |
| Aromatic | 25 | 24 | 10/10 | 10/2/10 | | | 4 |
| Carbonyl | 40 | 37 | | 17/15/30 | | | 7 |
| Enolates | 25 | 21 | 4/6 | 9/7/13 | | | 2 |
| Organometallic | 25 | 23 | | 3/3/9 | 12/12 | | 2 |
| Synthesis conversions | 30 | 26 | | | | 18/26 | |
| Retrosynthesis | 25 | 21 | | | 7/21 | | |
| Spectra | 30 | 30 | 24/30 | | | | |
| Advanced | 20 | 20 | 8/8 | 8/7/12 | | | |
| **Total** | **350** | **306** | **79/100** | **83/66/131** | **19/33** | **18/26** | **16** |

- **Products:** 78 positive rows supplied a named reaction template
  (`reaction_outcomes`): 66 included, 55 equal sets. The other 53 supplied
  reagent strings to `predict_reaction`: 17 included, 11 equal sets, 14 no
  prediction and 20 unsupported strings. Unsupported strings count as misses;
  synonyms, missing solvents, omitted excess/workup information, wrong partner
  order or a single template for a sequence can cause interface misses. For
  example 9-31d supplies neutral alkyne to an acetylide operation, 21-53a
  stops at the ketone and 23-50/51 request a nonregistered intramolecular
  operation. These results measure the frozen interface choices.
- **Product subsets:** exact stereoisomer inclusion **8/15**, exact set
  **8/15** on explicitly stereocoded keys; exact favored connectivity set
  **1/5** on selected major-product prompts. Other drawings with stereo are
  connectivity-only. `|` separates alternatives; `.` requires co-products
  together. Inclusion permits additional fragments; equal sets do not.
  Keys generally omit small byproducts (e.g. methanol in 21-49b and 21-53e).
  Equality penalizes extra chemically plausible products. No mechanisms,
  yields, independent electron-flow predictions or guided synthesis replay
  scores are inferred. Of 31 total unsupported requests, 25 were retained
  including five negative controls. None of 16 negative rows emitted a product.
- **Reverse:** exact canonical precursors (including MgBr, multiplicity and
  specified stereo) with exact toolkit replay to target; only selected key
  alternatives, not a demand for all routes. Multi-operation answers such
  as 23-62b are hard limits of one-cut enumeration. **Search:** original start
  and target supplied, required start, stock-only, strict stereo, ≤4 steps,
  30 nodes and top two. The scorer checks ordered stock closure and planner
  `exact_match` flags. Of 18 hits, 11 first routes used multiple operations,
  seven used one. This measures exact target reachability, not agreement with
  a particular manual route, reagent availability, experimental selectivity
  or proof that no route exists. For example, 19-60a is vulnerable to competing
  reduction and 19-60b explicitly used protection and deprotection.
- **Direct:** weak-to-strong index orders from class midpoints, no credit
  for ties or missing estimates. Acids stand in for conjugate bases in
  20-37 and equilibrium questions; the conjugate structures were supplied.
  Overlapping ranges do not establish selectivity. Percentages use manual
  rounding (±0.5 percentage point); 22-37 uses zero-based sites below a
  midpoint of 25. Aromatic direction and activation only for 16-46/47.
  Stereo tests use count, self-mirror enumeration or CIP order by SMILES
  index, not drawings or optical rotation; I/Br/Cl/F encode abstract ranks.
  5-52c accepts two meso arrangements differing at the OH-bearing site.
  Spectra use supplied structures and signal counts (H then C), DEPT-135
  positive/negative counts, or integrated splitting patterns. No unknown
  spectrum identification is implied. Chapter 30 supplies family, electron
  count and mode, checking motion or all-suprafacial permission only.

## Exclusions and disagreements

- `?` withholds eleven additional rows: 5-32c (1,3 vs 1,4), 5-70b.a/b
  (center counts cannot assess a racemate), 8-41b/d (geminal placement and
  chain length), 11-27c (chair transcription), 11-58a (ring digit collision
  on the nested tosylate), 11-59 (answer already stated in question), 21-53d
  (cis encoded for trans), 22-38 (ether in question versus ketone in manual)
  and 23-58c (oxalate encoded for carbonate). No request was repaired in place.
- 5-47a/b fail against the printed assignments: the frozen wedge translations
  reversed the second center in each case. 11-25d similarly encoded the
  opposite starting hand. Its absolute product fails the drawing check even
  though the predicted substitution inverted the supplied geometry. These
  are retained end-to-end transcription misses, not evidence of a CIP bug.
  13-34d/e miss terminal vinyl nonequivalence; 13-46a, 47e and 48e overcount
  symmetric environments; 13-38c gives a multiplet instead of the keyed quartet.
- 19-57.1e retains a frozen transcription error: the manual (ch. 19,
  p. 33) shows **two** methoxy groups, not the keyed hemiacetal. See the
  separate phase 77 adjudication in `../validation.md`.
  22-42d keys the benzoate ion, not the neutral acid after workup. For
  23-48 the probed stage is aldol **addition** before dehydration; 9-52
  checks only the first step. Diels–Alder drawings in chapter 14 are checked
  for connectivity only. No screening result licenses reusing these items
  as blind evidence after inspecting the answers.
