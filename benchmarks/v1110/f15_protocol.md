# First unseen panel: CU archive Fall 2015

Preselected the first unused complete three-exam term in archive-inventory.csv
before seeing content. Scan every page in order with the current package.
Freeze `blind_f15.py` output and SHA-256 before consulting the keys.
No manual crops, preview clicks, corrected inputs or tuning. Never replace
the first pass. The ten other unused pairs stay reserved.

Count each independent blank forward-product prompt given reactants and
conditions, including unsupported transformations, no-reaction answers and
missed rows. Inventory other tasks separately; do not infer a whole-exam
grade. Count spurious rows and wrong fills. Compare automatic substrate,
full conditions, connectivity, all keyed stereoisomers included, exact
group sets and explicitly favored sets separately. Canonicalize with
RDKit; preserve disconnected coproduct multiplicity. Expand explicit
racemates, keep unspecified stereo as printed. Retain disputed answers.
Report any supplied-input predictions separately from the frozen results.

Paper-only inventory before key review: 24 pages, 15 numbered questions
worth 20 points each. There are 15 blank forward-product subparts:

| Exam | Page and question | Count |
|---|---|---:|
| 1 | p7 Q5a | 1 |
| 2 | p3 Q2a–e, p6 Q4b (the product part), p7 Q5a | 7 |
| 3 | p3 Q2a–e, p7 Q5a (boxed intermediate), p8 Q5c | 7 |

Only two of 15 numbered questions consist entirely of these prompts.
Four other numbered questions mix them with mechanisms, transition states,
explanations or energy diagrams. Nine numbered questions concern other
skills: conformation, structure drawing, acid/base comparisons, charge,
stereochemical assignment, nucleophilicity and reagent selection. Already
drawn products in mechanism prompts do not constitute blank product tasks.
The cover sheets use CHEM 3351 despite the CU3451 archive directory.

Freeze SHA-256: `4da2dca0cb17149c7ee01fc63886eb6c67bca21ec6bbafefbbe8088c2340c941`
([first pass](f15_first.json)). Source digest and paper checksums are inside.
Fifteen [manual inputs](f15_inputs.csv) support a separate chemistry check.
The 13 detected rows align in page order; neither boxed 3-5a nor 3-5c
was found. A valence diagnostic appeared while scanning exam 2; it did
not stop the scan. Do not attribute a particular miss to it without a trace.

Exam 1 p7 Q5a: visually verified the key places Br on the methyl-bearing
ring carbon. Protonation at the opposite end leads to tertiary capture.
Independent bundled SMILES verifier: C6H11Br, seven heavy atoms, neutral.
The reaction is ranked correctly but the extra regioisomer prevents
an exact full-set match.

## First-pass results

| Metric across all 15 prompts | Automatic | With manual inputs |
|---|---:|---:|
| Detected | 13 | — |
| Exact substrate filled | 11 | — |
| Complete conditions mapped | 5 | — |
| Returned candidates | 4 | 11 |
| Keyed connectivity included | 4 | 10 |
| All keyed stereoisomers included | 4 | 8 |
| Complete product set matched | 2 | 4 |
| Ranked | 1 | 5 |
| Favored set matched | 1 | 4 |

[Scores](f15_scores.csv) · [Supplied run](f15_supplied.json) · [Exam 2](f15_exam2.md) · [Exam 3](f15_exam3.md)

There were no unrelated row detections, wrong automatic fills or wrong
condition assignments. All 13 detected rows offered a correct preview.
2-4b and 3-2b had conflicting structure readings. Only 3-2b among the five
correct condition assignments lacked an automatic fill. Four automatic
answers included the key; only 2-2b and 2-2d had no extras. In 2-2c
the rearranged bromide was present alongside two other connectivities.
All four hits were independently checked by bidirectional RDKit substructure
matching with chirality enabled. There were **no automatic predictions
on exam 3**. These results cover product subparts, not points or booklets.

### Failure analysis

- Eight detected rows had no usable condition profile. A diagnostic OCR
  replay read `Br2,CH3OH` (2-2a), separate HCl and CH2Cl2 lines (2-5a),
  and a `CH2I2,Zn-Cu` reading with ether (3-2a). These spellings or
  layouts were not routed. The drawn peroxide (2-2e and 2-4b), methoxide
  (3-2c), potassium tert-butoxide (3-2d) and Mg/water stages (3-2e)
  need reliable diagram or workup interpretation. Never reduce peroxide
  conditions to plain HBr.
- Even when supplied correctly, 2-2e lacks the four keyed stereoisomers,
  2-5a misses a ring-adjacent hydride shift, and 3-5c gives connectivity
  without required E geometry. The latter counts as a failed preference.
- No supported pathway was returned for selective displacement on the
  dibromide (3-2b) or elimination at a fused junction (3-2c). Neither
  the Mg/water sequence (3-2e) nor the dimethylamine substitution through
  the ammonium stage (3-5a) had a matching profile. Do not substitute
  Grignard formation alone or carbonyl condensation.

## Reproduction

Reviewers transcribed exams 2 and 3 separately from the prediction files.
The scorer checks the independently supplied substrates against the key
transcriptions. Opposite depths on the two methyl bonds in 2-2d and 2-4b
were checked by RDKit 3D assignment. Explicit hydrogens resolve the ring
junction in 3-2c and the two stereocenters in 3-5c. `ICH2ZnI/ether`
represents the carbenoid generated from CH₂I₂ and Zn–Cu; `HBr/ROOR`
represents HBr with a peroxide initiator. The supplied lane uses no
product hints. The first command scores saved files without inference.
The latter two are development retests; always use fresh output paths.

```sh
python benchmarks/v1110/f15_score.py --output new_scores.csv
python benchmarks/v1110/blind_f15.py new_scan.json
python benchmarks/v1110/f15_score.py --predict-supplied --output new_supplied.json
python benchmarks/v1110/f15_score.py --retest new_scan.json new_supplied.json --output retest_scores.csv
```

## Post-key development: reaction pathways

[Supplied-input predictions](f15_pathways_supplied.json) include all required
stereoisomers on 15/15, with 9 exact sets. Nine prompts have an explicit
preference matching the key. The two nines measure different things:
1-5a, 2-2a, 2-4b, 2-5a and 3-2c include extra candidates but rank the
keyed set first. 2-2c includes alternatives without a preference.
No reference SMILES or formula was passed as a product hint.
Bidirectional RDKit graph matching with chirality checked all 21 required
structures across the 15 prompts and found no extra favored structures.
This cross-check uses the same reference diagrams as the set comparison.

- [Radical faces and anti elimination](f15_stereo.md): verified two
  propagation steps per stereoisomer, and the E product and Z epimer by
  replay. No relative rate for trapping the radical is inferred.
- 2-5a: protonation next to the ring permits migration of the ring H
  from the saturated cyclohexyl carbon to the secondary cation. The
  resulting tertiary site captures chloride. Restrict the preference to
  simple vinylcyclohexane, HCl/HBr in CH₂Cl₂ or CHCl₃, no temperature
  specified. Keep direct products and withhold ranking without the medium.
- 3-2b: cyanide displaces the remote primary bromide. The other primary
  carbon is attached to a quaternary center. Restrict to one event, two
  alkyl bromides in an acyclic saturated hydrocarbon framework, DMF/DMSO.
- 3-2c: for the trans-fused 6/6 chair pair, compare the junction halide
  with each beta H by ring-relative parity. An independent RDKit check
  (10 embedded conformers, seed 42, MMFF) gave Br–C–C–H torsions near
  −177° at the junction, 171° and 54° at the methylene, and −18° at the
  methyl-bearing site in the lowest-energy conformer. The first two sites
  permit anti elimination. Methoxide favors the more substituted junction
  alkene in this model. The other accessible product remains a candidate.
  These are substrate geometries, not transition-state energies.
- 3-2e: only after aryl Mg insertion does the water workup replace the
  organomagnesium group with H. The two transformations are recorded as
  ordered steps; no elementary Mg insertion arrows are claimed.
- 3-5a: the nucleophile is neutral. The first substitution leaves a
  positively charged N, before base treatment. The halide ion is present
  in the arrow ledger but omitted from the requested intermediate.

## Automatic development retest

The [final scan](f15_phenyl_scan.json) and [scores](f15_pathways_scores.csv)
show 15/15 detections, correct fills, condition tuples and automatic
inclusions. No extra rows, incorrect fills or incorrect conditions.
Nine complete candidate sets matched; nine sets were explicitly favored
and all nine matched. The candidate groups, preferences and statuses
reproduced the supplied run for every prompt. Only exam 3 p8 changed
from the [pre-Ph run](f15_pathways_scan.json). RDKit emitted an oxygen
valence diagnostic during recognition; no row recorded an exception.
The original blind measurement remains **4/15 included and 2/15 exact**.
This second measurement uses the same questions after development.

### Rechecking the PDF workflow

[Row recognition](f15_conditions.md) covers the 24-page scan, drawing
disagreements and controls. Run `python benchmarks/v1110/f15_dashboard.py
--output new_dashboard.csv` with the local optional readers to exercise
the Problems → Reactions widget callbacks on the seven known pages.
The [dashboard replay](f15_pathways_dashboard.csv) agreed with the final
scan on all nine comparable metrics for each of the 15 prompts.
That replay selects a page and row, accepts the automatic fields and
predicts without choosing a preview. The scanner separately checks for
misses and extra detections across the full papers. Neither evaluation
awards credit for explanations, transition states or other exam tasks.
