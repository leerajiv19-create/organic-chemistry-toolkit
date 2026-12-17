# 1.11 development checks

Use a repository checkout for the frozen JSON predictions. They are
excluded from source distributions. Real-paper replays also require the
original local PDFs and optional readers.

## What changed

- [Fall 2010 blind evaluation](f10_protocol.md): 57 pages, 8/19 independent
  forward blanks detected and 1/19 exact product sets before review. The
  post-review replay reached 14 detections, 11 exact substrates and 10/19
  exact sets after ozone and boxed mechanism-menu improvements.
- Run `python benchmarks/v1110/worked_paper.py` with the local development
  papers and optional readers installed. This scans all seven pages of
  Fall 2014 exam 2 and simulates confirming parseable drafts without edits.
  Six reaction rows matched the archived structures and conditions;
  6/6 included all keyed groups, 5/6 matched both the full and displayed
  sets exactly. [2-5E](alternative_review_polar.md) retains an unfavorable
  extra pathway. Three rows had complete mechanism replays (2-5B, 2-5C
  and 2-5E). The surface check for 2-5A is separate from arrow replay.
  Two named compounds were also calculated; six entries were left for
  review, including pages without detected parts. Counts are not exam grades.
- The same script checks the worked explanations and PDF output using
  supplied inputs for 48 practice reactions. All 48 displays matched;
  42 had complete mechanism replay (76 paths, 206 verified steps), up from
  39 (172 steps). The audit reparses each displayed state for atom, isotope,
  charge and electron inventories, continuity and final stereochemical identity.
  These checks do not prove an elementary mechanism or a product preference.
  The aryl Grignard quench adds one verified step (207 total); insertion
  remains a net edit. Four hydrogenations have five checked surface paths
  but no pair arrows. Cage elimination remains conditional, with modeled
  reactant dihedrals, not an anti-E2 replay. The combined proof produced
  347 figure panels. No original paper pages or exported answer PDFs are
  stored by the benchmark.

- [Geometry replay](geometry54.csv): 54/54 correct automatic substrate
  fills. With the saved F13 and F14 results, 78/78 known prompts detected
  and filled correctly, 73 inclusions, 51 exact sets, 63 exact displayed
  and 22/23 favored matches. The [cage](bridge_review.md) now matches
  the key; the [furan pair](paired_drawing.md) retains oxygen despite
  the disputed printed bridge. No other rows changed from the aqueous
  capture replay. These are development results, not blind scores.

- Run `python benchmarks/v1110/practice_check.py` to compare all 48
  **Reactions → Practice question** adaptations to the archived exam
  records and matched Clayden candidate probes. These are supplied-input
  exercises, not new textbook coverage or blind tests.
  `check_exam_practice.py` checks the 32 additions separately (44 displayed
  groups, 12 questions ranked). `check_concept_examples.py` checks 68
  calculations of 17 kinds against matched records from 49 numbered
  Clayden problems. Practice also offers the 36 existing Exams cards.
  The 152-question widget replay (`practice_dashboard.py`) submits the references to check grading
  and solution display; that replay measures UI behavior, not prediction accuracy.

- [Six literal misses](missed_products_review.md): two drawings need
  confirmation and five printed answers are disputed (one overlaps).
  [Updated alternative replay](alternative_replay.csv): 41/41 extra
  paths verified, with the original ledger retained for comparison.

- [Joined and chiral rows](f14_protocol.md#joined-and-chiral-rows-development-only):
  78/78 known prompts detected, 76 correct automatic substrates, zero wrong,
  72 inclusions, 50 exact full sets, 62 exact displayed sets, 22/23 exact
  favored sets. These are development results, not independent exam grades.
  [Rearrangement evidence](rearrangement_preferences.md) explains why the
  course route is distinguished from a measured major product.

- [Alternative-product audit](alternative_audit.md): 37 extra entries in
  22 inclusive but nonexact sets, including 21 outside the picker.
  [Product ledger](alternative_products.csv) and independent
  [polar](alternative_review_polar.md) and [other pathway](alternative_review_special.md) reviews.

- [Arrow and hydration development replay](f14_protocol.md#curved-arrows-and-numbered-questions-development-only):
  13/15 Fall 2014 inclusions, 10 exact sets, plus a separate aqueous
  acidity check. Across 78 development product prompts: 76 detected,
  74 correct automatic substrates, zero wrong, 70 inclusions, 48 exact
  full sets, 60 exact displayed sets and 22/23 exact favored sets.
  Run `python benchmarks/v1110/compare_workups.py` to aggregate the CSVs.

- [Fall 2014 blind evaluation](f14_protocol.md): all 21 pages, 4/15
  independent forward prompts found, 3 correct fills, 0 wrong, 0 automatic
  answers. Entering the inputs separately gave 10 inclusions and 9 exact
  sets. After key review the development replay reached 11 detections,
  10 correct fills, zero wrong and 8 exact automatic sets. Four Fall 2010
  papers remain reserved.

- [Fall 2013 development retest](f13_protocol.md#post-key-development-retest):
  9/9 structures and condition tuples, 8/9 automatic inclusions, 6/9
  exact sets. The dependent PCC box matched separately. All previous
  54 picker rows reproduced. Across the **63 known product prompts**:

  | Metric | Before workup changes | After |
  |---|---:|---:|
  | Detected | 57 | 63 |
  | Correct automatic substrate | 54 | 61 |
  | Wrong automatic substrate | 0 | 0 |
  | All keyed structures included | 49 | 57 |
  | Full candidate set exact | 32 | 38 |
  | Displayed set exact | 44 | 50 |
  | Favored exact / ranked | 17/18 | 19/20 |

  These are product subparts on development pages, not exam grades.
  The 54 major requests use the picker policy; the nine Fall 2013
  prompts show the full candidate set. Reproduce the comparison with
  `python benchmarks/v1110/compare_workups.py` using the recorded
  [fall](workups-fall.csv), [spring](workups-spring.csv) and
  [Fall 2013](f13_workups_scores.csv) widget results.

- [Fall 2013 independent panel](f13_protocol.md): 21 pages, nine independent
  product prompts, three detections, two correct fills, zero complete
  conditions and zero automatic answers. Supplied inputs gave five
  inclusions and three exact sets. Seven papers were reserved at that point.

- [Major-product picker](major_picker.md): 44/54 exact displayed sets,
  including 27 unranked sets. The toolkit ranked 18 prompts, matching
  17 literal keys. The full candidate lists still matched 32/54 exactly.

- [Post-key Fall 2015 retest](f15_protocol.md#automatic-development-retest):
  15/15 automatic inclusions, 9/15 exact sets. Across all **54 development
  prompts**, detection rose from 52 to 54, correct fills from 48 to 52
  (zero wrong), automatic inclusions from 38 to 49 and exact sets from
  25 to 32. The other 39 prompts had no changes. Reproduce with
  `python benchmarks/v1110/compare_pathways.py`.

- [Unseen Fall 2015 first pass](f15_protocol.md): 24 pages in three
  exams, 15 forward-product prompts. Automatic inclusion 4/15 and exact
  sets 2/15; supplied inclusion 8/15 and exact sets 4/15. Frozen before
  key review. Ten pairs were reserved at that point.

- [Real exam pilot](exam_pilot.md): 39 blank-product subparts on eight
  development pages. [Fall 2016](f16_stereo_scores.csv) separates automatic,
  reviewed and supplied-input scores. [3371](exam-stereo-transfer.csv) and
  [Spring 2018](exam-major-dashboard.csv) retain separate page-reader results.
  Together: 37 correct automatic fills, two review cases, zero incorrect
  fills, 34 automatic inclusions and 23 exact candidate sets.

- [Lecture handwriting](handwriting.md): separate tests for structures,
  handwritten labels and printed abbreviation controls from B41 and B42.

- [Drawing recognition](drawing_cases.md): optional local MolVec read all
  12 selected original crops exactly. Separate paired image simulations
  test when the dashboard should ask the user to choose a reading.
- [Lab PDF scans](photo_drawings.md): exact automatic fields 15 → 19 of 22
  in photo mode, with three disagreements. [Printed tick assistance](tick_assist.md)
  raised matches from 17 to 24 of 24 visual landmarks across
  [five proton NMR panels](photo_nmr.md), with one extra detection.
- [Stock challenges](challenges.md): 5/12 → 12/12 exact autonomous targets,
  0/4 false positives; all 17 displayed routes replayed. The supplied chains
  already worked in 1.10. Two searches hit the node limit. The two disfavored
  steps belong to alternative routes in B9.66c and B9.66d. Neither is needed
  for those hits.
- [Seven new transformations](families.md): one-step checks include partner
  identity, atom origins, incompatible sites and stereochemistry.
- [Split IR](split.md): all 11 labelled ANB anchors recognized. The dashboard
  read pixels 39–813 and produced 14 detections at the documented settings.
  CO₂ still requires manual calibration. [Apparent couplings](couplings.md)
  are separate from assignments; an unknown field gives no J estimate.
- [Local shift extension](shifts.md): on 8,279 held-out connectivities, MAE
  on shared assignments decreased from 0.2945 to 0.2678 ppm (¹H) and from
  3.3370 to 3.0446 ppm (¹³C). CH₂ separation did not improve. The optional
  fitted file and original records are not distributed.

## Retained panels

The 300-row, 13-page Chemistry Steps run used RDKit 2026.09.2 and the same
inputs as the final 1.10 preview. Run `benchmarks/chemistry_steps/run.py`
in a scratch directory with copies of `cases.txt` and `extensions.txt`.
Compare the resulting case, replay and extension CSVs separately.

| Check | 1.11 |
| --- | ---: |
| Reagent profile candidate | 65/65 |
| Named template candidate | 100/103 |
| Supplied sequence | 53/55 |
| Explicit stereo candidate | 19/19 |
| Expected pathway included | 36/36 |
| Strict reverse target | 37/41 |
| Forward target | 13/13 |
| Negative withheld | 3/3 |
| Exact stock replay | 138/138 plans, 573 steps |
| Supplemental probes | 21/21 |

The 20 manual coverage rows are not scored. The trace recorded no explicit
valence warnings. Results differed only in the expansion count for `3-endpoint`
(307 → 310) and two more compatible cuts apiece for `0:benzene-h`,
`2:worked-automatic`, `2:practice-b` and `10:6-e`. All replay and supplemental
rows were identical. Eight reverse searches and one forward search were limited.

Strict endpoints 1, 5 and 6 still differ in [stereo detail](../v1100/stereo.md);
[3](../v1100/third.md) remains unresolved. The supplied operations in `2-J`,
`derivatives-k`, `acyl-f` and `sequence-c` still need different reagents or
templates. `1-5` uses a secondary halide outside the acetylide rule. See the
[original panel](../chemistry_steps/README.md) for assumptions.

`benchmarks/phase5/run.py --challenge --verify` retained 15/15 targets and
39 replays without limits. All 36 [coupling panel](../v1100/stock.md) rows
were unchanged, including 14/14 positive and 0/4 negative hits in each mode.
That panel still emits RDKit stereo-mapping warnings.
