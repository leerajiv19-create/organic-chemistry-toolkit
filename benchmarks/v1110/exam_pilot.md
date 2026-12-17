# Real exam pilot: CU Boulder CHEM 3451

The [local inventory](exam-inventory.csv) contains 15 pairs: MIT 5.12
Spring 2005 (1–4 and 2a), Boulder 3331 Fall 2024 (5–8), 3371 Spring 2017
(9–11), 3371 Spring 2013 (12) and 3451 Spring 2018 (13–14). All 111 exam
and 111 key pages rendered; 92 exam pages and 36 key pages had extractable
text. Match questions by number, not page offset: papers 3 and 4 differ
in length from their keys. The original `5answer.pdf` was incomplete.
The inventory uses the [archived key](https://orgchemboulder.com/Examarchives/31JRF24/31JRF24ex1k.pdf)
saved separately as `31JRF24ex1k.pdf`. Source PDFs remain local.

The [3451 archive](https://orgchemboulder.com/Examarchives/3451.shtml)
listed 28 matching exam/key link pairs, including the two used here.
Of the other 26 pairs, 16 downloaded successfully. The Spring 2017,
Fall 2012 and Fall 2011 links returned HTTP 404 (ten pairs). The
[inventory](archive-inventory.csv) records the 32 unique files, URLs,
SHA-256 digests and page counts. All 143 question and 138 key pages
rendered. Local folders: `test problems + data/Exams/CU3451/Papers` and
`Keys`. The PDFs are excluded from Git.

### Fall 2016 first pass

```sh
python benchmarks/v1110/archive_check.py --output new-inventory.csv
python benchmarks/v1110/archive_check.py --term 51DWF16 --output new-scan.csv
```

The [frozen scan](archive-f16.csv) used only question PDFs, all 20 pages
of three previously unused papers, before visual comparison to the keys.
Row zero marks a page with no detections. A nonzero row is a detection
index, not necessarily the printed subpart number. Review covered the
three blank-product blocks: exam 1 Q3 p4, exam 2 Q2 p3 and exam 3 Q2 p4.
These papers share an instructor with the Spring 2018 development set.

| Block | Rows detected | Conditions mapped | Predictions without edits |
| --- | ---: | ---: | ---: |
| Exam 1 | 4/4 | 3/4 | 3/4 |
| Exam 2 | 5/5 | 4/5 | 3/5 |
| Exam 3 | 4/5 | 0/5 | 0/5 |

Visual key review: all six predictions included the keyed connectivity.
Exam 1 a/b included alternatives; c matched alone. Exam 2 a/b matched the
meso and racemic sets (RDKit R,S and R,R/S,S). In e the cyclic bromoether
center was unspecified and dibromides were also offered. This is not an
automated key score or a major-product accuracy estimate. Other gaps:
aqueous acid, Pt/C, competing readings of a wedge substituent, drawn salts
and bases. The other 13 new pairs remain reserved for later evaluations.

### Fall 2016 development retest

The [first scan](archive-f16.csv) predates the changes below. The
[retest](archive-f16-retest.csv) covers the same 20 pages. No key was
supplied to either scan. The [scorer](f16_score.py) uses the [visually
verified key](f16_key.md) after prediction. Its automatic columns require
both the correct input and complete conditions; review permits selecting
an exact preview. Supplied-input checks bypass recognition. No partial
credit for finding just one member of a keyed pair.

```sh
python benchmarks/v1110/archive_check.py --term 51DWF16 --output retest.csv
python benchmarks/v1110/f16_score.py retest.csv --output scores.csv
python benchmarks/v1110/f16_score.py benchmarks/v1110/archive-f16.csv --missing 3b --output original.csv
```

Use only `auto_*` for historical product comparisons: the review and
supplied columns rerun today's chemistry. The original alignment skips
the visually confirmed missing 3b. Check layout manually if row counts change.

| Metric out of 14 | First scan | [Retest](f16-scores.csv) |
| --- | ---: | ---: |
| Located | 13 | 14 |
| Correct conditions | 7 | 14 |
| Agreed exact substrate | 6 | 10 |
| Incorrect agreed substrate | 0 | 0 |
| Exact preview available among routed rows | 7 | 13 |
| Automatic: keyed connectivity included | 6 | 10 |
| Automatic: all keyed structures included | 5 | 10 |
| Automatic: complete set matched | 3 | 5 |

Selecting a correct preview where available brings inclusion to 12/14,
with 7/14 exact sets. Supplied inputs also gave 12/14 inclusion, 7/14
exact sets and 3/14 exact favored sets. These are separate metrics.
1d is connectivity only. 3a's literal key adds a carbon without a donor;
3e lacks an exact preview and the bridged elimination is outside scope.
1b remains unranked without a specified medium. Both approaches to 3c
remain candidates. The [bromoether pair](bromoether.md) in 2e now
replays exactly, but the raw prediction retains external bromide capture
because the formula clue is not a prediction input. See [textbook
controls](f16_selectivity.md) for alkene stereochemistry and migrations.

### Formula and cage development retest

The [paper scan](f16_formula_scan.csv) reads `C5H9OBr` for 2e and `C8H14S`
for 3b. In the [scores](f16_formula_scores.csv), the automatic lane still
has ten correct fills, no incorrect fills, and ten inclusions. Exact sets
rise from five to six out of 14: the 2e formula removes two dibromides,
leaving both cyclic ethers unranked. Selecting exact previews gives 12/14
inclusions and 8/14 exact sets. There is no formula-based selection of
substrate previews.

The supplied-structure lane deliberately uses the same conditions **without**
formula hints as before. It now has 13/14 inclusions, 8/14 exact sets and
three favored matches. The gain is [3e elimination](bridged_elimination.md).
The [bridge preview](bridge_review.md) has connectivity only and earns
no exact preview credit. The literal 3a key discrepancy remains.

On the [3371 retest](exam-kinetic.csv), only 9c changed: the explicit
irreversible conditions now favor the keyed pair while preserving all
candidates. The [Spring 2018 dashboard](exam-formula-dashboard.csv)
retains six exact sets. Across these 39 development rows, 34 structures
filled correctly, five stayed blank and none filled incorrectly. Automatic
predictions included all keyed structures on 32 rows and matched the
complete set on 21 (previously 20). No reserved papers were used.

### Fine bromides and perspective review

The next [paper scan](f16_stereo_scan.csv) uses two enlargements before
recognition when an isolated Br glyph and at least four fine, transverse
hashes are present. A trial using hashes alone lost the 3371 11b diacid
reading. Requiring the Br label prevents that change. Agreement remains
mandatory. The [Fall 2016 scores](f16_stereo_scores.csv) show 13 correct
fills, zero incorrect fills, 12/14 automatic inclusions and 8/14 exact sets.
The new fills are 3a, 3b and 3d. The toolkit still rejects the extra carbon
in the 3a key. Choosing the [perspective preview](bridge_review.md) in 3e
gives 13/14 inclusions and 9/14 exact sets after review. The supplied-input
lane without formula clues has 13/14 inclusions, 8/14 exact sets and four
favored sets including the [3c steric estimate](f16_selectivity.md).

The **Major product requested** picker limits the displayed choices to
favored groups only when there is a preference. The candidate-set metric
continues to include alternatives. The [two-reactant preview](paired_drawing.md)
is a review action. The furan oxygen stays in the predicted bridge, so
neither the preview nor the balanced interpretation earns an automatic
match to the [literal 9e key](exam_extended_notes.md).

The [3371 transfer](exam-stereo-transfer.csv) and [Spring 2018 dashboard](exam-major-dashboard.csv)
reproduced the prior CSVs without changes. Combined automatic development
results rose from 34 to 37 correct fills, 32 to 34 inclusions and 21 to 23
exact sets out of 39, with no incorrect fills. A separate dashboard run
using `exam_rows.run(..., review=True)` on Fall 2016 ex3 p4 and 3371
paper 9 p3 confirmed both manual preview transfers, the exact 3e product,
four oxygen-bridged candidates for 9e and favored selections in 3c, 3d
and 9c. The two review clicks do not count as automatic recognition.

## Original manually cropped baseline

Importing each of the 15 exam PDFs through Problems opened Spectra for
manual selection and left Problem text empty. There is no automatic exam
segmentation or whole-paper score. The pilot covers **only** Q2(a–e) on
each of Walba's second and third Spring 2018 hour exams (13 p4, 14 p3).

Using the drawings extra with MolVec installed, run from the checkout:

```sh
python benchmarks/v1110/exam_inventory.py
python benchmarks/v1110/exam_pilot.py --output new-exam-results.csv
```

The runner reads ten manually boxed substrates at 144 dpi from the question
PDFs, then passes agreeing readings directly to the toolkit. Conditions were
supplied manually. `BH3` represents hydroboration with oxidative workup.
14b/c use guided `coupling` templates with methylamine and dimethylamine;
14e has no mapped profile and counts as an abstention. The runner loads the
[transcribed reference](exam_key.csv) only after predictions are complete.
Inputs and outputs were visually checked; RDKit and the skill's independent
SMILES verifier agreed on molecular formulas. Racemates count as both
enantiomers, with no inference of amounts. Geometry follows the drawings,
including the imine in 14b; this strict comparison is not an instructor grade.

| [Observed metric](exam-results.csv) | Parts |
| --- | ---: |
| Exact substrate after cropping | 10/10 |
| All keyed connectivities present, ignoring stereo and extras | 7/10 |
| All keyed stereoisomers present, allowing extras | 4/10 |
| Candidate set exactly equals key | 2/10 |
| Explicitly favored set equals key | 1/10 |

13a correctly favored the keyed product but also offered an alternative.
13d included the rearranged bromide without ranking it. 13e and 14d
returned the exact sets without ranking them. 13c missed the new center;
14b/c omitted double-bond geometry. 14a needs cyclic ketal formation on
a ketone; 14e needs intramolecular hemiacetal formation with both anomers.

**Disputed reference, 13b:** the paper and key print HCl in excess water
but the key draws a racemic trans chlorohydrin. Those conditions lack an
electrophilic chlorine source for the usual halonium pathway. The toolkit
returned chlorocyclohexane without ranking it. The comparison retains the
literal mismatch; neither that prediction nor a silently changed reagent
is treated as a verified answer.

## Follow-up: select a PDF page, then review each row

With both local drawing engines set up, run:

```sh
python benchmarks/v1110/exam_rows.py --output new-rows.csv
python benchmarks/v1110/exam_transfer.py --output new-transfer.csv
```

`exam_rows.py` drives the actual dashboard. It selects the two pages,
finds the rows and clicks through the proposed inputs without editing.
It supplies no question boxes, structures, reagents, partners or solvents.
Only after prediction does it load the same keys. This is a **development
retest** on known pages, not a measure of arbitrary exam accuracy. The
normal interface requires review before transfer.

| Metric (ten Q2 parts) | Original | [Page reader](exam-rows.csv) |
| --- | ---: | ---: |
| Exact starting structure | 10 | 10 |
| All keyed connectivities among candidates | 7 | 9 |
| All keyed stereoisomers among candidates | 4 | 9 |
| Entire candidate set exactly matches | 2 | 6 |
| Explicitly favored set exactly matches | 1 | 2 |

The two favored matches (13a/d) had extra alternatives. Six other parts
had exact but unranked candidate sets. 14b includes the keyed imine plus
the other geometry; the drawing alone does not establish exclusivity.
13b remains disputed. No inferred yield, preference between enantiomers
or mechanism credit is included. See [stereo controls](exam_stereo_notes.md)
and [cyclic carbonyl controls](carbonyl_checks.md) for textbook references.

## Additional page checks

On [three more supplied 3371 pages](exam-transfer.csv), the reader located
14 of 15 rows (9 p3, 10 p4 and 11 p4). 10b had conditions extending past
the arrow. Initially none mapped to a profile. After adding more condition
formats, five mapped. Only 10e had an agreed substrate among those five;
the other four required choosing the correct preview. With that assistance,
four of five included the keyed product group; one favored it (10a).
That earlier reader did not handle complete diester saponification (11a).
The ten remaining parts had no product score.

### Extended 3371 development retest

`exam_transfer.py` now checks for five rows per page, predicts from every
distinct preview, then loads the [reference](exam_extended_key.csv).
The [results](exam-extended.csv) record all 15 questions in page order.
The script uses the reader and predictor directly. The assisted score
selects a preview matching the visually verified substrate; it does not
measure how reliably a student will choose it.

| Check | Result |
| --- | ---: |
| Located rows | 15/15 |
| Recognized condition profiles | 14/15 |
| Correct agreed substrate among routed rows | 5/14 |
| Incorrect agreed substrate among routed rows | 0/14 |
| Key included without a preview choice | 4/15 |
| Entire set matched without a preview choice | 3/15 |
| Key included after nine preview choices | 13/15 |
| Entire set matched after review | 9/15 |
| Favored set matched after review | 1/15 |

Sets use the precision of the key: 11e checks connectivity only. For 11a
the [stoichiometric reference](ester_hydrolysis.md) counts both salt
equivalents. 9c/d include both capture pathways unranked. 9e has no
recognized profile and a disputed bridge. [10d](exam_sequences.md)
retains all 11 carbons; the literal key contains ten and scores as a miss.
See [reference notes](exam_extended_notes.md) for details. All five pages
were used for development. Additional archive papers remain reserved.

**Printed-row update:** the [grayscale retest](exam-printed.csv) on the
same three pages gave 14 correct fills among 14 routed rows, zero wrong
fills, 13/15 inclusions and 9/15 complete sets without preview selection.
The original ten 3451 dashboard rows were identical to `exam-rows.csv`.
