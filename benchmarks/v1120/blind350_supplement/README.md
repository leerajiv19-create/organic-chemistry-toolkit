# Supplement to blind350

**44 additional screened subparts, 306 + 44 = 350**, counting new exercises
from previously unopened chapters of the original external textbook. **16**
are from another source (Calgary) and **28** from McMurry. If independence
requires a different publisher or institution from the first sample, only
322 total qualify on that basis; the remaining gap is 28. These are subparts,
not 350 distinct numbered questions or independent observations.

|Topic|Needed|Calgary|McMurry|
|---|---:|---:|---:|
|Acid/base|1|1|0|
|Substitution/elimination|13|6|7|
|Alkenes/alkynes|4|0|4|
|Stereo|8|0|8|
|Aromatic|1|1|0|
|Carbonyl|3|0|3|
|Enolates|4|4|0|
|Organometallic|2|0|2|
|Multistep|4|4|0|
|Retrosynthesis|4|0|4|

|Executable check|Supplement|Combined with original|
|---|---:|---:|
|Direct|10/12|89/112|
|Product connectivity inclusion|17/23|100/154|
|Connectivity set equality|10/23|76/154|
|Exact stereo inclusion|2/3|10/18|
|Exact stereo set equality|1/3|9/18|
|Unique favored connectivity|4/4|5/9|
|Exact precursor set among suggestions|0/5|19/38|
|Autonomous stock-to-target search|1/4|19/30|

No additional negative controls (16 original), mechanism grades or guided
replays. Checks overlap. See [first_scores.csv](first_scores.csv) for every
decision and the two prediction files for actual outputs.

## Sources and sequence

- M = McMurry 10e [problem book](https://assets.openstax.org/oscms-prodcms/media/documents/organic-chemistry_-_WEB.pdf),
  Additional Problems, chapter.problem plus letter. The [manual archive](https://assets.openstax.org/oscms-prodcms/media/documents/Student_Solutions_Manual-OrganicChemistry10e.zip)
  had been opened previously, **not** its chapter 7, 10, 18 or 26 solutions.
  Those chapter PDFs were first consulted after the 67-request lock. See
  [original provenance](../blind350/README.md) for source hashes.
- [University of Calgary finals](https://www.chem.ucalgary.ca/courses/350/exams/3513/):
  Fyy = `351fyy/351finyy`, Wyy = `353wyy/353finyy` relative to that index
  (replace yy with the two digits). Append `v1.pdf` for questions, `mc.html`
  for numbered choices, `me.html` for mechanisms and `syn.html` for synthesis.
  IDs follow the paper's question or section/option. Questions were read
  separately from answers. Only normalized inputs and checks are included.
- Five pre-freeze collisions removed from 72: F25.6.2A/B (8-41e),
  M10.22d (21-53f), M18.23b (16-46c), M10.22e (11-54a).
  `predict.py --freeze` exclusively created the first snapshot and lock.
  After key review and additional pair screening, two topics still lacked
  one row each. Four more requests from separate unopened exams were frozen
  in `extra.json` before consulting their keys. The initial extra run stopped
  on unsupported HI; the retry reused the identical saved screen, recording
  that exception. No keys were consulted between attempts.
- LF-normalized SHA-256 locks are local integrity records, not independent
  timestamps. The scoring rules and key transcriptions were not pre-locked.
  Both batches reproduced all responses on separate runs. `_exam_stereo.py`
  changed between batches. `v1120/validation.md` changed after initial
  screening; the repeated search found no new match there.

## Decisions

First eligible in frozen order per topic: 71 executed, 44 selected, 8 surplus,
5 overlap holds, 14 ungraded. `screen.py` checked canonicalized inputs without
stereo, operation cues, all 350 earlier requests including exclusions and 357
benchmark files. `score.py --audit` also checks keyed pairs in either direction,
whole-file co-occurrences across lines, JSON and prior keyed rows. Held M7.57c
and M18.24a (reverse pairs), W25.7.2A (paired drawing), M7.53a and M18.27a
(conservative structure/pair leads). Other whole-file hits for W24.1/W25.1
are separate uses of common carbonyls, not the same alpha-H comparisons;
F24.7B/F25.7B share a target with an incidental candidate in Chemistry Steps,
not the same stock-to-target question. W18.5 is unused. Structural screening
cannot rule out synonyms, drawings, unrecorded exposure or model training.

Ungraded: F24.6 (four unavailable solutions), M18.27b (key diagram conflicts
with mechanism), M7.57d (missing second equivalent), W24.7.2B (unverified
reserve), M26.40d (wrong acyl donor), M26.37b (side-chain stereo), W23.23
(multistep versus one cut), F24.7A (additional carbon source), M18.45d/e
(unverified route reserves), M18.40e (multistep/stereo mismatch).

Structures, geometry and some transformation names are supplied. E/Z assignment
is direct, not product stereo; 7.47 uses corrected labels. W24.33 requires
only ring N (index 6), not a tie. Alpha checks use all three counts; W19.5
uses strict alpha-acidity order, weak to strong. F22.7i uses the iodide
drawn in the paper and solution despite the prose saying bromide. F25.6.1
uses the official anti-Zaitsev and SN2 descriptions to infer structures
(no answer images). F23.7A requires spatial inversion. Epoxide inputs omit
stereo and are graded for connectivity only. Valine derivatives use neutral
forms; M26.37a tests the keto acid plus ammonia. M7.58c requires all three
keyed products. Favored checks use only explicit single-major questions.
Suzuki precursor credit requires either exact keyed iodide/boronic-acid pair;
analogous bromides may be chemically plausible. Autonomous search uses the
original four-step, 30-node, two-route bound and exact ordered stock closure.
F24.7B reaches target via primary bromination, unlike the key's tertiary
intermediate: graph success does not establish practical selectivity.

## Reproduce from repository root

Use Python with RDKit for scoring and the local toolkit dependencies for reruns.
Both locks are checked by the scorer. Choose a fresh output filename.

```powershell
$s = "benchmarks/v1120/blind350_supplement"
python -B "$s/score.py" --audit
python -B "$s/predict.py" --rerun "$env:TEMP/opencode/new-supplement.json"
python -B "$s/score.py" "$env:TEMP/opencode/new-supplement.json"
python -B "$s/extra.py" --compare
```

The comparison file replaces only the 67 primary answers; the four extra
answers are scored from their lock and compared separately by the last command.
