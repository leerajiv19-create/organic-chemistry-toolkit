# Phase 53 — MIT 5.12 Spring 2005, exam 3 (2026-12-18)

**Eight screened, externally keyed checks from three questions.** Three
exact product candidates out of three, two as sole favored product; three
correct binary aromaticity decisions out of five, two unresolved. Four
additional frozen items excluded. No reviewer-only keys or post-key tuning.
These are item checks, not eight independent exam questions or full exam grades.

## Provenance and blind boundary

Kimberly Berkowski and Sarah O'Connor, [MIT OpenCourseWare 5.12](https://ocw.mit.edu/courses/5-12-organic-chemistry-i-spring-2005/pages/exams/),
[CC BY-NC-SA](https://creativecommons.org/licenses/by-nc-sa/4.0/).
Manually encoded selected diagrams; no source pages included.

- [Exam PDF](https://ocw.mit.edu/courses/5-12-organic-chemistry-i-spring-2005/d0fa51f43436d97b957516518d042683_exam3cc.pdf)
  SHA-256 `22c833d3285d2a5c6ce422eb1019e251e3c276c4feaca2cdba33ab645aab0802`.
  Read prompts and course index, no solutions. Selected 2b–e, 7a–b and
  10 positions 1–6 left to right. Omitted 2a before execution because of
  bridged stereochemistry. No earlier MIT source citation found in benchmarks.
- `freeze.py freeze` exclusively created [screen](screen.json),
  [first](first.json) and [lock](lock.json). Recorded lock SHA-256
  `45a88e52539a1408ef9282b9e36fa319fa9426e94433a5ced5ba14d0a4e94d0c`
  and reproduced predictions before requesting the solution. LF-normalized
  file hashes include 162 top-level toolkit Python modules. Local integrity
  record, not an external timestamp or claim about training exposure.
- Screened 528 benchmark/test files for literal SMILES by RDKit graph
  identity ignoring stereo. Held every hit, even different tasks: 2c, 2d,
  2e, 10.1. No credit for the three `no prediction` responses, including
  2d where the key indicates no reaction. The screen can miss other names,
  drawings, nonliteral encodings or previous undocumented inspection.
- [MIT solution PDF](https://ocw.mit.edu/courses/5-12-organic-chemistry-i-spring-2005/cc4f02a745983085deec4b59d7683d4b_exam3key.pdf)
  SHA-256 `470ee1dc944d33bb9117de81429b993d83eedb4def43f5bc29894caf3b7f225f`.
  **Variant numbering:** matched by visual comparison, not page number.
  Exam PDF p3 Q2b → solution PDF p3 Q2b; p6 Q7a/b → p7 Q9a/b
  (key explicitly asks for elimination; exam asks major product); p9 Q10
  → p10 Q12 first six only. Seventh solution diagram absent on exam.

## Scoring and reviewer observations

| Item | Key comparison | Frozen result |
|---|---|---|
| 2b | cis azide; invert iodide-bearing center, retain methyl-bearing geometry | sole exact favorite |
| 7a | trans-diaxial loss, methyl-bearing center retained | sole exact favorite |
| 7b | Z alkene, ethyl and isopropyl on same side | exact candidate among three, unranked |
| 10.2 | interrupted conjugation, not circled | correct |
| 10.3 | boron ring circled; empty p orbital, six π electrons in teaching model | unresolved |
| 10.4 | seven-membered sulfur ring not circled | unresolved |
| 10.5–6 | both five-membered rings circled | both correct |

Products compared by canonical isomeric SMILES including stereo. Supplied
substrates 2b/7a have RDKit R,R centers in SMILES order, 7b S,R. Sodium
counterions assumed for azide and ethoxide profiles. Skill SMILES verifier
and RDKit agreed on heavy atom counts for inputs and retained product keys.
Reviewer observations are same-agent sanity checks, not independent review.
No mechanism credit for 7a/b; no preferred-product credit for inclusion alone.
Binary negative requires an explicit negative classification. No grading of
image recognition, reaction mechanisms, percentages or route searches.

```powershell
$py = "$HOME/.venv-synthesis/Scripts/python.exe"
& $py -B benchmarks/v1120/phase53/score.py  # frozen answers only
& $py -B benchmarks/v1120/phase53/freeze.py # compare current checkout
& $py -B benchmarks/v1120/phase53/development.py # separate post-key grades
```

The post-key review in [validation](../validation.md) checked the diagrams
again and resolved 10.3 and 10.4 in development only. The 3/5 first result
remains frozen. Source hashes describe the snapshot at prediction time.
