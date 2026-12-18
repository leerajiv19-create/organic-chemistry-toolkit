# Phase 53b — MIT 5.12 Spring 2005, exam 2 (2026-12-18)

**Five eligible product subparts from three questions.** All required groups
appeared in 5/5 candidate lists. Complete sets matched 3/3 where requested;
the two major-product tasks were both unranked (0/2 sole correct favorites).
These are overlapping metrics on five subparts, not exam grades. No exam 3
results included.

## Blind boundary

Kimberly Berkowski and Sarah O'Connor, [MIT OpenCourseWare 5.12](https://ocw.mit.edu/courses/5-12-organic-chemistry-i-spring-2005/pages/exams/),
[CC BY-NC-SA](https://creativecommons.org/licenses/by-nc-sa/4.0/).
Manually encoded diagrams; no source pages included.

1. Found only exam 3 under this course in earlier benchmarks; no earlier
   exam 2 filename citation found. Inspected the index and
   [exam 2](https://ocw.mit.edu/courses/5-12-organic-chemistry-i-spring-2005/3218354ddc5ddfbf669532028221aeb8_exam2_s05.pdf)
   (SHA-256 `280584784350d6f08534d3df7a20d2015d286edde5410f19edfc968b17adba26`).
   Selected direct forward products from Q5–7 and Q11, omitting the bridged
   substrate 7a before running. Other questions outside selection.
2. `freeze.py freeze` exclusively created [screen](screen.json),
   [responses](first.json) and [lock](lock.json), including LF-normalized
   SHA-256 hashes for 162 toolkit modules. Recorded lock hash
   `b8a469aa1a40ecb6594c3564627915b2bb739add2a09176461d45e6891c22a00`
   and reproduced all eight responses before requesting any solution.
   Local integrity evidence, not a trusted timestamp.
3. Held every substrate match across 537 benchmark/test files, comparing
   literal SMILES by RDKit graph without stereo, including other tasks:
   **6a** (no prediction with MeOH), **11a**, **11b**. No credit for these.
   Screen can miss names, diagrams, nonliteral structures and undocumented
   inspection; no claim about training data.
4. Compared matching diagrams on PDF pages 5–6 of both exam and
   [key](https://ocw.mit.edu/courses/5-12-organic-chemistry-i-spring-2005/5216cbec86c699967cb44c5acf49a599_exam2_key.pdf)
   (SHA-256 `a7d53caf61106905ad78959f421cb033538c941469203001645e193cb6fb4f04`).
   No additional exclusions or tuning.

| Item | Key interpretation and supplied assumptions | Frozen comparison |
|---|---|---|
| 5a | Excess ozone, reductive workup; all three double bonds cleaved | All three fragments together, no extras |
| 5b | Terminal alkyne hydration, ketone tautomer | Complete |
| 6b | E alkene, remote S retained; methyl and ethyl cis on epoxide | Both diastereomers, no extras |
| 7b | Hydrogenation; cis dimethyl product | One of two, unranked |
| 7c | BH3/THF profile includes alkaline peroxide; boxed major has OH cis to tert-butyl, trans to methyl | One of two, unranked |

Q5 ignores stereo as requested. Q6–7 use canonical isomeric SMILES.
Q6b counts once; optical activity classification not evaluated. No image
reading, mechanism or search credit. Skill SMILES verifier and RDKit agreed
on heavy atom counts for all inputs and retained keys. Diagram review and
transcription were by the same agent at freeze time. The integrating reviewer
later rechecked the diagrams and [wedge directions](../mit_diagrams.py).

```powershell
$py = "$HOME/.venv-synthesis/Scripts/python.exe"
& $py -B benchmarks/v1120/phase53b/score.py  # locked answers
& $py -B benchmarks/v1120/phase53b/freeze.py # live comparison
```
