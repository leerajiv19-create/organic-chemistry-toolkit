# Phase 64b — Portland State, Carl C. Wamser (1997)

2026-12-18. Three screened forward subparts: **2/3 included, 1/3 equal
candidate sets, 1/1 sole favored**, no eligible stereo cases. Too small
to estimate general performance. No mechanism, synthesis or image-reading
credit. No full-exam score.

## Protocol

No Wamser, pdx.edu or Portland State references found in benchmarks, tests
or DEVELOPMENT.md beforehand. Discovery surfaced snippets from other exams
(including Wamser's 1996 offerings); those exams and all prior sources,
MIT and Jasperse included, were excluded. Selected 12 direct product blanks
from the following question pages, including one intermediate with its
immediate precursor and conditions explicitly supplied.

- Winter CH332 [E1](https://web.pdx.edu/~wamserc/CH332W97/exams/E1.htm)
  Q3 and [E2](https://web.pdx.edu/~wamserc/CH332W97/exams/E2.htm) Q3–4.
- Fall CH331 [Exam2](https://web.pdx.edu/~wamserc/CH331F97/Exam2.htm)
  Q2 and [Exam3](https://web.pdx.edu/~wamserc/CH331F97/Exam3.htm) Q3.
  Prefix `F` on local GIF IDs denotes Fall. Only Fall asks for major products.

[Requests](freeze.py) use the Phase 62b runner and stereo-stripped
canonical substrate screen on 570 benchmark/test files. Nine held by literal
graph match in any role ([evidence](screen.json)); no credit or key review
for held items. Screen can miss names, diagram-only exposure, generated
structures, syntax variants and different protonation. Not proof of
training independence. No hits in supplementary name searches for
p-toluidine, 4-methylaniline, cyclohexyl benzoate or 1-methylcyclobutene.

Verified the private extraction against every wheel file and checked wheel
SHA-256 `c34b70130f264860ebeb7476b7d043d215b50b4b89bcb2c8175db472bf26560d`.
Froze requests, source hashes, screen and responses, then reproduced all
12 before fetching the separate keys. [Lock](lock.json) SHA-256
`74624346c7647625f9164e32de39aa64dbd010e1c37ab3afa567037df01de892`
(LF normalization for local text; raw external bytes). Local chronology,
not third-party timestamped. No post-key substitutions or exclusions.
Same reviewer read both sets of diagrams. RDKit and the chemistry skill's
`smiles_verifier.py` agreed on heavy atom counts for all 12 starts and four
expected organic structures. Source files stay under ignored `build/phase64b`.

## Key checks

- [E1 Q3a](https://web.pdx.edu/~wamserc/CH332W97/exams/E1ans.htm):
  cyclohexyl benzoate, hydride then acidic workup. Both cyclohexanol and
  benzyl alcohol required together; sole candidate group, unranked.
- [E2 Q4](https://web.pdx.edu/~wamserc/CH332W97/exams/E2ans.htm):
  first product blank only. Nitrous acid/HCl converts the para amino
  substituent to diazonium; retain positive charge, omit chloride counterion.
  `HNO2/HCl` rejected as unsupported. This tests the frozen spelling only.
- [Fall E2 Q2c](https://web.pdx.edu/~wamserc/CH331F97/E2ans.htm):
  sulfuric acid in water mapped to `H2O/H+`. Key retains the four-membered
  ring with OH and methyl on the same carbon. Sole favored match; additional
  adjacent-OH candidate prevents set equality.

Key SHA-256 (page then embedded answer GIF):

```text
E1ans.htm   7778379849f64df43128887e6d8e88e4b453af37bd0dba27304fd2711728d133
E1_3aa.gif  af6a5d0496f05f5d09d6f63b57edb6115118fc40903d65a87ef2ec2542b4ec93
E2ans.htm   28194ce5e99d40ee5ba9d848e71e0a0b82599fe28539a639c23964cc3a7ddfc2
E2_4aa.gif  6971b16d3b20ccca70a97c7ab455bc1dbcc56716a6c6a6f37c64a44073d3a4ca
FE2ans.htm  e607d046ebac01cba746088504920743e3880be6b2a814013aa1d200cb6212e3
FE2_2cc.gif 6b58f269aaadbff81ac90b6ff30e9f314b508c1ac253883cae92e55146050794
```

Run `python -I -B benchmarks/v1120/phase64b/score.py` offline with RDKit.
For replay extract the original wheel using `python -I -B -m zipfile -e
build/phase63-dist/organic_chemistry_toolkit-1.11.0-py3-none-any.whl
build/phase64b/lib`, then run `python -I -B benchmarks/v1120/phase64b/freeze.py`
without arguments.
