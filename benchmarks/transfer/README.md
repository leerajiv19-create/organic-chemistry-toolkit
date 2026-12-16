# Original practice checks

These are development examples written for the toolkit, separate from
[Chemistry Steps](../chemistry_steps/README.md) and from past CHMC42 exams.
Run `python -X utf8 benchmarks/transfer/run.py` from the repository root
with an editable install. The runner writes [results.csv](results.csv)
and exits with a nonzero status if any expectation fails.

## Try one pair

In **Predict reaction**, use `Grignard` with `CC[Mg]Br` as the second
input. Compare `CC#CCC=O` with `C#CCC=O`. Only the second substrate has
a terminal alkyne hydrogen. Proton transfer can consume the reagent, so the
model withholds the simple carbonyl addition for that substrate.

```python
import organic_chemistry_toolkit as octk

for substrate in ("CC#CCC=O", "C#CCC=O"):
    answer = octk.predict_reaction(substrate, "Grignard", second="CC[Mg]Br")
    print(substrate, answer["status"], answer["notes"])
```

## How to read the 42 checks

| Measure | Checks | What counts |
|---|---:|---|
| Candidate | 10 | Expected structure appears among the products |
| Abstention | 10 | No supported product proposed |
| Sole favored / shared preference | 4 / 1 | Correct single choice or both tied sites |
| Mechanism | 3 | A verified path of the expected type conserves charge and electrons and reaches the specified product |
| Relative stereo | 2 | Expected cycloadduct present and opposite relative configuration excluded |
| Puzzle | 3 | Correct missing structure or both acceptable reagents |
| Stock search | 9 | Correct success or refusal with the stated step and carbon limits |

The last four rows distinguish **candidate geometry** from **unspecified
geometry**. Both geometries of hex-2-ene are candidates for one-position
migration from hex-1-ene. Hex-3-ene is outside this one-step rule. Starting
instead from 2-bromohexane, the elimination model leaves geometry open, so
it cannot certify an exact (E)-hex-2-ene route.

Some questions have separate candidate and ranking checks. An abstention
means the model cannot support the proposed answer. For example, with a
keto ester and LiAlH4, it would be misleading to draw a single-site product
as if the other group necessarily survived. The model does not predict the
complete reduction in this example.
