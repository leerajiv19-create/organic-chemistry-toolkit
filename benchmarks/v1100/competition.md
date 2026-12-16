# Route competition replay

`_competition(steps)` returns one row per displayed step, in order, including
shared steps in different routes. Join by `route, step`. Empty plans retain
the same columns. The replay uses `reaction_outcomes(..., explain=True)` in
the recorded input order, with `bulky_base=True` for KOtBu dehydrohalogenation.

| Columns | Interpretation |
| --- | --- |
| `route`, `step`, `reaction`, `conditions` | Displayed step and planner conditions. |
| `product`, `forward_product`, `exact_match` | Required step product, actual forward structure, and whether the reproduced structure equals the requirement including stereo. |
| `status`, `hit_match_cap`, `invalid_outcomes` | `reproduced` refers to the forward structure only. `blocked`, `truncated` and `unknown` leave preference unknown. Invalid outcomes, failed replay and missing or ambiguous matches are unknown. |
| `intended_set`, `coproducts` | Full matched product tuple, then that tuple with **one** occurrence of the forward structure removed. |
| `alternative_sets`, `alternative_labels` | Other template tuples and corresponding raw model labels in replay order. If no intended set can be identified, all returned sets appear here. |
| `major_sets`, `preference`, `evidence` | Raw template major tuples; intended set's `major`, `disfavored` (template `minor`), `unranked` or `unknown` assessment; supporting model text or reason for uncertainty. Raw sets and labels are partial when replay is incomplete. |
| `planner_selectivity`, `planner_alternatives` | Original planner assessment. Condition-specific models may include other pathways, so the count can differ from the number of alternative template sets. |

These are structural template matches. A single returned set is not evidence
of dominance. Stereo-unspecified replay drawings can appear alongside specific
configurations; do not count these as distinct physical products. The table
does not assess isolation, yields, mechanisms or competing reaction families.

## Local checks

Run `python -m pytest tests/test_route_competition.py -q` against the checkout.
Examples cover ethyl acetate hydrolysis and reduction (including two identical
ethanols), propene hydration versus terminal hydroboration, both base choices
for 2-bromobutane, missing tetrahedral stereo and mismatched alkene geometry.
Negative controls alter recorded steps or lower the replay cap; the planner
normally rejects blocked and truncated candidates before display.

Local timing (2026-12-16, synthesis environment): 30 routes, 79/79 displayed
steps reproduced, 21 distinct input/reaction/condition combinations. Three
batches of ten replays averaged 27.1, 23.3 and 22.4 ms per table respectively,
excluding route search. Repeated input/template/base combinations share one
replay within each call.

```python
from timeit import repeat
from organic_chemistry_toolkit import plan_retrosynthesis
from organic_chemistry_toolkit._route_competition import _competition

steps = plan_retrosynthesis(
    "CCOC(C)=O", ["CCBr", "CC#N"], top=30, max_steps=3, show=False
)["steps"]
print(_competition(steps).status.value_counts())
print(repeat(lambda: _competition(steps), number=10, repeat=3))
```
