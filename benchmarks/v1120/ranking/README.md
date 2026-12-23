# Offline ranking pilot

Protocol before training: compare `guided` with `learned` on the next 12
eligible ring-containing PaRoutes n1 targets after excluding the previous
five panels and screening project files. Training uses only generated
acyclic molecules. This separates ring scaffolds from training, not
necessarily from earlier development examples. Common small stock molecules
may recur. See [data sources](../../../DATASETS.md).

Use the same budget for both orders: three steps, 20 nodes, one forward
layer, two routes, exact stereo, stock only and competition review. Run
structural and fully traced arms separately. Alternate order across tasks,
use fresh processes and time only planner calls. Compare paired successes
after independent replay, losses, expansions, median elapsed time and
total elapsed time. Keep errors and limited searches in the denominator.
Freeze both arms before inspecting results. This is a small budget stress
test, not a comparison to the five-step 60-node panels. Keep guided as
default. Never use this panel to fit the model.

## Reproduce locally

The shipped JSON contains 40 shallow regression trees (9,169 bytes).
The trainer used RDKit 2026.09.2 and scikit-learn 1.9.1. Only retraining
needs scikit-learn. From the project root, choose an unused output path:

```sh
python -I tools/train_route_ranker.py candidate.json
python -I benchmarks/v1120/ranking/compare.py capture repeat.json
python -I benchmarks/v1120/ranking/compare.py score repeat.json
```

The comparison uses the bundled weights, not `candidate.json`. The trainer
checks the portable evaluator against scikit-learn on every training row.
Expected bundled SHA-256:
`22e898c067cdefd3f208382d98813adee0df377e17f5efcd6649f4fad80d91de`.
The 2,056 ordered molecule pairs span one to five edges (474, 666, 426,
267 and 223 pairs respectively). Labels are shortest observed paths in a
small generated graph, assuming any co-reactants are available. They are
neither minimum laboratory step counts nor measured feasibility. Training
agreement checks serialization only.

The model compares chiral Morgan count fingerprints and changes in atom
counts and unsaturation. It adjusts guided distance by at most 1.5 per
unsolved leaf, skipping known forward meetings. No adjustment is made
without stock or fingerprint overlap. Only the reverse queue changes;
the forward frontier, route acceptance and final route sort are independent
of the model. A capped search can still lose a route by reordering.

## Frozen first comparison

`first.json` SHA-256: `0fb764e1faa474b83f5688b2d58fc999563245a92ea1be1706c7068040fcc5dd`.

| Requirement | Order | Solved | Routes replayed | Expansions | Median seconds | Total seconds |
| --- | --- | ---: | ---: | ---: | ---: | ---: |
| Structural | guided | 6/12 | 11 | 182 | 0.823 | 9.638 |
| Structural | learned | 6/12 | 11 | 182 | 0.853 | 10.274 |
| Traced | guided | 4/12 | 8 | 177 | 0.900 | 9.532 |
| Traced | learned | 4/12 | 8 | 177 | 0.846 | 9.357 |

Six searches hit a limit in each row. No errors or invalid routes.
All 24 paired calls returned identical step records and expansion counts.
Learned was faster on 4 structural and 7 traced calls. Single observations
per condition, concurrent local checks and a small panel limit timing
interpretation. No demonstrated speed or coverage improvement. Keep guided
as default. Next measure queue order and time to first verified route;
equal final counts do not establish identical search order.
