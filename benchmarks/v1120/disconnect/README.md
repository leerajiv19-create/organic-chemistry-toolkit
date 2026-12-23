# Phase 3: learned disconnections with exact planner checks

Pre-training protocol: fit a product-bond classifier on 250,000 distinct
USPTO grant reactions through 2012, including Phase 2 training. Predict
which product bonds were formed or changed order. Retain no-positive
products (e.g. deprotection) and report them separately. Exclude prior
validation/test patents, products and reactant sets, and PaRoutes n1
reaction patents and products. Reserve fresh 2014 validation (2,000) and
2015–16 test (3,000) reactions. Compare the neural classifier to empirical
rates by endpoint element pair, bond order and ring membership. Score
top-one and top-three hits on positive records with fractional ties.

Separately reserve the next 16 screened n1 targets, excluding five chemistry
and three ranking panels. Compare guided and hybrid search at the same
four-step, 30-node, one forward layer budget with exact stock, strict
stereo, competition review and first-match stopping. Run both structural
and full carbon arms, alternating order in fresh processes. Rank existing
forward-checked proposals only. No false stock or skipped checks. Freeze
both modes before scoring, independently replay every displayed result,
record errors, changes in solved IDs, expansion order, counts and timings.
No reference intermediates used for search.

## How hybrid ranking works

Choose `search="hybrid"` or select **Retro → Compare routes → Search
limits & strategy → Search order → hybrid** after loading an example.
The product graph is encoded with the frozen 50,000-reaction Phase 1
network. The new head learns from 250,000 product structures, using
symmetric endpoint features, bond order, conjugation and ring information.
Targets are derived from [Lowe grants](../../../DATASETS.md) atom maps,
not manually certified or evidence of preferred conditions.

Only bonds that can be traced to both input atoms get a ranking hint.
An order change is distinct from a new carbon–carbon connection.
The planner takes the strongest mapped bond score per step, divides by
three and clips the result to [-1, 1]. That hint orders filtered options
and adjusts the latest step's guided queue priority. Exact forward
meetings retain their original queue score. Unmapped edits, unsupported
sizes and cleavage-only steps without surviving bond changes are neutral.
The model cannot add stock, accept a route, override exclusions or
choose the final route sort. Search order can still affect which routes
are found before a limit. `first_match=True` stops before comparison.

## Reproduction

Use the external inputs and partitions from [Phase 1](../centers/README.md)
and [Phase 2](../edits/README.md). Preparation writes under the system
temporary directory's `opencode/octk-disconnect-v1` folder. Do not
overwrite frozen files; use a clean temporary copy for regeneration.
`questions.json` was reserved before training with `reserve.py`. Run
from the repository root with the development Python environment:

```sh
python -I benchmarks/v1120/disconnect/records.py
python -I benchmarks/v1120/disconnect/check.py
python -I benchmarks/v1120/disconnect/train.py
python -I benchmarks/v1120/disconnect/evaluate.py capture bonds.npz
python -I benchmarks/v1120/disconnect/evaluate.py score bonds.npz
python -I benchmarks/v1120/disconnect/check.py --no-cut
python -I benchmarks/v1120/disconnect/routes.py capture first.json
python -I benchmarks/v1120/disconnect/routes.py score first.json
```

Only training needs PyTorch. Eight epochs, seed 43, weighted binary
cross-entropy with a positive weight of 12. Choose the epoch minimizing
validation loss. The comparison rates use add-one smoothing on the same
training labels. Ties at each cutoff receive the probability of including
at least one changed bond under uniform tie breaking. Intervals resample
the paired test patents 2,000 times. Related scaffolds and patent families
can recur. The single-step ranking metric does not measure full routes.

Training, validation and test span 56,335, 1,015 and 1,600 patents
respectively. Split years, patent disjointness and distinct products were
checked independently. All 100,000 Phase 2 training rows are included.
In a seeded sample of 1,000 training products, changed bond counts agreed
with the Phase 2 labels after excluding deleted bonds. All 96 tie-handling
checks passed.

## Frozen bond-ranking results

Training and feature preparation took 208.11 seconds on CPU. Of 6,426,245
training bonds, 317,103 had positive labels. Epoch 7 minimized validation
loss. The 224,407-byte NumPy model matched validation logits within
0.0000033 and ran without importing PyTorch.

| At least one recorded bond found | Empirical rates | Hybrid | Paired gain, 95% interval (points) |
| --- | ---: | ---: | ---: |
| First | 33.47% | 52.30% | 16.63–21.11 |
| First three | 63.93% | 79.94% | 13.88–18.05 |

These rates cover 2,561 products with a changed or formed bond, not all
3,000 products. The other 439 had no surviving changed bond. In an
exploratory check across all records, the maximum bond score distinguished
positive from no-cut products only modestly (rank-based ROC AUC 0.634 vs
0.562). A high score alone is insufficient to require a cut.

SHA-256 for `bond_ranker.npz`:
`cd6931b38c95997d3ffb2341092b9ab41e413dc7860f684243fb8f66cfc4cb80`.
Frozen `bonds.npz`:
`f91279088b328a5563a01fc46a7736d9891270ba1269956f134720910bc7714c`.

## Frozen autonomous search trial

`first.json` SHA-256 `e23c131f9c2ef76df9b7067e6981d45844eae3209fca568dbedc9831a48a4d39`.

| Requirement | Guided | Hybrid | Expansions guided → hybrid | Limited per mode |
| --- | ---: | ---: | ---: | ---: |
| Exact structural route | 6/16 | 6/16 | 292 → 288 | 7 |
| All target carbons from stock | 5/16 | 5/16 | 310 → 310 | 8 |

No gained or lost targets and no execution errors. Reverse expansion order
changed in 24/32 comparisons. Steps differed for 4532, 4546 and 5411 in
the structural arm and 4546 and 5411 in the carbon arm. All 22 displayed
route instances (50 steps, including repeats) passed independent template
replay. Total search time was 38.23 vs 36.60 seconds in a single run;
this small panel does not establish a speed advantage.

Both modes traced 4546, 4941, 5222, 5310 and 5411. For 4532 the formyl
carbon came from a template, not inventory. Formylation of this deactivated
arene also needs feasibility review. Both 5411 routes propose ester
aminolysis while leaving a more reactive acid chloride intact. Treat this
as an unresolved chemoselectivity issue despite successful graph replay.
Better bond ranking did not increase route coverage. Keep guided as default.
