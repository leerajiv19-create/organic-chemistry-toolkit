# Phase 3.5: stock-aware route completion

Before fitting: reserve 16 additional screened n1 targets excluding all
previous panels. Compare guided, Phase 3 hybrid and experimental completion
ordering on the same chemistry, with 4 steps, 30 nodes, one forward layer,
first exact stock match, strict stereo and competition review. Require
independent forward replay; score structural and carbon closure separately.
Also rerun the reviewed Phase 3 questions, never pool them with fresh IDs.

Train only on generated small-molecule template graphs. For one or two
simultaneous outstanding requirements, predict whether the remaining
budget suffices for the union of their preparation steps from the supplied
feeds. A negative label means no witness in the generated graph, not
chemical impossibility. Hold out ring stems for transfer checks. Use
the score only to reorder pending states; never prune or accept a route.
Keep the new model benchmark-only unless route results support adoption.

## Reproduction and interpretation

From this directory with the development environment and the external
[PaRoutes n1](../../../DATASETS.md) file in place, run `python -I reserve.py`
and `python -I train.py` only in a clean copy without existing outputs.
The first panel is `reviewed` (Phase 3), the additional one `fresh`
(Phase 3.5). To repeat on current source with new output names:

```sh
python -I run.py capture reviewed trial-a.json
python -I run.py capture fresh trial-b.json
python -I run.py score reviewed trial-a.json
python -I run.py score fresh trial-b.json
python -I audit.py fresh trial-b.json
```

The scorer requires the source fingerprint recorded at capture. The
post-freeze audit compares **current** templates to the exact listed
precursor tuples. A reference may include workup reagents or omit a
reagent the toolkit models explicitly. A direct miss need not imply a
missing transformation, and alternative routes can solve the target.

The 48-tree model uses 8,898 balanced generated states from acyclic stems.
It compares each unresolved leaf to stock and one-step products, aggregating
the closest similarities and size differences across branches. A shared
preparation costs one action. The 12,264 ring transfer states yielded
80.25% classification accuracy (ROC AUC 0.890). These are correlated
synthetic graph states, not experimental success rates. The model never
uses patent answers, route IDs or the reference intermediate sequence.
Portable JSON (12,604 bytes) SHA-256:
`ca63245ded4867cfdbc156eb7df38909873c364776c152ecdf0f68f3dc47802e`.

## First captures

One fresh process per question; rotate mode order within it. The completion
model modifies hybrid queue scores by at most two, preserving meeting
priorities, bounds, exclusions and route verification.

| Panel | Structural, all modes | Traced, all modes | Total expansions: guided / hybrid / completion |
| --- | ---: | ---: | ---: |
| Phase 3 reviewed | 8/16 | 7/16 | 506 / 502 / 506 |
| Fresh Phase 3.5 | 8/16 | 8/16 | 412 / 422 / 432 |

All 93 displayed route instances (227 steps counting repeats) replayed.
No execution errors or gains/losses between modes. On the fresh panel,
completion changed 16/32 reverse orders relative to hybrid. Six of the
eight guided carbon misses did not hit a limit. All eight lacked a direct
match for at least one reference edge. Overall direct coverage was 19/40
edges and 2/16 chains. On the older panel, coverage grew from 20/41 to
24/41 and 3 to 5 complete reference chains. The two new traced solutions
were 4398 (alcohol supplies the methoxy carbon) and 4908 (nitrile carbon
becomes the amide carbon). 5411 now reacts at the acid chloride before
the ester. No basis for promoting the new ranker over guided search.

`first.json` SHA-256 `a3ad589d1e539dc77a33909380db83d0493b47f84e04aa3a29bd9c226a43a241`.
`reviewed.json` SHA-256 `9ad0c6d033c6192c73fb4cf89b9d0e1a8966c7a2ae0dcf491ed63cf298e41dd8`.

## Post-review controls

After scoring, reuse actual primary chloride/iodide partners for phenol
alkylation, reject unsupported polyhaloarene Friedel–Crafts chemistry
and screen strong hydride reductions for competing functional groups.
The original 16 gained 4718: the phenol and chloroketone supply all
carbons, then hydroxylamine supplies nitrogen through an oxime. The
second 16 lost 6001: LiAlH4 cannot be assumed to leave both nitriles
intact. All modes reached 9/16 structural and 8/16 traced on the first
panel and 7/16 in both arms on the second. These are reviewed results.

`revised-prior.json` SHA-256 `8e17e1840ff8e6d9b55232ed25e7e8a7f28991993d227a885860c405d1cd6c68`.
`revised-new.json` SHA-256 `dc6c9f6afb39c1a1810620eebfef3adef36bc71340b22d285862ee4794d542de`.

## Final reviewed replay

Reject strong hydride steps that require alkyl bromide or iodide survival
and single-site Jones oxidation of exposed primary diols. All three modes
again solved identical targets within each panel.

| Previously seen panel | Structural | Traced | Expansions: guided / hybrid / completion |
| --- | ---: | ---: | ---: |
| Phase 3 | 9/16 | 8/16 | 490 / 484 / 490 |
| Phase 3.5 | 6/16 | 6/16 | 504 / 504 / 516 |

All 87 displayed instances (204 steps counting repeats) passed template
replay. No worker exceptions. RDKit reported carbon valence warnings during
search on the second panel. Relative to the first Phase 3.5 capture, 6001
and 6142 were lost in both arms. The latter relied first on single-site
diacid reduction, then on bromide survival and selective diol oxidation.
For 4941, reduction now precedes bromination; competing benzylic sites
still warrant review. 4532 is structural only: the proposed carbonyl
carbon comes from implicit CO2 or cyanide. Aromatic bromination and
subsequent site choice remain unverified. These are search results, not
experimental selectivity or isolation claims.

`scoped-prior.json` SHA-256 `bebea16285a6eab2da581793b462ce07b01ae1fecd6a147aa3b3c8dd5c8998de`.
`scoped-new.json` SHA-256 `be9d88e56dc79ea2166601c76ef350e801c43028df6c2bee218bcd39289f45a5`.
