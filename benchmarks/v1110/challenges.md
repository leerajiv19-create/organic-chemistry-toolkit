# Frozen multistep structural challenges

These are 12 positive endpoint tests and four matched negative controls. They
measure planning with **supplied structures and explicit stock**, not textbook
coverage, interpretation of drawings, laboratory feasibility or yields. The
reference chains were specified separately from search. A different exact
route can pass; a protected reference does not require the planner to choose
that protection strategy.

## Sources and assumptions

`B` references Paula Yurkanis Bruice, *Organic Chemistry*, 8th ed., local
CHMB41/42 copy (one-based PDF pages). I checked the diagrams locally; the
stock extensions, step budgets and comparison chains are benchmark choices.
No answer key is assumed. The three source pages had no matching `B` page
references in the existing benchmark files at selection time.

| IDs | Reference | Structural interpretation and additional stock |
| --- | --- | --- |
| B7.28b,c,e,f | Ch. 7, problem 28, PDF 346 | Start with ethyne. Supply bromoethane for b (reusable; Z target), bromomethane for c and f, and 1-bromopropane for e. Distinguish aldehyde formation from methyl ketone formation. |
| B9.66a,c,d | Ch. 9, problem 66, PDF 483 | Encode the fused epoxide in a as cis (meso). For c and d the ring is saturated and the initial double bond is on the side chain. Supply ethyne for the two-carbon extension in d. |
| B16.93a,c | Ch. 16, problem 93, PDF 834 | a: supply methylmagnesium bromide twice, mask the free alcohol, and count ester substitution and ketone addition as separate template steps, without implying isolation. c: keep the meta relationship; supply oxirane explicitly and protect the ketone before magnesium insertion. |
| mask-ester, mask-ketone | Original | Retain an aromatic aldehyde while reducing an ester or ketone. Assume selective aldehyde masking, compatible reduction and subsequent hydrolysis. Inspect direct bypasses for chemoselectivity. |
| retain-hand | Original | Extend a terminal alkyne and form the Z alkene while preserving a distant specified tetrahedral center. |
| missing-ethyl, missing-methyl, wrong-position, wrong-hand | Original controls | Remove a carbon donor from b or 93a, substitute a para isomer for the meta stock in 93c, or reverse the remote starting configuration. Expect no exact route within budget. A miss does not establish impossibility. |

Exact SMILES, intermediate expectations and reaction names are in
[`CASES`](challenges.py). Reusable structural stock has no quantity limit.
Common conditions and temporary protecting groups are implicit. All final
carbon atoms must trace to stock. Unspecified configurations remain
unspecified; an explicit isomer is not interchangeable with a generic drawing.

## Reproduction and scoring

Use the desired installed package with RDKit. From the repository root:

```powershell
python -I -B -X utf8 benchmarks/v1110/challenges.py --output "$env:TEMP/opencode/challenges-new.csv"
```

Use a fresh output name each time. Exclusive creation refuses an existing
file, including the [PyPI 1.10.0 baseline](challenges-baseline.csv). For a
source checkout use an editable installation. Compare by `case`, keeping
versions, inputs and planner options visible.

- **Autonomous:** `search=guided` is the toolkit's stock-prioritized search
  algorithm. It receives no route, reagents beyond stock, or intermediates.
  `exact_hit` requires a displayed route with exact target, ordered available
  inputs, no unused steps, exact stock leaves and stock carbon origins. It is
  separate from raw `found` and `displayed` (top 10).
- **Replay:** `replay_hit` additionally requires the competition replay to
  reproduce every exact step product in an identified product set. Route and
  step counts include repeated steps across displayed routes. `paths` marks
  failed audits `check`.
- **Preference:** `major`, `disfavored`, `unranked` count template labels only
  on replayed routes. `all_major_routes` requires a major label at every step;
  a sole unranked outcome is not a preference. Shared major labels are allowed.
- **Supplied-chain control:** `guided_labels` checks each stated intermediate
  independently even after a miss. `guided_hit` requires the entire chain
  (blank on negatives). This tests candidate inclusion, not search or ranking.
- **Limits:** `limited` is the planner flag, independent of success, with
  `expanded` recorded. Even unflagged misses are conditional on the templates,
  search strategy, depth-one forward frontier and per-case total step budget.

## Frozen PyPI 1.10.0 results (RDKit 2026.09.3)

| Measure | Baseline |
| --- | ---: |
| Autonomous exact positives | 5/12 |
| Negative controls with an exact route | 0/4 |
| Positive cases with an exact replay | 5/12 |
| Displayed routes passing exact replay | 11/11 |
| Replayed step preferences: major / disfavored / unranked | 0 / 1 / 28 |
| Replayed routes major at every step | 0/11 |
| Supplied chains reproduced | 12/12 |
| Supplied steps: major / minor / unranked | 1 / 0 / 32 |
| Limit flagged: positive / negative | 1/12 / 1/4 |

All four B7.28 cases and B9.66d missed despite successful supplied ethyne
alkylations. The 1.10 reverse cut in `reactions.py` requires an internal
alkyne; `_frontier.py` omits acetylide alkylation. B16.93a missed after 44
expansions. B16.93c and its wrong-position control reached the 100-node
limit. Both protected B16 chains replayed through four operations.

The disfavored step is a hydration alternative in B9.66c. Six of the eleven
routes belong to `mask-ketone`; only one of those uses the reference acetal.
For example, ketone deoxygenation while sparing the aldehyde, or selective
reoxidation of one benzylic alcohol in a diol, needs independent chemical
justification. Replay alone does not establish such selectivity.

Baseline CSV SHA-256: `1eb11940df45a17743b7769fb436c1303a92d002260a3157c13df1195a0e8a8d`.

## Local 1.11 development comparison

The [integrated run](challenges-current.csv) uses the same RDKit 2026.09.3,
stock, budgets and structures. The gaps above informed the changes; this
is a regression panel, not a fresh estimate of generalization.

- Autonomous exact hits **12/12**, exact negatives **0/4**, supplied chains
  **12/12**. All 17 displayed routes passed replay (47 operations).
- Preferences: 45 unranked, 2 disfavored, 0 major. No all-major route.
  B16.93c and wrong-position still reached the node limit.
- Ethyne can now join a primary or methyl bromide on the reverse side,
  and the planner can trace a terminal unit through partial or complete
  reduction. The forward frontier also tries acetylide alkylation.
- The protected ester route uses one stock organomagnesium species twice;
  the ketone is a formal intermediate. The aryl bromide route masks its
  ketone before insertion, opens the supplied epoxide and removes the mask.
  Check workup compatibility and actual selectivity separately.
