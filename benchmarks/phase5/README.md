# Phase 5 · Autonomous stock search

## Results

On the [challenge panel](challenge-current.csv), exact hits rose from
**7/15 to 15/15** and all **39/39** displayed routes replayed. No search
reported a limit. These are development exercises, including three close
structural variants, not a blind measure of synthesis accuracy.

| Newly matched targets | What changed |
|---|---|
| Registry 37, keto-ester and homolog | Protect a competing ketone, reduce the ester and restore the carbonyl. Registry 37 also needs benzoylation. |
| Amide and homolog | Forward expansion can prepare the second input of ester aminolysis. |
| β-keto-ester and homolog | Reverse the acylation of an ester enolate with an acid chloride. |
| Registry 22II | Reconstruct a malonate from the acid and the stock ester groups; open the five-membered ring and verify every forward step. |

Registry 3 and 41 and the halo-aldehyde probe now include protected routes.
Registry 16 retained the target but returned eight candidate routes instead
of nine. The planner excludes Wittig steps with unmasked carboxylic acid.
Registry 9, 16 and 17 still use alternatives to the guided protective-group
sequences. Matching a target does not verify the prescribed sequence.

## Original panel

The [current run](current.csv) retained **15/19** exact targets, **57/57**
displayed replays and four limit flags. Clayden C722a now has a one-step
route instead of two steps. The explicit alcohol–acid chloride coupling
can trace all product carbons to stock. Ordinary one-input benzoylation
also fits the drawing but cannot establish that carbon provenance.
The four numbered misses remain 1, 3, 5 and 6. See the [separate stereo
and ring-junction reviews](../chemistry_steps/README.md#separate-review-of-additional-stereochemistry).

The [frozen baseline](baseline.csv) was captured on 2026-12-16 from a temporary
copy of the pre-Phase-5 editable `src` tree (Python 3.11.18, RDKit 2026.09.2).
The copied `route_planner.py` SHA-256 was
`925ff344608ab9e746cd84bf4ff588b8089f46023a1e5952223df7aae2bc6218`.

| Panel | Exact targets | Displayed routes replayed | Limit flag |
|---|---:|---:|---:|
| Chemistry Steps 1–6 | 2/6 | 10/10 | 4/6 |
| Clayden textbook and solutions | 5/5 | 17/17 | 0/5 |
| CHMB41 and CHMB42 | 4/4 | 16/16 | 0/4 |
| Structural probes | 4/4 | 14/14 | 0/4 |
| Total | 15/19 | 57/57 | 4/19 |

The numbered hits were **2 and 4**. Searches 1–4 reported limits, including
both hits. Searches 5 and 6 returned no route without reporting a limit.
All searches are bounded by the template library and step and search budgets.
`limited` is the engine flag, not a test for `expanded == max_nodes`. A miss
does not establish impossibility. These are reused development inputs; do not
add them to textbook coverage or the permanent panels.

## Run from the repository root

```powershell
& "$HOME/.venv-synthesis/Scripts/python.exe" -X utf8 benchmarks/phase5/run.py --verify --current
```

`--verify` reruns the panel and prints each changed field against `baseline.csv`.
It rejects changed inputs or budgets, lost exact targets and lost named probe
features. Changes to counts, shortest displayed length, expansion or limit
flags are reported for review. `--current` writes a separate `current.csv`;
omit it for a read-only comparison. Verification also checks for lost hits
and protection coverage against the existing current snapshot before a
refresh. `--baseline` is exclusive creation only.
The engine path is printed so an unexpected installation is visible.

## Sources and assumptions

- [Chemistry Steps main problems](https://www.chemistrysteps.com/organic-chemistry-multistep-synthesis-practice-problems/):
  read the six original `0|N-endpoint` rows in [cases.txt](../chemistry_steps/cases.txt)
  verbatim, with the [original runner's](../chemistry_steps/run.py) 8 total
  steps and 500 nodes each. Problem 3 retains the frozen junction; the
  [alternative drawing interpretation](../chemistry_steps/README.md#problem-3-ring-junction-review)
  is a different constitutional isomer and is outside this score.
- [Textbook probes](../textbooks/run.py): Clayden et al., *Organic Chemistry*,
  2nd ed., PDF pp. 722 (two targets) and 723; corresponding solutions manual
  problem 28.1, PDF pp. 291–292. The explicit stocks in the existing probes
  are supplied assumptions, not inferred by the planner. Three steps, 100 nodes.
- [CHMB41 final review](../chmb41/README.md), PDF p. 18a/b: reviewer supplied
  bromomethylcyclohexane and bromoethane respectively; retain the specified
  alkene geometry in 18a. Three steps, 100 nodes. [CHMB42 Winter midterms](../chmb42/run.py),
  2013 Q15 and 2025 Q4: benzene alone, five steps, 150 nodes.
- [Planner controls](../../tests/test_route_planner.py): two ethyl acetate
  inventories and two masking challenges, three steps and 50 nodes each.
  `features` is the union across exact displayed routes. `convergent` means
  a step combines two different prepared intermediates; `shared` means an
  intermediate feeds multiple steps. These can overlap. The convergent probe
  also requires a route with independent branches (no shared intermediate).
  `protection` marks a registry protection-category step; it does not by
  itself establish chemical necessity or selectivity.

## What counts

Only the target and inventory are chemical inputs to `plan_retrosynthesis`.
The default stock-prioritized search heuristic receives no supplied route,
intermediate, operation sequence, AI proposal or target variant. Stock means
exact structural inputs; reagents may contribute atoms, inventory may be
reused and not every item must be used. This is not carbon-provenance scoring.

`found` is the planner count. `displayed` counts returned routes (default top
five); only those can be audited. For each, the runner walks backward from the
exact target to check connected preparations and stock leaves, then runs
`reaction_outcomes` forward in order from canonical isomeric stock. Each step
must reproduce its exact displayed product without a block, invalid outcome
or match cap. Search can emit RDKit valence diagnostics for discarded proposals.
`exact_replays` counts passing routes; one suffices for a target hit. Any
displayed replay failure, inconsistent hit status or exceeded budget fails
the run. `shortest` counts steps across all branches of the shortest verified
displayed route. Candidate inclusion does not establish preference or yield.

## Separate challenge panel

```powershell
& "$HOME/.venv-synthesis/Scripts/python.exe" -X utf8 benchmarks/phase5/run.py --challenge --verify --current
```

This compares against [challenge-baseline.csv](challenge-baseline.csv) and
writes `challenge-current.csv`. The same isolated source copy produced both
baselines. The challenge scored **7/15 exact targets, 25/25 displayed routes
replayed, zero limit flags**. The eight misses were registry 37 and 22II,
the keto-ester, amide and beta-keto-ester probes and all three variants.

- The eight `registry-` rows use the named exercise IDs in
  [registry.py](../../src/organic_chemistry_toolkit/registry.py), with stock
  comprising the starting structure and any explicit partners. Step ceilings
  and 500-node budgets follow `_exercise_routes()`. No operation lists enter
  the search. Exercises 22I and 22II compare open-chain and ring targets
  from diethyl malonate. A successful search may find a shorter alternative
  than the exercise, including an alternative that does not use protection.
- Registry 3, 16, 17 and 37 permit implicit reagent carbon (respectively
  methylene, acetaldehyde, carbon dioxide and benzoyl). All other rows use
  `carbon_stock=True`: the supplied structures can account for the target
  carbon skeleton, including the explicit ylide in 9. In addition to the
  original replay checks, the auditor checks the planner's final origin map
  for every target carbon against carbon atom indices in the actual stock
  leaves. This checks reported provenance, not an independent atom mapping.
- Four supplied development probes isolate selective ester reduction with
  a ketone present (3 steps), coupling with a halo-aldehyde (4), amide
  formation (2, forward depth 2), and beta-keto-ester formation (1, forward
  depth 0, reverse search only). The three `-homolog` controls vary ester
  and chain lengths; the first also moves the ketone within the same-sized
  target skeleton. All use 500 nodes; unspecified forward depth is 1.
  Exact stocks, targets, depths and carbon flags are frozen in the CSV.
