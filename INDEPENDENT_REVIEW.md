# Phase 42: independent endpoint evidence

Open **Reactions**, predict a product and select a path to inspect its
independent endpoint review. Use **Show mechanisms** to check electron
movement separately when arrows are available. For example:

```python
import organic_chemistry_toolkit as kit

report = kit.predict_reaction("CCBr", "NaOH", "water")
print(report["audit"]["independent"])
flow = kit.generate_mechanism("CCBr", "NaOH", "water", show=False)
print(flow["steps"][["path", "step", "independent_electrons"]])
```

The result is a JSON-ready list in candidate order (one-based `path`).
An empty candidate table yields `[]`. Each grouped outcome counts all fragments
with multiplicity. The check uses the resolved reagent, template name, sites,
mechanism label and structures. It does not reuse predictor verdicts, graph
traces, formula strings or audit deltas. It does not filter or rerank candidates.

* `atom_delta` counts all elements including hydrogen, with isotopes included
  in element totals. `isotope_delta` counts labels separately. `charge_delta`
  is the net formal charge difference. All differences are products minus
  explicit inputs. Expected differences refer to the reported endpoint only;
  omitted reagents, workup and byproducts prevent a full balance claim.
* For selected alkyl halide displacements and eliminations, single unsaturation
  additions, carbonyl reductions and organometallic additions, independent
  graph edits supply expectations. `skeleton` compares carbon adjacency,
  ignoring bond order. `mechanism` compares the heavy-atom endpoint including
  bond orders and the mechanism label. It cannot establish a pathway, rate,
  anti-periplanar alignment, selectivity or electron flow.
* `stereo` checks specified geometry against the edited structure where
  supported. Backside substitution replaces the leaving ligand in its original
  neighbor slot and inverts the local tetrahedron regardless of CIP letters.
  New faces and unspecified sites are unresolved; `unassigned` counts
  potential product sites without an assignment.
* Selected additional profiles get only single-conversion composition and
  carbon adjacency checks. Compatibility screens cover tertiary SN2 crowding
  and protic quenching risks for selected reagents. A `caution` warrants review.
* Overall `status` is `fail` for a contradiction, `partial` for limited
  endpoint agreement, or `unknown` without an endpoint model. Individual
  `pass` values apply only to their named checks. `electron_replay` is always
  `not checked` in the endpoint report. No status certifies the reaction.

During arrow replay, `independent_electrons` compares the arrows with
changes in bonding and nonbonding electrons at each atom. A disagreement
with a comparable ledger withholds the path. Changes in atom indexing,
implicit hydrogen representation or aromatic normalization can leave the
comparison `unknown`. Agreement checks bookkeeping, not reaction rates.

Focused check: `& $HOME/.venv-synthesis/Scripts/python.exe -m pytest -q tests/test_independent_review.py`
