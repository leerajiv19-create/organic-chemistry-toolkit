# Phase 57 — autonomous routes through 1,3-dithianes

The planner could already alkylate a dithiane and remove sulfur from one
in stock. It could not work backward from a ketone or alkane to the
**alkylated** intermediate. The new two-step cut reconstructs that carbon–carbon
bond and asks the normal search to supply both partners.

```python
from organic_chemistry_toolkit import plan_retrosynthesis

result = plan_retrosynthesis(
    "CCCCC1CCCCC1", ["OCC1CCCCC1", "CCCO"],
    max_steps=5, carbon_stock=True, show=False,
)
print(result["routes"][["steps", "longest_branch", "outside_stock"]])
print(result["steps"].query("route == 1")[["inputs", "reaction", "product", "check"]])
```

One branch oxidizes cyclohexylmethanol to the aldehyde and converts it
to a 1,3-dithiane. The other converts propan-1-ol to 1-bromopropane.
The sulfur-stabilized carbanion attacks the primary bromide, reversing
the usual electrophilic role of the aldehyde carbon. Mozingo reduction
replaces the two carbon–sulfur bonds with carbon–hydrogen bonds. This
gives butylcyclohexane in five modeled operations, four sequential stages.
All ten final carbons trace to stock. The dithiol auxiliary is supplied
by the formation template; its three carbons leave before the endpoint.
Oxidative hydrolysis instead reveals a ketone.

## Local development probes

Exact-stock searches, default strict stereo, `carbon_stock=True`, 50 nodes,
forward depth 1. No intermediate, final reaction, AI or reagent hints.
Each row returned **zero routes before** and **stock matched after**, with
no search limit. Numbers are expanded nodes before → after. The seven
distinct targets were also checked by disabling the new cuts in memory.
These are development examples, not frozen benchmark scores.

| Target | Inventory | Step budget | Nodes |
| --- | --- | ---: | ---: |
| `CCCCc1ccccc1` | `O=Cc1ccccc1`, `CCCO` | 4 | 33 → 37 |
| `CCCCC1CCCCC1` | `O=CC1CCCCC1`, `CCCO` | 4 | 3 → 7 |
| `CCCCCC` | `CCC=O`, `CCCO` | 4 | 3 → 5 |
| `CCCCc1ccc(F)cc1` | `O=Cc1ccc(F)cc1`, `CCCO` | 4 | 44 → 48 |
| `CCC[C@@H](C)CC` | `CC=O`, `CC[C@H](C)CO` | 4 | 3 → 7 |
| `CCCC(=O)c1ccccc1` | `C1CSC(c2ccccc2)SC1`, `CCCO` | 3 | 29 → 30 |
| `CCCCC(=O)CC` | `CCC1SCCCS1`, `CCCCO` | 3 | 21 → 22 |
| `CCCCC1CCCCC1` | `OCC1CCCCC1`, `CCCO` | 5 | 3 → 11 |

`python -m pytest -q tests/test_route_bridges.py` replays the first
route for each distinct target from its exact inventory. The remote
stereocenter stays intact despite the change in SMILES traversal;
opposite and unspecified configurations fail. The full stereo search
emitted an RDKit valence warning during exploration; every accepted step
replayed exactly. Candidate inclusion does not establish selectivity or yield.

The cut requires an exact donor dithiane or parent aldehyde in inventory
or the forward frontier. A frontier match must still be synthesized.
Scope is deliberately narrow: non-ring methylene or ketone center,
methyl or primary bromide, simple saturated or aryl fragments with optional
fluorine, up to 32 oriented cuts per expanded molecule. Disabling protection
disables this auxiliary strategy. Both operations count against the step
budget and pass the same route filters as ordinary disconnections.
