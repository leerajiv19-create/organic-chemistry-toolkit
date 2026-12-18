# Phase 46 · Offline mechanism discovery

Use one SMILES string for the entire starting mixture. Separate species with
dots. Include each molecule needed for a step, including water for a proton
transfer. For example, `CCBr.[OH-]` supplies bromoethane and hydroxide;
`CCBr` alone supplies no base. In SMILES `Br` represents HBr, `[Br-]`
is bromide and `[Br]` is an unsupported radical.

In **Reasoning**, enter **Mixture SMILES** and click **Discover paths**.
Use **Inspect path** to see which electron pairs moved. You can also run
this private development example from the editable environment:

```python
from organic_chemistry_toolkit._discovery import _discover, _replay, _audit_step

result = _discover("CCBr.[OH-]", max_steps=2, max_states=60)
for path in result["paths"]:
    print(path["smiles"], [step["kind"] for step in path["steps"]])
    assert _replay(result["input"], path["steps"]) == path["smiles"]
    assert all(_audit_step(step) for step in path["steps"])
```

Look for `CCO.[Br-]` from substitution and `C=C.O.[Br-]` from E2.
Both mixtures retain the bromine atom and the original total charge.
In E2, hydroxide takes a hydrogen from a neighboring carbon, that C–H
pair forms the second C–C bond, and the C–Br pair moves to bromine.
All three arrows belong to one step. Search order does not imply preference.

| Try this mixture | What to inspect |
| --- | --- |
| `CC(=O)O.N` | Proton transfer to ammonia; acetate and ammonium |
| `CC=C.Br` | Alkene protonation, then bromide capture |
| `[2H]Br.C=C` | Deuterium follows the transferred nucleus into the product |
| `CC(=O)C.[C-]#N.O` | Carbonyl addition and a possible proton exchange with water |
| `CC(=O)Cl.C[O-]` | Tetrahedral addition followed by carbonyl reformation and chloride release |
| `C[C@H]1CO1.[OH-]` | Two epoxide opening sites; check spatial inversion at the assigned center |
| `[CH2+]C(C)C.O` | A neighboring C–H pair migrates before water captures the cation |
| `[CH2+]C(C)(C)C.O` | A neighboring C–C pair migrates instead |
| `CC(C)(C)O.[OH3+].[Br-]` | With `max_steps=3`, protonation, water departure and capture |

## Reading and checking the JSON

- `input` is the original SMILES; `initial` is canonical. Each `paths`
  entry has `smiles` (the whole resulting mixture) and ordered `steps`.
  Each step has `kind`, `before`, `after`, `indexed_before`, `indexed_after`
  and `transfers`. Each transfer has `source`, `target` and `electrons: 2`.
  An integer denotes a lone-pair site; `[i, j]` denotes a bonding pair.
- Indices start at **zero** in the input parsed with `removeHs=False`
  and expanded with `Chem.AddHs`. They stay fixed across all steps.
  The two indexed snapshots explicitly label every atom, including H,
  with temporary map number **index + 1**. Ordinary `before` and `after`
  retain supplied maps and isotopes. Do not infer indices from SMILES order.
- `_replay(original_input, steps)` applies the recorded arrows without
  searching and compares the resulting snapshots, raising `ValueError` on
  a mismatch. `_audit_step(step)` independently counts changes in bonding
  and nonbonding electrons from the two indexed snapshots. It returns a
  boolean and does not run the graph editor. This ledger alone checks
  neither stereo nor mechanism labels. Neither check establishes feasibility.

## Scope

Breadth-first search retains one shortest history per distinct canonical
mixture, including intermediates. `states` includes the input. `attempts`
counts proposed moves, including duplicates and rejected edits. `truncated`
and `stop_reason` flag a state or attempt cutoff within the requested depth.
Bounds: 1–6 steps, 1–500 states, at most 20 attempts per budgeted state,
2,048 input characters and 160 atoms including H. Invalid inputs raise
`ValueError`. Empty paths mean no new mixture was found within these rules.

The search uses local charge, bonding and substitution patterns. It samples
intermolecular proton transfers by coarse acid/base classes, alkyl halide
and protonated alcohol departure, displacement, acyclic elimination,
substitution-increasing acyclic cation shifts, cation trapping, alkene
protonation, epoxide opening, aldehyde/ketone addition and selected acyl halide edits. It checks closed-shell valence,
isotope inventory, charge and electron accounting. It does not model
solvent, concentrations, pKa equilibria, barriers, yields or reaction order.
Ring geometry, resonance, steric access and competing functional groups
can require further review. No radical or pericyclic search is attempted.

Backside substitution inverts an assigned tetrahedral center in space;
the CIP letter can depend on changed priorities. New faces are unspecified.
Acyclic E2 assumes access to the anti conformation. When both centers
are assigned, relative spatial parity fixes alkene geometry. Otherwise
it stays open. On isolated saturated cyclohexanes the leaving group must
have an assigned face and a trans beta H. Ring flipping is assumed; use
**Approach** to inspect actual sampled chairs. Try `C[C@H]1[C@H](I)CCCC1.CC(C)(C)[O-]`
and invert the second center. The methyl-bearing beta carbon becomes available.
Free azide and alkyl sulfonates are supported. Tertiary protonated alcohols
can lose water at an isolated six-membered ring center.
