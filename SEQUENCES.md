# Follow a reaction sequence

Open **Synthesis → Synthesis Studio → Sequences** and click **Run sequence**.
You can also run `kit.dashboard("Sequences")` after importing the toolkit as `kit`.
Choose **Scheme** to return to your Linear or Freeform project. The first
example starts with ethanol (`CCO`). Follow oxygen in the numbered drawings:

1. **PCC** oxidizes ethanol to the aldehyde `CC=O`. This is a **net** result:
   the simulator skips the chromium intermediates. Assume the aldehyde is
   separated and transferred to dry solvent before the next reaction.
2. **CH3MgBr** adds a methyl group to the carbonyl carbon. The oxygen takes
   the π electrons. Remove the last step and rerun to see why `CC(C)[O-]`
   still **needs workup**. Only the organic ion is shown; the magnesium
   countercharge is included in the formal balance, and solvent coordination is omitted.
3. **H3O+** protonates the alkoxide to give `CC(C)O` (2-propanol).

Choose **Compare both carbonyl faces**, click **Load sequence**, then run.
Switch **Inspect branch** to compare the two configurations of 2-butanol.
Branch order does not predict yield. Try **Open in Workspace** to edit a
structure, or **Use as start** to copy a product into a new run. This copies
only the structure, not the history or pending workup.

## Build your own

Enter or draw one starting SMILES. Add, remove or reorder up to 12 steps.
For **Grignard**, supply a partner such as `CC[Mg]Br` and use dry ether or
THF. Explicit addition covers simple aldehydes and ketones. One equivalent
adds per carbonyl; allow one proton equivalent for the alkoxide plus one
per excess reagent equivalent for quenching. Blank amounts assume enough.
Incomplete conversion and quench byproducts are not simulated.

Other profiles, including **Grignard (net, including workup)**, give the
profile's overall products. Read its limits: solvent and temperature affect
only supported rules. No numeric equivalents are inferred for net profiles.
Multiple coproducts stay together; restart with one to continue. A stopped
branch explains the unsupported step. Raise **Branch limit** (up to 32)
if the simulator reports omitted candidates.

### Developer example (private helper)

```python
from organic_chemistry_toolkit._sequence_engine import _simulate_sequence

result = _simulate_sequence("CCO", ["PCC", "CH3MgBr", "H3O+"])
for step in result["branches"][0]["history"]:
    print(step["kind"], step["products"], step["charges"])
```
