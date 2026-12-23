# Follow a reaction sequence

Open **Synthesis → Synthesis Studio → Sequences** and click **Run sequence**.
You can also run `octk.dashboard("Sequences")` after importing the toolkit as `octk`.
Choose **Scheme** to return to your Freeform project. The first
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

### Protect an alcohol before extending an alkene

Choose **Protect OH and extend an alkene**, then **Load sequence** and
**Run sequence**. Compare both branches with **Inspect branch**.

1. `TBSCl/imidazole` masks the alcohol. A free OH could consume the Grignard
   reagent before it forms the desired carbon–carbon bond.
2. `mCPBA` converts the double bond to an epoxide. The two branches show
   attack from the two faces. The original stereocenter stays fixed.
3. `RMgX then aqueous workup (epoxide)` uses `C[Mg]Br` to add methyl at the
   terminal carbon. Assume the epoxide has been isolated and dried first.
   A brief mild workup protonates the alkoxide while the TBS ether survives.
4. `TBAF` supplies fluoride to remove the silicon group. The original OH
   returns. Try `CC[Mg]Br` in step 3 to add ethyl instead.

The two products differ at the new alcohol center. Neither branch is assigned
a higher yield. To inspect arrows for the opening, use the epoxide from step
2 in **Reactions** with **Typed reagent** `MeMgBr then water`.

### Carry one product forward after a workup

Choose **Ester → isolated acid → amide**, then **Load sequence → Run sequence**.

1. `NaOH then HCl` in water hydrolyzes ethyl butanoate and acidifies the
   carboxylate. The first card shows butanoic acid and ethanol together.
2. **Isolate and dry** selects `CCCC(=O)O` in **Isolate SMILES**. Separation
   and drying are assumptions. Both original products remain in the history.
3. `SOCl2/acid` converts the isolated acid to butanoyl chloride. Try changing
   the solvent to water: the sequence stops because water reacts with the
   reagent and can hydrolyze the acid chloride.
4. Methylamine (`CN`) replaces chloride to form N-methylbutanamide.

To try a different mixture, copy one neutral organic product from the
preceding card. The structure must match that branch, including isotope
labels and stereochemistry. **Isolate and dry** cannot convert a salt into
an acid. Supply acidification as part of the hydrolysis step.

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
Multiple coproducts stay together until you select one with **Isolate and dry**. A stopped
branch explains the unsupported step. Raise **Branch limit** (up to 32)
if the simulator reports omitted candidates.

### Developer example (private helper)

```python
from organic_chemistry_toolkit._sequence_engine import _simulate_sequence

result = _simulate_sequence("CCO", ["PCC", "CH3MgBr", "H3O+"])
for step in result["branches"][0]["history"]:
    print(step["kind"], step["products"], step["charges"])
```
