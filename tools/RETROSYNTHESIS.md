# Retrosynthesis in Organic Chemistry Toolkit 1.7.1

Run `%pip install -U "organic-chemistry-toolkit[dashboard]>=1.7.1"` in Jupyter,
then restart the kernel. The drawing editor and AI integrations have separate setup steps below.

```python
import organic_chemistry_toolkit as octk

octk.dashboard("Retrosynthesis")
```

## Solve a synthesis puzzle

Click **Solve puzzle → Run tool**. You can also find `solve_synthesis_puzzle`
under **CHMC42 → 28 · Retrosynthesis and route analysis**. Try this question:
how can bromoethane become propanoic acid if the last arrow is nitrile hydrolysis?

```python
import organic_chemistry_toolkit as octk

p = octk.solve_synthesis_puzzle(
    ["CCBr", "?", "CCC(=O)O"],
    ["?", "nitrile hydrolysis"],
    choices=["NaCN", "NaOH"],
)
print(p["status"], p["answers"])
print(p["steps"][["step", "reagent", "product", "rank", "reason"]])
```

The carbon count increases from two to three. Cyanide supplies the new carbon
in `CCC#N`, which becomes the acid carbon on hydrolysis. Hydroxide gives ethanol
instead. Try removing `NaCN` to see where the sequence stops.

- **structures**: enter each compound in order, including the start and end.
  Use `"?"` for any blank, including the product. A clue like `"formula:C2H4O"`
  checks the molecular formula in RDKit's element order. A specified SMILES
  must match exactly after canonicalization, including stereochemistry.
- **reagents**: enter one reagent or exact template name per arrow. For `"?"`
  the solver tries the **choices** list, or all compatible reagent profiles
  if you enter `[]`. Use `octk.reagent_reference()` to see the profile names.
- **starts**: for an unknown first structure, supply candidate SMILES.
- **partners**: for a two-input step, supply the second structure. Use `None`
  for other arrows, as in the example below.

```python
p = octk.solve_synthesis_puzzle(
    ["?", "formula:C2H4O", "CC(O)CC"], ["PCC", "Grignard"],
    starts=["CCCO", "CCO"], partners=[None, "CC[Mg]Br"],
)
print(p["answers"])
```

Each answer follows a single chain of up to 20 arrows. The dashboard draws
the first three chains. `product` is the structure followed to the next arrow;
`products` includes any co-products reported by the model. A reagent profile
can represent several operations including workup. Named templates test the
transformation directly, without all the competing pathways of a profile.

Try `["CC=O", "CCO"]`, `["?"]` and choices `["NaBH4", "LiAlH4"]`.
Both fit. Answers are listed in search order, not preference order.
`one match` means one solution within these clues and models. Check `limited`
and `notes`: incomplete predictions are skipped, and **max_checks** (default
500, maximum 5000) and **top** (default 10, maximum 100) bound the search.
For a branched synthesis with no fixed arrow sequence, use **Compare routes**.

## Trace a carbon–carbon bond

Choose **Compare routes**, enter `CC(O)CC` as Target and `CC=O; CC[Mg]Br` as
stock. Set Total steps to 1, check **Only from stock**, then run the comparison.
In each drawing, blue and orange track carbons from the two inputs to the forward
product. Grey marks atoms supplied by the reaction template. Colours start over
at each step. Try the same calculation in a notebook:

```python
result = octk.plan_retrosynthesis(
    "CC(O)CC", ["CC=O", "CC[Mg]Br"], max_steps=1, stock_only=True
)
print(result["steps"][["inputs", "forward_product", "carbon_origins", "new_cc_bonds"]])
```

`carbon_origins` maps each carbon index in `forward_product` to an
`(input number, atom index)` pair in `inputs`. All indices start at zero.
`None` means template-supplied; an empty mapping provides no trace.
`new_cc_bonds` lists connections between traced carbons that were not
neighbours before the reaction. A double bond becoming a single bond does
not count. These are template assignments; equivalent atoms can be ambiguous.

## Compare skeletons, then build a route

Choose **Skeletons and cuts**. Keep `CC(O)CC` and change stock to `CC=O; CCBr`.
Select **Analyse cuts**. The numbered drawing uses the canonical target order.
The carbon graph treats all carbon–carbon bonds as single and removes other atoms.
`pieces` counts connected components, `cycles` counts independent cycles and
`branch_points` counts carbons with three or more carbon neighbours.
For example, a straight chain and a branched isomer can have the same carbon
count but different graphs. `CCBr` resembles the required Grignard fragment;
the planner still has to make that reagent.

The cuts table lists one-step proposals that reproduced the target or left
stereochemistry unresolved. Check `check` and `forward_product`. The `cuts`
indices apply to that forward product. Within a stereo tier, inputs with no
stock skeleton match are deprioritized, followed by those with skeleton-only
matches. The planner then considers selectivity, C–C cuts, fragment sizes and
competing products. A blank cut list can indicate a change in functional
group or an untraced carbon, not necessarily a failed reaction.

Switch to **Compare routes** and load **Trace a carbon bond**. Check **Trace
all target carbon to stock**. Expand a route to see how the building blocks
combine. The Python equivalent:

```python
plan = octk.plan_retrosynthesis(
    "CC(O)CC", ["CC=O", "CCBr"], max_steps=2, search="guided",
    forward_depth=1, carbon_stock=True, show=False
)
print(plan["skeletons"])
print(plan["disconnections"].head())
print(plan["steps"].query("route == 1")[["reaction", "product", "route_origins"]])
```

`route_origins` follows each carbon back to a starting SMILES and its atom
index, or to a template step (steps start at 1). Repeated copies of the same
stock are indistinguishable. A missing trace or unresolved intermediate can
prevent certification. **Only from stock** requires all structural inputs but
allows reagent-derived carbons. `carbon_stock=True` also requires a complete
stock trace for final carbons. It permits temporary masks that are removed.
For example, `CCBr` can give `CCC#N` by cyanide substitution in the default
model, but cyanide supplies a carbon, so the stricter mode rejects it.

## Check stereochemistry before accepting a route

In **Compare routes**, load **Recover dienophile geometry**. Leave
**Require exact stereo** on. A reverse Diels–Alder cut can reconstruct
the geometry of the dienophile when both corresponding centres are specified
on the product. The toolkit tries both geometries and replays each forward.
For example, the trans product below matches E-but-2-ene, not Z-but-2-ene.

```python
import organic_chemistry_toolkit as octk

stock = ["C=CC=C", "C/C=C/C"]
exact = octk.plan_retrosynthesis(
    "C[C@H]1CC=CC[C@@H]1C", stock, max_steps=1, forward_depth=0,
    stock_only=True, show=False,
)
print(exact["steps"][["inputs", "check", "forward_product"]])
```

If the question leaves the product stereochemistry open, check **Allow extra
final stereo**. This lets the last arrow show a more specific product. It
does not excuse a missing or opposite configuration, or a mismatch earlier
in the chain. The planner labels these results `target_variant`, ranks them
after exact matches with equal unresolved counts and keeps the actual drawing.
For this example leave **Forward levels** at 1 to try the explicit stock alkene.

```python
review = octk.plan_retrosynthesis(
    "CC1CC=CCC1C", stock, max_steps=1, stock_only=True,
    allow_target_variants=True, show=False,
)
print(review["status"])
print(review["steps"][["product", "forward_product", "stereo_scope"]])
```

The displayed product is one candidate, not evidence of a favored face or
enantiomer. `alternatives` counts other predicted product sets. Check the
`review` column for possible competing reactions. For example a double
Friedel–Crafts ring closure can compete with elimination or rearrangement.
Unchecking **Require exact stereo** separately enables broader review of
unresolved proposals; keep it checked when the question specifies a configuration.

### Check the diene too

Load **Recover both alkene partners** and keep **Forward levels** at 0.
The two ends of the diene become ring centres. If both configurations are
given, the planner tries E/Z combinations on the reconstructed diene and
checks them together with the dienophile. A relative configuration can fit
more than one diene. The model does not establish that every matching diene
can readily adopt the required s-cis conformation.

```python
target = "C[C@@H]1[C@@H](C)[C@@H](C)C=C[C@H]1C"
for diene in ("C/C=C/C=C/C", r"C/C=C/C=C\C"):
    route = octk.plan_retrosynthesis(
        target, [diene, "C/C=C/C"], max_steps=1, forward_depth=0,
        stock_only=True, show=False,
    )
    print(diene, route["status"])
```

Only the first inventory matches. A slash specifies the direction of a
bond in SMILES. The `r` prefix keeps Python from interpreting the backslash.
For a different reason a cut can fail, see the [aromatic junction review](../benchmarks/chemistry_steps/README.md#problem-3-ring-junction-review).

### Moving a double bond versus predicting its geometry

In **Compare routes**, load **Move a terminal double bond**. The starting
material is pent-1-ene; the target is (E)-pent-2-ene. The migration model
moves a terminal double bond one position inward. Both geometries are
possible products. A route to one of them does not guarantee a pure sample.

```python
import organic_chemistry_toolkit as octk

shift = octk.reaction_outcomes("C=CCCC", "terminal alkene isomerization")
print(shift["outcomes"])        # both (E)- and (Z)-pent-2-ene
print(shift["major_outcomes"])  # no preference assigned
```

Now try **Predict reaction** with `NaOEt`, `CC(Br)CC` and 80 °C.
The elimination model favors the internal double bond over the terminal
one. That addresses *position*. The `geometry_options` column shows E and
Z drawings for the internal product, without selecting either one. These
illustrations do not count as exact predictions or feed the route search.

```python
result = octk.predict_reaction("CC(Br)CC", "NaOEt", temperature=80)
print(result["candidates"][["rank", "products", "geometry_options"]])
```

Check **Compare stereochemistry** to replay both geometries separately.
Rotation can place either hydrogen on the adjacent CH₂ opposite bromine.
The internal alkene is still preferred, but the model cannot pick one
geometry. If the starting configurations fix the anti elimination, this
option does not add the opposite geometry.

```python
result = octk.predict_reaction("CC(Br)CC", "NaOEt", temperature=80,
                               enumerate_faces=True)
print(result["favored_groups"])  # Both internal alkene geometries
print(result["favored"])         # None: no single winner
```

## Choose a search order

- **guided** (default): prioritize molecules reachable from inventory and
  those with similar carbon skeletons. Give a coupling branch credit for
  each distinct structural input it has already matched to stock.
- **astar**: prioritize the accumulated route penalty plus one step per
  distinct unsolved molecule. Use skeleton proximity to break ties.
- **breadth**: expand partial routes in order of steps already used.
- **hybrid** (experimental): combine guided search with graph-model hints
  about which product bonds to disconnect. In **Search limits & strategy**
  choose **hybrid** after loading the exercise. Compare against **guided**
  with the same inventory and limits. The local model only orders forward
  matches. `product_bond_edits` records mapped bonds formed or changed,
  indexed in the actual forward product. No score is applied to unmapped
  bonds or products with more than 72 atoms.
- **learned** (experimental): adjust guided order with a small local model.
  It compares a missing precursor with the most similar stock fingerprint
  and estimates the distance in synthetic steps. Similarity never supplies
  a missing reactant. No separate AI installation or network is needed.
  Load an example before selecting this option; loading resets the order
  to **guided**.

Expand **Search limits & strategy**.
Choose **Stop at first exact stock match** for one route without comparing
alternatives. In Python set `first_match=True`. Supply inventory, keep
strict stereo on and leave target variants off. The search still checks
required starting materials, intermediates and exclusions. **Trace all
target carbon to stock** remains a separate requirement. Turn first match
off to compare lengths, selectivity or alternative cuts.

**Forward levels** sets the depth of a small forward search using selected
transformations. Set it to 0 for reverse-only search, 1 for immediate stock
products, or 2 for another layer. The forward side spends at most a quarter
of the node budget, capped at 24 expansions. Level two can combine two
first-level products or use a stock molecule in either reactant position.
Both directions share the total budget. A meeting
means the same structure appeared on both sides; the full route must still
replay. Try **Meet at a primary alcohol** and compare levels 0 and 1.

**Compare routes** allows 1–20 total steps across all branches, up to 500
expansions and up to 20 partial-route signatures per allowed expansion. A
shared intermediate is prepared once and can supply multiple branches;
quantities aren't checked. If `limited` is true the search was truncated.
Even a completed search covers only the modelled reactions. No search order
guarantees an experimentally preferred or globally optimal synthesis.

Read `steps.cautions` before choosing a plan. For example, making a side
chain first can avoid a Friedel–Crafts step on a deactivated haloarene.
The planner uses fewer cautions to break otherwise equal ties. These checks
cover selected patterns, so an empty list is not evidence of feasibility.

## Autonomous synthesis in V1.6.0

In **Retro → Compare routes**, load
**Share an intermediate** and run it. Read `steps.depends_on` as earlier
step numbers within that route. `stage` is one plus the latest parent
stage, starting at one. `routes.joins` lists steps using at least two
distinct preparations. A join may reuse an earlier intermediate.

Try two independent branches instead:

```python
import organic_chemistry_toolkit as octk

r = octk.plan_retrosynthesis(
    "CCC(=O)NCC", ["C=CC(=O)OC", "CCBr"], max_steps=3, max_nodes=90,
    forward_depth=2, carbon_stock=True, show=False,
)
print(r["routes"][["steps", "longest_branch", "joins"]])
print(r["steps"][["stage", "reaction", "depends_on", "route_origins"]])
```

The alkene is hydrogenated on one branch and the halide becomes an amine
on another. Ester aminolysis joins them. The longest branch is two steps,
but the total is three. A two-step budget therefore fails. A structural
match does not settle practical issues such as overalkylation.

**Control allowed chemistry.** In Python pass `exclude=["ester aminolysis"]`
to forbid that named template, including in AI-assisted plans. Use exact
names from `octk.list_reactions()`. Different templates can model related
chemistry. In the dashboard separate names by semicolons. `avoid_minor=True`
excludes steps labeled `minor` or `alternative`, not every unranked step.

**Trace a ring.** A malonate can supply an acid carbon and its neighbor.
In this example four more carbons close the five-membered ring. One ester
group is ultimately lost. Two hydrolyses count as separate template steps.

```python
r = octk.plan_retrosynthesis(
    "O=C(O)C1CCCC1", ["CCOC(=O)CC(=O)OCC", "BrCCCCCl"],
    max_steps=5, max_nodes=90, carbon_stock=True, show=False,
)
print(r["steps"].query("route == 1")[["reaction", "product"]])
```

**Check an AI proposal.** In `ai_review`, `source` distinguishes proposals,
`connected` checks order and whether all arrows contribute, `required_stock`
lists leaves and `missing_stock` compares them to your list. `exact_stock`
checks those structures, while `all_steps_replayed` checks the chemistry.
Read `proposal_status` for the combined result. A proposal can supply
individually verified suggestions even if another step lacks a replay.
Disconnected routes provide none. Use `routes` for plans that passed your
search constraints. A ZINC entry never adds a material to your inventory.

**Interpret a puzzle.** `inferences` uses one-based positions within
`structures` and `reagents` separately. Only complete chains contribute
answers. `checks` counts distinct prediction calls; identical calls can
be reused. A limited search cannot establish a unique answer.

## Try the expanded chemistry

```python
print(octk.reagent_reference("MnO2"))
print(octk.predict_reaction("C=CCO", "MnO2")["candidates"])
print(octk.reaction_outcomes("CC(=O)CCC(C)=O", "Paal-Knorr furan")["outcomes"])
print(octk.reaction_outcomes("CC(=O)N(C)OC", "Weinreb Grignard addition", "CC[Mg]Br")["outcomes"])
```

In the dashboard's **Index**, select `predict_reaction` to change the reagent
and substrate or `reaction_outcomes` to edit the template and partner. The
**Protect during ester reduction** preset illustrates why a direct strong
hydride reduction can fail: the aldehyde also reacts. The planner masks it as
an acetal, reduces the ester and then restores the aldehyde.

## Draw and name a molecule

Choose **Draw & name** from any dashboard, or run:

```python
import organic_chemistry_toolkit as octk
octk.dashboard("Workspace")
```

1. Draw in the local editor, then click **Use drawing**. Check the preview
   below it, especially wedges and double bonds. Changes on the canvas only
   reach the workspace when you click **Use drawing**.
2. Click **Name structure**. Try the preloaded aspirin first. You can also
   paste `CC(C)O` into **Active SMILES** and name it without the editor.
   **Load into editor** replaces the canvas with the active molecule.
3. The offline library recognizes 864 structures, including straight-chain
   series, common aromatics and selected R/S and E/Z isomers. It is a lookup,
   not a general IUPAC name generator. For other structures, select **Try
   PubChem if unknown** and click **Name structure** again. This sends an
   InChIKey to PubChem. Only a returned isomeric structure matching your
   drawing is accepted. PubChem's title can differ from its systematic name.
   Unmatched structures still show their formula, molar mass and SMILES.
4. **Save structure** keeps the molecule in this dashboard. Enable **Settings →
   Remember on this computer** to keep it across restarts.
   Choose it in **Saved structures** and click **Recall** to reuse
   it. Download the active structure as a `.mol` file for longer storage.
   The download regenerates coordinates, not the original page layout.
5. Choose **Send to**, then **Send structure**. For example, send an alcohol
   to **Synthesis · Starting material**, then return to **Draw & name** and
   send a ketone to **Synthesis · Target**. For **Puzzle · Structure**, count
   the start as position 1. When sending a prediction partner, select a
   two-input reagent such as Grignard in **Predict reaction** first.

```python
print(octk.structure_name("CC[C@H](C)O")["name"])  # (2S)-butan-2-ol
print(octk.structure_name("C/C=C/C")["name"])     # (2E)-but-2-ene
print(octk.structure_name("Cn1c(=O)c2c(ncn2C)n(C)c1=O", online=True))
```

`structure_name` also accepts an RDKit molecule or Molfile **text**. Use
`Path("structure.mol").read_text()` after `from pathlib import Path`.

## Draw a target locally

Restart the notebook kernel after installing or updating the editor,
then run the dashboard. Opening **Draw & name** or **Draw
target** starts the editor automatically. No extra terminal is needed.
The local kernel serves the three editor files on an available loopback
port shared by its widgets. Shutting down the kernel stops it. Use a browser
on the same computer as the kernel.

Choose **Draw target**, edit the structure and select **Use drawing** to
update Target. To start from a different target, close and reopen the drawing.
The editor sends SMILES and a Molfile; the planner reads SMILES.
After restarting the kernel, rerun the dashboard cell to reconnect the editor.

The 1.11 package includes a prebuilt editor. The 1.10.0 wheel
requires the separate assets; see [the repair steps](../README.md#draw--name-shows-a-preview-but-no-drawing-canvas).
To rebuild from source on Windows, install `anywidget` in the dashboard
kernel, install Node.js (tested with 26), then run from the checkout:

```powershell
New-Item -ItemType Directory -Force "$HOME/ketcher-dev"
Copy-Item tools/editor/package.json "$HOME/ketcher-dev/"
npm.cmd install --prefix "$HOME/ketcher-dev" --legacy-peer-deps
node tools/editor/build.cjs "$HOME/ketcher-dev"
```

Maintainers: `python tools/bundle_editor.py "$HOME/ketcher-dev"` builds
the portable archive including third-party notices. The packaged archive
takes precedence over a separate build.

## Optional AI proposals

In **Compare routes**, check **Use local AI suggestions** to combine the
toolkit's search with independently checked steps from up to ten local
AiZynthFinder proposals. The model may suggest a useful intermediate even
when its full route cannot be verified. Each accepted step must reproduce
the exact product from the proposed inputs using a toolkit forward template.
Your step limit and inventory still apply. The AI worker has a separate
search budget, and missing models leave the regular planner available.

```python
result = octk.plan_retrosynthesis(
    "CC(=O)Oc1ccccc1C(=O)O", ["O=C(O)c1ccccc1O", "CC(=O)OC(C)=O"],
    max_steps=1, ai_assist=True, carbon_stock=True, show=False,
)
print(result["ai_review"])
print(result["routes"])
print(result["notes"])
```

`ai_review` uses the AI's own route numbers. `matching_templates` lists
all exact replays, not a claim about which reagents the AI intended.
`all_steps_replayed` checks every arrow but does not test your inventory.
The planner's `routes` and `steps` tables are numbered separately.
`ai_supported_steps` counts matching arrows, even when the toolkit also
found them independently. `comparison` explains the first ranking difference
from route 1. Read `review` for competition and compatibility cautions.
AI support never increases a route's chemical ranking.

Select **AI proposals · ZINC stock** and enter `CC(=O)Oc1ccccc1C(=O)O`
for aspirin. **AI search** uses a separate Python process, a ZINC snapshot
and a short search (eight iterations, 15-second search budget plus startup).
The number of routes can vary. The worker searches ZINC; enter an inventory
to compare the proposal leaves with it after the search. Clear the stock
box to leave that check unspecified.
`exact_replay` names a toolkit transformation only when the proposed inputs
and product have an exact structural replay. `unverified` means the toolkit
could not confirm that step. Neither label establishes yield or availability.

The optional worker expects Python 3.11 in `~/.venv-retro`, AiZynthFinder
4.4.1, NumPy below 2 and PyArrow 20.0.0. With that environment active,
use `download_public_data` with `~/.octk/aizynthfinder` (expand `~` to your
home path) to create `config.yml` and the six files. The [ONNX policies](https://doi.org/10.5281/zenodo.7797465)
and [USPTO templates](https://doi.org/10.5281/zenodo.7341155) are CC BY 4.0;
the [ZINC stock](https://ndownloader.figshare.com/files/23086469) is separate.
Resources stay outside the package. The standard planner works without them.
