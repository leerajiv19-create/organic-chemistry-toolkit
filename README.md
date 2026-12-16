# Organic Chemistry Toolkit

[![PyPI](https://img.shields.io/pypi/v/organic-chemistry-toolkit)](https://pypi.org/project/organic-chemistry-toolkit/)
[![Python](https://img.shields.io/pypi/pyversions/organic-chemistry-toolkit)](https://pypi.org/project/organic-chemistry-toolkit/)
[![Tests](https://github.com/leerajiv19-create/organic-chemistry-toolkit/actions/workflows/tests.yml/badge.svg)](https://github.com/leerajiv19-create/organic-chemistry-toolkit/actions/workflows/tests.yml)

Explore organic reactions, compare synthesis routes, interpret spectra and plan
lab calculations in Python or Jupyter. The CHMC42 dashboard groups revision tools
by topic. Predictions are teaching models: check conditions, competing products
and stereochemistry against experimental evidence.

Open the [retrosynthesis notebook](https://github.com/leerajiv19-create/organic-chemistry-toolkit/blob/v1.10.0/examples/Retrosynthesis.ipynb),
[step-by-step setup](https://github.com/leerajiv19-create/organic-chemistry-toolkit/blob/v1.10.0/tools/RETROSYNTHESIS.md) or
[1.10.0 PDF guide](https://github.com/leerajiv19-create/organic-chemistry-toolkit/blob/v1.10.0/Organic_Chemistry_Toolkit_V1.10.0_Guide.pdf).

**New in 1.10.0:** [Read spectrum images](#from-a-spectrum-image-to-an-unknown)
and [compare coupling routes and competing products](#coupling-partners-and-competing-products).
Try **Solve puzzle → Run tool** to [fill a missing reagent and intermediate](tools/RETROSYNTHESIS.md#solve-a-synthesis-puzzle).
For [drawing and structure naming](tools/RETROSYNTHESIS.md#draw-and-name-a-molecule),
open `octk.dashboard("Workspace")` and choose **Use drawing → Name structure**.
The local editor starts automatically after its one-time build. In **Compare routes**,
you can also [include verified AI suggestions](tools/RETROSYNTHESIS.md#optional-ai-proposals).
Load **Recover dienophile geometry** to [work backwards from a trans cycloadduct](tools/RETROSYNTHESIS.md#check-stereochemistry-before-accepting-a-route).
Try **Move a terminal double bond** to [compare double-bond position and E/Z geometry](tools/RETROSYNTHESIS.md#moving-a-double-bond-versus-predicting-its-geometry).
The [Chemistry Steps report](benchmarks/chemistry_steps/README.md) separates exact matches from
candidate products that specify more stereochemistry than the question.

**Updated in 1.7.1:** [Try the NMR and reaction examples](#worked-examples-for-171),
[save a drawing project](#dashboard-tour) or inspect the
[experimental comparisons](https://github.com/leerajiv19-create/organic-chemistry-toolkit/blob/v1.7.1/benchmarks/v170/README.md).

**New in 1.6.0:** [Dashboard tour](#dashboard-tour), [autonomous synthesis examples](#autonomous-synthesis)
and [before/after benchmarks](benchmarks/phase5/README.md).

## Install from PyPI

Use Python 3.11 or later on Windows, macOS or Linux. In a terminal, run:

```sh
python -m pip install --upgrade "organic-chemistry-toolkit[dashboard]"
```

In Jupyter, use `%pip install --upgrade "organic-chemistry-toolkit[dashboard]"`
in a cell. Restart the kernel after installation or updates.
Use `[all]` for the dashboard and PySCF, `[quantum]` for PySCF and 3D visualization,
or omit the brackets for core tools. PySCF requires a compatible platform build.

**Windows:** If Application Control blocks `rdFMCS.pyd`, upgrade to 1.8.1
or later and restart the kernel. Only `common_structure` and
`structure_difference` need that extension. They remain unavailable while
it is blocked; the dashboard can start without it.

## First use

```python
import organic_chemistry_toolkit as octk

print(octk.__version__)
print(octk.reaction_outcomes("CC=C", "alkene hydrogenation")["outcomes"])
print(octk.tool_index("nmr", examples=True))
```

In Jupyter, run `octk.dashboard("CHMC42")` as the last line of a cell.
Choose a topic, select a function and click **Run tool**. For the complete
catalogue, use `octk.dashboard("Index")`. The Index shows examples with bare
function names; prefix toolkit functions with `octk.` when using this import style.
SMILES work offline. PubChem names and CIDs require a connection.

Try `octk.course_checks()` for practice checks or open the
[starter notebook](https://github.com/leerajiv19-create/organic-chemistry-toolkit/blob/main/examples/Toolkit_Starter.ipynb).

## Dashboard tour

**New in 1.8.0:** Restart the notebook kernel, open
`octk.dashboard("Spectroscopy")` and choose **Coupled CH₂ → Simulate fragment**.
Change **Field (MHz)** from 100 to 600 and rerun. A and B are two different
hydrogens on the same carbon. X is a proton on the neighboring carbon.
The three input positions stay fixed in ppm; coupling spacings in ppm
change with field. Use **Export HTML** to save the parameters and plot.
See the [experimental example and assumptions](benchmarks/v180/README.md).
To simulate a fitted system instead, enter a local GISSMO `spin_simulation.xml`
path. A single, unsplit 1–8 proton matrix replaces the A/B/X inputs.

**PubChem spectra** (online): enter `Ethanol` or its CID `702` and click **Fetch
and plot**. Select a different record and run again to compare solvents.
The plot uses the reported peak list. Heights are not proton counts;
positions without intensities use equal sticks. MS lists show only the
reported top peaks. See the source and conditions above the graph.
Check **Compare 1D NMR with prediction** for a mirror plot using the same CID.
The comparison uses individual lines; a multiplet can supply several lines.

**Overlay** (offline with SMILES): try `CCO`, **1H**, `1.17, 3.64` and
**Compare positions**. Estimates appear above the axis and observations below.
Set **Highlight row** to `1` and run again to see the corresponding atoms.
Change the tolerance to see which positions stay paired. Exchangeable protons
are shown but left unpaired. The mean distance covers paired positions only;
these provisional matches do not establish experimental assignments.
For optional environment estimates load a [local shift model](benchmarks/v180/README.md)
or leave the JSON field empty for the standard rules. A local model may show
two different positions for a CH₂ group. It cannot label which H is which.

Choose **IR** or **EI** and enter bands in cm⁻¹ or peaks in m/z. Alternatively
leave positions blank and enter a local plain JCAMP-DX file (IR `XYDATA`
or EI `PEAK TABLE`). Check identity, phase and ionization. IR uses a 5%
prominence threshold; EI shows possible nominal ions, not predicted abundance.
After **Run synthesis**, select a **Product or intermediate** and click
**Predict spectra** to open Overlay with that structure.

On panels with **Export HTML**, run the calculation first, then click the
button and open the file link. The report saves the result, including
tables and figures. Choose the route comparison or quiz question you want
before exporting: the report captures the current selection. Interactive
3D views require internet access for 3Dmol.js and a WebGL-capable browser.
For a PDF, open the downloaded report in a browser, click **Print / Save PDF**
and choose **Save as PDF**. Check the preview for wide tables. A PDF cannot
rotate a 3D model.

In **Draw & name**, choose **Use drawing** to update the active structure.
**Save structure** adds it to your library. Expand **Structure projects**,
add notes, then **Save project → Download project (.json)**. **Open file**
accepts that JSON or a single `.mol` drawing. Opening a project merges
the library and replaces your active molecule and notes. It does not store
exam answers, calculations or the editor layout.

### Worked examples for 1.7.1

Try ethanol (`CCO`) in **Spectra → Predict from structure**. The CH₂ quartet sits
near the unsplit OH in the illustration. Rapid exchange is the default;
if coupling is resolved, use **Tool index → predict_h_nmr**. Enter `CCO`
and `[(0,1,7),(1,2,5)]` in **couplings**, leaving **equal_j** off.
The two spacings in the CH₂ expansion now use your J values. The **¹³C NMR ·
drawing + shifts** option shows two carbon environments. Plotted positions
are estimates, not measured shifts.

**Aromatic example:** In **Spectra → Predict
from structure**, choose **¹H NMR · drawing + shifts** and enter
`c1ccc2c(c1)Oc1ccccc1O2`. The overview counts two sets of four hydrogens.
The trace below shows how coupling can change line spacing and intensity.
It treats the two rings independently at 400 MHz, with illustrative
ortho/meta/para couplings of 8, 2 and 0.5 Hz. This is a simulation, not an
experimental spectrum. Supplied couplings take priority over this model.

Supported benzene rings use rounded substituent corrections relative to
7.36 ppm, following the [additive approach discussed by UW–Madison](https://www2.chem.wisc.edu/deptfiles/OrgLab/handouts/Estimating%20the%201H%20shifts%20of%20aryl%20H-atoms.pdf).
An aryloxy group is approximated as alkoxy. Other sites, including fused
aromatic systems such as naphthalene and heteroaromatics, use range midpoints.
When estimates coincide, check the contributions in the label and table:
overlap does not establish chemical equivalence.

Run `python benchmarks/synthesis_nmr.py` to stress-test the plots with
generated synthesis intermediates, products and archived targets. The
audit checks atom counts, integration and label placement, and reports
unplaced nuclei separately. It does not score experimental accuracy.

```python
import organic_chemistry_toolkit as octk

# Illustrative slow exchange: CH₂ couples to CH₃ and OH.
print(octk.predict_h_nmr("CCO", couplings=[(0, 1, 7), (1, 2, 5)]))

# Change solvent to water to compare halohydrin and haloether formation.
flow = octk.generate_mechanism("CC=C", "Br2", solvent="MeOH", show=False)
print(flow["steps"][["path", "action", "arrow_guide"]])

route = octk.plan_retrosynthesis("CO[C@@H](C)[C@@H](C)Br", ["C/C=C/C"],
                                max_steps=1, stock_only=True, show=False)
print(route["steps"][["inputs", "reaction", "check"]])
```

In **Reactions**, set **Reagent** to `Br2`, **Substrate** to `CC=C` and
**Solvent** to `MeOH`. Compare the two favored mirror images with halide
capture. The numbered arrows move electron pairs together within each step.
In **Compare routes**, load **Recover alkene from a bromoether**. Try
changing the stock to `C/C=C\C`: opposite geometry gives different relative
stereochemistry. Methanol supplies one carbon, so tracing **all** target
carbon to alkene stock excludes this route.

In a Jupyter cell with the dashboard extra installed, run:

```python
import organic_chemistry_toolkit as octk
octk.dashboard()
```

![Home screen in dark mode](https://raw.githubusercontent.com/leerajiv19-create/organic-chemistry-toolkit/v1.7.1/examples/dashboard-home.jpg)

**Menu** shows or hides navigation. It starts closed in narrow notebooks.
Type `ester` in **Find**, choose a match and press **Open**. **Index** still
has editable forms for all 189 functions. Use **Favorite** to pin the current
tool to Home. **Settings** switches between Light and Dark. Beginner mode
shows tips; Advanced opens **Search limits & strategy** in Retro. Both
modes use the same chemistry and scoring.

1. **Reactions:** Choose a reagent, click **Load example** and then
   **Predict reaction**. Select a product to inspect competing paths.
   **Show mechanisms** replays the supported paths; match path numbers
   to the product list. An unranked list does not imply an order of preference.
2. **Draw or recall:** In a structure field, open the picker. Use a saved
   structure or draw with [local Ketcher](tools/RETROSYNTHESIS.md#draw-a-target-locally)
   and click **Use drawing**. SMILES and offline name, formula and mass
   previews work without the editor. **Use as substrate** starts another
   reaction. **Save to library** keeps the selected product. The other
   buttons send it to **Workspace**, **3D** or the **Spectroscopy** candidate
   list. Check the formula and observed data before comparing a new candidate.
3. **Retro → Compare routes:** Choose **Share an intermediate**, load it and
   run the comparison. With **Draw routes** on, inspect the molecular tree.
   Choose a **Step** to check its conditions, carbon sources, bond changes
   and cautions. **Use structure** opens the selected drawing. For multiple
   solutions, enable **Compare two routes** and choose each route independently.
4. **Spectra → Compare unknowns:** Run the ester example. Choose an atom or
   assignment and compare supplied and estimated NMR peaks on the same scale.
   Predicted positions use estimated shifts. Select a **2D peak** for a
   correlation map. Clicks need `anywidget`; use the dropdowns for overlapping
   peaks or turn off **Enable plot and atom clicks** for static diagrams.
   In **Peak viewer**, zoom around a row. Purple steps sum entered H counts.
   J₁, J₂ and linewidth in Hz illustrate splitting, not fitted measurements.

**Saving between sessions:** By default, state lasts for one dashboard.
Enable **Settings → Remember on this computer** to save favorites, recent tools,
saved structures, settings and completed exam progress in
`~/.octk/dashboard.json` on the kernel computer. Active sessions and raw
answers are not restored. Turning it off deletes the profile file and keeps
your current session. Use one dashboard at a time for saved progress.

## Course hubs

Open one dashboard and switch courses with the
book buttons in **Menu**. Each topic has a principle, a worked example,
a review question and a link to that course's exam bank.

```python
import organic_chemistry_toolkit as octk
octk.dashboard("CHMB41")  # or "CHMB42" or "CHMC42"
```

| Course | Where to start |
| --- | --- |
| CHMB41 · 23 examples | Chapters 1–10 and final review. Try **9 · Substitution and elimination** and compare the SN2 and E2 candidates. |
| CHMB42 · 27 examples | Lectures 1–11 and midterm review. Try **Midterm review · Spectral unknowns → 2013 Q11**. Predict how many distinct ethyl groups the spectrum shows. |
| CHMC42 | Choose a course topic and function, or use **Practice → CHMC42** for a scored quiz. |

For CHMB41 and CHMB42, choose **Course topic → Example → Run tool**.
Open **Check your reasoning** for an explanation of the original example.
Change a field and rerun to compare, or click **Restore example**. Expand
**Python example** to copy the original call. These exercises work offline.

### Practice and timed exams

Run `octk.dashboard("Exams")` or click **Exams** beside the course buttons.
Choose CHMB41, CHMB42 or CHMC42, then filter by chapter and difficulty.
Each course has 12 original questions. **Start session** draws up to the
requested number without repeats.

- **Practice:** Try CHMC42 → chapter 28 → Intermediate. Fill in the missing
  intermediate. Use **Hint** if needed, then **Submit answer** for an explanation.
- **Structures:** Enter SMILES or click **Draw answer** in a kernel with the
  [local editor](tools/RETROSYNTHESIS.md#draw-a-target-locally). Click **Use drawing**
  before submitting. Equivalent SMILES are accepted; stereochemistry must match.
- **Timed exam:** Set minutes and submit each answer. Use **Question navigator**
  to jump between drafts and **Flag question** to keep the session open for review.
  Resubmit edits before finishing. **Focus mode** hides navigation. The clock
  continues across workspaces. Time expiry grades the set, including blanks.
- **Review:** Finish the session to update chapter scores. **Retry missed**
  starts untimed practice under the current filters. A correct retry removes the
  question from the retry list. **Review missed** shows solutions. Home counts
  distinct questions by latest result; cumulative topic scores count attempts.
  Matching connectivity with incorrect stereo earns feedback but no points.

## Compare carbon donors (1.5.0+)

In **Predict reaction**, select **Gilman** or **Grignard** first. This loads an
editable example. Set `substrate` to `CCC(=O)Cl` and `second` to the corresponding
partner below. Run each example to see why the products differ.

```python
import organic_chemistry_toolkit as octk

for reagent, partner in [("Gilman", "C[Cu-]C"), ("Grignard", "C[Mg]Br")]:
    result = octk.predict_reaction("CCC(=O)Cl", reagent, second=partner)
    print(reagent, result["candidates"][["products", "mechanism"]])
```

The cuprate gives a ketone. The Grignard profile assumes excess reagent:
the ketone reacts again, giving a tertiary alcohol after workup. Its `changes`
field includes the intermediate and two separate bond-change records.
With a nitrile, the ketone appears only during hydrolysis, after the reagent is quenched.

Try `Br2/hv` and `Cl2/hv` on `CC(C)C` to compare radical selectivity. The
model weighs the number of equivalent hydrogens against their reactivity.
These scores apply to simple alkanes and do not predict experimental yields.
See the [Chemistry Steps comparison](benchmarks/chemistry_steps/README.md).

## Plan a synthesis from a target (1.4.0+)

The dashboard shortcuts open **Plan routes**, **Predict reaction**,
**Generate mechanism** and **Solve spectra**. Each opens an editable Index form.
If the buttons are missing, check `octk.__version__`, restart the kernel and
rerun the dashboard cell. An old widget does not update itself.

### Try a guided example without writing code

1. Open **Retro** and set **Reverse search → Compare routes**.
2. Choose **Ester from two branches** and click **Load route example**.
3. Click **Compare routes**. Expand a route to see the inputs and product of each step.
4. Inspect **routes** for starting materials and **steps** for conditions and forward checks.
   Change **Total steps** from 3 to 2. With **Only from stock** enabled, two
   steps are insufficient for the preparations and final esterification.

In **Retro**, separate stock entries with semicolons (`CCBr; CC#N`).
In **Plan routes** or Python, use a list (`["CCBr", "CC#N"]`).
To suggest starting materials, leave stock empty and turn off **Only from stock**.

```python
import organic_chemistry_toolkit as octk

plan = octk.plan_retrosynthesis(
    "CCOC(C)=O", inventory=["CCBr", "CC#N"], max_steps=3, stock_only=True
)
print(plan["status"])
print(plan["routes"])
print(plan["steps"][["route", "step", "inputs", "reaction", "product", "check"]])
```

One route makes ethanol from bromoethane and acetic acid from acetonitrile,
then combines the two by esterification. Other routes may reuse a prepared
intermediate or use only part of the inventory. **Stock matched** refers to structural
inputs only. Reagents, workup materials and quantities are outside the inventory.

- **Ranking:** fewer unresolved steps first, then fewer missing materials when stock
  is supplied. The next comparison is total steps + 4 per minor step + 1 per step
  with competing products. Smaller is better. This is a teaching score, not a yield.
- **Stereo:** exact matches are required by default. Disable **Require exact stereo**
  to review unspecified configurations. Compare the required `product` with
  `forward_product`. Even an exact match can be one member of a mixture.
  When **Allow extra final stereo** is on, `target_stereoisomers` lists
  products of that last step which preserve your specified configurations
  and add others. Select one in **Structure**, click **Set exact target**
  and run **Compare routes** again. This keeps your stock and restores
  exact stereo checking.
- **Protection:** try **Protect an alcohol** or **Protect an aldehyde**. The planner
  tests a TBS ether before selected organometallic additions or a cyclic acetal
  before ketone reduction. Each extra step counts. Check compatibility independently.
- **Limits:** `top` limits displayed routes. `max_steps` counts all branches.
  `max_nodes` limits expanded structures, with a secondary cap of 20 times that
  many route combinations. `limited=True` flags a budget stop. No route means
  none found with the selected templates, settings and search budget.

### Autonomous synthesis

Open **Retro → Compare routes**. Select **Prepare the amine partner**,
click **Load route example**, then **Compare routes**. With **Forward
levels** set to 2 the planner can prepare the second partner before
joining it to the ester. Enter `ester aminolysis` under **Exclude templates**
and compare again. This excludes that exact template name, not all chemistry
that might give the same product.

```python
import organic_chemistry_toolkit as octk

plan = octk.plan_retrosynthesis(
    "CC(=O)NCC", ["CCOC(C)=O", "CCBr"], max_steps=2,
    forward_depth=2, carbon_stock=True, avoid_minor=True, show=False,
)
print(plan["status"], plan["limited"])
print(plan["steps"][["step", "reaction", "depends_on", "check"]])
```

### Coupling partners and competing products

In **Retro → Compare routes**, load **Couple an aryl iodide**. The planner
checks the iodine-bearing structure in your stock even when the reverse rule
suggests a bromide. Try **Prepare a boronate partner** to make an aryl
pinacol boronate (Bpin) before joining two rings. This route requires the
diboron reagent in stock. The toolkit can also model hydrolysis of an aryl
Bpin ester to its boronic acid.

```python
import organic_chemistry_toolkit as octk

plan = octk.plan_retrosynthesis(
    "COc1ccc(-c2ccccc2)cc1", ["COc1ccc(I)cc1", "OB(O)c1ccccc1"],
    max_steps=1, forward_depth=0, carbon_stock=True, show=False,
    prioritize_selectivity=True, review_competition=True,
)
print(plan["competition"][["reaction", "exact_match", "preference", "alternative_sets"]])
```

Under **Search limits & strategy**, **Review competing products** replays
each displayed step. Co-products form together; alternative sets represent
other possible outcomes. **Unranked** means there is no preference evidence.
**Prefer fewer competing steps** sorts the routes found by disfavored steps
and then steps with alternatives, after stereo and stock checks. This favors
routes with fewer *modeled* conflicts; missing alternatives can reflect
limited template coverage. It does not estimate yield.

### More examples

- **Share an intermediate** makes ethanol once, reserves some, and converts
  another portion to acetic acid. `uses` counts input slots; `stage` and
  `longest_branch` describe dependencies, not quantities or reaction times.
- **Mask before metal insertion** protects an aldehyde before preparing
  the organometallic partner. **Retain a ketone** uses a temporary ketal
  during ester reduction. Check the workup and competing sites.
- **Inspect a competing site** shows a possible but disfavored bromination.
  Turn on **Skip disfavored steps** to remove it. Unranked products remain
  eligible. `other_products` shows alternative outcomes of the same template.
- **Solve puzzle** now shows `inferences` for each blank. Here both
  reagents lead to the same intermediate, so only the reagent is ambiguous:

```python
puzzle = octk.solve_synthesis_puzzle(
    ["CC=O", "?", "CC(=O)O"], ["?", "Jones"], choices=["LiAlH4", "NaBH4"]
)
print(puzzle["inferences"])
```

For ring synthesis, carbon tracing and local AI review, see the
[worked examples](tools/RETROSYNTHESIS.md#autonomous-synthesis-in-v160).

## Draw mechanisms and investigate an unknown (1.4.0+)

```python
import organic_chemistry_toolkit as octk

flow = octk.generate_mechanism("CC(Br)CC", "NaOEt", temperature=80)
print(flow["steps"][["path", "action", "after", "verified"]])

fit = octk.solve_spectra(
    "C4H8O2",
    h_nmr=[(1.25, "triplet", 3), (2.05, "singlet", 3), (4.12, "quartet", 2)],
    c_nmr=[14, 21, 60, 171], ir=[1740], show=True,
)
print(fit["leaders"], fit["status"])
print(fit["assignments"])
```

Each path is an alternative. Follow the numbered arrows within one path.
The generator covers selected halide and sulfonate substitutions and eliminations,
polar HBr addition, tertiary alcohol substitution with HBr, acid hydration and
imine/enamine hydrolysis. Try `octk.generate_mechanism("CC=NC", "H3O+")`.
It checks atoms, charge, electrons
and the predicted product. These checks cannot establish a reaction rate.
Use `show=False` for tables alone.

In **Index → generate_mechanism**, select **NaCN** to load a locked
two-ring example. Compare the two paths. In the favored path cyanide attacks
carbon 10 from behind. The oxygen stays on carbon 9 and picks up a proton
during workup. Both new substituents point along the chair axis, one up
and one down (trans-diaxial). The attacked carbon inverts in space even
though its R/S label stays the same.

```python
ring = "C[C@@]12CCCC[C@H]1CC[C@@H]3[C@H]2O3"
flow = octk.generate_mechanism(ring, "NaCN", show=False)
print(flow["steps"][["path", "rank", "action", "verified"]])
```

Try `C[C@H]1[C@H](CC)O1` instead. Both opening paths can be verified,
but this flexible substrate has no locked chair to choose between them.
You can also use **NaN3** to follow azide attack.

### Follow a Wittig reaction

In **Index → predict_reaction**, select **Wittig** and run the example.
The two carbons that form the new double bond come from the aldehyde and
the ylide. This simple alkyl ylide usually favors Z under salt-free conditions.
To compare both drawings with a synthesis target, open **Index → reaction_outcomes**
and enter the same `name`, `reaction` and `second` shown here:

```python
ylide = "C[CH-][P+](c1ccccc1)(c1ccccc1)c1ccccc1"
step = octk.reaction_outcomes(name="CC=O", reaction="Wittig reaction", second=ylide)
print(step["outcomes"])
print(octk.predict_reaction("CC=O", "Wittig", second=ylide)["favored"])
```

`C/C=C/C` is E and `C/C=C\C` is Z. `CC=CC` leaves geometry open so you can
replay a target drawn without stereochemistry. It is not a third isomer.
Each product group includes phosphine oxide. For a guided route, use
`select={1: r"C/C=C\C"}` in `multistep_synthesis` to carry the Z alkene
into the next step. Selecting a drawing does not establish a preference.

### Interpret the example spectrum

The example spectrum favors ethyl acetate. Lower penalties mean fewer or
smaller mismatches. Automatic search covers acyclic C/H/O structures with
at most seven heavy atoms, two oxygens, one double bond and no O–O bond.
For two degrees of unsaturation, the toolkit searches up to six C/O atoms
(at most two oxygens): two double bonds, a triple bond, or a ring and a
double bond. Bicyclic structures are excluded. The toolkit also searches
saturated acyclic monoamines (up to six carbons), small neutral structures
with one trivalent N and at most one O (up to six heavy atoms for 0–1 degree
of unsaturation, five for two; no bicyclic structures or zwitterions),
haloalkanes (up to five carbons and three halogens), and one or two separate
benzene rings with up to four additional C/O atoms, at most two O and at
most one extra double bond. Check `scope`: the assumed ring systems exclude
other possible isomers. For other structures pass `candidates` as a list of SMILES.
Check `leaders` for ties and `assignments` for conflicting evidence.
Both tools have editable forms under Dashboard → Index.

### From a spectrum image to an unknown

Restart the notebook kernel and run `import organic_chemistry_toolkit as octk`
then `octk.dashboard("Spectroscopy")`. Try this offline example:

1. **Read image → Try carbon example → Extract peaks**. Check the markers
   against the drawing. Expect 171, 60, 21 and 14 ppm. Correct any positions
   in **Reviewed peaks**, then **Send to unknowns**. This starts a blank
   investigation unless you opt to keep other evidence.
2. Enter `88.05243` in **Neutral exact mass (Da)**. Click **Find CHNO formulas**
   then **Use formula** for C₄H₈O₂. Check the element limits and mass tolerance.
   An ion's m/z is not automatically the neutral mass.
3. Enter these **¹H peaks** (ppm, splitting, absolute proton count):

   ```text
   1.25 t 3
   2.05 s 3
   4.12 q 2
   ```

4. Click **Compare structures**. Ethyl acetate leads this bounded search:
   the triplet and quartet suggest an ethyl group, the downfield quartet
   suggests CH₂ bonded to oxygen, and the singlet fits an acetyl methyl.
   Read **Evidence and next checks** for conflicts and ways to distinguish
   alternatives. Ties and missing candidates can prevent identification.

For your own PNG, JPEG or PDF, select a page and **Preview file**. Choose
the image type and try **Read horizontal axis**. Check that the pink edges
line up with the reported ticks. On slightly distorted scans the reader
interpolates between recognized ticks. Editing a horizontal endpoint
switches back to two-point calibration. If needed, set both edges and tick values
manually, even if the numbers decrease to the right. Set the vertical crop
to isolate one linear plot and exclude labels. Leave the original image
intact so the reader can still inspect the numbers below the plot.
Use downward peaks for IR transmittance. If a faint printed curve breaks into
dots, try **Thin scanned IR trace** and check the positions against printed
labels. This bridges small gaps but can suppress narrow lines or pick up dust.
Changing calibration resets edits.
For faint or broken lines try **Ink contrast** around `75` (smaller values
retain fainter ink; `0` restores automatic detection). This can also pick
up text, so inspect the marked image. The horizontal reader only covers
the outermost recognized labels. Look for peaks beyond them.
To include those peaks on a straight scale, set the horizontal crop first,
check **Keep my horizontal crop**, then click **Read horizontal axis**.
Positions beyond the ticks are extrapolated (up to 20% of the axis span).

**IR units:** Choose the printed unit yourself. For a wavelength axis
select **µm** or **nm** and enter the tick values as printed. The reader
converts each position to cm⁻¹ after locating it. Near-IR peaks outside
400–4000 cm⁻¹ are available as CSV but do not transfer to mid-IR tools.
If tick spacing changes at 2000 cm⁻¹, read the two sections separately.
Keep the first list before changing the crop.
Check missed peaks, grid lines and solvent signals. EI positions go only
to **Overlay**. The reader does not interpret question text.

**¹H review:** After **Extract peaks**, choose the solvent, optionally
flag water, then click **Suggest groups**. Inspect the individual line
positions and printed relative areas. Nearby lines can belong to different
signals; try a smaller maximum gap if they merge. Printed brackets keep
their lines together, so turn off **Read printed integrals** to split a
bracket. Check an omitted group
to keep it when an analyte may overlap solvent. **Restore raw lines**
returns to the original detections.

If a known 2 H reference has area 1.92, set **Area per 1 H** to `0.96`.
Click **Use selected groups**. This replaces the draft, proposing integer
counts only within 0.2 H. With this scale a printed area of 2.30 remains
unresolved. `7.28 d ?` means the count needs review; `7.28 ? 2` means
the splitting is unknown. **Overlay** needs only positions; **Send to
unknowns** requires a positive count for each retained group. Verify
all counts and splitting against the original. Peak heights aren't areas.

In **Overlay**, click **Compare positions**, then choose a predicted line
or atom to highlight its partners. These are proposed assignments. Leave
the model path blank for rules, or use a [locally trained V2 JSON](benchmarks/v190/shifts.md)
and choose **V2 pooled** or a solvent. Check `method` for fallbacks. The
optional model improved average held-out errors but performed worse on the
small D₂O handbook example; CH₂ pairs have no stereospecific shift labels.

For setup issues use **Settings → Check installation** or, from a checkout,
`python tools/check_install.py` with your notebook interpreter. The optional
`--probe-fmcs` switch tests the extension in a separate process.

### Interactive spectroscopy

Restart your notebook kernel after updating. Open the **Spectra** tab or run:

```python
import organic_chemistry_toolkit as octk
octk.dashboard("Spectra")
```

1. In **Compare unknowns**, try the ester investigation. Click **Compare
   structures**. Select **Assignment** to highlight a peak and the proposed
   atoms. Switch **Inspect structure** to compare a runner-up. Lower penalties
   mean fewer discrepancies under the model, not higher measured probabilities.
2. Try **DEPT-135**. Remove `-` and compare again: both alcohols fit the
   65 ppm observation. Restore the minus sign to favor the CH₂ site in
   propan-1-ol. `+` means CH or CH₃, `0` means absent in DEPT, and `?` means
   you did not check. Keep **Allow partial NMR lists** on for this single peak.
3. For your own problem choose **Blank investigation**. Enter a formula for
   bounded search or paste candidate SMILES, one per line. For candidates
   with different formulas leave the formula blank. You can also send a
   drawing from **Draw → Spectroscopy · Add candidate**.
4. **Peak viewer** takes two pasted CSV or tab-separated columns: position
   and positive intensity. **Use peak list** replaces the chosen NMR or IR
   list. For ¹H use absolute proton integrals, not line heights. Edit `?` to
   enter known splitting. Re-enter cross-peaks after replacing an NMR list.
   MS is view-only here; the comparison field takes **neutral monoisotopic
   mass in Da**, not an adduct m/z. Switching spectra preserves separate
   inputs. The viewer does not extract peaks from images.
5. Use **Download assignments** for the displayed candidates or **Reproduce
   in Python** to save your inputs. **Predict this structure** opens the
   original structure-based tools, including DEPT, COSY, HSQC and HMBC.

**Seeing ¹H splitting:** Open **Spectra → Peak viewer → 1H**. Try the
ethyl acetate example. Enter `ppm,H count,splitting`, e.g. `1.25,3,t`.
The triplet has a 1:2:1 pattern and the quartet has a 1:3:3:1 pattern.
Choose **Highlight row → Plot peaks** to include that resolved signal
in the expanded views. Each expansion has its own vertical scale.
The example uses illustrative couplings of 7 Hz (and 2 Hz for compound
patterns like `dd`). Two-column rows have unknown splitting. **Use peak
list** carries known splitting into the comparison. For a structure, choose
**Predict from structure → ¹H NMR · drawing + shifts**.

![Ethyl acetate splitting](https://raw.githubusercontent.com/leerajiv19-create/organic-chemistry-toolkit/v1.7.1/examples/ethyl-acetate-splitting.png)

**Reading an IR trace:** In **Spectra → Peak viewer**, select **IR**.
Ethanol loads automatically. Compare its broad O–H trough with the sharper
C=O trough in **2-Butanone → Load IR example**. The horizontal scale
expands below 2000 cm⁻¹. Absorption lowers percent transmittance.
For another molecule try `octk.ir_spectrum("CCO")` or **Predict from
structure → IR spectrum**.

![Illustrative ethanol IR spectrum](https://raw.githubusercontent.com/leerajiv19-create/organic-chemistry-toolkit/v1.7.1/examples/ethanol-ir.png)

- **Peak list** accepts wavenumber (400–4000 cm⁻¹), positive relative
  absorbance and optionally full width at half maximum in cm⁻¹. For
  example, `3370,87,325` gives a broad band. Two-column inputs use a
  width of 22 cm⁻¹. The viewer combines overlapping bands into a simulated
  curve; heights and fingerprint details are illustrative.
- **Measured trace (%T)** accepts wavenumber and percent transmittance
  from 0 to 100. The viewer connects these points without rescaling or
  broadening them. Only resolved peak lists can transfer to the solver.

Peak numbers start at **1 in input order**, independently for proton and
carbon lists. `COSY 1 3` links two proton signals. `HSQC 1 1` links the
first proton to the first carbon; HMBC tests two- or three-bond H–C paths.
Atom numbers start at **0** in the returned SMILES. One possible assignment
is shown. A `limited` result means the cross-peak search reached its bound
or several aromatic groupings were possible with cross-peaks.

```python
fit = octk.solve_spectra(
    "C4H8O2", [(1.25, "t", 3), (2.05, "s", 3), (4.12, "q", 2)],
    [14, 21, 60, 171], [1740], candidates=["CCOC(C)=O", "CCC(=O)OC"],
    dept135=[1, 1, -1, 0],
    correlations=[("COSY", 1, 3), ("HSQC", 1, 1), ("HMBC", 2, 4)],
)
print(fit["leaders"], fit["assignments"])
print(octk.solve_spectra(candidates=["CCCl", "CCCCl", "CC(Cl)C"],
                         mass=78.023628, ppm=5)["leaders"])
```

**Unlisted is different from absent.** In the CHMB42 alcohol investigation
first compare only the positive IR bands. If you inspected the terminal
alkene pattern and could not see it, choose it under **Checked absent**.
The potential conflict counts against the unsaturated alcohol. Weak or
overlapping bands can be missed, so this does not exclude it.

```python
bands = [3320, 2950, 1050]
print(octk.ir_compare(bands, "C=CCCO", absent=["terminal_alkene"])["conflicts"])
print(octk.solve_spectra(ir=bands, candidates=["C=CCCO", "CCCCO"],
                         absent=["terminal_alkene"])["leaders"])
```

Other keys are `aromatic` (benzene ring pattern), `carbonyl`, `broad_oh`,
`nitrile`, `terminal_alkyne`, `aldehyde_ch` and `nh`. For a positive-band
match, `ir_compare` reports possible structural sites under `sites`.

**Resolved coupling:** in **Index → predict_h_nmr**, uncheck `equal_j`.
Enter each measured `(atom, atom, J in Hz)` once. Use adjacent atoms that
bear the coupled protons. Include all resolved partners of each listed
site. The supplied values replace the usual splitting at those sites.

```python
enol = r"CC(=O)SC/C=C\O"
print(octk.predict_h_nmr(enol))
print(octk.predict_h_nmr(enol, couplings=[(4, 5, 8), (5, 6, 6), (6, 7, 6)]))
```

The enol OH normally appears as `exchange` here. With the supplied coupling
it becomes a doublet. Two equal 6 Hz couplings at atom 6 give an apparent
triplet. These are first-order interpretations of measured data.

### Try a spectrum with overlapping peaks

```python
import organic_chemistry_toolkit as octk

peaks = [(7.2, "m", 5), (4.15, "exchange", 1), (3.7, "t", 2), (2.7, "t", 2)]
fit = octk.solve_spectra("C8H10O", peaks, [140.2, 128.4, 127.9, 125.7, 68.5, 44.6], [3350, 1600])
print(fit["scope"], fit["searched"], fit["leaders"])
print(octk.mass_spec("COCCCC", fragments=True)["fragments"])
print(octk.aromaticity("C1=CC=C1", return_details=True)["classification"])
print(octk.compare_acidity(["CC=O", "CC(C)=O", "CC(=O)CC(C)=O", "CCC#N", "CC"]))
```

The single 5H multiplet can cover several aromatic sites in 2-phenylethanol.
The solver also tries grouping up to eight aromatic environments into multiple
unresolved multiplets when the total integration agrees. `envelope_partitions`
counts possible groupings. The mass table shows possible electron-ionization
cuts, not measured intensities. Aromaticity details explain simple ring cases;
the drawing still uses RDKit flags. Compare acidity by looking for the lowest
midpoint, allowing for solvent effects and overlapping ranges.

## Compare competing reactions (1.2.0+)

In **Predict reaction**, try `c1ccccc1CC(Br)c1ccccc1` with `NaOEt` at
80 °C. Rotation lets either hydrogen on the adjacent CH₂ align opposite
the departing bromide. The two paths give E and Z stilbene. The model
can favor elimination over substitution without choosing between E and Z.
For this flexible diaryl pattern, `reaction_outcomes` also returns both
geometries for alcohol dehydration and sulfonate elimination. For ordinary
2-bromobutane, `geometry_options` still contains illustrative drawings only.

Terminal alkyne rules that assume an implicit hydrogen skip a carbon
directly bonded to `[2H]` (deuterium). An unlabelled end can still react.
This is a limit of isotope tracking, not a prediction of inertness.

If the installed version is older, run `python -m pip install ".[dashboard]"` from the
current source folder. In Jupyter, use `octk.dashboard("predict_reaction")`.
Changing the reagent loads an editable example. In regular Python:

```python
import organic_chemistry_toolkit as octk

for base in ("KOtBu", "NaOEt"):
    result = octk.predict_reaction("CC(Br)CC", base, temperature=80)
    print(base, result["status"], result["favored"])
    print(result["candidates"][["mechanism", "products", "rank"]])

print(octk.reagent_reference("hydride"))
print(octk.stereochemical_pathway("C[C@@H](Br)CO", ["halide to nitrile"]))
print(octk.combustion_analysis(0.46069, 0.8802, 0.54045, 46.07))
print(octk.balance_reaction(["CCO", "O=O"], ["O=C=O", "O"]))
```

Each row is a candidate pathway. `favored` is `None` for unresolved cases and ties;
inspect `favored_groups`, `notes` and the candidate table. Conditions apply to
specific profiles only. A graph match doesn't establish yield or an exclusive product.
`balance_reaction` expects a complete list of species, including byproducts.

### CHMB41 examples

In **Predict reaction**, select `NaSMe` or `NaSPh` for thiolate displacement,
`MeOH` or `EtOH` for solvent capture, `NaOCl/AcOH` for controlled alcohol
oxidation, or `Hg(OAc)2/MeOH/NaBH4` for methoxymercuration. For dienes try
`HCl` or `HBr` first. Choose the separate `(thermodynamic)` profile only
when the question assumes equilibrium. It compares substitution of the
remaining double bond, and can leave ties.

```python
import organic_chemistry_toolkit as octk

print(octk.compare_acidity(["ClCC(=O)O", "ClCCC(=O)O", "ClCCCC(=O)O"]))
print(octk.predict_reaction("C=CC=C", "HBr (thermodynamic)")["favored"])
for substrate, reagent in [("CC(Br)C(C)C", "EtOH"), ("OCCCC=C", "Br2")]:
    result = octk.generate_mechanism(substrate, reagent, show=False)
    print(result["status"], result["steps"][["path", "step", "action", "after"]])
```

Use **Generate mechanism** to see arrows. A `partial` result means some
candidate paths could not be replayed. For example, the `Br2` arrow model
shows a tethered alcohol closing a ring, while ordinary dibromination is
listed separately as a possible product.

### Compare reaction paths

In **Index → generate_mechanism**, select the reagent first, then enter
`C=C(C)C`. With **HBr**, a proton adds first. With **HBr/ROOR**, a bromine
radical adds first, leaving a more substituted carbon radical on the favored
path. Each fishhook moves **one** electron. The second step regenerates the
bromine radical. This example starts after initiation.

```python
import organic_chemistry_toolkit as octk

for reagent in ("HBr", "HBr/ROOR"):
    r = octk.generate_mechanism("C=C(C)C", reagent, show=False)
    print(r["candidates"][["products", "rank"]])
    print(r["steps"][["path", "action", "electrons_per_arrow", "verified"]])
```

Try `CC(C)C=C` with **HCl**. Compare direct chloride capture with a hydride
shift: a neighboring hydrogen moves with its bonding electrons. Both paths
can balance, so a verified endpoint alone cannot tell you which dominates.

### Compare aldol products

Open **Index → reaction_outcomes**. Choose `aldol addition`, enter `CCC=O`
and `CC=O` as **second**, then check **enumerate_faces**.

```python
aldol = octk.reaction_outcomes("CCC=O", "aldol addition", "CC=O", enumerate_faces=True)
for row in aldol["ranked_outcomes"]:
    print(row["aldol_relative"], row["products"])
print(octk.reaction_outcomes("CC(=O)CC(O)C", "aldol dehydration")["outcomes"])
```

The alpha substituent and beta OH point to the same side in a **syn**
zigzag drawing and opposite sides in an **anti** drawing. You should see
two of each. `None` is the unspecified drawing, not a fifth isomer. The
reacting carbon becomes planar in the enolate, so its starting configuration
does not establish which face will react. `explain_product` accepts the
same checkbox. Dehydration can give E and Z drawings plus an unspecified
one for targets that ask only for connectivity.

For `Claisen rearrangement`, clear **second** and enter
`C=C(OCC)OC(C(C)C)C=C(C)C`. Compare `geometry_options` with the box
unchecked and the explicit products with it checked. Here the chair model
suggests E (`claisen_tendency`), without excluding Z.

### Compare ketone faces

In **Index → generate_mechanism**, choose **NaBH4**, enter `CCC(C)=O`
(butan-2-one) and check **enumerate_faces**. Hydride can approach either
side of the flat carbonyl. Follow each path through protonation: the two
alcohols are mirror images. Neither is favored under these achiral conditions.

```python
paths = octk.generate_mechanism("CCC(C)=O", "NaBH4", enumerate_faces=True, show=False)
print(paths["candidates"][["hydride_face", "products", "rank"]])
print(paths["steps"][["path", "action", "verified"]])
```

Re and Si name the two faces. In this example incoming H has the lowest
priority, so Re attack gives S and Si attack gives R. Other incoming groups
can change that relationship. Uncheck the box to see a single drawing with
unspecified stereochemistry. `predict_reaction` and `reaction_outcomes`
also accept `enumerate_faces=True`.

Now try `CCCCC(=O)[C@@H](Cl)CC`. The existing stereocentre makes the two
paths different even with the box unchecked. The polar Felkin–Anh model
favors Re attack here. Change `@@` to `@` and compare. For a free alcohol
that can direct hydride delivery, try `O=C1[C@H](C)[C@@H](CC)[C@H](CO)C1`.
These preferences are limited to simple substrate patterns. Arrow verification
checks the transfers and final structure, not the preference.

### Try the textbook checks

```python
import organic_chemistry_toolkit as octk

fit = octk.solve_spectra("C4H6O2", c_nmr=[178, 86, 40, 27], ir=[1770])
print(fit["searched"], fit["leaders"], fit["status"])
print(octk.structure_name("O=C(O)CCCCC(=O)O")["name"])
steps = octk.generate_mechanism("O=C1CCC1", "NaBH4", show=False)["steps"]
print(steps[["action", "after", "verified"]])
print(octk.predict_reaction("CCC#CC", "HBr")["candidates"])
```

In **Solve spectra**, clear the proton list for this example. Inspect the
carbon assignments and the IR band before accepting the lactone. In **Generate
mechanism**, choose `NaBH4` or `LiAlH4` for an aldehyde or ketone. The second
step represents later workup. In **Predict reaction**, `HBr` on an alkyne
models one addition; inspect alternative positions and unspecified geometry.

See the [textbook benchmark](benchmarks/textbooks/README.md) for paired
results, additional challenges and the Clayden problem coverage index.
V1.7.1 has executable checks for **443 of 444** numbered manual
problems across chapters 2–42. A check may cover just one part, such as the
balance of a supplied equation. This is coverage, not an exam score.

Choose **Index → hybridization**, type `C=C=C`
and enable **return_details**. The central carbon uses linear sp orbitals;
both ends are trigonal planar sp². These are ideal arrangements, not measured angles.

```python
print(octk.hybridization("C=C=C", return_details=True)["atoms"])
octk.functional_groups("OC1OCCC1")  # hemiacetal: OH and OR on the same carbon
octk.reactive_sites("CC(=[NH2+])C")  # look for the electrophilic carbon
print(octk.predict_h_nmr("O=C1C=CC(C)(C)C1"))  # two distinct vinyl doublets
```

For chapters 7–12, open **Index → conjugation** and leave **return_details**
on. The two lists below are separate groups of connected atoms, numbered
from zero. Try **tautomers** next: the list shows possible drawings, not
which form is most abundant.

```python
print(octk.conjugation("C=CC=CCCC=CC=O", return_details=True)["systems"])
print(octk.tautomers("O=c1cccc[nH]1", return_details=True)["smiles"])
print(octk.aromaticity("c1ccc2[nH]ccc2c1", return_details=True)["reason"])
print(octk.compare_acidity(["Oc1ccccc1", "Oc1ccc([N+](=O)[O-])cc1"]))
print(octk.predict_c_nmr("O=C1C=C([O-])CC(C)(C)C1"))
result = octk.predict_reaction("O=C1OCCCC1", "Grignard", second="C[Mg]I")
print(result["candidates"][["products", "changes"]])
```

The nitro group stabilizes the phenoxide; treat the pKa ranges as rough
estimates. Look for five carbon environments in the symmetric enolate.
Equivalent sites can have broad shift ranges. In **Predict reaction**, the
lactone example opens the ring, adds the same carbon donor twice and gives
a diol after workup. The intermediate in `changes` is a keto alkoxide.

For chapters 13–18, open **Index → optical_rotation**. Enter the specific
rotation from a reference, the cell length in decimetres and concentration
in **g/mL**. A 2 dm cell with the example solution gives −12°. Halve the
concentration and run again: the rotation becomes −6° under the linear model.
Keep solvent, temperature and wavelength fixed. The sign cannot be inferred
from an R or S label.

```python
print(octk.optical_rotation(-60, 2, 0.1))
print(octk.chirality("N[C@@H](CS)C(=O)O", return_details=True)["centres"])
forms = octk.stereoisomers("CC(O)C(O)C", return_details=True)
print(forms["enantiomer_pairs"], forms["self_mirrors"])
print(octk.predict_h_nmr("CCCC[N+](=O)[O-]", equal_j=True))
```

The diol has one mirror-image pair and one structure identical to its mirror.
For nitrobutane, enable `equal_j` only when the neighbouring proton couplings
are approximately equal. Switch it off to see the more cautious multiplets.
In **chair_analysis**, disabling `require_pair` allows a single sampled chair
to be inspected; its reference energy cannot tell you the cost of a ring flip.

For chapters 19–24, choose **Index → generate_mechanism**, enter `O=C1C=CCC1`
and `NaBH4`, and compare the two paths. Direct attack changes the carbonyl
to an alcohol. Conjugate attack changes the carbon–carbon double bond and
leaves a ketone after workup. The paths are unranked.

```python
paths = octk.generate_mechanism("O=C1C=CCC1", "NaBH4", show=False)
print(paths["steps"][["path", "action", "verified"]])
print(octk.reaction_outcomes("Clc1ccncc1", "SNAr amination")["outcomes"])
print(octk.predict_reaction("COc1ccccc1", "Na/NH3")["candidates"].products)
```

Compare 4-chloropyridine with `Clc1cccnc1` (3-chloropyridine). Only the
first has the ring nitrogen positioned to activate this substitution in
the model. The Birch example assumes a proton donor and keeps the methoxy
group on a double bond.

In **Index → reaction_outcomes**, compare the two Peterson eliminations.
Use the same starting structure for both. Under basic conditions the groups
leave from the same side (syn); under acidic conditions they leave from
opposite sides (anti). For this example the products are Z and E, respectively.

```python
substrate = "C[C@@H]([Si](C)(C)C)[C@@H](O)C"
for medium in ("basic", "acidic"):
    print(octk.reaction_outcomes(substrate, f"{medium} Peterson elimination")["outcomes"])
```

Reverse just one `@@` to `@` and the results switch. Leave either centre
unspecified and the toolkit leaves the alkene geometry open.

For a **Beckmann rearrangement**, locate the group across the C=N bond
from oxygen. That group moves from carbon to nitrogen. Change the slash
direction below to switch the migrating group. Without geometry the model
shows both possibilities. The ring example expands a six-membered ketoxime
to a seven-membered cyclic amide.

```python
for oxime in ("C/C(=N/O)c1ccccc1", r"C/C(=N\O)c1ccccc1", "ON=C1CCCCC1"):
    print(octk.reaction_outcomes(oxime, "Beckmann rearrangement")["outcomes"])
print(octk.reaction_outcomes("CC(C)(O)C(C)(C)O", "pinacol rearrangement")["outcomes"])
print(octk.reaction_outcomes("CC(=O)N=[N+]=[N-]", "Curtius rearrangement")["outcomes"])
```

The pinacol model considers carbon shifts only. The Curtius example stops at
the isocyanate. In **Index → tautomers**, try `CCC(C)=NNc1ccccc1` to see
which adjacent carbons can donate hydrogen as the C=N bond changes to C=C.
These alternatives are unranked. In **predict_h_nmr**, try `C/C=C\C(C)C`.
The vinyl protons couple to one another and to different alkyl groups, giving
first-order estimates of a doublet of quartets (`dq`) and a doublet of
doublets (`dd`). Measured coupling constants and peak overlap can change
the observed pattern.

### Try the later chapters

Open **Index → reaction_outcomes** and enter the starting structure and
reaction name from an example. In the first two reactions, the same radical
forms different rings depending on which alkene carbon it reaches. The
unpaired electron is supplied as `[C]`; both examples include final hydrogen
capture. Comparing the products alone does not tell you which is faster.

```python
radical = "C=CCCC[C](C#N)C(=O)OCC"
for mode in ("5-exo", "6-endo"):
    print(octk.reaction_outcomes(radical, f"{mode} radical cyclization")["outcomes"])
print(octk.reaction_outcomes("C[C@H]1C=C[C@H]1CC", "4pi ring opening")["outcomes"])
print(octk.reaction_outcomes("CC(=O)Cl", "Stille coupling", "C[Sn](C)(C)/C=C/CC")["outcomes"])
```

Thermal opening of the cis cyclobutene gives E,Z and Z,E alternatives. Flip
one centre to compare the trans case. For the Stille example, follow the
alkene geometry as the carbon bonded to tin forms the new carbon–carbon bond.

In **Index → tautomers**, enable `return_details`. Compare the results with
`retain_stereo` off and on. The default can remove a label if an alternative
form makes that carbon planar. Turning retention on assumes no epimerization
at centres that remain tetrahedral. It does not assign new configurations.

```python
vitamin_c = "OC[C@H](O)[C@H]1OC(=O)C(O)=C1O"
forms = octk.tautomers(vitamin_c, retain_stereo=True, return_details=True)
print(forms["note"], forms["smiles"])
```

## Development

Try the [original practice checks](benchmarks/transfer/README.md) to see how
the toolkit handles competing reactions, ambiguous puzzles and stock constraints.
The [CHMB41 comparison](benchmarks/chmb41/README.md) covers all ten chapters
and selected final-review problems, with a separate mechanism audit.
The [CHMB42 comparison](benchmarks/chmb42/README.md) covers the 2013 and 2025
Winter midterms, tutorials and selected lecture examples.

In a virtual environment, run `python -m pip install -e ".[dev]"` and
`python -m pytest`. Edit the modules under `src/organic_chemistry_toolkit/`;
restart the kernel to load changes. Bump the version in `pyproject.toml`, update
the changelog and run `python -m build` followed by `python -m twine check dist/*`.
Install a newer wheel with `python -m pip install --upgrade "path/to/new.whl[dashboard]"`.
See [release instructions](https://github.com/leerajiv19-create/organic-chemistry-toolkit/blob/main/RELEASING.md)
for GitHub Actions and PyPI Trusted Publishing.

The exercise checks reference [Chemistry Online synthesis problems](https://www.chemistry-online.com/organic-chemistry/problems/organic-synthesis-list-of-solved-problems/).
These are guided structure checks, not a prediction of exam performance.

## Documentation

📖 [V1.10.0 User Guide (PDF)](https://github.com/leerajiv19-create/organic-chemistry-toolkit/blob/v1.10.0/Organic_Chemistry_Toolkit_V1.10.0_Guide.pdf)

The package guide includes:
- All 189 functions with examples
- Reaction prediction and retrosynthesis
- Spectroscopy and laboratory calculations
- Interactive dashboard tutorials
- CHMB41, CHMB42 and CHMC42 study tools
- Complete reaction reference
