# Organic Chemistry Toolkit

[![PyPI](https://img.shields.io/pypi/v/organic-chemistry-toolkit)](https://pypi.org/project/organic-chemistry-toolkit/)
[![Python](https://img.shields.io/pypi/pyversions/organic-chemistry-toolkit)](https://pypi.org/project/organic-chemistry-toolkit/)
[![Tests](https://github.com/leerajiv19-create/organic-chemistry-toolkit/actions/workflows/tests.yml/badge.svg)](https://github.com/leerajiv19-create/organic-chemistry-toolkit/actions/workflows/tests.yml)

Explore organic reactions, compare synthesis routes, interpret spectra and plan
lab calculations in Python or Jupyter. The CHMC42 dashboard groups revision tools
by topic. Predictions are teaching models: check conditions, competing products
and stereochemistry against experimental evidence.

Open the [retrosynthesis notebook](examples/Retrosynthesis.ipynb),
[step-by-step setup](tools/RETROSYNTHESIS.md) or
[1.5.8 PDF guide](Organic_Chemistry_Toolkit_V1.5.8_Guide.pdf).
Try **Solve puzzle → Run tool** to [fill a missing reagent and intermediate](tools/RETROSYNTHESIS.md#solve-a-synthesis-puzzle).
For [drawing and structure naming](tools/RETROSYNTHESIS.md#draw-and-name-a-molecule),
open `octk.dashboard("Workspace")` and choose **Use drawing → Name structure**.
The local editor starts automatically after its one-time build. In **Compare routes**,
you can also [include verified AI suggestions](tools/RETROSYNTHESIS.md#optional-ai-proposals).
Load **Recover dienophile geometry** to [work backwards from a trans cycloadduct](tools/RETROSYNTHESIS.md#check-stereochemistry-before-accepting-a-route).
Try **Move a terminal double bond** to [compare double-bond position and E/Z geometry](tools/RETROSYNTHESIS.md#moving-a-double-bond-versus-predicting-its-geometry).
The [Chemistry Steps report](benchmarks/chemistry_steps/README.md) separates exact matches from
candidate products that specify more stereochemistry than the question.

## Install from PyPI

Use Python 3.11 or later on Windows, macOS or Linux. In a terminal, run:

```sh
python -m pip install --upgrade "organic-chemistry-toolkit[dashboard]"
```

In Jupyter, use `%pip install --upgrade "organic-chemistry-toolkit[dashboard]"`
in a cell. Restart the kernel after installation or updates.
Use `[all]` for the dashboard and PySCF, `[quantum]` for PySCF and 3D visualization,
or omit the brackets for core tools. PySCF requires a compatible platform build.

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

The four buttons above the tabs open **Plan routes**, **Predict reaction**,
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
- **Protection:** try **Protect an alcohol** or **Protect an aldehyde**. The planner
  tests a TBS ether before selected organometallic additions or a cyclic acetal
  before ketone reduction. Each extra step counts. Check compatibility independently.
- **Limits:** `top` limits displayed routes. `max_steps` counts all branches.
  `max_nodes` limits expanded structures, with a secondary cap of 20 times that
  many route combinations. `limited=True` flags a budget stop. No route means
  none found with the selected templates, settings and search budget.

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

The example spectrum favors ethyl acetate. Lower penalties mean fewer or
smaller mismatches. Automatic search covers acyclic C/H/O structures with
at most seven heavy atoms, two oxygens, one double bond and no O–O bond.
For two degrees of unsaturation, the toolkit searches up to six C/O atoms
(at most two oxygens): two double bonds, a triple bond, or a ring and a
double bond. Bicyclic structures are excluded. The toolkit also searches
saturated acyclic monoamines (up to six carbons),
haloalkanes (up to five carbons and three halogens), and one or two separate
benzene rings with up to four additional C/O atoms, at most two O and at
most one extra double bond. Check `scope`: the assumed ring systems exclude
other possible isomers. For other structures pass `candidates` as a list of SMILES.
Check `leaders` for ties and `assignments` for conflicting evidence.
Both tools have editable forms under Dashboard → Index.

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
Separate peaks stay separate. The mass table shows possible electron-ionization
cuts, not measured intensities. Aromaticity details explain simple ring cases;
the drawing still uses RDKit flags. Compare acidity by looking for the lowest
midpoint, allowing for solvent effects and overlapping ranges.

## Compare competing reactions (1.2.0+)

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

📖 [V1.5.8 User Guide (PDF)](https://github.com/leerajiv19-create/organic-chemistry-toolkit/blob/main/Organic_Chemistry_Toolkit_V1.5.8_Guide.pdf)

The package guide includes:
- All 186 functions with examples
- Reaction prediction and retrosynthesis
- Spectroscopy and laboratory calculations
- Interactive dashboard tutorials
- CHMC42 study tools
- Complete reaction reference
