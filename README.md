# Organic Chemistry Toolkit

[![PyPI](https://img.shields.io/pypi/v/organic-chemistry-toolkit)](https://pypi.org/project/organic-chemistry-toolkit/)
[![Python](https://img.shields.io/pypi/pyversions/organic-chemistry-toolkit)](https://pypi.org/project/organic-chemistry-toolkit/)
[![Tests](https://github.com/leerajiv19-create/organic-chemistry-toolkit/actions/workflows/tests.yml/badge.svg)](https://github.com/leerajiv19-create/organic-chemistry-toolkit/actions/workflows/tests.yml)

Explore organic reactions, compare synthesis routes, interpret spectra and plan
lab calculations in Python or Jupyter. The CHMC42 dashboard groups revision tools
by topic. Predictions are teaching models: check conditions, competing products
and stereochemistry against experimental evidence.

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
   Change **Total steps** from 3 to 2. With **Only from stock** enabled, neither
   branch can be skipped, so the example no longer has a complete route.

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

The planner makes ethanol from bromoethane and acetic acid from acetonitrile,
then combines the two by esterification. **Stock matched** refers to structural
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
For rings or larger structures, pass `candidates` as a list of SMILES.
Check `leaders` for ties and `assignments` for conflicting evidence.
Both tools have editable forms under Dashboard → Index.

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

## Development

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

📖 [V1.5.0 User Guide (PDF)](https://github.com/leerajiv19-create/organic-chemistry-toolkit/blob/main/Organic_Chemistry_Toolkit_V1.5.0_Guide.pdf)

The package guide includes:
- All 186 functions with examples
- Reaction prediction and retrosynthesis
- Spectroscopy and laboratory calculations
- Interactive dashboard tutorials
- CHMC42 study tools
- Complete reaction reference
