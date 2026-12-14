# Organic Chemistry Toolkit

Explore organic reactions, compare synthesis routes, interpret spectra and plan
lab calculations in Python or Jupyter. The CHMC42 dashboard groups revision tools
by topic. Predictions are teaching models: check conditions, competing products
and stereochemistry against experimental evidence.

## Install locally

Use Python 3.11 or later. In the project folder, run:

```sh
python -m pip install "./dist/organic_chemistry_toolkit-1.1.0-py3-none-any.whl[dashboard]"
```

In Jupyter, use `%pip install "./dist/organic_chemistry_toolkit-1.1.0-py3-none-any.whl[dashboard]"`
in a cell in the project folder. Restart the kernel after installation or updates.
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

Try `octk.course_checks()` for practice checks or open `examples/Toolkit_Starter.ipynb`.
The V1.0.0 guide's chemistry examples still apply. The original notebook is not needed
to import the package.

## Development

In a virtual environment, run `python -m pip install -e ".[dev]"` and
`python -m pytest`. Edit the modules under `src/organic_chemistry_toolkit/`;
restart the kernel to load changes. Bump the version in `pyproject.toml`, update
the changelog and run `python -m build` followed by `python -m twine check dist/*`.
Install a newer wheel with `python -m pip install --upgrade "path/to/new.whl[dashboard]"`.

The exercise checks reference [Chemistry Online synthesis problems](https://www.chemistry-online.com/organic-chemistry/problems/organic-synthesis-list-of-solved-problems/).
These are guided structure checks, not a prediction of exam performance.

## Documentation

📖 [Complete User Guide (PDF)](Organic_Chemistry_Toolkit_V1.0.0_Guide.pdf)

The 53-page guide includes:
- All 174 functions with working examples
- Reaction prediction and retrosynthesis
- Spectroscopy and laboratory calculations
- Interactive dashboard tutorials
- CHMC42 study tools
- Complete reaction reference