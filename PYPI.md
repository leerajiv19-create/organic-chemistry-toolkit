# Organic Chemistry Toolkit

Explore reactions, plan synthesis routes, interpret spectra and check lab
calculations in Python or Jupyter. SMILES input works offline. Chemical name
and PubChem ID lookups need a connection.

## Start with Python 3.11 or newer

**New to Jupyter?** In a terminal with your Python environment activated,
install JupyterLab alongside the dashboard, then launch it:

```sh
python -m pip install "organic-chemistry-toolkit[dashboard]" "jupyterlab>=4,<5"
python -m jupyterlab
```

In the browser, choose **Notebook → Python 3**.

**Already using Jupyter?** Run `%pip install --upgrade "organic-chemistry-toolkit[dashboard]"`
in a notebook cell and restart the kernel.

In either case, run this in a notebook cell with **Shift+Enter**:

```python
import organic_chemistry_toolkit as octk

octk.dashboard()
```

Try **Reactions → Predict** to compare products, **CHMB41** or **CHMB42**
to follow a lecture mechanism, or **Synthesis → Synthesis Studio** to draw
and edit a route. Predictions are teaching models; compare conditions,
stereochemistry and competing reactions.

For just the Python tools, install `organic-chemistry-toolkit` without
extras. For example, `octk.predict_h_nmr("CCO")` estimates proton
environments for ethanol.

## Explore reaction paths in 1.11.9

In **Retro → Compare routes**, choose `bidirectional` to match target
bonds to stock fragments and check the proposed steps forward. Enter
each structural portion separately. Carbon tracing identifies the
inventory entry and atom that supplied each traced target carbon.
Guided search remains the default.

Choose **Reactions → Mechanism editor → Practice** and select CHMB41 or
CHMB42. Check one step or the entire selected path, get hints, and compare
your product. Interactive lessons include both electron-pair arrows
and single-electron fishhooks. Illustrated lessons without a verified
path remain view-only.

## Guides for this release

- [View or download the PDF guide](https://github.com/leerajiv19-create/organic-chemistry-toolkit/blob/v1.11.9/Organic_Chemistry_Toolkit_V1.11.9_Guide.pdf)
- [Full instructions and examples](https://github.com/leerajiv19-create/organic-chemistry-toolkit/blob/v1.11.9/README.md)
- [Lecture mechanisms](https://github.com/leerajiv19-create/organic-chemistry-toolkit/blob/v1.11.9/COURSE_STUDIO.md)
- [Independent product and curved-arrow checks](https://github.com/leerajiv19-create/organic-chemistry-toolkit/blob/v1.11.9/INDEPENDENT_REVIEW.md)
- [Release changes](https://github.com/leerajiv19-create/organic-chemistry-toolkit/blob/v1.11.9/CHANGELOG.md)
