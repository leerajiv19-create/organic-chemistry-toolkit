# Organic Chemistry Toolkit

Explore reactions, plan synthesis routes, interpret spectra and check lab
calculations in Python or Jupyter. SMILES input works offline. Chemical name
and PubChem ID lookups need a connection.

Install the notebook dashboard with Python 3.11 or newer:

```sh
python -m pip install "organic-chemistry-toolkit[dashboard]"
```

In a notebook, run:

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

## Practice mechanisms in 1.11.8

Choose **Reactions → Mechanism editor → Practice** and select CHMB41 or
CHMB42. Check one step or the entire selected path, get hints, and compare
your product. The 172 interactive lessons include both electron-pair arrows
and single-electron fishhooks. Eight illustrated lessons are view-only.

## Guides for this release

- [Download the user guide (PDF)](https://github.com/leerajiv19-create/organic-chemistry-toolkit/blob/v1.11.8/Organic_Chemistry_Toolkit_V1.11.8_Guide.pdf)

- [Full instructions and examples](https://github.com/leerajiv19-create/organic-chemistry-toolkit/blob/v1.11.8/README.md)
- [Lecture mechanisms](https://github.com/leerajiv19-create/organic-chemistry-toolkit/blob/v1.11.8/COURSE_STUDIO.md)
- [Independent product and curved-arrow checks](https://github.com/leerajiv19-create/organic-chemistry-toolkit/blob/v1.11.8/INDEPENDENT_REVIEW.md)
- [Release changes](https://github.com/leerajiv19-create/organic-chemistry-toolkit/blob/v1.11.8/CHANGELOG.md)
