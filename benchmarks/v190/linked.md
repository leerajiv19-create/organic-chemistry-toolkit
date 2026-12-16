# Linked NMR predictions · local V1.9.0

In a dashboard-enabled Jupyter kernel, run:

```python
from rdkit import Chem
from organic_chemistry_toolkit._overlay import _positions
from organic_chemistry_toolkit._linked_peaks import _linked_peaks

mol = Chem.MolFromSmiles("CC(C)O")
kind = "13C"
view = _linked_peaks(mol, _positions(mol, kind), kind)
display(view)
```

Click the 30 ppm marker. Both equivalent methyl carbons (indices 0 and 2)
should have rings. Choose **Atom 1** in **Inspect** to switch to the 70 ppm
marker. Use Tab and Enter on a diagram button, or select **Clear selection**
to reset. These are rule midpoints for propan-2-ol, not measured assignments.
The axis decreases from left to right. Stick heights do not encode intensity.

For `1H`, click the atom bearing the hydrogens. Two predicted shifts for
one CH₂ site are unordered: selecting the site shows both. Clicking a line
selects all rows at that exact shift. Choose a single row in **Inspect** to
disambiguate coincident or closely spaced lines. Unplaced rows retain atom
links but have no stick. Rows start at 1 in input order; atom indices start
at 0. Pass the original molecule without renumbering or a SMILES round trip.

## Integration and checks

Mount the returned widget as the interactive child for `1H` or `13C`.
Pass the same `_positions` frame used in the comparison, including any local
model refinements. `view._report_html()` returns the current highlighted
diagrams and escaped row text for static export. The widget uses local
anywidget code and SVG image data; the selection requires a live kernel.

`python -m pytest -q -o pythonpath=src tests/test_linked_peaks.py` passed
3 tests in the project regression environment. Tests cover the carbon
example, synthetic coincident/split rows, empty and unplaced data, malformed
messages, and static export. Synthetic shifts test linking only.

A separate Playwright smoke check in Chromium 159 at 380 px viewport width
rendered both SVG images, clicked atom 0 and activated the 70 ppm button
with Enter. It used a stand-in widget transport with the actual renderer
and Python handler. Full live Jupyter dashboard integration remains untested.
