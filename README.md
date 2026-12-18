# Organic Chemistry Toolkit

[![PyPI](https://img.shields.io/pypi/v/organic-chemistry-toolkit)](https://pypi.org/project/organic-chemistry-toolkit/)
[![Python](https://img.shields.io/pypi/pyversions/organic-chemistry-toolkit)](https://pypi.org/project/organic-chemistry-toolkit/)
[![Tests](https://github.com/leerajiv19-create/organic-chemistry-toolkit/actions/workflows/tests.yml/badge.svg)](https://github.com/leerajiv19-create/organic-chemistry-toolkit/actions/workflows/tests.yml)

Explore organic reactions, compare synthesis routes, interpret spectra and plan
lab calculations in Python or Jupyter. The CHMC42 dashboard groups revision tools
by topic. Predictions are teaching models: check conditions, competing products
and stereochemistry against experimental evidence.

### New in 1.11.5: reactivity and sequences

| I want to… | Where to go |
|---|---|
| See what a reagent might do | **Reactions → Predict** |
| Apply a specific transformation | **Reactions → Named template**. Select **Single reaction** for one input or **Coupling** for two, then **Run template**. |
| Draw electron movements | **Reactions → Mechanism editor** |
| Edit a synthesis project | **Synthesis → Synthesis Studio → Scheme**. Switch between **Linear** and **Freeform**. |
| Follow reagents and workups in order | **Synthesis → Synthesis Studio → Sequences** |
| Check templates or worked examples | **Advanced → Validation → Run validation** |

Scheme and Sequences keep their own edits when you switch between them.
In **Draw & name**, send a starting material to **Reactions** to apply a
template, or to **Synthesis** to plan a route.

[Read the independent endpoint and arrow checks](INDEPENDENT_REVIEW.md)
to distinguish product agreement from electron bookkeeping.

In Jupyter, run `import organic_chemistry_toolkit as kit` and
`kit.dashboard("Sequences")`. Click **Run sequence**. The three cards
show an aldehyde, a negatively charged alkoxide, then the alcohol after
workup. [Edit the sequence, compare branches or inspect equivalents](SEQUENCES.md).

In **Reactions**, enter `CC(Br)CC` as Substrate and `[Na+].CCCC[O-]`
as Typed reagent. Leave Partner, Solvent and temperature blank. Compare
substitution with the two possible elimination sites. Inspect the arrow
steps and repeat at 80 °C. Heat is a qualitative teaching heuristic.
The open-chain model reads the O or S donor from the anion structure.

```python
import organic_chemistry_toolkit as kit

report = kit.predict_reaction("CC(Br)CC", "[Na+].CCCC[O-]")
print(report["reactivity"], report["preferred_elimination"])
print(report["candidates"][["mechanism", "products", "rank"]])
blocked = kit.predict_reaction("O=CCCO", "Grignard", "THF", second="C[Mg]Br")
print(blocked["reactivity"]["blocked"])  # Free OH consumes reagent.
```

### Blind Test Studio

To repeat a graded batch later, open **Review previous assessments**.
Paste the downloaded `assessments.json` into **Saved assessments** and
click **Recheck saved predictions**. This regrades the locked predictions,
runs the current model separately and lists gains and losses by metric.
**Download comparison** saves the new locks and both grades. The answer
key is used for scoring, never as input to prediction. This is a development
comparison, not a new blind assessment.

In Jupyter, run `import organic_chemistry_toolkit as kit` and
`kit.dashboard("Blind Test Studio")`. Try the default bromoethane question:

1. Select **Grade favored set**, then **Lock prediction**. Download the JSON
   before opening the key. Its digest detects edits against the original
   fingerprint; it cannot establish when someone saw the answers.
2. Enter `CCO` under **Expected groups** and select **Compare with key**.
   Ethanol is included and favored. The candidate list also contains an
   elimination product, so it does not equal a major-only key.
3. **Build assessment PDF** exports this question. Download the session
   assessments before closing. **New question** keeps reaction fields:
   replace or clear the example conditions before locking another question.

For a new problem, type SMILES or transfer drawings. Put alternative outcomes
on separate lines. Join co-products with dots and repeat identical fragments.
Turn off exact stereo before locking if the question leaves geometry open.
Isotope labels still count. See the [dashboard fields](DASHBOARD_FIELDS.md).

In **Retro → Compare routes**, load **Alkylate a cyclic keto ester**
or **Fuse rings by conjugate addition**. [Trace the target carbons](REASONING.md#which-carbons-survive-the-route)
and see why two possible alkylation sites can give different products.

In Synthesis, try a [two-step route from a diester to a cyclic ketone](REASONING.md#building-and-opening-carbonyl-rings).
Route details show which small molecules form alongside each intermediate.

In Reactions, load `AgNO3` and compare the two trienes. See
[What can compete at an allylic site?](REASONING.md#what-can-compete-at-an-allylic-site)
for arrow replay, thermal ring closure and new ring disconnections.

Compare `H2/RhCl(PPh3)3` and `H2/Pd-C (excess)` on
`C=CCC(C)=CC`. See [Which bond does the catalyst reduce?](REASONING.md#which-bond-does-the-catalyst-reduce)
for competing sites, protecting groups and chiral catalysts.

Try `CC(=O)CCCC(C)=O` with **intramolecular aldol**.
Compare [ring formation and elimination](REASONING.md#when-does-the-ring-lose-water)
and work backward from the conjugated product.

Try `OCC(CCl)CBr` with `NaOH` and click **Explain selected path**.
See [What can the intermediate do next?](REASONING.md#what-can-the-intermediate-do-next)
for ring formation, proton transfer and remote substitution.

Compare `NaBH4` with `NaBH4 (excess)` on `CC(=O)CCC=O`.
The first lists single events; the second reduces both carbonyls. Click
**Explain selected path** to follow each transfer. The [carbonyl comparison](REASONING.md#which-carbonyl-reacts)
separates site preference from stereochemistry. Excess `NaBH4` and `H2/Pd-C`
cover one to four supported sites; excess `PCC` covers two to four separate
sites on simple open chains. A net change from drawn inputs can include atoms
from omitted reagents or workup. Check arrow replay separately.
When substitution competes with elimination, `preferred_elimination` can
identify a leading alkene even with no overall `favored_groups`. For example,
try `kit.predict_reaction("CC(Cl)CC", "NaOH")["preferred_elimination"]`.
For E2, the template and planner use anti alignment when both acyclic
centers are specified and only one beta hydrogen is available. On a
cyclohexane, a substituted beta carbon can lack the required trans hydrogen.
The E1 model does not impose this E2 constraint.

Open the [retrosynthesis notebook](https://github.com/leerajiv19-create/organic-chemistry-toolkit/blob/v1.11.5/examples/Retrosynthesis.ipynb),
[step-by-step setup](https://github.com/leerajiv19-create/organic-chemistry-toolkit/blob/v1.11.5/tools/RETROSYNTHESIS.md) or
[1.11.5 PDF guide](https://github.com/leerajiv19-create/organic-chemistry-toolkit/blob/v1.11.5/Organic_Chemistry_Toolkit_V1.11.5_Guide.pdf).

The [Dashboard field guide](DASHBOARD_FIELDS.md) explains
screen labels and every function parameter, including units and defaults.
In Synthesis Studio, **Operation** is the transformation (e.g. `esterification`);
**Partner** is the second molecule (e.g. ethanol, `CCO`, when starting with
acetic acid). For a one-input step such as `CCBr` with `NaOH`, use `NaOH`
as the operation and leave Partner empty.

**New in 1.11.0:** [Build a worked exam answer PDF](#build-a-worked-exam-answer-pdf),
[open a problem](#open-a-problem) or [try protected synthesis](#protected-synthesis).

**New in 1.10.0:** [Read spectrum images](#from-a-spectrum-image-to-an-unknown)
and [compare coupling routes and competing products](#coupling-partners-and-competing-products).
Try **Solve puzzle → Run tool** to [fill a missing reagent and intermediate](tools/RETROSYNTHESIS.md#solve-a-synthesis-puzzle).
For [drawing and structure naming](tools/RETROSYNTHESIS.md#draw-and-name-a-molecule),
open `octk.dashboard("Workspace")` and choose **Use drawing → Name structure**.
For 1.10.0, [install the editor files once](#draw--name-shows-a-preview-but-no-drawing-canvas).
In **Compare routes**,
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

**Android:** [Install with Termux and Ubuntu](#android-with-termux-and-ubuntu)
and open JupyterLab in your phone's browser.

**Windows:** If importing `rdBase` fails with **“An Application Control
policy has blocked this file”**, see [Run JupyterLab in Ubuntu on Windows](#run-jupyterlab-in-ubuntu-on-windows).
Already installed it? [Restart JupyterLab](#restart-jupyterlab).

If Application Control blocks only `rdFMCS.pyd`, upgrade to 1.8.1
or later and restart the kernel. Only `common_structure` and
`structure_difference` need that extension. They remain unavailable while
it is blocked; the dashboard can start without it.

### Android with Termux and Ubuntu

This route targets **64-bit ARM Android**. It runs Ubuntu 24.04 inside
Termux without rooting the phone. Ubuntu provides the Linux environment
needed by RDKit. Install the Python packages **inside Ubuntu**, not in
the original Termux shell. Use Wi-Fi and allow several GB of free space.
These steps have not been tested on a physical Android device.

**1. In Termux.** Install [Termux from F-Droid](https://f-droid.org/packages/com.termux/).
Open it and run one line at a time. `uname -m` should print `aarch64`.

```sh
uname -m
pkg update
pkg upgrade
pkg install proot-distro
proot-distro install ubuntu:24.04
proot-distro login ubuntu
```

The version tag selects Ubuntu 24.04; its login name is `ubuntu`.
If the tag isn't recognized, update Termux packages and check the
[current PRoot-Distro instructions](https://github.com/termux/proot-distro).
If you already have Ubuntu, log in instead of installing it again.

**2. Inside Ubuntu.** The prompt normally ends in `#`. Run these commands
without `sudo`. `python3 --version` should show Python 3.12 on Ubuntu 24.04.

```bash
apt update
apt install -y python3 python3-venv ca-certificates libxrender1 libxext6
apt install -y libsm6 libgl1 libglib2.0-0t64 libgomp1 fonts-dejavu-core
python3 --version
python3 -m venv ~/chemistry
source ~/chemistry/bin/activate
python -m pip install --upgrade pip
python -m pip install "organic-chemistry-toolkit[dashboard]" "jupyterlab>=4,<5"
python -c "from rdkit import Chem; print(Chem.MolFromSmiles('CCO').GetNumAtoms())"
```

The last command should print `3`. If pip cannot find RDKit, check
`dpkg --print-architecture` (expected `arm64`) and `which python`
(expected a path ending in `/chemistry/bin/python`). Use the Ubuntu
home folder for the environment, not Android shared storage.

**3. Start JupyterLab in Ubuntu.** The default Ubuntu session uses a
simulated root account, so Jupyter needs `--allow-root`. Keep it local.

```bash
mkdir -p ~/notebooks
cd ~/notebooks
jupyter lab --allow-root --no-browser --ip=127.0.0.1
```

Leave Termux running. Copy the full `http://127.0.0.1:…/lab?token=…`
address into the **same phone's browser**, including the private token.
Try landscape and **Desktop site** for more drawing space. Choose
**Notebook → Python 3 (ipykernel)**, enter this cell and tap **Run** (▶):

```python
import organic_chemistry_toolkit as octk
octk.dashboard()
```

**4. Save and restart.** Save the notebook. To stop, return to Termux,
press **Ctrl+C** and confirm, then type `exit` to leave Ubuntu. Next time
start in Termux with the first line below; the rest run inside Ubuntu.

```bash
proot-distro login ubuntu
source ~/chemistry/bin/activate
cd ~/notebooks
jupyter lab --allow-root --no-browser --ip=127.0.0.1
```

Open the new token URL and rerun your notebook cells. If Android stops
the server when you switch apps, allow Termux to run in the background.
Download important notebooks from JupyterLab before clearing Termux data.

**5. Optional: add a Chemistry shortcut.** After stopping JupyterLab
and typing `exit` to return to **Termux** (not Ubuntu), paste this
whole block once. It creates a launcher named `chemistry`. If you
already use that name for another script, choose a different name.

```bash
mkdir -p ~/.shortcuts
chmod 700 ~/.shortcuts
cat > ~/.shortcuts/chemistry <<'EOF'
#!/data/data/com.termux/files/usr/bin/bash
exec proot-distro login ubuntu -- /bin/bash -c '
  cd ~/notebooks || exit 1
  source ~/chemistry/bin/activate || exit 1
  exec jupyter lab --allow-root --no-browser --ip=127.0.0.1
'
EOF
chmod 700 ~/.shortcuts/chemistry
ln -s ~/.shortcuts/chemistry "$PREFIX/bin/chemistry"
```

Now type `chemistry` in Termux instead of repeating step 4. For a
home-screen button, install [Termux:Widget from F-Droid](https://f-droid.org/packages/com.termux.widget/)
from the **same source** as Termux. Open it once. Long-press an empty
area of your Android home screen, choose **Widgets → Termux:Widget**
and add the widget. Refresh its list if needed and tap **chemistry**.
This opens the server in Termux. Open the new token URL in your browser;
don't save an old token in a shortcut. If the server is already running,
just reopen its browser tab.

### Run JupyterLab in Ubuntu on Windows

Windows Smart App Control can block `rdBase.pyd` or an `RDKitRDBoost` DLL
even after pip reports a successful installation. RDKit needs these files
to start. On Windows 11, [Windows Subsystem for Linux (WSL)](https://learn.microsoft.com/windows/wsl/install)
lets you run the Linux version locally while keeping Smart App Control on.
You'll use your usual Windows browser.

**1. In PowerShell (Run as administrator)**, install Ubuntu once:

```powershell
wsl --install -d Ubuntu
```

Restart Windows if prompted, then open **Ubuntu** from Start. Create a Linux
username and password. **Nothing appears as you type a password**, not even
asterisks. Press Enter, type it again and press Enter. Use this password
when `sudo` asks for it.

**2. In Ubuntu**, run these commands one line at a time. Check that Python
is 3.11 or newer. This creates a Linux environment separate from Windows Python.

```bash
python3 --version
sudo apt update
sudo apt install -y python3-venv
python3 -m venv ~/chemistry
source ~/chemistry/bin/activate
python -m pip install "organic-chemistry-toolkit[dashboard]" jupyterlab
python -c "from rdkit import Chem; print(Chem.MolToSmiles(Chem.MolFromSmiles('CCO')))"
```

If the last line prints `CCO`, RDKit loaded. Start JupyterLab:

```bash
cd ~
jupyter lab --no-browser
```

**3. In your Windows browser**, paste the full `http://localhost:…/lab?token=…`
URL printed in Ubuntu. Keep the token private and the Ubuntu terminal open.
Choose **Python 3 (ipykernel)** under **Notebook**, then run this cell with
**Shift+Enter**:

```python
import organic_chemistry_toolkit as octk
octk.dashboard()
```

### Restart JupyterLab

If you closed the terminal, stopped the server or restarted Windows, open
**Ubuntu** from Start (or run `wsl -d Ubuntu` in PowerShell). In Ubuntu:

```bash
cd ~
source ~/chemistry/bin/activate
jupyter lab --no-browser
```

Use the **new URL** printed in the terminal. Open your saved `.ipynb` file
and rerun its cells. You don't need to reinstall anything. If you only closed
the browser tab, run `jupyter server list` in a second Ubuntu terminal after
activating the environment to find the running server.

**Notebook missing?** Jupyter starts in the folder you launch it from.
`cd ~` opens your Linux home. If you previously saved a notebook in your
Windows user folder, replace `cd ~` with `cd "/mnt/c/Users/YourName"` using
your Windows folder name, or use JupyterLab's **Upload Files** button.
Save with **Ctrl+S** before stopping the server with **Ctrl+C** in Ubuntu.

### Draw & name shows a preview but no drawing canvas

The published **1.10.0** wheel expects a separate local Ketcher build.
If **Load into editor** is disabled and you see “build the local Ketcher
editor”, reinstalling the same wheel won't supply the missing files.
Version **1.11.5** bundles the editor and starts it when you
open **Draw & name**. Use the `[dashboard]` extra for `anywidget`.

To repair 1.10.0 with the [editor bundle from this checkout](src/organic_chemistry_toolkit/ketcher.zip),
copy `ketcher.zip` to the PC running Jupyter. Use **Upload Files** to place
it next to your notebook. Run this once in that notebook so the files go
into the correct home directory, including when the kernel runs in Ubuntu:

```python
from pathlib import Path
from zipfile import ZipFile

with ZipFile("ketcher.zip") as bundle:
    bundle.extractall(Path.home() / "ketcher-dev")
```

Restart the kernel, rerun the dashboard and click **Draw & name**. Draw a
structure and choose **Use drawing**. Check that **Active SMILES** changes.
For a source build, see [local editor instructions](tools/RETROSYNTHESIS.md#draw-a-target-locally).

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
After **Reactions → Named template → Run template**, select a **Product or intermediate** and click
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

In **Quantum**, select **Hückel diagram** and click **Run**. The diagram
appears in the results and is included in **Export HTML**. Dashboard plots
do not require a `%matplotlib` command or a separate desktop window.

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
| CHMC42 | Choose a course topic and function, or use **Practice → Quick quizzes → CHMC42** for a scored quiz. |

For CHMB41 and CHMB42, choose **Course topic → Example → Run tool**.
Open **Check your reasoning** for an explanation of the original example.
Change a field and rerun to compare, or click **Restore example**. Expand
**Python example** to copy the original call. These exercises work offline.

### Practice and timed exams

Run `octk.dashboard("Practice")` and open **Question library**. Filter the
152 questions by course, chapter or paper, topic and difficulty. Pick a
question or click **Random question** to favor unseen ones. The library
includes 40 exam reactions, 8 Clayden reactions, 68 Clayden concept exercises
and the 36 course questions also available in Exams.

1. Try **Clayden → Acidity → 8.5**. Read the drawings labelled A and B.
   Type your ranking using `>` with the strongest acid first and click
   **Check answer**. **Show solution** explains the reference and runs the
   calculation separately. Try `CC(=O)O; CCO` in **Try other structures**
   and click **Calculate**. Midpoint comparisons are estimates; use
   **Problems → Acidity** to check for overlapping ranges.
2. For **Fall 2016 2b**, enter both product SMILES separated by a semicolon.
   Order does not matter. Missing stereoisomers and incorrect configurations
   count as errors. **Run in Reactions** opens the editable live prediction.
3. The first scored answer counts once. Revealing a solution or running the
   reaction before checking makes that question unscored. Changing filters
   keeps your score until **Reset score** or a new dashboard. **Quick quizzes**
   opens the original quiz modes.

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

## Fischer projections beyond sugars

Open **Stereo → Analysis → Fischer projection**. Draw a molecule or paste
isomeric SMILES and click **Run**. The highlighted chain runs from top to
bottom. Horizontal bonds point toward you; vertical bonds point away.
For your own orientation, use **Molecules → Atom numbers**, then enter a
list of bonded indices in **Index → fischer_projection → backbone**.

```python
import organic_chemistry_toolkit as octk

octk.fischer_projection("D-Glucose")
alanine = octk.fischer_projection("N[C@@H](C)C(=O)O", backbone=[3, 1, 2])
print(alanine["rows"][0]["left"])  # NH2, with COOH above and CH3 below
octk.fischer_projection("CC(O)C(=O)O")  # no configuration supplied
```

Indices start at zero. A label such as `C[5]` identifies the attachment
atom in the companion drawing. Unspecified groups appear unordered. For
ring interiors, mixtures or an unsupported geometry, read the explanation
beside the structure. A single Fischer cross would be misleading there.

## Synthesis Studio

Open **Synthesis → Workflow → Synthesis Studio**. Under **Example collection**
choose **General** (21 projects), **CHMB41** (12) or **CHMB42** (15), then choose a
**Studio example**. **Run example** loads and solves it in one click.
Use **Load example** to edit first, then **Run synthesis** to solve the
current project. Loading an example replaces the scheme; **Undo** restores it.

You can also start from a **CHMB41** or **CHMB42** course topic and click
**Open topic in Synthesis Studio**. See the [chapter and lecture projects with worked checks](COURSE_STUDIO.md).

Use [Reasoning](REASONING.md) to inspect charge and orbital evidence, explore
[electron movements](DISCOVERY.md) from a mixture, or compare energy data.
The predictor can now show [checked polar paths and 3D observations](REASONING.md#inside-a-reaction-prediction).
Try a [five-step dithiane route](ROUTE_BRIDGES.md) or explore the separate
[Suzuki ligand screen](EXPERIMENTAL_RANK.md) under Reasoning.
Try [Approach](APPROACH.md) for 3D access, [Stereo](STEREO_ANALYSIS.md)
for Newman projections and carbonyl faces, or [Elucidation](ELUCIDATION.md)
to generate structures from a formula. In **Retro → Compare routes**, choose **Route
priority** to compare step count, protection, traced stock carbon or the longest
chain of dependent steps (**convergent**). This
reorders the routes found within the search budget. For example:

```python
import organic_chemistry_toolkit as kit

plan = kit.plan_retrosynthesis("CCC(=O)CC", ["CCC=O", "CC[Mg]Br"],
                              stock_only=True, max_steps=2,
                              route_priority="stock carbon", show=False)
print(plan["routes"][["stock_carbons", "target_cuts", "mask_steps"]])
```

`target_cuts` links each known new carbon–carbon connection in the target
to the step that made it. Missing atom mappings are not evidence that a
bond was never formed. The two atom numbers refer to `plan["target"]`,
counting from zero.

| Try these examples | What to look for |
| --- | --- |
| Fill two gaps · Find the starting material · Formula clue | Missing reagents and structures, candidate starts and molecular formulas |
| Convergent ester · One alcohol, two products | Two routes joining or one intermediate feeding two arrows |
| Two reducing agents · Substitution or elimination | Different reagents giving the same product, or competing products from one reagent |
| SN2 inversion · Epoxide opening | Which centre changes configuration and which one retains it |
| Grignard addition · Nitrile chain extension | Carbon contributed by a partner or reagent |
| Hydroboration and oxidation · Protect a carbonyl | Alcohol placement and acetal formation |
| Beckmann rearrangement · Baeyer–Villiger migration | Ring expansion and alternative migrating groups |
| Advanced · E/Z fork | Alkylate twice and choose different reductions for the two hex-3-ene geometries |
| Advanced · Double Grignard | Protect an OH and follow both additions to an ester through the transient ketone |
| Advanced · Protect and extend | Mask a ketone, form an aryl Grignard, open an epoxide and unmask |
| Advanced · Masked aldehyde | Prepare the organometallic partner without consuming its aldehyde |
| Advanced · Build a biaryl | Prepare the boronate before Suzuki coupling |
| Advanced · Convergent ketone | Make the aldehyde and Grignard separately, join and oxidize in five arrows |

Switch **Layout** between **Linear** and **Freeform** on the same project.
Linear displays branches in rows. Identical M numbers refer to one shared
structure. Freeform retains drag positions. **Save project** includes layout,
conditions and clues. Older whiteboard JSON projects open in Freeform.
From Draw, send a structure to **Synthesis · Studio node** to replace the
selected molecule. For reagent profiles, expand **Conditions** in Linear or
enter solvent and °C in Freeform. Fixed templates use their own conditions.

Choose **Convergent ester → Run example**, then **Apply scheme**.
The two branches make ethanol and acetic acid before
they join to make ethyl acetate. Drag molecules or change X and Y. Select a
node to enter SMILES or draw. Choose **New** or an existing arrow, set its
inputs, product and operation, then click **Set arrow**. Use `?` for a gap
or `formula:C2H6O` for an intermediate clue. For one unknown start, enter
candidate SMILES separated by semicolons in **Starts**.
Every branch must agree on the exact identity of a shared intermediate.
**Save project** gives a JSON download for **Open project**.

Select the product and click **Suggest routes to node** to search from the
starting nodes independently of the drawn arrows. Compare steps, competing
outcomes and cautions. **Open in Studio** replaces the scheme; **Undo**
restores it. In **Retro**, try **Diversify final cuts** to see different
last operations or precursor sets before repeats within the same stereo and
inventory tier. Compare protection on and off. **Make intermediate** requires
a structure made and consumed along the route; omit it from stock.

```python
import organic_chemistry_toolkit as octk

routes = octk.plan_retrosynthesis(
    "CCOC(C)=O", ["CCBr", "CC#N"], stock_only=True, via="CCO",
    final_reaction="esterification", diverse_cuts=True, show=False)
print(routes["steps"])
result = octk.solve_spectra("C3H8O", candidates=["CCCO", "CC(C)O"],
                            mass=60.057515, ir=[3350], ei_mz=[31])
print(result["leaders"])
```

### Related practice

- **Spectra → Compare unknowns**: try the EI alcohol example. Change 31 to
  45 and compare the tie. Enter nominal EI fragments without isotope or
  molecular peaks alongside NMR, DEPT, COSY, HSQC, HMBC, IR and neutral mass.
  Formal single cleavages only break ties. An unmatched peak is inconclusive.
- **Stereo → Stereo studio**: click **Update stereo** for anti butane,
  then change the angle to 60°. Rotate the alanine Fischer projection by
  180°. In Haworth and chair, switch beta D-glucose from 4C1 to 1C4:
  the C1 OH stays up but becomes axial. Sampled conformer energies are estimates.
- **Reactions → Mechanism editor**: for `CCBr` and `NaOH`, path 1, click
  atom 3 then 1, then bond 1–2 and atom 2. Alternatively type `3>1; 1-2>2`.
  **Check step**, then compare `CCO`. The editor checks indexed electron
  pairs against a verified path, not every possible mechanism.
- **Exams → Adaptive tutor**: start a session, click **Hint** twice for
  progressively more help and retry a mistake. Only the first attempt counts.
  Missed cards come before unseen cards in the next session.

See the [blind assessment](benchmarks/v1120/holdout/README.md) for
product-set, preference and stereochemical results and unsupported cases.

### Linear editing in Studio

Choose **Fill two gaps → Load example**. The example starts
with bromoethane and ends with ethanal. Click **Run synthesis** to find
ethanol at M2 and PCC at A2. **Replay arrow** shows the matching electron
flow where available. **Apply scheme** copies only the gaps. Run again
after editing, then **Build route PDF** and follow the download link,
or use **Export HTML** for the selected route and visible replay.

- **New scheme** starts a blank chain. Draw each molecule or type SMILES.
  Enter a reagent or template above each arrow, and a second reactant
  below it if required. Scroll across long routes. Insert before the
  selected arrow; deleting an arrow removes its output node.
- Use `?` for an unknown structure or reagent, `formula:C2H4O` for a
  molecular formula, and semicolons between **Choices** or candidate
  **Starts**. The search checks up to 500 predictions and shows up to ten
  paths. Inspect the other product sets: the first match need not be favored.

```python
import organic_chemistry_toolkit as octk
route = octk.solve_synthesis_puzzle(
    ["CCBr", "?", "CC=O"], ["NaOH", "?"], choices=["NaBH4", "PCC"])
print(route["answers"])
```

In **Generate mechanism**, try `Beckmann`, `Curtius` or `Baeyer-Villiger`.
The [worked checks](benchmarks/v1120/phase1011.md) distinguish a migrating
group's spatial retention from a change in its CIP label. For chair effects,
compare the two faces of `O=C1CCC(C(C)(C)C)CC1` with `NaBH4`.

In **Spectroscopy**, **Load path model** selects a separately fitted local
NMR file. See [training and held-out results](benchmarks/v1120/validation.md).
The standard rule estimates work without that file.

## Plan a synthesis from a target (1.4.0+)

### Edit a route and check its reagents

1. In **Retro → Compare routes**, load **Protect an aldehyde**. Open
   **Starting material & available reagents**. The selected profiles require
   a matching forward prediction at every step. Clear the selection to
   search all templates. Solvents and workup supplies are assumed.
2. Click **Compare routes**. Select **Step** and **Replay arrows**. Inspect
   both possible protection sites. A matched pathway does not establish
   selective isolation. A schematic guide alone is not an arrow replay.
3. Choose an intermediate or alternative in **Structure → Edit & replan**.
   Edit **Required start** or draw a replacement. Click **Compare routes**
   again to search from that structure plus your stock. This replaces the
   earlier plan; the new start is assumed available.
4. Use **Export HTML** to save the illustrated routes and current step,
   including its open replay. Use **Print / Save PDF** for a static copy.

```python
import organic_chemistry_toolkit as octk

plan = octk.plan_retrosynthesis(
    "CC(O)CCC=O", ["CC(=O)CCC=O"], required_start="CC(=O)CCC=O",
    reagents=["ethylene glycol/H+", "NaBH4", "H2O/H+"], stock_only=True,
)
print(plan["steps"][["reaction", "conditions", "forward_product"]])
```

In Python, include `required_start` in inventory. Use names from
`octk.reagent_reference()`. The open hydroxyaldehyde can also form a cyclic
hemiacetal. The route does not assign its equilibrium composition.

**More examples:** [halide capture and cyanocuprate opening](benchmarks/v1120/chemistry.md),
[acetal electron flow](benchmarks/v1120/acetal.md) and
[exam results and limitations](benchmarks/v1120/exam_panel.md).
Try `octk.predict_h_nmr("ClC1CC1")` and `octk.predict_c_nmr("CC(C)=CC=C(C)C")`.
Face A/B rows distinguish environments even if the estimated shifts overlap.
The atom indices are possible sites, not a downfield assignment.

For example, compare `octk.predict_h_nmr("C=CC")` with
`octk.predict_h_nmr("C=C(C)C")`. In the first molecule, one end hydrogen
is on the same side as the methyl group, the other is across from it.
In the second molecule the two methyl groups are identical, so the two
end hydrogens share one signal. Use the table to count environments;
the plotted shift estimates can overlap.

Try `octk.predict_h_nmr("C[C@H](O)CC")` for 2-butanol. The `@` specifies
the shape at the alcohol carbon. Its neighboring CH₂ has two different
hydrogen environments, each worth one H. The labels A and B do not tell
you which hydrogen gives the higher shift.

For `CCC1CCC1` (ethylcyclobutane), compare hydrogen and carbon tables.
A ring carbon can have one hydrogen on the ethyl side and another on
the opposite side. The two hydrogens can give separate signals even
when the ring changes shape. Counts assume an ordinary achiral solvent
and fast conformational averaging. Some more complex rings remain grouped.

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

### Compare reaction paths

In **Reactions → Predict**, enter `CCC[C@H](C)[C@@H](O)CC` and `HCl`.
Choose **Explain selected path**. After water leaves, a neighboring hydrogen
can move with its bonding electrons. Compare where chloride attaches before
and after that move. The rearranged product has two identical carbon chains,
so its central carbon no longer has a left- and right-handed form.

```python
import organic_chemistry_toolkit as octk

flow = octk.generate_mechanism("O=CCc1ccccc1", "MeOH/H+", show=False)
print(flow["steps"][["step", "action", "after"]])
```

Step three shows the **hemiacetal** (one OH and one methoxy group).
The second methanol gives the **acetal** (two methoxy groups).
Removing water favors this direction. See [reaction examples](REASONING.md)
for how to compare partial and complete reactions.

In **Retro**, turn on **Carbon stock** when all target carbon must come
from inventory. **Stock only** checks the starting structures, but a named
reagent can supply carbon. For example, converting cyclopentanone to
1-methylcyclopentanol needs an extra methyl group. Include `C[Mg]Br`
to trace that carbon. `outside_stock` counts untraced target carbons.

### Open a problem

Restart your kernel and run:

```python
import organic_chemistry_toolkit as octk
octk.dashboard("Problems")
```

Click **Open problem** with the default example, then **Compare structures**.
The tool converts the known singly charged ion to a neutral mass and opens
an editable investigation. Check the leading structure, ethyl acetate, against
the observations and inspect the next candidate. You can paste this text:

```text
Formula: C4H8O2
HRMS: [M+H]+ 89.059706
1H: 1.25 t 3; 2.05 s 3; 4.12 q 2
13C: 14, 21, 60, 171
IR: 1740, 1240
```

Use `Mass: 88.05243` **instead of** HRMS for a known neutral exact mass.
Don't use fragment peaks as molecular ions. Optional fields are `Candidates`
(SMILES separated by semicolons), `DEPT` and `Links` (e.g. `HSQC 1 1`).

- **Load problem example** switches between spectra, product prediction,
  stock planning and a single structure. Opening replaces the destination
  inputs. Review the fields there before running.
- Import UTF-8 text, a single MOL structure, SMILES or `stock.stock>>target`.
  A dot on the stock side separates reusable inventory items. Atom maps are
  removed. A scheme requests a route, not verification of a particular mechanism.
- **Import problem** reads embedded SMILES in supported RDKit PNGs.
  Other images and PDFs open **Read image**. Set the spectrum type, page
  and crop. To read bonds from pixels, use **Read molecular drawings** instead.

### Read molecular drawings

Install the dashboard, ONNX Runtime and Java runtime with
`python -m pip install -U "organic-chemistry-toolkit[drawings]"` and restart the kernel.
Open `octk.dashboard("Problems")` and expand **Read molecular
drawings**. Click **Download MolVec** if shown. This downloads the
[NCATS MolVec](https://github.com/ncats/molvec) 1.0.1 engine from Maven
Central and checks its SHA-256. The JAR is cached in `~/.octk/molvec`.
Recognition runs locally in the notebook kernel without a network connection.

1. Click **Try arrow example → Read arrow scheme**. Compare the originals
   on the left with the redraws on the right. Check the oxygen double bond
   in the starting ketone and the single bond in the alcohol.
   If the previews differ, the example has no wedge or dash: choose the
   matching redraw without an assigned stereocenter.
2. Edit either SMILES if needed and press Enter to redraw. Check labels,
   bond orders, wedges, dashed bonds and alkene geometry. An unspecified
   stereocenter may be intentional or a lost wedge. A valid molecule can
   still be a wrong reading.
3. Click **Use reviewed drawing → Open problem → Compare routes**. The
   example asks for a route from acetophenone to 1-phenylethanol. The
   arrow supplies a start and target, not reagents or experimental evidence.

For a photo, scan or PDF use **Choose drawing**, set **Drawing page** and
move the pink edges to exclude surrounding text. **Uneven lighting** is on
by default. It checks two readings, filters detached frame lines and can
expand a printed left-edge `EtO` when the `t` touches the `O`. Verify the
redraw shows an ethyl group attached through oxygen. If readings disagree,
the field stays blank. **Preview thin strokes** appears when a third pass
offers a distinct alternative. Choose a preview or type a correction.
Turn off **Uneven lighting** to try a single pass without label expansion.
For a single molecule, **Read molecule →
Structure → Use reviewed drawing → Open problem** opens the drawing workspace.
For a scheme with multiple inputs, read each crop separately, using **Add
to stock** for each starting material and **Set target** for the product.
Automatic arrow reading expects one nearly horizontal right arrow with
one molecule on each side. Rotate sideways photos first. Tiny structures
with fewer than two bonds, fragments and ambiguous labels may require
manual entry. See the [drawing evaluation](benchmarks/v1110/drawing_cases.md).

### Handwritten structures and chemical labels

In **Problems → Read molecular drawings**, click **Download label model**
once for optical character recognition. The toolkit checks the SHA-256 of
[RapidOCR's PP-OCRv6 small recognition model](https://github.com/RapidAI/RapidOCR)
(21 MB from ModelScope) and caches it in `~/.octk/labels`. The model reads
pixels locally. You can also type `MeOH` directly in **Problem text** and
click **Open problem** without downloading either model.

1. **Choose drawing**, select the page and crop one item with the sliders.
2. For a standalone label like `MeOH` or `CH₃OH`, click **Read chemical
   label**. Compare the displayed text to the original. Click the matching
   preview, or enter `MeOH` under **Chemical label** and click **Preview
   label**. Both spellings should show methanol (`CO`). A correction is
   marked explicitly. Attached groups such as `OEt` need the rest of the drawing.
3. For bonds and rings, crop the whole molecule including its labels and
   click **Read hand drawing**. Try each preview. Count the ring vertices,
   check double bonds and verify attached groups such as `Br`. The geometry
   reader does not infer wedge stereochemistry. Install both engines for
   the full set of previews.
4. Both modes start with blank **Drawing SMILES**. Choose or edit a
   preview, then select **Structure → Use reviewed drawing → Open problem**.
   If none matches, enter the structure manually. See the
   [lecture examples and limitations](benchmarks/v1110/handwriting.md).

### Read a page of product questions

1. In **Problems → Read molecular drawings**, install both engines as above.
   Use **Choose drawing** and select an upright page with one column of
   horizontal reaction arrows, a substrate on the left, conditions above
   or below, and blank space for the product on the right.
2. Click **Find reaction rows**, pick a **Reaction row** and click **Read
   selected row**. Check the starting molecule against the image. Review
   **Reagent profile**, **Reaction solvent** and **Partner SMILES**. A blank
   profile means you need to choose the conditions yourself. Use the exact
   name from `octk.reagent_reference()`. A workup is not the reaction solvent.
3. Click **Use reviewed drawing → Open problem → Predict reaction**. Compare
   all the products. An unranked pair does not identify a major product.
   Return to Problems to choose another row. Multistep and crowded schemes
   can require manual entry. [Exam results](benchmarks/v1110/exam_pilot.md)
   distinguish automatic readings from reviewed choices.

To try the chemistry without a PDF, enter `Substrate: CCCC=O`, `Reagent:
secondary amine/H+` and `Partner: CNC` on three separate lines in **Problem
text**. Or run:

```python
import organic_chemistry_toolkit as octk

for substrate, reagent, partner in [
    ("CCCC=O", "primary amine/H+", "CN"),
    ("CCCC=O", "secondary amine/H+", "CNC"),
    ("O=CCCCO", "TsOH (cat)", None),
    ("O=C1CCCCC1", "ethylene glycol/H+", None),
]:
    result = octk.predict_reaction(substrate, reagent, second=partner)
    print(result["candidates"][["products", "stereo", "rank"]])
```

The amines give imine and enamine candidates, respectively. A tethered
alcohol can close onto an aldehyde to give a five- or six-membered
hemiacetal. Ethylene glycol can protect an aldehyde or ketone. Check both
configurations at a new stereocenter; the model does not predict their ratio.

### Follow a sequence or check an ester hydrolysis

In **Reactions**, choose one of the profiles below. The **Partner** for
the Grignard sequence is the carbonyl compound, not the intermediate you
make from the starting alcohol. Use **Predict reaction** and read the notes
in order. If a stage has several possible intermediates, the sequence stops.

```python
import organic_chemistry_toolkit as octk

for substrate, reagent, partner, solvent in [
    ("COC(OC)CCc1ccccc1N", "H3O+ then TsOH", None, "benzene"),
    ("CCCCO", "PBr3 then Mg then carbonyl", "O=Cc1ccccc1", "ether"),
    ("CCCC(=O)OCCOC(=O)CCC", "NaOH/H2O (excess)", None, "water"),
]:
    result = octk.predict_reaction(substrate, reagent, second=partner, solvent=solvent)
    print(result["notes"])
    for row in result["candidates"].itertuples():
        for step in row.changes.get("steps", []):
            print(step["template"], step["product"])
        print("Products together:", row.products)
```

The first sequence unmasks an aldehyde before closing a six-membered imine.
The second uses dry ether for magnesium insertion and water only after
carbonyl addition. Both new alcohol configurations are candidates. In the
third example, count repeated fragments: two ester bonds consume two NaOH,
giving two butyrate ions, two sodium ions and one ethylene glycol. The
aqueous NaOH profile assumes enough base for complete cleavage of supported
esters and no acid workup. Mixed functional groups can require manual review.

Other profiles include `H2SO4/benzene`, `Hg(OAc)2/H2O`, `alkylamine/SNAr`,
`P2O5` and `CH3I/K2CO3`. Try their editable examples in **Reactions**.
`HCl (cold)` and `HCl/FeCl3` show competing capture sites on simple cyclic
dienes. Neither identifies a unique major product.

### Run a practice question with a checked answer

Open **Reactions → Practice question**. Choose one of 40 exam examples
or eight Clayden textbook subparts. The reactants are drawn above the
editable fields. Predict the answer on paper, then click **Predict reaction**.
The solver runs first. Compare its products with the reference drawings
and explanation. A match checks the displayed structures, including any
specified stereochemistry; it does not establish a yield or exclusivity.

Try **Fall 2016 2a** and **2b** to compare a meso product with an
enantiomeric pair, or **Clayden 10.8** to follow a lactone opening.
Use **Explain selected path** when available. Editing an input switches to
**Custom reaction** and clears the reference. Reselect the question to
restore it. **Load example** loads the reagent's default instead.

The prompts are adaptations with supplied structures, not full textbook
solutions. They run offline without the source PDFs.

### Check a printed reaction and its stereochemistry

Leave **Uneven lighting** on for question pages. **Read selected row** compares
two grayscale readings to preserve small charge marks and dashed bonds.
If they disagree, the drawing normally stays blank. A narrow exception
for upright bridge drawings uses two independent geometry checks below.
Compare previews against the original; an enlarged reading is another
option, not a deciding vote.
Check the metal, counterion and solvent as well as the organic structure.

For small printed **Br** labels with fine dashed bonds, the reader enlarges
the drawing at two scales before comparing. On a PDF with selectable text,
check **Major product requested** against the heading. You can also enter
`Request: major product` in **Problem text**. When a preference is supported,
the product picker shows the favored groups. Expand **Compare all paths** for
alternatives, or clear the checkbox and predict again to inspect them.
An unresolved preference leaves the candidates available for review.
On a full page with one detected reaction, a request for the major product
of that reaction can also check the box. A single candidate does not
establish a preference. `major_answer` contains only supported favored
groups; `displayed_groups` records the distinct groups in the picker when
the box is checked. The full `candidates` table keeps every route.

Read **Path assessment** before treating an alternative as a byproduct.
For example, enter `C=CC(C)C`, **HBr**, and `CHCl3`. Compare direct
bromide capture before a hydride shift (**minor candidate**) with the
reverse orientation through an unstable primary carbocation
(**mechanistically unfavorable**). A verified arrow sequence checks
the bond changes; it cannot establish how much product forms.
**Plausible, uncertain** means the route is credible but its importance
is unresolved. **Not assessed** means no separate assessment applies.
In Python, inspect `result["candidates"][["products", "rank", "assessment", "assessment_reason"]]`.

For an isolated furan plus a dicyanoalkene under mild, irreversible heating,
check both redraws, especially which side of the double bond each nitrile
occupies. A matching printed layout can fill both structures after the
reader checks the ring oxygen, bonds, methyl branch, nitrile labels and
conditions. If only a suggestion is available, try **Preview reactant pair**.
In **Reactions**, choose `Furan [4+2]` or run:

```python
import organic_chemistry_toolkit as octk

pair = octk.predict_reaction("c1ccoc1", "Furan [4+2]", second=r"N#C/C=C(\C#N)C")
print(pair["candidates"][["products", "formula", "verification"]])
```

The oxygen stays in the bridge. The two nitrile groups start on the same
side and stay on the same side. Both endo and exo approaches remain possible.

In **Reactions**, try the following substrates and profiles, or run:

```python
import organic_chemistry_toolkit as octk

for substrate, profile, solvent in [
    ("CC/C(C)=C(C)/CC", "H2/Pt-C", ""),
    ("C/C=C/C", "ICH2ZnI/ether", "ether"),
    ("Br[C@H]1[C@H](C)CCCC1", "NaOtBu", "tBuOH"),
    ("SCC[C@@H]1[C@H](Br)CCCC1", "NaOEt", "EtOH"),
    ("C=CC(CC)(CC)CC", "H2O/H+", "water"),
    ("C=CCCCO", "Br2", ""),
]:
    result = octk.predict_reaction(substrate, profile, solvent=solvent)
    print(profile, result["notes"])
    print(result["candidates"][["products", "formula", "rank"]])
```

- Hydrogen and the transferred methylene each add from one face. Change
  the geometry of the starting alkene to see whether both approaches give
  distinct products. Missing geometry can leave two new centers unassigned.
- Sodium tert-butoxide favors accessible anti elimination. In the thiol
  example, ethoxide first removes the thiol proton. The sulfur attacks
  from behind, inverting the carbon that loses bromide.
- In the hydration example three equivalent ethyl groups can migrate.
  The preferred connectivity does not pick an enantiomer. Try **Show
  mechanisms** to follow the migrating bond and subsequent water capture.
- With bromine, compare the two cyclic ethers to the competing dibromides.
  A question specifying **C5H9BrO** requires one bromine. Only the cyclic
  pair fits. In **Problems**, check the editable **Product formula** against
  the page. The reader recognizes a formula above an answer rule or a
  two-line “molecular formula of this product” hint on some printed rows.
  You can also type `Product formula: C5H9BrO` below the reagent. Clear the
  field in **Reactions** to compare all paths.

```python
import organic_chemistry_toolkit as octk

result = octk.predict_reaction("C=CCCCO", "Br2", product_formula="C5H9OBr")
print(result["candidates"][["products", "rank", "verification"]])
print(result["excluded"])
flow = octk.generate_mechanism("C=CCCCO", "Br2", product_formula="C5H9BrO", show=False)
print(flow["steps"][["path", "action"]])
```

Each retained group must contain a neutral product matching the formula.
Matching does not establish a major product. **Checks** reports which
atom, charge, carbon skeleton and spatial inversion checks ran. These
compare the reported products with expected changes for supported reactions;
they do not balance an entire flask. Failed checks withhold ranking.

For `CC1=CCCC=C1`, compare `HCl (cold)` with `HCl (kinetic)`. Use the
latter only for explicit irreversible conditions. Nearby chloride can
capture the tertiary allylic site quickly. Both faces remain possible.
Choose a product and click **Explain selected path** to see just its arrows.
**Show mechanisms** compares all supported routes. The path number starts
at 1; atom indices start at 0. Different routes can reach the same product.

**Compare anti and syn addition.** In **Reactions**, enter `C/C=C/C`
(trans-2-butene) and choose `Br2`, leaving the solvent blank. Predict,
then choose **Show mechanisms**. Bromide opens the bromonium bridge
from behind. The two approaches give the same meso dibromide. Repeat
with `OsO4`: the cyclic osmate ester puts both oxygens on the same face,
giving an enantiomeric pair after hydrolysis. No ratio is inferred.

**Follow the carbon atoms.** Enter `O=C1OCCCC1` as substrate,
`Grignard` as reagent and `C[Mg]I` as partner. The lactone uses two
equivalents: the first opens the ring and the second attacks the new
ketone. Hydronium is tracked for balance but only added at workup.
Under **Reactive sites**, substrate and partner indices each start at
zero. Arrow drawings instead number all fragments together.

```python
import organic_chemistry_toolkit as octk

flow = octk.generate_mechanism("O=C1OCCCC1", "Grignard", second="C[Mg]I", show=False)
print(flow["steps"][["step", "action", "after", "verified"]])
```

For a different use of nitrogen, try `alkylamine/SNAr` with substrate
`Fc1ccc([N+](=O)[O-])cc1` and partner `CCN`. Compare the addition to the
nitro-activated ring with backside substitution at a saturated carbon.
The replay uses a second amine molecule as base. For an aldehyde, try
`CCCC=O` with `secondary amine/H+` and `CNC`: inspect why the iminium
ion loses an alpha proton to form an enamine.

**Compare two chloride capture paths:**

```python
import organic_chemistry_toolkit as octk

for number in (1, 5):
    flow = octk.generate_mechanism(
        "CC1=CCCC=C1", "HCl (kinetic)", path_number=number, show=False
    )
    print(flow["steps"][["path", "rank", "action", "after"]])
```

Here both routes start with the same allylic ion. In path 1, chloride
attacks next to the protonated carbon. In path 5, chloride attacks the
far end while the double bond shifts. Selecting path 5 does not make it
favored. For `HCl/FeCl3` the arrows show net addition without modeling
iron coordination or turnover.

To compare competing reactions, enter `C1=CCCCC1` under **Substrate**,
`HCl` under **Reagent** and `water` under **Solvent**. Click **Predict
reaction**, then **Show mechanisms**. Chloride and water can each attack
the same carbocation. The model lists chlorocyclohexane and cyclohexanol
without picking a winner. A chlorohydrin would require a different chlorine
source. This comparison covers unsubstituted five- to seven-membered
cycloalkenes in aqueous HCl or HBr.

```python
flow = octk.generate_mechanism("C1=CCCCC1", "HCl", "water", show=False)
print(flow["steps"][["path", "action", "after"]])
```

For `primary amine/H+`, try butanal (`CCCC=O`) and methylamine (`CN`)
as **Partner**. Both imine geometries have six steps, including water
loss and acid regeneration. `ICH2ZnI/ether` shows same-face methylene
transfer. `Br2/FeBr3` shows ring attack and restoration of aromaticity
with iron coordination omitted. For `Furan [4+2]`, follow the oxygen
into the bridge. With `MsCl/base` and pyridine, follow the alcohol
oxygen into the mesylate ester.

When a printed scheme joins two branches, check **both intermediates**.
For a sodium alkoxide and a straight-chain alkyl tosylate, choose
**alkoxide/OTs** in **Reactions**. Click **Load example** to try the
pair below, or enter the tosylate as **Substrate**
and the negatively charged alkoxide as **Partner**, omitting sodium.
**Explain selected path** shows the ether oxygen coming from the
alkoxide. The original ester oxygen leaves with the tosylate ion.

```python
import organic_chemistry_toolkit as octk

flow = octk.generate_mechanism(
    "CCOS(=O)(=O)c1ccc(C)cc1", "alkoxide/OTs",
    second="[O-]CCc1ccccc1", show=False,
)
print(flow["steps"][["action", "after", "verified"]])
```

**Find reaction rows** can read this bracketed layout on selected upright
text PDFs. Check the charge symbols and the aromatic ring. Suggested
preparations from the starting alcohols are separate from the final
coupling. For a condensed vinyl drawing with H₂ and Pd/C, check which
bond points toward you. Hydrogenation can make two substituents identical,
so a stereocenter in the starting material can disappear.

For `C=CC(C)C` with `HCl` or `C=CC(C)(C)C` with `HBr` and no solvent
specified, **Course model** identifies the path through the tertiary
carbocation. Compare it with direct capture. A more stable intermediate
does not by itself tell you which process is faster.

For `C=CC(C)(C)C` with `HBr` in `CH2Cl2`, the adjacent carbon has no H
to migrate. Its three equivalent methyl groups offer the same 1,2 shift
to a tertiary carbocation. Compare direct capture as an alternative.
Leaving the medium blank withholds this preference. In the butanal and
methylamine example, E places the alkyl groups farther apart, but both
imine geometries remain available. See [the evidence](benchmarks/v1110/aldimine_evidence.md).

**Preview bridge (no stereo)** gives connectivity. **Preview bridge perspective**
can suggest configurations when the interrupted rear bond and downward
Br bond are clear. If a grayscale reading supports the connectivity and
two geometry models agree, the reader can fill the upright cage despite
a conflicting single bridgehead tag. Check the perspective before transfer.
Try `Br[C@H]1C[C@H]2CC[C@@H]1C2` with `NaOtBu`
in `tBuOH`. If HX is lost, one site avoids a strained bridgehead double
bond. The cage allows near-syn alignment, so there is no ordinary anti
E2 arrow replay or major-product claim. Read the estimated dihedral angles
in **Competition**: 0° is syn and 180° is anti. These are angles in one
modeled reactant conformation, not measurements of a transition state.

Compare `C1CCC[C@@H]2CCC=C[C@@]12C` with `ICH2ZnI/ether`. In this rigid
trans-fused system the junction methyl crowds one face of the alkene.
The toolkit favors approach from the opposite side as a steric estimate,
while retaining both candidates. It withholds that estimate for cis fusion.

### Working through an exam reaction

In **Reactions**, enter a substrate, choose a reagent, then check the solvent.
Compare the **favored** answer with the full candidate list. Try these examples:

```python
import organic_chemistry_toolkit as octk

for substrate, reagent, solvent in [
    ("CC1=CCCCC1", "HBr/ROOR", ""),
    ("C[C@@H](F)[C@@H](Br)c1ccccc1", "KOtBu", "tBuOH"),
    ("C=CC1CCCCC1", "HCl", "CH2Cl2"),
    ("BrCC(C)(C)CCCBr", "NaCN", "DMF"),
    ("CC[C@H](Br)C", "dimethylamine", ""),
    ("Cc1ccc(Br)cc1", "Mg then water", "ether"),
]:
    result = octk.predict_reaction(substrate, reagent, solvent)
    print(reagent, result["favored_groups"], result["candidates"].products.tolist())
```

- **HBr with peroxide:** bromine addition and hydrogen abstraction happen
  separately. Compare four configurations here. Plain HBr follows a different pathway.
- **KOtBu:** align the departing Br opposite the neighboring H. For this
  starting configuration, F and phenyl end up opposite each other (E).
  Use **Show mechanisms** to follow the bond changes.
- **HCl:** shifting a neighboring hydrogen with its bonding electrons gives
  a tertiary carbocation. Direct capture remains possible.
- **NaCN:** compare the two primary bromides. The nearby bulky branch
  obstructs backside attack at one end. Only the first replacement is shown.
- **Dimethylamine:** the first substitution inverts the attacked carbon.
  Nitrogen has four bonds and a positive charge before deprotonation.
- **Mg then water:** inspect the intermediate in the ordered steps. Mg
  insertion happens in dry ether. Water added afterward replaces C–Mg with
  C–H. **Partial** means that arrows show the water quench only. The metal
  insertion is checked as a net change.

### Build a worked exam answer PDF

Run `octk.dashboard("Problems")` and expand
**Worked exam answers**. Add one question at a time:

1. Choose **Problem example → Predict products**, then **Load problem example**.
   Click **Add Problem text**. Give the part a label such as `1A`.
2. Check the substrate drawing, reagent and temperature. Add
   `Request: major product` on its own line. Click **Preview inputs**,
   then **Confirm inputs**. Repeat with **Mechanism steps** as `1B`.
3. Click **Solve reviewed** and switch between answers with **Exam part**.
   Compare the favored pathway with alternatives. Numbered curved arrows
   show verified electron moves where supported. A product can be predicted
   even when its mechanism replay is unavailable.
4. Choose **Build answer PDF → Download worked answers**. Save the file
   before clearing the paper or restarting the kernel.

Repeat the same steps with these **Problem example** choices:

- **Proton NMR** draws an indexed ester and a schematic spectrum. Match
  the six methyl hydrogens to the doublet and the adjacent CH to the septet.
  Two predicted shifts can overlap without the hydrogens being equivalent.
- **Combined spectra** compares structures against entered observations.
  Transcribe peaks from scanned questions and remove unused lines. Check
  peak assignments, conflicts and suggested measurements. A single supplied
  candidate is marked **Limited** because no alternative was compared.
- **Stock to target** accepts `CC=O.CCBr>>CC(O)CC`. Check the intermediate
  and replay of each step. The search uses exact reusable stocks, strict
  stereochemistry, up to three steps and 50 nodes. A miss is inconclusive.

For your own questions, replace the example SMILES and conditions in
**Problem text**. To work directly on a structure, open **Draw & name**,
paste SMILES or draw and click **Use drawing**, then choose **Send to →
Synthesis · Starting material** and click **Send structure**.

In the answer builder, **Use Problem text** replaces the selected inputs;
**Add Problem text** adds another question. Use **Exclude part** to skip one.
Edits clear that part's calculation and the download link. Confirm and
solve again to update the answer.

The key marks unreviewed, excluded and failed
parts. **Calculated** means the model ran. **Limited** flags gaps such as
overlapping acidity ranges, partial mechanism replay or a major-product
request with no supported preference. Free-form essays and arbitrary diagrams still need manual work.
The PDF uses part labels, inputs and generated drawings, not the source pages.

### Working through an exam

In **Problems**, expand **Read molecular drawings**, select **Choose
drawing** and upload the PDF. **Index exam PDF** lists up to 100 pages
with topic hints from selectable text. Choose **Exam page** to jump there.
Scanned pages may only say *inspect page*. For product questions use
**Find reaction rows**. Repeated, aligned two-column layouts with a clear
gutter are read down the left column first. A blank
box may contain a small compound number. Check the drawing and both
lines of conditions before transfer, especially a peroxide below HBr,
a drawn alkoxide with its metal label, or two numbered workup stages.
If the readings conflict, compare the previews with the paper and edit
the SMILES before predicting.

For repeated blank product boxes with **E1, E2, SN1, SN2** printed beside
them, use the full upright page. Confirm the letter, substrate, solvent
and **Row temperature (°C)** before transfer. An empty substrate needs a
manual redraw. In **Worked exam answers**, compare the mechanism choices
with the products. **Limited** can mean both pathways are plausible but
the conditions do not establish which dominates.

Try `CI` with `KOtBu` in `tBuOH`. There is no adjacent carbon to supply
a beta hydrogen, so E2 is impossible. Change the substrate to `CCCCBr`:
backside substitution and elimination now compete. The model checks this
ether pathway for methyl and straight-chain primary bromides and iodides
in tert-butanol. `KCN` uses the cyanide model with the counterion omitted
from the arrows.

Use **Find exam questions** on the current PDF page to list numbered
prompts and supported curved-arrow drawings. Select **Exam question**,
then **Load selected question**. Review **Problem text** and complete any
empty inputs before **Open problem**. A listed prompt is not necessarily
solvable. Scans without selectable text still need manual entry.

Try **Curved arrows: elimination** from **Problem example**, or enter:

```text
Task: arrows
Move: elimination
Structures: C[O-]; CC(Br)C
```

Methoxide takes a hydrogen as the C=C bond forms and bromide leaves.
The three arrows describe one concerted event. The answer includes
propene, methanol and bromide. **Curved arrows: addition** instead follows
a lone pair from hydroxide to trimethylborane. Oxygen becomes neutral
and the four-coordinate boron carries the negative charge. The reader
requires the matching condensed labels, charge and rightward curved
arrows. It cannot infer arbitrary mechanisms from pictures.

For a **Reaction row** showing two adjacent phenyl-bearing centers,
check both solid wedges and both sets of dashes against the redraw.
For hydration, these two examples show how direct capture competes with
a hydride shift, and how attack from either face creates stereoisomers:

```python
import organic_chemistry_toolkit as octk

for alkene in ["C=CC(C)CC", "C=C1CCC2CCCCC2C1"]:
    flow = octk.generate_mechanism(alkene, "H2O/H+", "water", show=False)
    print(flow["candidates"][["products", "rank"]])
    print(flow["steps"][["path", "action", "verified"]])
```

The first example does not assign product ratios. In the second,
the new center is specified while unspecified ring junctions stay open.

For connected boxes, start with the full upright PDF page with selectable
text. **Reaction row** can offer both `BH3` for the first box and
`BH3 then PCC` for the second. Both start from the original terminal
alkene. Check **Ordered steps** for the alcohol before PCC oxidation.
The model assumes isolation and a dry oxidation step. It stops if the
intermediate is ambiguous. A downward `D2O` arrow requires a preformed
alkylmagnesium halide above the arrow, not the earlier alcohol.

```python
import organic_chemistry_toolkit as octk

for substrate, reagent in [
    ("CC1=CCCCC1", "BD3"),
    ("CC(C)CC[Mg]Br", "D2O"),
    (r"C/C=C\C", "Hg(OAc)2 then NaBH4"),
    ("C=CC1CCCC1", "BH3 then PCC"),
]:
    result = octk.predict_reaction(substrate, reagent, solvent="THF")
    print(result["candidates"][["products", "formula", "stereo"]])
```

`[2H]` means deuterium. Try **Product formula** `C7H13DO` for the first
example. With `BD3` followed by alkaline peroxide, D and OH appear on
the same face. Switch products to compare **Product configurations**:
the atom numbers refer to the product drawing. A change of R/S label
alone does not prove spatial inversion. With `D2O`, D replaces the carbon–magnesium bond. For
aqueous alkene oxymercuration followed by reduction, compare both
configurations of 2-butanol. The final reduction need not give a fixed
anti relationship. This last reduction is not replayed with arrows.

**Track a workup.** In **Reactions**, choose `BD3`, enter `CC1=CCCCC1`
in `THF` and click **Predict reaction → Explain selected path**. Follow
one C–D bond through oxidation. The model uses three equivalent alkene
copies to illustrate a trialkylborane. It does not predict which mixture
of boranes forms. Arrow panels hide spectator fragments but keep the full
atom numbers. Water and peroxide in the ledger are reserved for workup.

```python
import organic_chemistry_toolkit as octk

flow = octk.generate_mechanism("CC1=CCCCC1", "BD3", "THF", path_number=1, show=False)
print(flow["steps"][["step", "action", "verified"]])
surface = octk.generate_mechanism("CC/C(C)=C(C)/CC", "H2/Pt-C", show=False)
print(*surface["surface_paths"][1], sep="\n")
```

For `H2/Pt-C` or `H2/Pd-C`, the **Surface model** checks net H₂ addition
and product geometry. It does not assign elementary electron-pair arrows
to a metal surface. A request for arrow steps therefore remains **Limited**.
Try `CCC#CCC` with `Hg(OAc)2/H2O` to follow an enol to a ketone. For
`O=C(O)CCC(=O)O` with `P2O5`, inspect how activation lets phosphate leave
instead of hydroxide. Both examples show possible formal paths. Neither
determines the actual catalyst or phosphorus species present.

In **Problems → Problem example**, try **Draw from name**. Load the
example, edit `Name: (R)-3-methylpent-1-ene` and click **Open problem**.
The offline reader supports selected short chains, rings, substituents
and stereo descriptors. Positions in the name start at 1. A missing
configuration stays unspecified. In **Worked exam answers**, check each
lettered name against the PDF before confirming its draft.

For **Configuration** or **Isomer relationship**, enter SMILES instead.
Try `C[C@H](F)CC; C[C@@H](F)CC` for a mirror pair. Drawing indices start
at 0. **Chair flip** compares axial crowding while preserving up and down.
In **Resonance**, try `CC(=O)N` and compare the neutral and charge-separated
drawings. Follow the numbered nitrogen lone pair and carbonyl pi bond.

For a conceptual question, choose **Problem example → Hybridization**,
click **Load problem example**, edit `Structures` and click **Open problem**.
Use one SMILES per entry, separated by semicolons. Also try **Acidity**,
**Carbon classes**, **Resonance**, **Conformation** or **Naming**.
For **Basicity**, try `Nc1ccccc1; CCN`. The stronger base has the higher
conjugate-acid pKa. The model ranks selected nitrogen bases only when
ranges separate. **Carbocation stability** compares simple acyclic alkyl
ions before rearrangement. **Aromaticity** explains how conjugation and
planarity affect electron counting. For **Resonance**, try `CC(=O)[O-]`
to compare contributors with the same atom numbers.
Carbon classes count directly bonded carbon neighbors. The numbered drawings use
input order starting at zero. Acidity uses approximate donor ranges and
normally leaves overlaps unranked. For a question about ordering methanol,
ethanol, isopropanol and tert-butanol in water, the reader can load all
four condensed labels and explain the aqueous trend. Naming requires an exact offline library match.
These are guided tools: the page index does not supply the structures.

For **Missing reagent and intermediate**, try this in **Problem text**:

```text
Task: synthesis
Structures: C=CCC; ?; CCCC=O
Reagents: ?; PCC
Choices: BH3; HBr
```

Here hydroboration and oxidation give butan-1-ol; PCC converts it to
butanal. A match is relative to the supplied choices. Use `Starts` for a
missing initial molecule or `Partners` for a coupling, with `-` for each
arrow without a partner. `formula:C2H5D` distinguishes D from H.

**Mechanism steps** shows each intermediate and electron transfer. For
curved arrows in **Reactions**, click **Explain selected path**. Compare
two proton transfers with these executable examples:

```python
import organic_chemistry_toolkit as octk

for substrate, reagent, solvent in [
    ("CC[Mg]Br", "D2O", "THF"), ("CC#C", "NaNH2", "liquid ammonia")
]:
    flow = octk.generate_mechanism(substrate, reagent, solvent, show=False)
    print(flow["steps"][["action", "arrow_guide", "after"]])
```

The first tracks both deuteriums and shows formal magnesium and OD
fragments. In the second, amide takes the terminal alkyne proton to
form ammonia. These diagrams track electrons, not solution speciation.

See the [frozen Fall 2015 benchmark](benchmarks/v1110/f15_protocol.md)
for the difference between reading a page and solving a supplied reaction.

See [the Fall 2016 retest](benchmarks/v1110/exam_pilot.md#fall-2016-development-retest)
for the difference between automatic results, reviewed structures and
predictions made from supplied structures.

### Protected synthesis

Try `CC(O)CC(=O)OC.C[Mg]Br>>CC(O)CC(C)(C)O` in Problems. Set **Total steps**
to 4 and **Forward levels** to 1 in Retro. Click **Compare routes**.
The alcohol would consume the organometallic reagent. The protected route
masks it, uses the same stock partner twice, then restores the alcohol.
The ketone is a formal intermediate, not a proposed isolation.

```python
import organic_chemistry_toolkit as octk
plan = octk.plan_retrosynthesis(
    "CC(O)CC(C)(C)O", ["CC(O)CC(=O)OC", "C[Mg]Br"],
    max_steps=4, max_nodes=100, forward_depth=1,
    carbon_stock=True, review_competition=True, show=False)
print(plan["steps"][["reaction", "check", "rationale"]])
```

The planner can also mask a competing amine for alcohol acylation, or a
carbonyl before making a Grignard reagent for epoxide opening. Review
workup compatibility and possible acyl migration. See [seven new reaction
rules](benchmarks/v1110/families.md) and the [stock checks](benchmarks/v1110/challenges.md).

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

**Warped NMR scan or several plots on one page?** Set the two horizontal
edges and their ppm values, high to low. End the vertical crop just above
the printed axis. Click **Find intermediate ticks** to follow the rule
below that panel. It estimates a regular ppm grid from the edges and tick
count, without reading the numbers. Check the pink marks and the proposed
ppm values against the print. Correct **Interior ticks** as needed: one
`pixel ppm` pair per line, in left-to-right order, excluding endpoints.
Use pixels from the full page. Clear this field to return to linear mapping.
For practice click **Try carbon example → Find intermediate ticks**:
`250 160` means pixel 250 marks 160 ppm. Then click **Extract peaks**.

**IR units:** Choose the printed unit yourself. For a wavelength axis
select **µm** or **nm** and enter the tick values as printed. The reader
converts each position to cm⁻¹ after locating it. Near-IR peaks outside
400–4000 cm⁻¹ are available as CSV but do not transfer to mid-IR tools.
If spacing changes at a printed tick, choose **Read split IR scale (cm⁻¹)**
before **Read horizontal axis**. Leave crop extrapolation off. Check the
junction and endpoints. The reader needs three labelled intervals per side.
If it fails, uncheck split mode, read one linear section at a time and save
the first list before changing the crop.
Check missed peaks, grid lines and solvent signals. EI positions go only
to **Overlay**. The reader does not interpret question text.

**¹H review:** After **Extract peaks**, choose the solvent, optionally
flag water, then click **Suggest groups**. For apparent J estimates enter
the proton frequency in MHz first (0 means unknown). At 400 MHz a 0.0175 ppm
spacing corresponds to 7 Hz. A tentative `dd` can also be two doublets;
unresolved or overlapping lines may have no estimate. Inspect the individual line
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

Optional: [fit a local extended V2 model](benchmarks/v1110/shifts.md) for
rare carbon environments. In Overlay click **Load extended V2** when the
file is detected, or enter its path and choose **V2 pooled**. A `local v2 pooled
shell` estimate uses related sites without a solvent correction.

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

📖 [V1.11.5 User Guide (PDF)](https://github.com/leerajiv19-create/organic-chemistry-toolkit/blob/v1.11.5/Organic_Chemistry_Toolkit_V1.11.5_Guide.pdf)

The package guide includes:
- All 189 functions with examples
- Reaction prediction and retrosynthesis
- Spectroscopy and laboratory calculations
- Interactive dashboard tutorials
- CHMB41, CHMB42 and CHMC42 study tools
- Complete reaction reference
