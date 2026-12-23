# Solvent-aware ¹H group centers

Use **Spectra → Predict from structure → ¹H NMR · drawing + shifts**.
Choose the experimental solvent, not the solvent that gives the closest
answer. Blank model path uses group rules. If a local model is available,
its file path can also be used from Python:

```python
from pathlib import Path
import organic_chemistry_toolkit as octk

data = Path("test problems + data/Spectra")
model = data / "shift-model-v2-neighbors.json"
print(octk.predict_h_nmr("Cc1ccc(N)cc1", solvent="CDCl3",
                         shift_model=model if model.exists() else ""))
```

Use the `method` column to distinguish solvent-specific estimates from
pooled estimates and fallback rules. The solvent column records the
requested medium, not proof that every row was corrected. `support` is
the smallest supporting training count among applied terms, not the
number of identical molecules. The displayed range is still the rule
range and a fitted estimate can lie outside it. Neither pH, temperature
nor concentration is inferred. The H counts are structural. The drawing
view omits peaks at risk of deuterium exchange in D₂O or CD₃OD. The
table keeps those rows for inspection. Overlay can split selected CH₂
groups; the predictor retains centers for atom-indexed couplings.

## Local reproduction

Use Python 3.11, RDKit 2026.09.2, NumPy, pandas and SciPy. Start with
the [NMReDATA snapshot](../v180/README.md) and the
[local V2 shell model](../v1110/shifts.md). `shifts.py` produces the
path model; skip that step if it already exists. The scripts require
the original snapshot and path-model digests and write new files only.
Keep all measurements and model files outside distributions.

```powershell
$env:PYTHONPATH = "src"
$data = "test problems + data/Spectra"
python benchmarks/v1120/shifts.py $data
python benchmarks/v1120/solvent_shifts.py train $data "$data/shift-model-v2-exchange.json"
python benchmarks/v1120/solvent_shifts.py refine $data "$data/shift-model-v2-neighbors.json"
python benchmarks/v1120/solvent_shifts.py evaluate $data "$data/shift-model-v2-neighbors.json"
```

Use the [proton panel](proton_groups.md) assignment filters and split.
Training uses connectivity folds 1–4, evaluation fold 0. This is a
reviewed development comparison, not a new blind test. No labels from
fold 0 entered coefficient fitting. Close analogues can span folds.
Score every explicit assigned proton with a finite baseline, including
flagged exchange sites, against the same atom in each arm. Never rematch
to the nearest prediction. Two face rows use the same group center.

The first extension adds 308 NH/OH environments, including 12 solvent
keys, to the existing substituent-path estimates. Take the median of per-structure
medians, requiring six distinct connectivities. Search solvent-specific
Morgan shells from radius 3 down to 1, then pooled shells. Ignore D₂O
and CD₃OD for exchange fitting. An additional robust ridge fit tests
residuals from neighboring atom environments up to five bonds away.
It uses the existing path fitter (minimum 15 training structures per
feature) on 92,891 training sites, retaining 28,732 coefficients. It
does not require a GPU or training libraries at inference.

Local SHA-256 digests for the original run:

- Exchange: `b23efd52b99254b3fa81d67364fd7cedb1d2ae16653c36eaea2aa51dcfef6956`
- Neighbors: `69d0ae71cc2bd51ab683f9ee3132ae939c33a90d39a762afd8e1cfbc134dad52`

## Scope decisions

Uniform CDCl₃ rules for alcohol and phenol OH were withdrawn. In a
leave-one-connectivity-out diagnostic on the training folds, the
initial CDCl₃ adjustments increased NH/OH MAE from 1.67 to 1.77 ppm
(102 assignments); DMSO-d₆ reduced it from 2.04 to 1.42 (102).
For CDCl₃ alcohol OH alone the error was 1.51 → 1.78 ppm. DMSO-d₆
rules for alcohol OH helped (1.59 → 0.81). Prefer supported local
estimates to rule overrides. The solvent rules are illustrative,
not experimental constants. Records with unspecified solvent can
support pooled predictions but not solvent-specific corrections.

## Reviewed fold 0 results

MAE in ppm. **Exchange** includes the earlier carbon model plus the
NH/OH extension. **Pooled** uses the neighbor model with solvent blank.
**Final** uses that model with the reported solvent when recognized.

| Attached atom | Assigned H | Rules | Solvent rules | Exchange | Pooled | Final |
|---|---:|---:|---:|---:|---:|---:|
| C | 23,301 | 0.5793 | 0.5793 | 0.2572 | 0.2302 | 0.2292 |
| N | 690 | 2.1446 | 2.1349 | 1.5298 | 1.4484 | 1.4340 |
| O | 539 | 2.2583 | 2.2194 | 1.4940 | 1.4130 | 1.3683 |
| S | 14 | 2.1912 | 2.1912 | 2.1912 | 2.1912 | 2.1912 |

Across 24,544 assignments the weighted MAE fell from about 0.661 to
0.289 ppm. Chemistry context accounts for most of the gain. On the
3,768 C–H assignments with recognized solvents, pooled → final was
0.2075 → 0.2013. In CDCl₃ (2,401) final C–H MAE was 0.1821; D₂O
(485) 0.2048; DMSO-d₆ (260) 0.3005; CD₃OD (414) 0.1987.

Not every comparison improved. For acetone-d₆, solvent conditioning
raised C–H error from 0.1239 to 0.1270 (69); in pyridine-d₅ the neighbor
extension raised it from 0.2092 to 0.2397 (15). In CDCl₃ the four changed
rule-only NH assignments worsened (1.033 → 1.118), and final OH error
was 1.735 vs 1.641 for rules (19). Only 29 NH and 39 OH assignments
had recognized solvent labels. Missing exchange peaks, pH and differences
in compound mix preclude a general solvent-effect claim.

## Small-molecule reference check

The 28 [CDCl₃ reference shifts](../v170/nmr_reference.py) favor the
built-in rules: MAE 0.077 ppm, versus 0.103 with the exchange model
and 0.084 with its neighbor extension. The latter places the nitromethane
methyl at 3.44 vs 4.33 ppm measured. A broad first-shell match can miss
the effect of substituents. No compound-specific override was added.
Use the model as a second estimate, not a guarantee of lower error on
each molecule.

On the [D₂O handbook checks](../v180/handbook.py) the 21 carbon-bound
positions gave 0.199, 0.164 and 0.147 ppm respectively using structural
group centers for both H6 positions. This does not assign individual faces.
