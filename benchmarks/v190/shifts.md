# Optional local shift model V2

Use the same [nmrshiftdb2 NMReDATA export and V1 model](../v180/README.md)
as the frozen benchmark. From the checkout, with the toolkit installed:

```powershell
$data = "test problems + data/Spectra"
python benchmarks/v190/shifts.py "$data/nmrshiftdb2.nmredata.sd" "$data/shift-model-v2.json"
python benchmarks/v190/shift_compare.py "$data/nmrshiftdb2.nmredata.sd" "$data/shift-model.json" "$data/shift-model-v2.json"
```

The first command creates a **new** `octk-morgan-2` JSON file and refuses
to overwrite it. Keep the data and both models local. No download, training
data or fitted model is required for the toolkit's rule estimates.
Append `--handbook-only` to the comparison command to reproduce the
three-example check instead of the held-out evaluation.

For example, inspect the terminal CH₂ in propene:

```python
from rdkit import Chem
from organic_chemistry_toolkit import predict_h_nmr
from organic_chemistry_toolkit._shift_v2 import _refine_v2

mol = Chem.MolFromSmiles("C=CC")
path = "test problems + data/Spectra/shift-model-v2.json"
print(_refine_v2(mol, predict_h_nmr(mol), path, solvent="CDCl3"))
```

Atom 0 gives two one-proton rows near 5.13 and 5.25 ppm in this fit.
The two sites differ in their relation to the methyl group across the
double bond. The table does not identify which shift belongs to which site.

## Split and features

RDKit 2026.09.2, source SHA-256
`831a31e78b004a308c7c40989e27d30698a34c506e722a91c78b6ed448fc4720`.
The scripts import the frozen `v180.assigned.records` reader, including
its assignment filters and first eligible record per non-isomeric SMILES.
64,723 records read; 33,374 training structures and 8,279 held out by
connectivity hash. No test assignments enter fitting. This does not exclude
close analogues, shared literature or errors in deposited assignments.

Start with a radius-1 Morgan median for each nucleus. Learn successive
corrections to the residual for small ring size, neighboring and next-nearest
groups, complete radius-2 to radius-4 neighborhoods, then solvent at radii
1 and 2. Each training structure contributes one median per key. Average
matched partial-group corrections within each shell. Shrink corrections
toward zero (`n/(n+k)` with k = 5, 6, 12, 2, 2, 2, 10, 8 in order).
Require eight structures for the initial median, ring and partial groups,
four for later corrections. Without the initial median, use the original
rule. `support` is the minimum number of training structures among terms
used, not a confidence interval. The model contains 15,589 H terms, 47,006
C terms and 88 pair-gap terms.

`solvent=""` gives pooled estimates. Supported labels and training structure
counts from `NMREDATA_SOLVENT`: CDCl3 (1,927), DMSO-d6 (304), CD3OD (242),
acetone-d6 (119), D2O (94), C5D5N (77), C6D6 (54), CCl4 (50). Case is
ignored. `DMSO-D6, C2D6SO`, `C2D6SO`, `(CD3)2SO` and `(CD3)2CO` are
recognized aliases. Other labels and mixtures use pooled estimates.
30,507 training structures had no recognized solvent. `method` names
the solvent only when a correction applies; for example C6D6 has only
carbon corrections here. These are associations with reported conditions,
not solvent changes measured on the same molecule. No temperature, pH,
field or concentration correction is inferred.

## Held-out results

All three methods scored exactly the same finite assignments. The model
column counts assignments given a fitted estimate; other scored assignments
use the rule fallback. MAEs are in ppm, per assignment.

| Nucleus | Structures | Scored | Model | Omitted | V1 MAE | V2 pooled | V2 with reported solvent |
|---|---:|---:|---:|---:|---:|---:|---:|
| ¹H | 2,991 | 20,637 | 19,872 | 21 | 0.3469 | 0.2950 | 0.2945 |
| ¹³C | 6,468 | 68,937 | 66,472 | 173 | 4.1219 | 3.3409 | 3.3370 |

Most improvement comes from the structural model. On just the sites
with solvent terms, pooled → solvent-aware MAE was 0.1933 → 0.1887
for 2,062 H assignments and 2.4772 → 2.4480 for 9,230 C assignments.
The CCl4 carbon subset worsened (26 assignments, 1.5560 → 1.6218 ppm
MAE). Sparse strata are not reliable validation
of individual solvents.

## CH₂ handling

Only split a single-carbon, two-proton row with a supported center.
For sp³ CH₂ require assigned stereocenters, none unassigned, and different
non-mirror products on virtual D substitution. This extends the screen to
ring and remote sites. For terminal C=CH₂ check that the two substituents
opposite CH₂ differ by symmetry. Estimate a symmetric gap around the
predicted center from the median absolute separation of two deposited
assignments, including coincident values. Training pools ring and chain
sites separately in molecules with possible stereocenters (including
unassigned ones), and vinyl sites separately. Use the most specific
supported radius 2, radius 1 or class median (≥8 structures); below
0.02 ppm retain one row. Two `m` rows of one H each indicate unspecified
multiplicity. No pro-R/pro-S, cis/trans assignment, J or experimental
resolution follows. Near-equivalent sites can be over-separated.

Following V1, sort shifts within a site; if multiplicities of reported
and predicted positions differ, repeat the predicted median for each
assignment. Of 708 two-assignment H sites with distinct shifts, V1
separated 13 and V2 separated 204. V2 also split eight sites with two
equal reported shifts (V1: zero). MAE across the distinct pairs was
0.3139 ppm V1, 0.2584 pooled and 0.2589 with solvent, a small regression
from pooled. These counts measure separation, not correct stereo labels.

The [handbook panel](../v180/handbook.py) regressed: MAE 0.1852 ppm pooled
and 0.1946 ppm with D2O vs 0.177 ppm V1 on 21 positions. All three H6 pairs
separated but received the same 3.652/3.817 ppm D2O estimates; 0/6 dd labels.
Morgan features do not encode stereochemistry. The substitution test
affects eligibility, not the fitted shift or the gap's stereochemical order.
