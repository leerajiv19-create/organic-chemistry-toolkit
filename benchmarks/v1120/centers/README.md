# Phase 1: predict reaction centers from reactants

Protocol before training: sample 50,000 distinct training reactions through
2012, 2,000 validation reactions from 2014 and 3,000 test reactions from
2015–September 2016. Use a deterministic shuffle within each split. Exclude
PaRoutes n1 reaction patents and products. Reject repeated patents across
splits, repeated stereo-stripped reactant sets or products, multiple
products, invalid/incomplete product maps, excessive edits and large graphs.
This is chronological transfer, not a scaffold or patent-family split.

Predict both endpoints of each changed heavy-atom bond. Include broken
bonds to leaving atoms but ignore bonds wholly inside omitted fragments.
Only the left reaction field is visible. No products, agent field, atom
maps, patent, year, row position or reaction class as model features.
Exclude reactions without a bond edit (including stereo-only changes).
Labels are inferred from patent extraction, not expert adjudication.

Compare a no-message atom classifier to a four-layer graph classifier.
Use the same atom features, weighted loss and training rows. Pick the
threshold by validation micro F1, then freeze predictions before test
scoring. Report precision, recall, F1, exact center sets and top atom hit
(fractional credit across tied maxima). No product prediction in Phase 1.

## Using the experiment

From the project root, try an acid chloride and a primary amine:

```sh
python -I benchmarks/v1120/centers/predict.py "CC(=O)Cl.CCN"
```

Read the numbers as zero-based RDKit atom indices in your input. Stars
mark scores at or above the validation threshold. A hand check for this
example is the carbonyl carbon (1), leaving chlorine (3) and nitrogen (6).
Scores are from a weighted classifier, not calibrated probabilities.
Use dot-separated reactants with at most 72 atoms. The model cannot see
conditions and may miss competing sites. It does not determine the product,
favorability, mechanism or stereochemical outcome. This is a development
experiment outside the installed planner. Inference uses NumPy and RDKit.

## Reproduction

Download the [grants archive](https://ndownloader.figshare.com/files/8664379)
from [Lowe v1](https://doi.org/10.6084/m9.figshare.5104873.v1) (CC0).
SHA-256: `d10f8ecb013d3f7bc85abdf6a8c5da8a7dd992931c1fda5db14fbd764343bc4e`.
Extract `1976_Sep2016_USPTOgrants_smiles.rsmi` under the system temporary
directory's `opencode` folder. Place the [PaRoutes n1](../paroutes36/README.md)
file `paroutes-v2-n1.json` there for exclusions. See [data sources](../../../DATASETS.md).
Use a fresh working copy and temporary directory for regeneration: scripts
write new artifacts exclusively. Keep the frozen manifest and results.

```sh
python -I benchmarks/v1120/centers/check.py
python -I benchmarks/v1120/centers/prepare.py
python -I benchmarks/v1120/centers/check.py --audit
python -I benchmarks/v1120/centers/train.py
python -I benchmarks/v1120/centers/evaluate.py capture first.npz
python -I benchmarks/v1120/centers/evaluate.py score first.npz
```

Only training requires PyTorch. Preparation verifies the extracted data
digest, and `manifest.json` records accepted partitions and rejection
counts. Local partitions are stored under `opencode/octk-centers-v1`.
The optional audit derives endpoints independently from neighbor lists
on 500 seeded training records. This checks label extraction, not the
underlying patent atom assignments. RDKit may warn about isolated H
spectators: 3,378 training inputs have explicit H atoms; none is labeled
as a center.
The training script never loads the test rows. Neither scores nor labels
enter the synthesis planner.

The atom model uses element, degree, hydrogen count, charge, aromaticity,
ring and stereochemical indicators and double/triple bond counts. The MPNN
adds four 64-channel updates with bond-order-weighted neighbors and a
shared mean across all reactant atoms. This comparison measures the whole
architecture change, including parameter count and global context.
Both use seed 41, eight epochs of class-weighted binary cross entropy
and validation selection across epochs and thresholds 0.01–0.99.
Uncertainty estimates resample test patent IDs 2,000 times in pairs;
they do not account for patent families, extraction errors or training
seed variability.

## Frozen Phase 1 result

`first.npz` SHA-256 `6f9479a04a0057859dd6b9089f93e735e28f5afc4b040c20ac3adc6cab4d96bb`.
On 3,000 later reactions from 1,604 patents, 11,050 of 106,505 atoms
had center labels. All reactions scored. Validation selected epoch 6
and threshold 0.79 for the atom model, epoch 8 and 0.86 for the MPNN.

| Metric | Atom only | MPNN | Paired gain, 95% interval (percentage points) |
| --- | ---: | ---: | ---: |
| Precision | 40.49% | 66.22% | 24.55–26.95 |
| Recall | 48.82% | 70.90% | 20.93–23.28 |
| Micro F1 | 44.27% | 68.48% | 23.21–25.20 |
| Exact reacting atoms | 34/3,000 | 682/3,000 | 20.01–23.25 |
| Top atom hit, tie-adjusted | 61.83% | 81.91% | 18.32–21.98 |

The MPNN included all labeled atoms plus extras in 863 reactions, missed
atoms without adding extras in 450, and did both in 1,005. Its top atom
is a useful candidate; treating the thresholded set as a hard constraint
would exclude many correct answers. Phase 2 should rank alternative
edits and retain independent forward checks.

The 218,400-byte MPNN ran on CPU without importing PyTorch, scoring the
test inputs in 4.15 seconds versus 2.82 for the atom model (single run).
Maximum validation score difference after NumPy export was 0.00000114.
The acid chloride example above selected exactly indices 1, 3 and 6.
