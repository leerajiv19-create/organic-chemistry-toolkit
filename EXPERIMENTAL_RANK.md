# Which ligands ranked higher in a Suzuki screen?

In **Reasoning**, set **Screen solvent** (the liquid used in the experiment)
to THF and **Screen reagent** (the additive tested alongside the catalyst)
to K3PO4. Click **Compare ligands**. Each row represents a molecule that
can bind the metal catalyst, or a control. Change the reagent to NaOH and
compare the leading entries. The mixture drawing is independent of this exercise.

Choose a solvent and reagent from the screen to compare 11 ligands and a
no-added-ligand control. A higher point total means that the entry more often
gave a higher product UV area than alternatives in the training panels.
**Points are not yield percentages, probabilities or major-product predictions.**
The model does not take a molecule as input or recommend conditions for a new synthesis.

```python
from organic_chemistry_toolkit._experimental_rank import (
    _SOLVENTS, _REAGENTS, _SCOPE, _rank_ligands,
)

print(_SCOPE)
print(_SOLVENTS, _REAGENTS)  # editable dropdown choices
rows = _rank_ligands("THF", "K3PO4")
print(rows[:3])  # CataCXium A (220), P(Ph)3 (200), P(Cy)3 (178)
```

This optional private example runs offline with embedded aggregate scores.
Display all rows so tied ranks stay visible. `"None"` is a literal screen
control, not a missing value. The ranker rejects unknown settings.

## What was measured

[Perera et al., Science (2018), Data File S1](https://doi.org/10.1126/science.aap9112),
via [IBM RXN's pinned workbook copy](https://github.com/rxn4chemistry/rxn_yields/blob/d9e6b87ce1b881978490d68bfc00021e3b48127a/data/Suzuki-Miyaura/aap9112_Data_File_S1.xlsx).
SHA-256: `a869e020ba31bd5676c67a4791c3b7384711b5216de6af444b8cd0a24c284640`.
We use Sheet1 `Product_Yield_PCT_Area_UV`, a chromatographic readout,
not isolated yield. Mass ion counts, reaction numbers and product features
are never inputs. The workbook stays under ignored `build/phase59/`.

Of 5,760 measurements, 192 use `THF_V2` or `MeOH/H2O_V2 9:1` only in the
held-out block. Exclude these settings rather than equate them with ordinary
THF or MeOH. Trim ligand whitespace. Group by exact partner pair, solvent
and reagent; each panel includes all 12 entries under Pd(OAc)2.

* Train: 1a–1d × 2a–2c, quinoline electrophiles with organoboron partners,
  384 panels (4,608 measurements).
* Test: 1e–1g × 2d, quinoline organoboron partners with a bromide,
  80 panels (960 measurements). Neither exact partner appears in training.
  The coupling roles reverse, but the same product scaffold, screen conditions
  and related reactant variants recur. This is **not** scaffold-disjoint or
  independent laboratory validation. All three test pairs share 2d.

For each solvent/reagent setting, compare each ligand with the other 11
within each of 12 training pairs. Award two points for a higher UV area,
one for a tie, zero otherwise (maximum 264). Pooling all settings instead
gives a single baseline ordering. No tuning or refit on test rows.

## Held-out results

| Ranking | Pair concordance ↑ | Top hit ↑ | Mean UV gap ↓ |
|---|---:|---:|---:|
| Solvent + reagent | 68.07% | 23.13% | 13.27 |
| Pooled training order | 62.30% | 23.75% | 11.65 |
| Uniform random, exact expectation | 50.00% | 10.63% | 26.61 |

For each panel, concordance counts correct orderings among unequal measured
pairs, crediting half for predicted ties. Average over 78 informative panels;
two all-tied panels have no comparable pairs. Top hit counts any measured
maximum; gap is the maximum minus the chosen UV area in percentage points.
Both average over all 80 panels, breaking predicted ties uniformly in expectation.
The context model improved pair ordering **but lost to pooling on both top-pick
metrics**. The three test pairs contributed 16, 32 and 32 panels respectively;
their context concordances were 73.83%, 67.40% and 66.23%. Panels are correlated,
and small UV differences need not be experimentally meaningful.

## Reproduce from a source checkout

In a development environment with the checkout installed editable, run:

```sh
python -m pip install openpyxl==3.1.5
python benchmarks/v1120/phase59/train.py --download
python benchmarks/v1120/phase59/train.py --weights
```

Only the first download requires network access. The script verifies the digest,
checks panel completeness and disjoint identities, fits from training rows,
compares all embedded scores with the fit and prints aggregate and per-pair
JSON metrics. `--weights` prints just the regenerated Python constants.
