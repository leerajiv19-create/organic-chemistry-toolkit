# Offline ¹H NMR group estimates

The estimator first applies the existing environment rules, then refines
specific parent classes. The same carbon can be next to both oxygen
and a benzene ring: a benzylic OCH₂ needs a different estimate from
an ordinary ether. Specific acetal and epoxide assignments take priority.
NH and OH remain exchangeable. No solvent correction or fit is applied.

## Checks

Run from the checkout with `src` on `PYTHONPATH`:

```powershell
$env:PYTHONPATH = "src"
python benchmarks/v170/nmr_reference.py
python benchmarks/v1120/proton_groups.py "test problems + data/Spectra/nmrshiftdb2.nmredata.sd" 2
```

The [published CDCl₃ examples](../v170/nmr_reference.py) are a reviewed
regression panel. Mean absolute error (MAE) decreased from 0.148 to
0.077 ppm on 28 shifts, retaining 28 range and 28 splitting matches.
The 38 carbon assignments retained 6.804 ppm MAE. The historical script
calls all positions midpoints, including the new group estimates.

For the broader check use the [same local NMReDATA snapshot](../v180/README.md)
and connectivity hash. Compare the current rules with their proton
refinements disabled. Within each fold keep the first eligible proton
record per connectivity, not the first record of either nucleus. Match
explicit proton assignments by label, value and heavy-atom index,
including NH and OH. Score each assigned H with a finite baseline, not
one vote per molecule. Both faces share the same rule estimate. The
script checks unchanged integral and splitting for scored sites.
Depositions can contain errors; equivalent H, close analogues and
measurements under different conditions are not independent replicates.

The first fold (0) informed scope decisions. With a uniform alcohol OH
estimate, error rose from 1.36 to 1.84 ppm on 261 assignments. With one
estimate for all primary arylamines, it rose from 1.50 to 1.90 on 82.
Retain the alcohol OH fallback and restrict the aniline rule to simple
phenyl environments. Keep the aryl methyl position at 2.35 ppm and
restrict the amine methylene refinement to acyclic tertiary amines.
These are reviewed comparisons, not a blind test. The optional local
shift models are not loaded.

## Results by attached atom

MAE in ppm, old → revised. Folds 0 and 1 were evaluated before adding
the N-ethyl methyl rule; fold 2 checks the final rules. These are local
comparisons on existing data, including partitions previously available
for optional model development. They are not new independent experiments.

| Fold | Connectivities | C–H | N–H | O–H |
|---|---:|---:|---:|---:|
| 0 | 3,299 | 0.6066 → 0.5794 (23,301) | 2.7602 → 2.1446 (690) | 2.8174 → 2.2583 (539) |
| 1 | 3,364 | 0.5897 → 0.5625 (24,467) | 2.5820 → 2.0659 (708) | 2.7929 → 2.2927 (542) |
| 2 | 3,353 | 0.5922 → 0.5639 (24,435) | 2.6664 → 2.0309 (681) | 2.7487 → 2.2288 (557) |

For simple aniline NH₂, fold 0 worsened (0.780 → 0.897 ppm, three
assignments), while folds 1 (1.515 → 0.335 ppm, six) and 2
(1.380 → 0.524 ppm, seven) improved. That is
too little evidence for a calibrated default. Phenol OH still has
large errors even after improvement. A separate solvent-aware study
needs more than the 9, 7 and 10 CDCl₃ N–H assignments in these folds.

Selected changed groups from fold 2, across solvents:

| Group | Assigned H | Old MAE | Revised MAE |
|---|---:|---:|---:|
| Allylic methyl | 396 | 0.526 | 0.197 |
| Ester OCH₂ | 308 | 0.445 | 0.215 |
| Ether methoxy | 138 | 0.479 | 0.125 |
| Benzylic OCH₂ | 90 | 0.998 | 0.219 |
| Amide NH | 113 | 2.719 | 1.726 |
| Phenol OH | 155 | 5.823 | 3.954 |
| Secondary alcohol CH | 355 | 0.440 | 0.433 |
