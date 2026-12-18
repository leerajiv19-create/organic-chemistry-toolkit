# Phases 10–11: migration and chair checks

Local working tree, 2026-12-17. Read the original diagrams in the local course
PDFs; page references below are PDF indices starting at 1. No pages are
distributed. The probes and expected structures are in `tests/test_phase1011.py`.

```python
from organic_chemistry_toolkit import generate_mechanism

for reagent, start in [
    ("Beckmann", r"C/C(=N\O)c1ccc(Cl)cc1"),
    ("Curtius", "ClC[C@H](C)C(=O)N=[N+]=[N-]"),
    ("Baeyer-Villiger", "CC(=O)C1CCCCC1"),
    ("NaBH4", "O=C1CCC(C(C)(C)C)CC1"),
]:
    run = generate_mechanism(start, reagent, show=False)
    print(run["candidates"][["products", "rank", "stereo"]])
    print(run["steps"][["path", "action", "transfers", "verified"]])
```

Use `show=True` for drawings. Select the named oxidation profile for ketone
migration; plain `mCPBA` is the existing alkene epoxidation profile.

## Evidence and scope

| Original | Verified portion | Limits |
|---|---|---|
| CHMC42 solutions p. 462, problem 3 | Supplied para-Cl as X in the anti-aryl ketoxime. Aryl migration gives the acetanilide; reversing geometry gives the N-methyl benzamide. Both appear with unspecified geometry. | Six steps including aqueous workup. No Hammett analysis, pre-isomerization, fragmentation or activation of oxime sulfonates. |
| CHMC42 solutions p. 457, 38.12 | The ortho-amino acyl azide releases N2 and reaches the drawn aryl isocyanate. | **Intermediate only**. Thermal concerted arrow model, no assertion of a free nitrene. The source continues to a cyclic urea; the profile stops before trapping. |
| CHMC42 solutions p. 413, 36.8 first and third structures | Exact stereochemical inclusion for fused-ring expansion and the enantiopure symmetric ketone. Both ring-expansion candidates replay; the symmetric ketone gives one distinct ester. | No preference assigned. The aryl aldehyde is outside this mechanism profile. |
| CHMB41 + 42 text p. 810, §16.12 | Cyclohexyl methyl ketone includes cyclohexyl acetate and the alternative methyl ester. Three-step peracid ledger includes peroxide cleavage and neutralization. | mCPBA represents the peracid instead of the illustrated trifluoroperacid. The book favors cyclohexyl migration; this profile leaves migration unranked because alignment is not evaluated. |
| CHMB41 + 42 text p. 788, §16.5 problem 20c | 4-tert-butylcyclohexanone gives both exact relative alcohol configurations. The trans product has equatorial OH in the tert-butyl-equatorial chair. | The question supplies the substrate, not a ratio. Axial hydride approach is a qualitative small-hydride torsional model. Rank only with default or MeOH/EtOH medium and no explicit temperature. Straight-chain C4 alkyl alternatives stay unranked. |
| Exams `11answer.pdf` p. 4, 2e | NaBH4 then workup: levulinic acid gives the drawn hydroxy acid connectivity. With face enumeration both enantiomers replay without preference. | The key gives connectivity only. Acid/base consumption and lactonization are not modeled. |

The retention controls compare exact structures, including a chloromethyl
example whose CIP letter changes on replacing carbonyl carbon by N. The chair
control independently embedded both alcohols with RDKit (seed 42, MMFF
optimization): projections of the tert-butyl and OH bonds on a common fitted
ring normal had opposite signs for trans and equal signs for cis. This checks
geometry, not rates or populations. The reaction ledger checks atoms, isotopes,
charge, electrons and closed shells after each transfer group; the final
organic product must match the predicted isomer.

## Local validation

`python -m pytest -q tests/test_phase1011.py tests/test_prediction.py tests/test_carbonyl_flow.py tests/test_migration_scope.py tests/test_rearrangement_scope.py`

205 passed, including 19 new cases. Headless drawing smoke checks exercised
all four profiles (Matplotlib Agg warnings; no interactive visual inspection).
No new whole-problem coverage or autonomous solving score is claimed.
