# V1.11 local: seven reaction families

These are original connectivity controls. Each row has a forward example and
an inverse checked by replay against the exact input structures. The four
carbonate rules complement the existing **amine** Cbz/Fmoc rules.

| Transformation | Example inputs → principal product | Scope |
| --- | --- | --- |
| Cbz alcohol protection / deprotection | `CCO` ↔ `CCOC(=O)OCc1ccccc1` | Primary alcohol adjacent to saturated carbon; hydrogenolysis on removal |
| Fmoc alcohol protection / deprotection | `CCO` ↔ `CCOC(=O)OCC1c2ccccc2-c2ccccc21` | Same alcohol scope; base-promoted elimination on removal |
| Aryl alkyl urea formation | `O=C=Nc1ccccc1` + `CCN` → `CCNC(=O)Nc1ccccc1` | Aryl isocyanate and primary alkylamine |
| Aryl alkyl thiourea formation | `S=C=Nc1ccccc1` + `CCN` → `CCNC(=S)Nc1ccccc1` | Aryl isothiocyanate and primary alkylamine |
| Diaryl sulfide coupling | `Brc1ccccc1` + `Sc1ccccc1` → `c1ccc(Sc2ccccc2)cc1` | Aryl bromide and arenethiol; only non-ring C–S cuts |

Chloroformates are implicit reagents. Removal retains the substrate oxygen;
the reverse proposes a specific masked precursor, not a unique history.
Both partners are explicit stock in each coupling. Either orientation of
an asymmetric diaryl sulfide may give a cut. No preference is assigned.

## Controls

`tests/test_advanced_families.py` checks five stereochemical examples (seven
directions), eleven local mismatches, ten compatibility blocks and four
unrelated inverse targets. It compares isomeric structures, including E/Z,
and checks atom origins for the three couplings. Examples of exclusions:
additional reducible groups during Cbz removal, a second Fmoc mask during
base treatment, diamines, and competing aryl iodides. These are conservative
screens, not a complete model of chemoselectivity.

Local in-memory registration: **37 passed** (30 focused cases plus the
seven new rows of the shared family test). To repeat with the full registry:

```console
python -m pytest tests/test_advanced_families.py tests/test_disconnections.py::test_family_products_and_reverse
```

These checks measure candidate inclusion and
one-step replay, not yields, mechanisms, textbook coverage or autonomous search.
