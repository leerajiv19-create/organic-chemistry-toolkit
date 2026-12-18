# V1.12 chemistry: competing carbocation pathways and epoxide opening

Development replay with manually supplied structures. Sources checked visually:
CU3451 Fall 2010 `51HYF10ex4` paper and key p. 5; Bruice 8e, printed
pp. 248–249 and 514; Clayden solutions, printed pp. 489–490. These cases
have been seen. They do not change the blind paper score or frozen textbook
panels. No optical recognition, autonomous synthesis or measured yields are scored.

```python
from organic_chemistry_toolkit import generate_mechanism

a = generate_mechanism("C=CC(C)(C)C", "HCl", enumerate_faces=True, show=False)
g = generate_mechanism("CC(C)[C@@H]1[C@@](C)(CC)O1", "Me2Cu(CN)Li2", show=False)
for replay in (a, g):
    print(replay["candidates"][["products", "rank", "assessment"]])
    print(replay["steps"][["path", "action", "verified"]])
```

## Q4a

The paper specifies heat but gives no temperature or solvent. Neither is
invented; the replay tests ionic pathways only. Previously direct secondary
capture was a single unspecified stereocenter. With `enumerate_faces=True`:

- Secondary cation → `C[C@H](Cl)C(C)(C)C` and `C[C@@H](Cl)C(C)(C)C`.
  Equal amounts **within this pair** follow from mirror symmetry in achiral
  conditions. The key's “unequal” can describe the overall mixture; it
  supplies no basis for unequal enantiomers.
- Adjacent C–C bond migration → tertiary cation → `CC(C)C(C)(C)Cl`.
  This achiral product is marked major by the key and Bruice p. 248.
  No solvent or kinetic evidence is supplied for independently ranking
  migration against direct capture here. The prediction stays unranked.
- All three exact structures are included. The full table also retains
  `CC(C)(C)CCCl` from formal primary cation formation as *mechanistically
  unfavorable*. The full set is **not** the key set; excluding that explicit
  diagnostic gives the three keyed products. All four are C6H13Cl.

Scope: simple acyclic hydrocarbons R–CH=CH2 or R–CH=CH–R, HCl or HBr. Only the capture
site is varied. The Bruice p. 248 HBr example `C=CC(C)C` tests a hydride
shift instead, with CHCl3 supplied separately for the model's conditional
preference. The p. 249 `C=CCC(C)C` control lacks an adjacent branching
site. Peroxide initiation does not invoke these shifts. A chiral donor
control checks retention during direct capture and loss of its configuration
at the migrated cation. No equality is inferred from a chiral substrate.

For an internal alkene, compare `CC=CC(C)C` with `HBr` and then `HCl`.
Both initial carbocations are secondary. Only one is next to a tertiary
carbon bearing H. Its C–H electron pair can migrate before halide capture.

```python
from organic_chemistry_toolkit import generate_mechanism

paths = generate_mechanism("CC=CC(C)C", "HBr", enumerate_faces=True, show=False)
print(paths["candidates"][["products", "selectivity"]])
print(paths["steps"][["path", "step", "action"]])
```

The two direct connectivities each admit two configurations. After
migration the capture carbon has identical methyl groups. No ranking
between direct capture and migration follows from this count.

## Q4g

The existing low-level methyl opening template alone offered both sites.
The new cyanocuprate profile gives just `CC(C)[C@H](C)[C@@](C)(CC)O`
(C9H20O), matching the key. I checked the wedge transcription separately
by assigning RDKit stereochemistry from approximate drawing coordinates
with opposite depth signs for solid and hashed bonds. The secondary carbon
inverts spatially, the tertiary carbon keeps its oxygen and geometry.
The mirror input gives the mirror product. No major label is assigned.

Bruice p. 514 supports nucleophilic organocuprate opening and workup, not
an exact solution structure for the cyanocuprate. The formal ledger uses
Me2Cu− plus spectator CN−, with hydronium reserved for later workup;
counterions are omitted. One Cu–C bond supplies the methyl, leaving MeCu;
the original epoxide oxygen is protonated. Each step checks atom balance,
charge, electron count, state continuity and final stereochemical identity.
Only simple saturated monoepoxides with unequal substitution are supported;
assume dry ether/THF before workup. No copper speciation or side reactions.

**Disputed comparison:** Clayden 41.3 uses Me3Al and a free epoxy alcohol.
The pictured methyl and departing C–O bond appear on the same face in
the depicted chain, unlike backside inversion. This remains a separate
unresolved example. The cyanocuprate profile rejects that substrate.

## Checks

`python -m pytest -q tests/test_v112_chemistry.py tests/test_prediction.py tests/test_phase3_paths.py tests/test_exam_selectivity.py tests/test_path_assessment.py tests/test_hydration_faces.py`

223 passed locally, including 16 new cases. The count includes regression
tests, parameterized inputs and negative controls, not 223 textbook problems.
