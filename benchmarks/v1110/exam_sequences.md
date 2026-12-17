# CHEM 3371, Spring 2017 — file 10, Q2b and Q2d

**Integration update:** The subsequent profiles `H3O+ then TsOH` and
`PBr3 then Mg then carbonyl` now replay the sequences below. The former
uses a registered, constrained intramolecular aniline condensation. The
latter enumerates both alcohol configurations. The original manual
investigation below describes the pre-integration behavior.

Compared the question and key diagrams on PDF page 4 of `10.pdf` and
`10answer.pdf`. These are **manually supplied structures and ordered steps**
checked against the local 432-template source tree. Neither row is an
automatic page-to-answer success. In particular, **Q2d's key is one carbon
short**. Keep the literal key and the chemistry reference separate.

## Q2b — masked amino aldehyde

1. `dimethyl acetal hydrolysis` on `COC(OC)CCc1ccccc1N` gave only
   `Nc1ccccc1CCC=O` (3-(2-aminophenyl)propanal), unranked. Mild aqueous
   acid unmasks the aldehyde, releasing two methanols. This neutral drawing
   represents the reactive form; the amine can be protonated in acid.
   `predict_reaction` with `H3O+` alone returned no candidates.
2. Catalytic TsOH in benzene with water removal favors condensation. The
   ortho amine attacks the tethered aldehyde; the cyclic carbinolamine loses
   water via an iminium ion. The key shows the neutral six-membered fused
   imine **3,4-dihydroquinoline**, `C1=Nc2ccccc2CC1` (C9H9N). The two
   methylenes remain saturated. No tetrahedral stereocenter or independent
   C=N geometry choice is required.

The registered `imine formation` requires two inputs. Passing the aldehyde
twice gave `Nc1ccccc1CCC=Nc1ccccc1CCC=O` (C18H20N2O), an intermolecular
product. A **diagnostic only** RDKit run grouping the reactant side of that
SMARTS as one molecule gave exactly the key. This is not a registered
cyclization or a general ring-size/selectivity rule.

## Q2d — track the four donor carbons

The substrate in both PDFs has a left endpoint and three additional carbon
vertices before the **O** label. The key's product has only three carbons
to the right of the new carbinol carbon.

| Step | Supplied input → observed candidate |
| --- | --- |
| `PBr3 alcohol substitution` | `CCCCO` → `CCCCBr` (primary substitution; CH2 has no configuration to score) |
| `Grignard formation` | `CCCCBr` → `CCC[CH2][Mg][Br]` (n-butylmagnesium bromide) |
| `Grignard addition` | `O=Cc1ccccc1` first, preceding organomagnesium product second → `CCCCC(O)c1ccccc1` (1-phenylpentan-1-ol, C11H16O) |

Assume the bromide is separated from protic material before Mg in dry
ether. The butyl carbon bonded to Mg adds to the planar aldehyde carbon;
the magnesium alkoxide is protonated only afterward. The last template
includes workup. Reversing its input order gave no outcomes. Profiles
`PBr3`, `Mg/ether`, `Grignard` reproduced these single candidates with
empty favored groups. Even `enumerate_faces=True` left the alcohol center
unspecified. Separate `stereoisomers(..., return_details=True)` enumeration
gave the expected enantiomer pair: `CCCC[C@H](O)c1ccccc1` (S) and
`CCCC[C@@H](O)c1ccccc1` (R). Achiral inputs and equivalent aldehyde faces
support **racemic** product; enumeration alone does not establish that.

**Literal key control:** substituting propan-1-ol `CCCO` gave `CCCBr` →
`CC[CH2][Mg][Br]` → `CCCC(O)c1ccccc1` (1-phenylbutan-1-ol, C10H14O).
The key shows `CCC[C@H](O)c1ccccc1` (S, OH toward viewer) labeled racemic,
so include `CCC[C@@H](O)c1ccccc1` (R) too. The control changes the stock.
The drawn question requires 4 + 7 = 11 carbons; no listed step removes one.

## Reproducible supplied-input checks

Run with `src` on the import path. The final assertion for Q2b uses a
modified query in memory. The Q2d checks compare connectivity before
separately testing the stereoisomer sets.

```python
from rdkit import Chem
from rdkit.Chem import rdChemReactions
from organic_chemistry_toolkit import reaction_outcomes, stereoisomers, templates

def single(substrate, template, second=None):
    report = reaction_outcomes(substrate, template, second, enumerate_faces=True)
    [(product,)] = report["outcomes"]
    return product

aldehyde = single("COC(OC)CCc1ccccc1N", "dimethyl acetal hydrolysis")
assert aldehyde == "Nc1ccccc1CCC=O"
assert single(aldehyde, "imine formation", aldehyde) == "Nc1ccccc1CCC=Nc1ccccc1CCC=O"
library = templates.coupling_library
lhs, rhs = (library() if callable(library) else library)["imine formation"].split(">>")
probe = rdChemReactions.ReactionFromSmarts(f"({lhs})>>{rhs}")
assert {Chem.MolToSmiles(p) for p, in probe.RunReactants(
    (Chem.MolFromSmiles(aldehyde),)
)} == {"C1=Nc2ccccc2CC1"}

for chain in ("CCCC", "CCC"):
    bromide = single(chain + "O", "PBr3 alcohol substitution")
    assert bromide == chain + "Br"
    donor = single(bromide, "Grignard formation")
    assert donor == chain[:-1] + "[CH2][Mg][Br]"
    alcohol = single("O=Cc1ccccc1", "Grignard addition", donor)
    assert alcohol == chain + "C(O)c1ccccc1"
    assert set(stereoisomers(alcohol, return_details=True)["smiles"]) == {
        chain + tag + "(O)c1ccccc1" for tag in ("[C@H]", "[C@@H]")
    }
```

Textbook cross-checks: *CHMB41 + 42 text*, printed pp. 769–770 (§16.9,
PDF 804–805, acetal equilibrium), 760–762 (§16.8, PDF 795–797, imines),
464–465 (PDF 499–500, phosphorus trihalides), 745–747 (§16.4, PDF
780–782, dry Grignard formation, aldehyde addition, workup and racemates).
These support the transformations; the structures and carbon-count dispute
come from the exam diagrams.
