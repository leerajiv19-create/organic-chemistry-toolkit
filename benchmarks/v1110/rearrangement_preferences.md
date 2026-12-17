# Ionic HX addition: when to favor the shifted product

**Course prediction:** both CU 3451 keys support drawing the shifted halide as the single expected major answer. **General prediction:** F15 has a defensible qualitative lean under the supplied textbook model; for F16, leave the two routes unranked because a direct reference reports comparable amounts. Neither key warrants exclusivity. If a favored flag cannot distinguish a teaching convention from evidence of predominance, abstain on F16.

## Original diagrams and competing routes

Number from the terminal alkene carbon (C1). In both drawings only HX is specified. Protonation at C1 gives a secondary C2 cation in the course model. Halide can trap C2 before migration. A more stable C3 cation explains why migration is attractive; it does not establish how often migration beats capture.

| Key inspected | Why the keyed product is reasonable | Keep as a competitor |
|---|---|---|
| `51DWF15ex2k.pdf` p. 3, Q2(c), [2-2c](f15_exam2.csv) | 3,3-Dimethyl-1-butene + HBr. Quaternary C3 has no hydrogen. One of three equivalent C3–methyl bonds migrates with its pair to C2. Bromide traps tertiary C3 to give **2-bromo-2,3-dimethylbutane**. Q2 allows two major products; the key draws one here. | **3-Bromo-2,2-dimethylbutane** by direct capture. Its abundance is uncertain. |
| `51DWF16ex1k.pdf` p. 4, Q3(b), [1b](f16_key.csv) | 3-Methyl-1-butene + HCl. The C3–H bond migrates with its pair to C2; chloride traps tertiary C3 to give **2-chloro-2-methylbutane**. A methyl shift would leave a secondary cation. Q3 explicitly requests one major product. | **2-Chloro-3-methylbutane** by direct capture. There is direct support for substantial formation, stronger than a merely hypothetical alternative. |

Neither direct product requires reverse protonation. The terminal 1-halides would require an unfavorable primary cation in this model. RDKit and the bundled SMILES verifier agreed on C6H12 → C6H13Br and C5H10 → C5H11Cl for both routes. RDKit found no stereocentre in either shifted product and one unspecified centre in each direct product; neither face is preferred by these achiral inputs.

## Evidence and limits

- **Supplied Bruice, `CHMB41 + 42 text.pdf`, §6.7, printed pp. 248–249 (PDF 283–284):** both diagrams label shifted capture major and direct capture minor. The halides are **crossed** relative to these questions: HCl for the F15 carbon skeleton and HBr for the F16 skeleton. The text explicitly teaches fast migration to a more stable carbocation. That supports a qualitative classroom prediction, not a measured ratio for either exam reaction.
- **Supplied `CHMB41/chapter 6.pdf`, PDF pp. 13–15 (slides 12–14):** the paired examples specify ether. The methyl-shift case is the F15 skeleton with **HCl**; the hydride-shift case is **vinylcyclohexane with HBr**. The handwritten arrows show both direct and shifted capture. No solvent is printed on the two exam arrows.
- **Direct counterexample to a unique F16 favorite:** [McMurry, OpenStax Organic Chemistry, §7.11, first reaction diagram and hydride-shift scheme](https://chem.libretexts.org/Bookshelves/Organic_Chemistry/Organic_Chemistry_(OpenStax)/07%3A_Alkenes-_Structure_and_Reactivity/7.11%3A_Evidence_for_the_Mechanism_of_Electrophilic_Additions_-_Carbocation_Rearrangements) shows approximately equal amounts of the two chlorides from **3-methyl-1-butene + HCl**. The same section also describes equal amounts for **3,3-dimethyl-1-butene + HCl**, in tension with the supplied major/minor labels. That second example is not F15 HBr. No independent condition-matched product distribution was verified for F15 HBr. Do not transfer a ratio across halides or treat a teaching diagram as a universal distribution.

## Adjacent controls and scope

- **No stability gain:** Bruice p. 249, 4-methyl-1-pentene + HBr, explicitly rejects an initial secondary → secondary hydride shift. Do not jump across a methylene to reach a remote tertiary site.
- **Already tertiary:** F16 Q3(a), 1-methylcyclohexene + HBr, favors direct 1-bromo-1-methylcyclohexane. Bruice p. 242 (PDF 277) shows the other regioisomer as minor. The same page shows 2-methyl-2-butene + HCl giving the F16(b) chloride pair by competing protonation orientations; that ranking cannot be inferred from product identities alone.
- **Different mechanism:** F15 Q2(e) explicitly adds peroxide to HBr; use radical addition. F15 Q2(a–b) use bromonium chemistry. F16 Q3(d) uses aqueous acid and an ethyl shift; it is not evidence for halide capture rates.

Limit any teaching preference to simple ionic addition with a single clearly stabilizing adjacent shift and one distinct shifted connectivity. Reassess competing migrations, resonance, ring strain, alternative trapping media and explicit reaction conditions separately. Keep candidate inclusion, ranking and stereochemical claims separate.
