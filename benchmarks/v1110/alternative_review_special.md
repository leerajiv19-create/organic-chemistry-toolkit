# Alternative products: 11 supplied-input checks

All 11 full candidate sets include the key; **none equals it**. Eight favored sets equal the key. Three are unranked (9d, 10e, 14b). There are **20 extra structures in 14 case-specific groups** after merging duplicate paths and grouping six enantiomer pairs. A plausible competitor is not evidence of an observed byproduct or another accepted major answer.

I reran the working-tree `predict_reaction` with `enumerate_faces=True`, using the key substrates, the profiles and media below (14b: `second="CN"`), and compared canonical isomeric structures using RDKit. This checks chemistry given inputs, not automatic drawing recognition or picker visibility. I inspected the indicated local key diagrams. Pages throughout are one-based PDF pages. **T** = `CHMB41 + 42 text.pdf`; **C** = supplied CHMB41 chapter slides; **L** = CHMB42 lecture PDFs. Citations support principles; classifications below apply them to these structures.

## 3371 — `exam_extended_key.csv`

**9c and 9d — `9answer.pdf` p. 3, Q2c–d.** Label the diene A=B(Me)–C=D. The drawings show one racemate each: Cl on the methyl-bearing carbon in c, Cl at the far end with the double bond shifted in d. Each row below includes **both R and S** at the sole stereocenter. The three pairs are constitutional alternatives, not six independent pathways.

| Pair (one representative and its mirror) | Origin | 9c HCl (kinetic) | 9d HCl/FeCl₃ |
|---|---|---|---|
| `C[C@]1(Cl)C=CCCC1` + `@@` | H at A, chloride at B; direct trapping of the tertiary end of the allylic ion, leaving C=D | Key, favored | Plausible kinetic competitor; less substituted residual alkene |
| `CC1=C[C@H](Cl)CCC1` + `@@H` | H at A, chloride at D; distal trapping of the same ion leaves trisubstituted B=C | Plausible competing 1,4 capture even in the cold | Key, unranked |
| `CC1=CCCC[C@H]1Cl` + `@@H` | H at D gives an allylic ion with two secondary ends. Trapping at C or A gives the same constitution by ring reversal. | Less supported opposite-end protonation | Possible competing regioisomer, unranked; also a trisubstituted alkene |

Cold irreversible trapping supports the first pair. Lewis-acid-assisted chloride departure can reopen the first pair to the ion giving the second; the second has the more substituted alkene **within that channel**. Alkene substitution alone cannot distinguish pairs two and three, and reionizing pair one does not directly give pair three. No measured equilibration or product ratio is supplied. Each run returned eight path rows but six distinct structures. **T pp. 383–387; C8 pp. 29, 31–34** (kinetic versus reversible capture; the teaching examples do not establish a specific FeCl₃ equilibrium).

**10a — `10answer.pdf` p. 4, Q2a; Br₂/FeBr₃.** The drawing and favored product place Br ortho to OMe and meta to NO₂ on para-nitroanisole. The extra **3-bromo-4-nitroanisole** is a **strongly disfavored regioisomer**: attack meta to OMe loses lone-pair stabilization of the arenium ion and attack ortho to NO₂ gives a contributor with charge at the nitro-bearing carbon. Neither director supports it. Each pair of symmetry-related sites gives just one product. **T pp. 925–928; L2 pp. 28–30.**

**10e — `10answer.pdf` p. 4, Q2e; EtOH.** The key replaces the tertiary allylic Br with OEt and retains the vinyl Br and original alkene geometry. The extra `C=C(C)/C(Br)=C/C` is a **credible E1 competitor**: after allylic ionization, loss of H from either equivalent methyl instead of solvent capture gives a conjugated diene. No vinyl C–Br cleavage is required. The output is unranked; solvent alone does not quantify this competition. **T pp. 454–455, 466; C9 pp. 119–121.**

## Spring 2018 — `exam_key.csv`

**14b — `14answer.pdf` p. 3, Q2b; primary amine/H⁺.** The drawing places n-propyl opposite N-methyl across C=N. The key is **E** `CCC/C=N/C`; extra **Z** `CCC/C=N\C` is a **possible geometric isomer**, not an enantiomer. Methylamine addition to butanal, proton transfer and dehydration give the same imine skeleton. Z brings the alkyl groups onto the same side; E avoids that proximity. Reversible condensation does not prove exclusive E formation. Both are unranked. **T pp. 795–797; L7,8 pp. 38–41** support formation, not a measured E/Z preference.

## Fall 2015 — `f15_exam2.csv`, `f15_exam3.csv`, conditions from `f15_inputs.csv`

**2-2a — `51DWF15ex2k.pdf` p. 3; Br₂/MeOH.** The key shows OMe behind on the branched carbon and Br forward at its neighbor, with the mirror included. For each line below, configurations are in **secondary, tertiary carbon** order (RDKit CIP). Each line is a different constitution with its own **(R,S) + (S,R)** pair. Anti opening of either face-derived bromonium ion accounts for each pair.

- **Key, favored:** secondary Br, tertiary OMe. The more substituted carbon better accommodates developing positive charge during solvent attack.
- **Disfavored but plausible regioisomer:** secondary OMe, tertiary Br. Methanol can attack the less crowded end, against the electronic preference.
- **Plausible competing nucleophile:** secondary Br, tertiary Br. Bromide released during bridging can open the ion instead of methanol; solvent abundance supports methanol interception. No syn pair is required.

**T pp. 289–291, 307–310; C6 pp. 22–24** (halonium opening; the water example illustrates the same polarization).

**2-4b — `51DWF15ex2k.pdf` p. 6; HBr/ROOR.** The key shows forward CH₂Br, cis to one methyl and trans to the other. Br radical addition to terminal CH₂ leaves a tertiary ring radical for H abstraction. The extra `C[C@@H]1C[C@@H](C)CC(C)(Br)C1` instead places **Br and methyl on the ring carbon**. **Poorly supported under radical conditions:** reverse addition would leave a primary exocyclic radical. Ionic HBr addition could give that connectivity, but an appreciable ionic branch is not established. Both structures retain the two R methyl-bearing centers; symmetry removes the apparent additional ring tag in the keyed structure. No second enantiomer follows from that tag. **T pp. 578–580; C6 p. 4** contrasts ordinary ionic HBr.

**3-2c — `51DWF15ex3k.pdf` p. 3; NaOMe/MeOH.** The drawing puts C=C on the shared fusion bond and retains the wedged methyl. The extra `C[C@@H]1CCC[C@H]2CCCC=C21` is a **geometrically credible E2 regioisomer**: abstraction at the adjacent CH₂ in the unmethylated ring gives a trisubstituted rather than the keyed tetrasubstituted alkene. The small base and accessible junction H support the key. On the explicit-H CSV substrate, RDKit embedding (20 attempts, seed 17) and MMFF optimization gave absolute Br–C–C–H torsions near 179° for the junction H, 173° for one CH₂ H and 48° for the methyl-bearing methine H in the lowest sampled conformer. Thus the extra has anti alignment; the third site does not in that conformer. These are ground-state checks, not barriers. **T pp. 450, 462–463; C9 pp. 83–85, 93, 102–104.**

## Other fall keys

**F16 3c — `f16_key.csv`, `51DWF16ex3k.pdf` p. 4, Q2c; ICH₂ZnI/ether.** The keyed methylene bonds both project forward, opposite the dashed junction methyl. The extra `C[C@]12CCCC[C@@H]1CC[C@@H]1C[C@@H]12` has **syn delivery from the more crowded face**. In canonical traversal the junctions stay S,R while the two new centers change from S,R to R,S. This is a **plausible disfavored diastereomer**, not a mirror partner or a stepwise trans addition. The steric inference is qualitative. **T p. 321, problem 91** identifies the transformation; **C6 pp. 61–64** covers substrate-induced diastereoselection generally.

**F13 2-5A — `f13_key.csv`, `51ZTF13ex2k.pdf` p. 4; Cl₂/water.** The key places OH on the ring and Cl on the exocyclic carbon. Extra `OCC1(Cl)CCCCC1` is a **disfavored reverse chlorohydrin**: attack of water at terminal CH₂ is less crowded but forfeits the greater positive character at the substituted ring carbon during chloronium opening. Both products are achiral because the ring paths are equivalent. **T pp. 290–291; C6 pp. 23–24.**

**F14 3-7E — `f14_key.csv`, `51ZTF14ex3k.pdf` p. 5; NaOEt/EtOH.** The drawing places the phenyl groups across the internal alkene from each other. Anti removal of the adjacent benzylic H and Br gives that **E** alkene, tetrasubstituted and conjugated with both rings. Extra `C=C(c1ccccc1)[C@H](C)c1ccccc1` is a **credible competing E2 regioisomer**: methyl rotation presents an anti H, giving terminal CH₂, conjugation with only one ring and retention of the neighboring stereocenter. It is neither the Z isomer nor a racemate. **T pp. 450, 459–460; C9 pp. 83–85, 93, 118.**

The keys establish drawn targets, not experimental detection limits. No candidate was promoted to a second keyed answer. No numerical selectivity or independent mechanism-replay score is inferred.
