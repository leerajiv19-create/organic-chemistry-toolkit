# CHMB41 and CHMB42 · Synthesis Studio

In Jupyter, run:

```python
import organic_chemistry_toolkit as kit
kit.dashboard("CHMB42")
```

Choose **Course topic → 7–8 · Aldehydes, ketones and carbon donors**.
Click **Open topic in Synthesis Studio**. You now have an editable project.
Before running it, sketch the missing structures on paper or use the drawing
controls. **Run synthesis** solves the scheme as edited. **Apply scheme**
fills in the selected solution. **Undo** restores the previous scheme.

From **Synthesis → Synthesis Studio**, switch **Example collection** to
**CHMB41** or **CHMB42** to browse all 27 exercises. **Load example** opens
the selected starting puzzle; **Run example** reloads it and solves it.
Browsing alone does not replace the board. Switch between **Linear** and
**Freeform** to see the same molecules and arrows in either layout.

**Lecture 5 extension.** Compare `CCC(Cl)CC` and `CC(Cl)C` with
`kit.predict_h_nmr`. In 3-chloropentane, replacing either H on a CH₂
can create two stereocenters. The two CH₂ proton environments each
integrate to 2H across the two arms. In 2-chloropropane the two methyls
give one 6H environment. Face A/B rows identify possible sites, not
experimentally resolved shifts. This model covers selected stereotopic
relationships, not every nonequivalent proton.

These are original practice projects aligned with the supplied chapter
and lecture topics. Introductory chapters use a reaction as a way to
practice a structural idea. A `?` is a gap; `formula:` constrains composition,
not connectivity or stereochemistry. A possible match need not be the
preferred product. Spectral clues in the prompt are for **you** to interpret.

## CHMB41 · worked checks

| Chapter | Project | Check after running |
| --- | --- | --- |
| 1 | Count bonds and electrons | Ethanol becomes ethanal. The carbon bonded to oxygen becomes trigonal; neutral oxygen still has two lone pairs. |
| 2 | Make a carbon nucleophile | The terminal alkyne loses H to a strong base. Its acetylide attacks the primary ethyl carbon, giving but-1-yne. |
| 3 | Rotate the carbon chain | Open butane in Stereo studio → Newman accessibility. Compare `0 1 2 3` at 180° and 60°. The anti methyl groups are farther apart. |
| 4 | Mirror-image challenge | The incoming azide inverts the local arrangement. Starting from the mirror image gives the mirror-image product. Compare the bonds, not the printed `@` alone. |
| 5 | Remove one π bond | Dissolving-metal reduction gives E-but-2-ene. Both E and Z have formula C₄H₈. |
| 6 | Reverse the orientation | Polar HBr addition favors 2-bromopropane; radical addition with peroxide favors 1-bromopropane. The two branches use separate portions. |
| 7 | Assemble Z-pent-2-ene | Three carbons plus two give pent-2-yne. Lindlar reduction puts the two alkyl groups on the same side. |
| 8 | Construct a six-membered ring | Each end of the diene bonds to a dienophile carbon. The two inner diene carbons form the remaining alkene. |
| 8 | Conjugated diene competition | Both 1,2 and 1,4 capture are possible. The 1,4 product has the more substituted remaining double bond. |
| 9 | Nucleophile or base? | Ethoxide can displace chloride to give an ether or remove a neighboring H to form propene. Compare 20 and 80 °C. |
| 10 | Open, then oxidize | Attack at the less hindered end gives butan-2-ol after workup, then butan-2-one. The formula alone also permits an aldehyde. |
| Final | Extend phenylacetylene | Make the C–C bond before dissolving-metal reduction. Check the two substituents are opposite. |

## CHMB42 · worked checks

| Lecture | Project | Check after running |
| --- | --- | --- |
| 1 | Recover aromaticity | Loss of H⁺ from the substitution intermediate restores the ring’s six π electrons. |
| 2 | Direct a second substitution | Nitro withdraws electron density. Meta attack avoids the particularly unfavorable resonance contributor with positive charge on the nitro-bearing carbon. |
| 3 | Molecular-ion isotope pair | Bromoethane has one Br. Its two common Br isotopes explain the nearly equal peaks two mass units apart. |
| 4 | An IR mystery | The aldehydic C–H clue favors propanal, formed from propan-1-ol. A ketone also has a carbonyl band. |
| 5 | One six-proton singlet | Both oxidation products fit C₃H₆O. Equivalent methyl groups in acetone give a 6H singlet. Propanal would also have an aldehydic proton. |
| 6 | Competing acyl substitutions | Water gives acetic acid; excess ammonia gives acetamide. Chloride leaves in each case. |
| 7–8 | Assemble hexan-3-one | One portion gives propanal. A second gives 1-bromopropane, then propylmagnesium bromide. Combine under dry conditions, work up to hexan-3-ol and oxidize. Count three carbons from each branch. |
| 7–8 | Add to a cyclic substituent | Ethyl adds to the carbonyl carbon. After workup that carbon bears OH, ethyl, methyl and cyclopentyl. |
| 9 | Alkylate an enolate | The two methyl ends of acetone are equivalent. Carbon alkylation extends one end to give butan-2-one. |
| 9 | Aldol addition and dehydration | The donor retains its aldehyde. The acceptor carbonyl becomes the β-OH of 3-hydroxybutanal. Dehydration gives but-2-enal; unspecified geometry is not a third isomer. |
| 10 | Self-Claisen condensation | The central carbon of the β-keto ester lies between both carbonyls. Count eight product carbons after losing the two-carbon ethoxy group from one ester. |
| 11 | Build a primary amine | The incoming cyanide carbon becomes the CH₂ next to NH₂ in propan-1-amine. |
| 11 | Brominate pyrrole | Under controlled monosubstitution, attack next to nitrogen allows more resonance stabilization of the intermediate. |
| Review | Two methylene triplets | The side chain is CH₂–CH₂OH, consistent with hydroboration and oxidation of styrene. A CH(OH)–CH₃ group would split differently. |
| Review | Aromatic relay | Nitrate, reduce to aniline, form the diazonium ion under cold conditions, then replace the diazonium group with Br. |
