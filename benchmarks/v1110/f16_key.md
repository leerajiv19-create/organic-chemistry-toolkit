# CU3451 Fall 2016 product key

Visually compared the blanks and matching `k.pdf` drawings for `51DWF16ex1`
page 4 Q3, `51DWF16ex2` page 3 Q2 and `51DWF16ex3` page 4 Q2.
[CSV](f16_key.csv) IDs start with the exam number. `input` is the drawn
substrate. Semicolons expand a racemate or separate distinct outcomes (2d);
none of these rows shows separate organic coproducts. These are reference
structures, not model results. CIP labels below follow CSV atom order.

| Case | Visual reading and check |
| --- | --- |
| 1a | HBr: Br and methyl share the same cyclohexane carbon. |
| 1b | HCl: the tertiary chloride is consistent with a hydride shift. |
| 1c | H₂, Pd/C: methylcyclohexane. |
| 1d | Acidic hydration: one of three ethyl groups migrates. Two remain on the alcohol carbon. The adjacent CH is stereogenic but the key gives only connectivity; no configuration or racemate label added. |
| 2a | E-3-hexene, Br₂: anti addition gives one meso dibromide (S,R). |
| 2b | Z-2-pentene, Br₂: both Br wedges on the redrawn zigzag, racemic (S,S)/(R,R). |
| 2c | E-3,4-dimethylhex-3-ene, H₂, Pt/C: both methyls wedged, racemic (S,S)/(R,R). |
| 2d | Br₂: clockwise from the original top Br, wedge/wedge/dash and wedge/dash/wedge. Both retain the first center and add Br anti. These are diastereomers. RDKit removes the redundant middle tag in the first (R,R); the second is (R,r,S), with a pseudoasymmetric middle carbon. |
| 2e | Br₂: the alcohol closes onto the internal alkene carbon. The five-membered ether bears CH₂Br, racemic R/S, C₅H₉BrO. |
| 3a | NaN₃ in DMSO: dashed Br becomes a solid wedge. **Disputed carbon count**, below. |
| 3b | NaOEt in EtOH: the two-carbon thiol tether closes by displacement. Top H stays forward; lower H goes back. Trans-fused sulfide (R,S), C₈H₁₄S. |
| 3c | ICH₂ZnI in ether: both bonds to the new methylene project forward, opposite the dashed junction methyl. The original junctions remain R,S; the new centers are S,R. |
| 3d | Sodium tert-butoxide in tert-butanol: trans-diaxial elimination toward the unmethylated neighbor. The methyl remains dashed (R). |
| 3e | Same base and solvent: norbornene, double bond on the right, away from the bridgeheads. Read the uninterrupted vertical bridge as in front of the broken rear bond and Br as pointing down. The stereotags encode that perspective; there are no explicit wedges here. |

**3a discrepancy.** The keyed wedge ends at a bend before the bond to N.
Taken literally this adds CH₂, giving C₆H₁₃N₃ from C₅H₁₁Br without a carbon
donor. The CSV retains that drawing. Direct backside substitution would give
`CCC[C@@H](N=[N+]=[N-])C` (C₅H₁₁N₃), with inversion at C2 (R to S).
The extra vertex may be a drawing error; the direct product is not listed
as another keyed answer.

Loaded `tooluniverse-organic-chemistry` via the skill tool. Checked heavy
atom counts with its bundled SMILES verifier and checked formulas, alkene
geometry and stereocenters with RDKit 2026.09.2. Independently reconstructed
ring orientations using 3D coordinates, including explicit junction H atoms
for 3b and 3c. Only 1d has an unassigned potential tetrahedral center.
