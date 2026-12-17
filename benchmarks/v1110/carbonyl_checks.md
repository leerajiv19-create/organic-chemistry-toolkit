# Cyclic hemiacetal template checks

`tests/test_exam_carbonyl.py` runs the two registered SMARTS directly with
RDKit. The 12 cases passed locally (RDKit 2026.09.2). These are supplied-input
checks, separate from reagent routing, anomer enumeration and product ranking.

| Local reference | Executable check and assumptions |
| --- | --- |
| CHMC42 Text Solutions Manual, chapter 6 problem 7, first example (printed p. 46, PDF p. 48); `benchmarks/textbooks/phase2.py:216` | Reverse the illustrated ring opening: 5-hydroxypentanal gives a six-membered lactol. Check connectivity; the existing benchmark checks only the product's functional group. |
| CHMC42 Text Solutions Manual, chapter 6 problem 6 (PDF p. 47); `benchmarks/textbooks/phase2.py:214` | Opening the supplied five-membered structure gives a hydroxyketone. Exclude it from **aldehyde** rules even though hemiketal formation is possible. |
| CHMB41 + 42 text, §20.10, printed p. 963 (PDF p. 998) | Supply open-chain D-glucose. Check C5 alcohol closure to the pyranose with C2–C5 configuration retained. C4 closure to the furanose is an additional structural control, not a claim about the illustrated products or their proportions. |

Additional controls use 4-hydroxybutanal, oxygen isotope labels, an unspecified
stereocenter, out-of-range tethers, an ether, carboxylic acids and separate
reactants. The templates require a saturated carbon tether and a free alcohol.
Formula is conserved. The aldehyde oxygen becomes OH and the alcohol oxygen
becomes the ring oxygen. Only the former aldehyde carbon (map 1) is left for
new stereochemistry assignment. `TsOH (cat)` is a supplied acid-catalysis
cue; closure is reversible. No new numbered textbook coverage is claimed.
