# CU3451 F15 exam 2 — blind reference

Compared the paper and key diagrams on pp. 3, 6 and 7. The CSV lists
organic products only; semicolons separate required stereoisomers, each
balanced individually. The first member of each mirror pair follows the
drawn example. No prediction or mechanism scoring was performed.

| Case | Diagram evidence | Net formula change |
|---|---|---|
| 2-2a | E alkene; methoxy behind at the branched carbon, Br forward at its neighbor. S,R in that order, plus R,S. | +CH3BrO |
| 2-2b | Trans vicinal bromines, R,R and S,S. The methyl wedge fixes the drawing orientation. | +Br2 |
| 2-2c | Rearranged skeleton: adjacent carbons each carry two methyl groups; one bears Br. | +HBr |
| 2-2d | Left methyls remain trans (upper forward); both right methyls are forward. One product. | +H2 |
| 2-2e | Adjacent methyl and Br, cis and trans, each expanded to a mirror pair. | +HBr |
| 2-4b | Bromomethyl forward, cis to upper-left methyl and trans to bottom methyl. | +HBr |
| 2-5a | Cl and ethyl share a ring carbon; six-membered ring retained. | +HCl |

RDKit 2026.09.3 parsed seven substrates and twelve products. Checked
element counts including H, mirror pairs and ring tags against clockwise
ring coordinates with signed substituent heights. The CSV keeps literal
wedges even where symmetry makes them redundant: RDKit canonicalization
drops the methyl-bearing ring tag in 2-2b and the bromomethyl-bearing
ring tag in 2-4b. Flipping either redundant tag alone gave the same
canonical structure. Neither implies another required product.
