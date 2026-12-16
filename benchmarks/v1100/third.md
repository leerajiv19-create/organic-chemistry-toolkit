# Chemistry Steps 3: where the route breaks

**Keep `3-endpoint` unresolved.** I inspected the cached [problem 3 drawing](https://www.chemistrysteps.com/organic-chemistry-multistep-synthesis-practice-problems/)
(`cs140/0_17.png`). In both the acid after F and the final imine, the
substituted junction of the upper-left ring bonds directly to the upper
fusion carbon of the benzene ring. The other junction abuts the central
ring alkene. This supports the [archived re-read](../chemistry_steps/junction-review.csv).
The drawing does not supply F or specify junction stereochemistry.

| Reading | Imine (C20H23N) | Formal partner of butadiene on cutting the acid |
| --- | --- | --- |
| Frozen | `C1C=CCC2C1(C=NC1CCCC1)C=Cc1ccccc12` | 2-naphthoic acid |
| Drawing | `C1C=CCC2C1(C=NC1CCCC1)c1ccccc1C=C2` | 1-naphthoic acid |

The frozen cut puts the acid one carbon too far from the benzene fusion
for oxidation of the depicted 1-methylnaphthalene. Ignoring stereochemistry
cannot move a substituent. The re-read resolves this connectivity conflict
but leaves a second, independent problem: either reverse cut restores a
naphthalene π system. In the forward direction, creating the two new C–C
bonds would sacrifice aromatic stabilization. The carboxyl group alone
does not establish that butadiene will add there. Neither acid gives any
product under the ordinary Diels–Alder rule. No special activation or
precedent for this exact dearomatization was established.

The toolkit can reach 1-naphthoic acid in five steps from the specified
stock: Friedel–Crafts acylation, Clemmensen reduction, intramolecular alkene
hydroarylation, tetralin aromatization, benzylic oxidation. The direct
aromatization substitutes for the diagram's brominations and eliminations.
This checks candidate inclusion, not the exact reagent sequence. From
each **supplied** tricyclic acid, reduction, primary alcohol oxidation
and condensation with cyclopentylamine reproduce its respective imine.
Even a hypothetical one-step bridge would make this particular sequence
5 + 1 + 3 = 9 steps, exceeding the eight-step benchmark. A larger budget
alone would not validate the missing chemistry.

Local V1.10 diagnostic: the five-step prefix and both three-step tails
passed exact forward replay. Both strict endpoint searches returned
`no route within limits` with `limited=True` (307 expansions frozen, 291
re-read). RDKit reported carbon valence 5 during the run. No invalid
outcome occurred in the replayed prefix or tails. The searches do not
exclude other routes.

Run `& $HOME/.venv-synthesis/Scripts/python.exe -X utf8 benchmarks/v1100/third.py`
from the repository root for the stock prefix, both reverse cuts and forward
controls, separate supplied tails and strict 8-step/500-node endpoint searches.
The diagnostic reads the historical inputs without writing benchmark scores.
