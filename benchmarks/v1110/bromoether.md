# Terminal bromoether closure: local stereo check

Reviewed the supplied CU 3451 Fall 2016 `51DWF16ex2` question and key,
page 3, Q2e only. The drawing gives `C=CCCCO` with Br2 and the formula
hint C5H9OBr. The key marks the five-membered ether **rac**. The frozen
`archive-f16.csv` includes its connectivity but leaves the center unspecified.

The alcohol oxygen opens the bromonium ion opposite the bridge at the
internal alkene carbon. Deprotonation gives a cyclic ether; the external
CH2Br group has two identical hydrogens. Either alkene face is possible.
Bruice, *Organic Chemistry*, 8th ed., pp. 256 and 272 (Fig. 6.6), supports
oxygen capture and anti opening. The tethered example on p. 710 is a
lactonization, an analogy rather than a direct ether answer. These are
mechanistic references, not additional scored textbook problems.

| Input + Br2 | Expected cyclic candidates | RDKit check |
| --- | --- | --- |
| Q2e `C=CCCCO` | `BrC[C@H]1CCCO1`, `BrC[C@@H]1CCCO1` | R and S, C5H9BrO |
| Control `OCCCCC=C` | `BrC[C@H]1CCCCO1`, `BrC[C@@H]1CCCCO1` | R and S, C6H11BrO |

`tests/test_bromoether_stereo.py`: 10 passed against source. Tests use
actual template traces for both closures and the internal-alkene negative.
A synthetic substituted tether checks preservation of an existing configuration
and an unresolved site; the current terminal templates require CH2 tethers.
Other negatives cover external capture, wrong atom origins, already assigned
products, ring size, halogen and nonterminal substitution.

With the helper attached to `_new_stereo` in memory, both examples gave
two exact cyclic candidates and two competing dibromides, unranked.
For Q2e this includes both keyed structures but the full set has two extras;
the formula hint rules out the dibromides. No favored product was assigned.
The working-tree arrow replay gave two continuous three-step cyclic paths
per example, all steps balanced, with HBr as coproduct.
