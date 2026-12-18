# Ethylene glycol protection and aqueous hydrolysis

Checked the original diagrams in Bruice, *Organic Chemistry*, 8th ed.,
§§16.9–16.10, printed pp. 769–772. Pages 769–771 show the reversible
acid-catalyzed mechanism with alcohol and water. Page 772 connects that
mechanism to ring closure with a diol and shows pentan-3-one plus ethylene
glycol in equilibrium with the five-membered ketal plus water. The test
`test_bruice_p772_pentan_3_one_glycol_equilibrium` checks both directions
against the manually transcribed structures `CCC(=O)CC` and `CCC1(CC)OCCO1`.
This is one supplemental textbook example, separate from frozen panels.

The dashboard structures below are supplied development cases, not answers
from the book. Run `python -m pytest -q tests/test_protection_replay.py`.

| Input | Reagent | Expected organic product | Other neutral product |
| --- | --- | --- | --- |
| `CC(=O)CCC=O` | `ethylene glycol/H+` | `CC(=O)CCC1OCCO1` (aldehyde protected) | water |
| `CC(=O)CCC=O` | `ethylene glycol/H+` | `CC1(CCC=O)OCCO1` (ketone protected) | water |
| `CC(O)CCC1OCCO1` | `H2O/H+` | `CC(O)CCC=O` | ethylene glycol |

Each replay uses seven steps with hydronium regenerated. The tests reapply
the electron transfers to the mapped initial state, checking each subsequent
state, inventory, charge and final fragments. Both ring oxygens come from
glycol. On hydrolysis, water supplies the new carbonyl oxygen. The bundled
SMILES verifier independently gave C7H12O3 for both protected products and
C5H10O2 for the free hydroxyaldehyde.

Water removal favors protection; aqueous acid favors hydrolysis. Both
single-site protection candidates remain unranked. The replay neither
establishes selective isolation nor models further protection. The free
hydroxyaldehyde can cyclize to a five-membered hemiacetal; the reported
open chain is the deprotection endpoint, not an equilibrium assignment.
The alcohol stereocenter stays unspecified unless supplied. Substituted
diol bridges are excluded from the ethylene glycol hydrolysis ledger.
