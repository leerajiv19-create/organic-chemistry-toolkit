# Complete ester hydrolysis with excess aqueous NaOH

`python -m pytest -q tests/test_ester_hydrolysis.py` — 31 passed at the
helper level: 10 exact product tuples and 21 abstentions.

**Exam 11a.** Visually checked CU Boulder CHEM 3371, Spring 2017, third
hour exam and key, p4 Q2(a). The arrow specifies NaOH and water; complete
conversion with sufficient base is an assumption. The key draws each product
type once. One `CCCC(=O)OCCOC(=O)CCC` consumes two NaOH, giving **two**
`CCCC(=O)[O-]`, **two** `[Na+]` and one `OCCO`. The combined formula
is C10H20Na2O6, net charge zero. The historical transfer reference lists
only one salt equivalent; comparing its literal tuple loses multiplicity.

**Independent textbook controls.** Adapted the supplied structures from
[B1067 §22](../textbooks/extension.py) (R = ethyl: methyl propanoate →
methanol and sodium propanoate) and [Clayden 42.6](../textbooks/chapters40_42.py)
(representative tripalmitin → glycerol and three sodium palmitates).
These checks use the basic endpoint rather than the neutral replay convention.
They add no new numbered textbook coverage. Other controls check benzoate,
succinate, lactone opening, formate, alkoxy oxygen tracing with ¹⁸O and
retained spatial configuration and alkene geometry.

**Scope.** One neutral, closed-shell substrate; all oxygens must belong to
supported esters. Alkoxy groups are methyl, primary or secondary; acyl groups
are formyl, saturated at the adjacent carbon or aromatic. Unsupported groups
anywhere (including halides, acetals, ethers, silyl groups, other carbonyls
and tert-butyl esters) cause abstention. No partial hydrolysis, acid workup,
reaction rates, favored-product ranking or automatic exam routing was tested.
