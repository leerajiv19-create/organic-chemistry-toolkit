# CU3451 independent structure panel

Expectations recorded before toolkit execution. Original diagrams reviewed in
`test problems + data/Exams/CU3451/Papers/` (1993 papers); manual inputs,
no diagram recognition or official solutions assumed. No prior `93ex3`
reference found in local benchmarks or the development log.

## Expected outcomes

`51DWF93ex2.pdf`, PDF p. 4. Test supplied reagent choices by forward replay.

- 3a: `C=C(C)CCC` → `CCC[C@H](C)CO` and its mirror. Borane then alkaline
  peroxide puts oxygen at the terminal carbon; either face is accessible.
- 3b: `BrCCC1CCCCC1` → `ICCC1CCCCC1`. Iodide in acetone displaces the
  primary bromide; no stereocenter.
- 3c: `CC1=CCCC1` → `C[C@]12CCC[C@H]1O2` and mirror. Peracid oxygen
  transfer bridges one face; both bridgehead configurations reverse together.
  Pre-run RDKit embedding corrected the initial trans-fusion transcription
  (S,S failed; S,R embedded, seed 3).
- 3d: `CCCCCOC1CCCC1` has five carbons on each side; equivalent ring
  paths make the wedge non-stereogenic. Stock **only** `C1=CCCC1`, `C=CCCC`.
  The first run stopped on a missing cyclopentene ring-closure digit;
  corrected the input before scoring.
  Hydrate cyclopentene to `OC1CCCC1`; hydroborate/oxidize pent-1-ene to
  `CCCCCO`, then use PBr3 to get `CCCCCBr`. NaH then primary substitution
  with cyclopentoxide gives the ether. Score these supplied steps separately
  from unguided exact-stock planning. Check inorganic reagent restriction.

`51DWF93ex3.pdf`, PDF pp. 3–4.

- 2a: `C#CC1CCC1` + `CI` after amide deprotonation → `CC#CC1CCC1`;
  methyl substitution preserves the small ring.
- 2b: `c1ccc2c(c1)CCCC2` → `C1=CCC2=C(C1)CCCC2`. Birch reduction with
  sodium/ammonia/methanol: expect isolated double bonds with both
  alkyl-substituted fusion atoms still sp² (course directing-rule prediction).
- 3b: `C#C` → `C#CCC` → `CCC#CCCC` by successive deprotonation and
  primary alkylation with `CCBr`, `CCCBr`; dissolving-metal reduction
  gives `CC/C=C/CCC` (E only).
- 3c: `c1ccccc1` → `O=[N+]([O-])c1ccccc1` by mixed-acid mononitration.

Compare whole sets of principal organic structures, expanding racemates to
two explicit stereoisomers. Inclusion tolerates extra candidates; exact set
does not. Guided intermediates are supplied even if a previous step fails.

## Observations

Run `python -B benchmarks/v1120/exam_panel.py` from the repository root in
the synthesis test environment. `--save` creates the CSV only if absent.
Inputs were checked with the skill's SMILES verifier and RDKit. The verifier
alone missed the initial unclosed ring. Four carbon-valence warnings appeared
during execution; no invalid structure was accepted in the audited routes.

| Guided checks | Connectivity included | Exact included | Exact set |
| --- | ---: | ---: | ---: |
| Exam 2, 3a–c | 3/3 | 3/3 | 3/3 |
| Exam 2, 3d individual steps | 4/4 | 4/4 | 4/4 |
| Exam 3, 2a–b, 3b–c | 5/6 | 5/6 | 5/6 |

Both enantiomers appeared for each racemate, and only E for the heptene.
The single miss was tetralin (3rd exam 2b): no prediction. The Na/NH3
arene profile is restricted to alkoxy substitution. Eight successful reagent
profiles were unranked; four binary steps were explicit template replays.
No favored-product, mechanism or automatic reagent-selection credit.

**Autonomous exam 2, 3d:** exact stock and carbon tracing enabled, five
steps, 500 nodes, forward depth two. Stock matched after 42 expansions;
search reported limited. All five displayed routes passed the Phase 5
structural replay audit. Route 2 independently recovered the four-step
reference using inorganic reagents (THF as solvent, NaH as base); route 3
uses a more general bromide template for the same conversion. The shorter
route 1 and route 5 rely on radical HBr addition: an organic peroxide
initiator would fall outside the constraint, so no unconditional credit for
those conditions. Route 4 proposes remote terminal bromination of pent-1-ene;
that site lacks the allylic stabilization available elsewhere, and bromine
addition can compete. Structural replay does not establish selectivity.

## After review

`exam_results.csv` preserves the first run. `exam_retest.csv` uses the
same inputs after adding an ortho-dialkylbenzene rule. Clayden solutions
23.3 (PDF p. 233) illustrates how donor-bearing positions stay unsaturated;
applying this to the two adjacent alkyl-bearing sites of tetralin is an
inference, not a published solution for this paper. The formal product
gains two H and retains both rings. The 13/13 exact sets on retest are
development results, not new unseen evidence. The Birch candidate remains
unranked. Neither a preferred product nor an electron-flow replay is scored.
