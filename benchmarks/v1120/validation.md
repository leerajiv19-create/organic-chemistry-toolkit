# Experimental shifts, canvas and held-out checks

## Phase 78 · NMR symmetry and internal alkenes

[Bruice 14.78](bruice1478/README.md) was frozen before adjudication.
Initial proton counts 1/4, carbon counts 3/4; after review 4/4 each.
These are independently derived counts for four structures in one
problem; the supplied appendix lacks 14.78. No publisher-key credit.
The proton model distinguishes cis/trans positions in monosubstituted
saturated carbocycles and compares deuterium substitutions for two
specified ring methines. The mirror comparison in achiral solution
uses the entire structure. Symmetric vinyl splitting uses a first-order
approximation. No measured shift or line shape is inferred.

McMurry 7-58c (p. 240; solutions ch. 7 p. 25): HBr, no solvent,
temperature or alkene geometry supplied. The manual draws two direct
products and one hydride-shift product, without selecting among them.
HCl transfer is a mechanistic comparison (§§7.7–7.8, 7.11), not a
second keyed result. 180 NMR and 72 HX atom-order checks passed.

Post-key 350 + 67 rerun: only 13-34d,e, 13-38c, 13-46a, 13-47e,
13-48e and M7.58c changed. Main spectroscopy 24→30/30, combined direct
89→95/112. Inclusion 148→149/154; equal connectivity 114→115/154.
One empty (frozen extra), four incomplete, 34 with extras. Stereo 16/18
included, 12/18 equal; 6/9 favored, 23/30 autonomous structural hits.
No frozen answers or scores replaced.
2,589 source tests passed with one warning. All 300 Chemistry Steps
result/rank/stereo triples retained, 138 plans, 572 steps and 21
supplemental matches. Paired review vs phase 76 found eight inclusion
gains and four equal-set gains, with zero losses on either metric.
Clean wheel and source installs each passed 1,064 tests (two warnings),
50 CHMC42 checks and live Chrome/JupyterLab dashboard verification.

## Phase 77 · diene extent, solvolysis and route inventory

Post-key rerun (350 main, 67 supplement, frozen extras). No losses in
the main score columns. Inclusion 141→148/154, equal sets 111→114/154,
one empty, five incomplete nonempty, 34 with extras. Stereo inclusion
15→16/18, equal stereo 12/18, favored 5→6/9. The three bare H2SO4
errors are excluded (two overlaps and one unresolved); no errors among
306 eligible main cases.

McMurry pp. 375, 378–379, 481–482; ch. 11 solutions pp. 10–11, 14,
23, 26 and ch. 14 pp. 11–13. Acetate can trap the allylic center or
accept a proton after ionization (11-27b assumes acetic acid). The
frozen 11-30c and 11-58c start with reversed configurations; the
neighboring center in 11-58c is retained as supplied. 11-30d eliminates
outside the ring. 14-27a compares adjacent and remote bromination,
b keeps both cleavage fragments together, f adds tetrol candidates
for excess oxidant while retaining single additions. 14-30 favors
preserving aryl conjugation after terminal protonation.

**Separate corrected reading:** 19-57.1e and .2e specify two methanols
and catalytic HCl (p. 699, solutions pp. 33–34). Both drawings show
two methoxy groups. The frozen .1e key misread the upper OCH3 as OH.
Both full acetals match; the hemiacetal occurs at step three of seven
(§19.10, Fig. 19.11). No key or baseline change.

Autonomous structural score 19→23/30. Only 17-47e of the four gains
traces all target carbon to its original start. 17-49c,d and 19-64a
use an external methyl reagent; strict carbon stock requires a donor.
`route_inventory.py` (separate expanded inventory, corrected 21-52g)
gives 8/8 guided, 6/8 autonomous within four steps. 21-52f succeeds
with a six-step budget; 19-64b remains unsolved. These inventory runs
require exact input and forward structures, not full carbon tracing.
`route_inventory.py --carbon-audit` separately requires full target
carbon tracing on the original 30 starts and targets. 18/30 passed;
17-48d and 21-52d also require outside carbon. A budget-limited miss
cannot establish that no route exists.

Calgary CHEM 351 Fall 2023 final, p. 12, [7.I.B solution](https://www.chem.ucalgary.ca/courses/350/exams/3513/351f23/351fin23me.html):
HCl, loss of water, migration of the adjacent C–H electron pair and
chloride capture give an achiral center with two propyl arms. Ten paths
including direct capture and E1 alternatives passed 34 independent step
checks. Only F23.7B changed in the supplement; including the rearranged
chloride does not imply equality or a measured major product.
Chemistry Steps retained all 300 result/rank/stereo triples, 138 plans
and 21 supplemental matches (572 steps, down one). All 16 synthesis
challenges retained their outcomes with 373 expansions and no budget flags.
2,576 source tests passed with one warning. Each clean install passed
1,037 tests, 50 CHMC42 checks and the live Chrome/JupyterLab gate.

## Phase 76 · cleavage, Grignard reactions and monoalkynes

Checked McMurry 10e 18.24b and 18.56a (pp. 636–637, 642; manual
pp. 10, 25). HBr gives phenol plus alkyl bromide via tertiary ionization
or direct primary displacement. TFA comparison: 18.44b, manual p. 20.
21-50c and 21-51 (p. 785; manual p. 26): frozen requests omit workup
and the latter omits excess. The amide quench illustrates one equivalent;
the carbonate consumes three, recording both methanols separately.
9-31b and 9-32d (p. 310; manual p. 17): one equivalent of Cl2 gives
the E alkene; BH3 includes a subsequent alkaline peroxide workup.

Post-key 350 + 67 rerun: zero errors among 306 eligible main cases.
Inclusion 135→141/154, equal connectivity 105→111/154. Four empty,
nine incomplete nonempty, 30 with extras. Exact stereo inclusion
11→15/18 and equality 10→12/18. 8-29a recovers the trans pair; 19-63g
retains an unspecified Wittig replay witness and 9-33b retains both
geometries of each regioisomer, so neither is an equal stereo set.
Favored 5/9 and autonomous routes 19/30 unchanged. 454 focused tests.
Chemistry Steps preserved 300/300 result/rank/stereo triples; 138
plans, 573 steps (up two), 21 supplemental matches. Both clean installs
passed 960 tests, 50 CHMC42 checks and the live browser test including
the new navigation. Source suite 2,505 passed, one default HBr profile
failure. Restored connectivity output by default, distinct E/Z structures
for explicit enumeration and named templates. Focused rerun passed.

Route review (pp. 609, 700, 785; chapter 17 manual pp. 25–26,
chapter 19 pp. 38–39 and chapter 21 p. 27): 21-52g requests 3-hexanone
in the frozen panel but the original asks for 2-hexanone. 17-49d
requests one absolute configuration instead of the trans pair. 21-52f
uses six published operations, exceeding the four-step cap. Several
routes require carbon donors absent from stock. Keep original scoring
and evaluate expanded stock and corrected structures separately.

## Phase 75 · enone addition and Android setup

McMurry 10e 19-63, printed p. 700, chapter 19 solutions p. 38 and
§19.13: reviewed the original structures independently. Only a and c
changed across 350 main and 67 supplemental requests. The question
includes acid workup in a and b, omitted from the frozen requests.
The Gilman profile discloses the protonation assumption. In c the
amine relay is illustrative. No copper cycle, experimental ranking or
face assignment claimed. The five keyed-path steps passed independent
electron checks. Direct 1,2 reduction in b remains unranked.

Post-key combined inclusion 133→135/154 and exact connectivity
103→105/154. Still 30 sets with extras, nine incomplete nonempty and
ten empty. Stereo inclusion 11/18, equal stereo 10/18, favored 5/9
and autonomous routes 19/30 unchanged. Zero eligible main request
errors. 144 randomized substrate/partner orders (four enones, three
donors, twelve permutations) matched template and replay endpoints.
CHMB41 47/47 and CHMB42 65/68. 329 focused tests passed.
Full source suite: 2,474 passed, one warning.
Chemistry Steps: all 300 result/rank/stereo triples unchanged across
13 pages. Strict stock replay covered 138 plans and 571 steps. All
21 supplemental checks matched. Still 20 uncovered, five operation
misses, four reverse misses and eight reverse budget flags.

Android README and preview guide pp. 4–5 use identical command blocks.
Checked Bash syntax and exercised both shortcut paths with stand-ins
for proot-distro and Jupyter. Windows pip dry-run retained pywinpty
markers; uv pip compile targeting aarch64-manylinux_2_39, Python 3.12,
binary-only resolved 110 packages including the published 1.11.0
dashboard, JupyterLab 4.7.0 and RDKit 2026.9.3. No Android runtime test.
Preview guide 189 nonblank pages, 189 functions, 52 links. All 179
wheel Python modules matched source AST. Both archives excluded PDFs,
private review scratch and course source paths.
The first browser assertion expected the previous reduction-specific
label. Confirmed the new reaction balance passed in the snapshot,
updated the assertion and added live checks for both enone replays.
Both clean installs passed 930 tests, 50 CHMC42 checks and live Chrome
and JupyterLab, including the two new arrow replays.

## Phase 74 · acyl substitution

McMurry 10e, p. 785, chapter 21 solutions pp. 25–26: independent
diagram review confirmed 48d,g, 49d,f and 50d. See sections 21.4,
21.6 and 21.7. Score only the principal organic structures. Additional
ledger checks cover chloride, methanol, hydronium and ammonium. Water
represents excess aqueous solvent. Amide hydrolysis assumes heat;
ester aminolysis has no specified time, temperature or conversion.
Keep these post-key predictions separate from frozen scores.

Five acyl cases recovered; 21 arrow steps passed independent electron
checks. Across eight acyl examples 160 randomized atom orders preserved
the organic and detached fragments, net balances and replay checks.
The paired acid chloride mechanism also reproduced the separate polar
search endpoint with four amine/alcohol partners. CHMB41 47/47 and
CHMB42 65/68 before vinyl expansion.

McMurry 11-64a–c, p. 380 and solutions p. 29: the original requests
omit the second operation (H3O+). Preserve those requests unchanged.
The drawings show syn H/Cl in a, anti H/Br in b and anti H/Cl in c.
See §11.8 and 11-63 for the alignment comparison. No quantitative
rate transfer. No amount specified. One equivalent gives the neutral
alkyne on elimination; workup can trap ammonia. Two equivalents for
terminal alkynes are a separate illustrative assumption (§9.7).

`build/phase74-final.json` relative to phase 73: only those eight
answers changed. All 67 supplemental answers unchanged. Zero errors
among the 306 eligible main requests. Combined post-key inclusion
125→133/154, equal sets 95→103/154, extras 30, incomplete nonempty
nine, empty 20→12. No new preferences. Stereo inclusion 11/18, equal
stereo 10/18, favored 5/9, autonomous targets 19/30. The three vinyl
matches are neutral endpoints under the one-equivalent illustration,
not evidence that the frozen requests specified acid.

`acyl_vinyl_replay.py`: 160 acyl and 100 vinyl permutations passed.
Final CHMB41 47/47, CHMB42 65/68. Intermediate acyl-only source run
2,444 passed, Chemistry Steps 300 triples unchanged. Both new examples
executed. Preview PDF: 186 nonblank pages, 189 functions and 51 links.
All 178 wheel Python modules matched source AST. Neither archive
contained PDFs, private review material or course source paths.
Final Chemistry Steps rerun preserved all 300 result/rank/stereo
triples across 13 pages, 138 plans with 571 replayed steps and 21
supplemental matches. Still 20 uncovered, five operation misses,
four reverse misses and eight reverse budget flags.
Final source suite including vinyl workups and the dashboard partner
replay: 2,455 passed, one warning.

## Phase 73 · stock search and reaction scope, 2026-12-18

Bruice 8e printed 849, 17.66b,d and 17.69a,b,d,e. `phase73b/replay.py`
and `check.py` reproduced 2/6 frozen phase 72 endpoints after screening
624 files. The six additional screened synthesis subparts bring the count
to 447. No published solutions located; compare target drawings only.
Stock includes ten analyst-selected donors, not an unrestricted reagent
search. `phase73b/development.py` after review: 6/6 with the same stock,
four steps and 50 nodes. All displayed routes checked against exact
forward outputs and the specified starting material's carbon origin.
69b includes crossed ester acylation and aldol/oxidation strategies.
69b,d,e reached the limit. For 69e, formal enol silane oxidation followed
by two Michael additions assumes control of competing enolates. No
junction assignment, experimental selectivity or arrow-replay credit.

`search_budget.py` vs `--baseline` (phase 72 wheel): guided, reverse
only, separate stocks for Warren & Wyatt 14, 24 (five steps), 34.
25 nodes: 0→2/3; 50 nodes: 2→3/3. All limited. Original shared stock
still 1/4. Extended A* panel preserved the routes; five-step 24 expanded
154 vs 150 nodes. No new blind credit. Twenty randomized drawings per
new enolate family preserved the expected groups across 200 inputs.

`product_gaps.py` consumes the two snapshot/score CSV pairs from
`blind350/score.py` and `blind350_supplement/score.py`. Among 154
eligible positive questions, 87→95 equal connectivity sets, 30 with
extras, nine incomplete nonempty, 28→20 empty. All eight gains were
explicit template calls: 9-30b, 9-31c,d, 9-52, 11-25b, 11-30b,
19-57.1f and M18.25b. No other snapshot answers changed. Inclusion
117→125/154, stereo inclusion 10→11/18, equal stereo 9→10/18.
Favored 5/9 and autonomous 19/30 unchanged. Post-key only. Of the
20 remaining empty answers 19 are profile calls, one is a template.
This classification measures output, not causes or free-text parsing.
Both Markdown examples and the route example executed. Preview guide
185 nonblank pages, 189 functions, 51 links.

Strict-stock challenge vs phase 72: 420→373 expansions, two→zero
budget flags, all other CSV fields identical. Chemistry Steps across
13 pages: all 300 result/rank/stereo triples unchanged, 138 plans
replayed in 571 rather than 573 steps, 21 supplemental matches.
Forward budget flags fell from one to zero; eight reverse flags remain.
Still 20 uncovered, five operation misses and four reverse misses.
CHMB41 47/47, CHMB42 65/68. The first dashboard test assumed the
last preset was esterification. Explicitly selected that example for
export after exercising all presets. Final source suite: 2,422 passed.
Each final clean installation passed 883 tests, all 50 CHMC42 checks
and the live Chrome/JupyterLab dashboard gate.

## Phase 72 · carbonyl routes and Michael partners, 2026-12-18

Warren & Wyatt 2e chapter 28 pp. 208–211. `phase71b/development.py`
retains 1/4 complete routes and 4/4 reference cuts with original stock.
`phase71b/extended.py --baseline` uses the hash-checked phase 71 wheel:
0/3 with separately supplied book inputs. Current `extended.py` finds
3/3 without intermediate hints, then checks exact stock, intermediates,
each forward product group and target stereo. Same four-step, 50-node
budget. Worked examples, no blind credit or new screened subparts.

- 14: dimethoxybenzene, succinic anhydride, methanol and **methyl**
  bromoacetate. Four steps via 16, 23 and an inferred hydroxy diester.
  Formal methanol loss on cyclization; not proof of isolated 15 or a
  unique hydrolysis sequence. Search reached 50 nodes.
- 24: supplied cis diester 32, Dieckmann closure to 33 and hydrolysis/
  decarboxylation. Two junctions retained; new alpha stereo unspecified.
  Separately 0→1 target from protected alkene 31 and methanol at five
  steps/300 nodes (150 expanded). Esterifications counted separately;
  formal oxidative opening, not a claim about ketal survival under acid.
- 34: protected ketone 42, phosphonate 49 and vinylmagnesium bromide.
  Four steps via 41, 38, 35 with copper-assisted conjugate addition,
  formaldehyde loss on cleavage and spiro closure. 50 nodes reached.
  These are forward graph checks, not elementary mechanism replay.

Only McMurry 23-62b–f changed among 350 records vs phase 71. Exact
precursor pair inclusion 1→5/6 for 23-62; 21→25/36 overall post-key
(two unkeyed). 23-62b remains a one-cut miss: ethyl acetoacetate and
methyl vinyl ketone give an ester-bearing adduct. Separate two-step
stock search succeeds with hydrolysis and loss of CO2 and ethanol.
All 67 supplemental records unchanged. No frozen assessment edits.
Synthesis challenge outcomes unchanged; B16.93a expanded 43→50 nodes,
missing-methyl 31→36. Chemistry Steps retained all 300 triples, 138
plans, 573 steps and 21 supplemental matches. CHMB41 47/47, CHMB42 65/68.

13 families × 20 randomized SMILES preserved complete outcome groups.
2,389 source tests, 860 per clean wheel/source install, pip check, 50
CHMC42 checks and live Chrome/JupyterLab passed on each. 176 wheel
modules match source AST; neither archive contains PDFs or phase71b.
Both new Markdown examples executed. 184 nonblank preview pages, 189
functions, 51 links. Chemistry and packaging skills loaded via tool;
reviewer checked diagrams and molecular graphs. Local only.

## Phase 71 · allylic competition and carbonyl disconnections, 2026-12-18

Levy chapter 6 pp. 110–111 and 236–239. Independent review confirmed
3d (four diene connectivities), 4b (seven illustrated structures) and
4d. `phase67b/development.py`: post-key 7→15/17 connectivity endpoints,
6→9/9 any, 6→8/9 all, 1/9 equal. Five anti geometry targets included,
zero equal stereo sets, five conditional preferences. 44 keyed electron
steps checked, including distinct drawings with the same transfer pattern.
Frozen 0/9 unchanged. No new screened subparts.

3d retains competing bromination. Migration can lose allylic stabilization;
no dominance inferred. 4b retains local E2 alongside the carbonyl-assisted
1,4 relay and direct/remote amination. 4d gives both central triene
geometries. The other two keyed connectivities appear only as separate
thermal comparisons. The starting bromide can undergo [3,3] rearrangement
(vinyl bromide geometry unresolved); Z-hexatriene can close by 6π
electrocyclization, not the book's second Cope label. AgNO3 alone does
not establish either thermal outcome. Solvent capture remains open.

The first full suite failed one test: two internal CHMC42 examples
expected direct closure of E,E,E-octatriene. Verified the middle bond
and retained those inputs as negative controls, using E,Z,E for the
positive thermal and photochemical examples. Check the relative sides
of the actual chain arms, not just CIP priority. No frozen files changed.

Warren & Wyatt chapter 28 pp. 207–210: `phase71b/development.py`
verifies the lock, original inventory and every displayed route against
forward products. 1→4/4 reference intermediates, positions 2, 6, 2, 1;
0→1/4 targets solved. 1, 14 and 34 reached 50 nodes. 24 exhausted
24 nodes. Target 1 also passes the guided book order (alkylation,
Michael addition, aldol condensation). The formal matching-alkoxide
path does not establish pyrrolidine/HOAc selectivity. For 24 the formal
cis-diol plus acetone cut differs from the actual earlier protection
with dimethoxypropane. No blind credit: solution cues visible.

Original four annulation routes retained. 350 McMurry and 67 supplemental
answer records unchanged vs phase 70. Challenge CSV byte-identical vs
69. Chemistry Steps 300 result/rank/stereo triples unchanged, 138 plans,
573 steps, 21/21 supplemental. CHMB41 47/47, CHMB42 65/68.
Final runs: 2,356 source tests, pip check, 840 tests and 50 CHMC42
checks on each clean wheel/sdist install; live Chrome/JupyterLab passed
including silver-assisted elimination and separate thermal possibilities.
175 wheel modules matched source AST. No PDFs or phase71b files in
either distribution. Executed both new examples; 181 nonblank guide
pages, 189 functions and 51 links. Both reviewers loaded the chemistry
skill via tool. NaNH2 absent from the facts helper; verified directly
against diagrams and graph edits. Local only.

## Phase 70 · oxidation, 2026-12-18

Carruthers & Coldham 4e ch. 6 pp. 386–387, 402–403, key p. 483.
Only 6.6 was eligible among 6.1–8. `phase69b/score.py` verifies the
immutable phase 68 prediction: unknown reagent, 0/1. This raises the
screened total to 441 subparts (559 remaining). Post-key
`phase69b/development.py`: included 1/1, exact set 0/1, sole favored
match 1/1 (diagnostic, no ranking requested). The favored allylic
oxidation places the exocyclic double bond adjacent to the lactone
carbonyl. Retain the other end as an alternative. No stereo question.

The structural checks reconstruct the aldehyde and cyclic hemiacetal
as well as the ester. No elementary silver steps or yield credit.
Short diol and mixed diol controls compare hydroxy ketones with other
oxidations. On p. 387 the 1,3-butanediol product is favored but not
exclusive; the cyclohexanediol control checks connectivity only.
Generated checks: six substrates × 20 randomized inputs retained sets,
preferences and no failed independent audits. 81 focused tests passed.
Preview guide: 180 nonblank pages, 189 functions, 51 links. Executed
both new Markdown examples and exercised the editable reaction forms.

Phase 70: 2,338 source tests. Clean wheel and sdist each passed pip
check, 823 tests and live Chrome/JupyterLab, including switching between
the two lactol drawings. All 174 wheel modules matched source AST.
Neither archive contained a PDF or phase69b material. McMurry and
supplement answer dictionaries identical to phase 68 (including the
three existing errors outside eligible requests). Chemistry Steps:
all 300 result/rank/stereo triples identical across phases 68–70;
138 plans, 573 steps, 21 supplemental matches. Still 20 uncovered,
five operation misses and four reverse misses. One forward and eight
reverse searches hit limits.

## Phase 69 · catalyst and substrate selectivity, 2026-12-18

Carruthers & Coldham 4e ch. 7 pp. 409, 418, 426–427, 453–454.
Independent diagram review confirmed questions 7.1, 7.3, 7.5, 7.11
and the supplied keys. `phase65b/development.py` verifies the frozen
0/4 separately. Post-key 4/4 included, 3/4 equal connectivity, 2/2
stereo included, 1/1 sole favored. 48 requests with reordered inputs,
72 net balances. No new blind credit. Pd/C retains partial conversion
alongside the deprotected, reduced product. Wilkinson's mild model
selects the accessible alkene; existing unspecified stereo remains
unspecified. Zinc targets the alpha bromide. Both CBS faces are
shown; the favored face uses branch order before assigning CIP.
Balances include formal coproducts, not elementary metal mechanisms.

Phase 69 vs 68: 350 McMurry and 67 supplemental answer records
identical; challenge CSV byte-identical. CHMB41 47/47 and CHMB42 65/68.
All 173 wheel modules matched source AST at build; neither local
archive contained PDFs or phase69b material.
2,321 source tests passed. Both clean distribution gates passed pip
check, 807 tests each and live Chrome/JupyterLab reduction examples.
The parent loaded `python-packaging` and `tooluniverse-organic-chemistry`
via the skill tool; reviewers loaded the chemistry skill. The local
facts helper lacked silver carbonate; pp. 386–387 supplied the evidence.

## Phase 68 · Robinson annulation, 2026-12-18

Warren & Wyatt 2e, ch. 21 pp. 156–157. `annulation.py` runs four
supplied-stock connectivity checks. Two simple analogues already
passed with `--wheel` pointing to `build/phase67-dist`. The additional
worked targets 73 and 82 now pass guided closure and two-step reverse
search with no stock-side expansion, all carbon traced to exact stock.
All four intermediate and product formulas balance. Each selected
aldol condensation replay has five electron-checked steps. These
are development checks, zero extra blind coverage.

Independent review confirmed the diagram transcriptions. For 73 use
neutral 76 and methyl vinyl ketone as stock; the formal base path
does not reproduce the amine/acid sequence or establish cis-77.
For 82 supply chalcone without E/Z and ethyl acetoacetate. Retain
the ester, leaving both stereocenters unspecified. No claim of an
exact match to E-specific stock, diastereomer ratios or conversion to
78. The ethyl control has competing regioisomers.

Expanded `aldol_order.py`: 135 requests, 355 paths, 870 checked steps.
`build/phase68.json` and supplemental answers unchanged vs phase 67.
Challenge CSV identical to phase 66. Chemistry Steps 300 triples
unchanged, 138 plans, 573 steps, 21/21 supplemental. CHMB41 47/47
and CHMB42 65/68. 2,289 source tests passed. Both phase 67 installs
passed 769 tests but failed the later browser script during example
switching. Phase 68 passed on both formats. To prevent stale example
values satisfying the browser check, separate identical starting
values and wait for product selection. Repeated clean wheel and sdist
checks (`build/phase68-*-final.log`): pip check, 779 tests each and
live Chrome/JupyterLab passed. 172 wheel modules matched source AST.
Neither archive included PDFs or phase67b files. Executed the Markdown
examples. Guide: 179 nonblank pages, 189 functions, 51 links. Local only.

## Phase 67 · ring formation and elimination, 2026-12-18

Checked McMurry 10e p. 855 and the ch. 23 student manual p. 29,
Carey & Sundberg B (3e) pp. 75–76, and Levy ch. 6. On 23-50/51 the
locked profile omits endpoint conditions. Keep both the reversible
alcohol and the dehydrated product where possible. 23-51's reported
ratio does not establish a general preference. The independent diagram
review confirmed both substrates and the three keyed condensations.

`build/phase67-verified.json`: 306 eligible, zero eligible request
errors. Five McMurry answer changes vs phase 66: 11-52, 14-27d,
23-49b, 23-50, 23-51. 23-49b adds the expected precursor by opening
the ring. 11-52 prefers the key within elimination only. 14-27d
reproduces both isotope positions. Supplemental answers unchanged.
Combined post-key inclusion 113→117/154, equal 86→87/154, exact-stereo
inclusion 10/18, equal stereo 9/18, favored 5/9, routes 19/30.

`phase67b/score.py` verifies nine screened Levy ch. 6 questions,
bringing the screened total to 440 (560 short of 1,000). Frozen
0/9 and 0/5 stereo; `phase67b/development.py` after inspection
6/9 included, 1/9 equal, 7/17 individual connectivities. E/Z
inclusion 5/5, equal stereo sets 0/5 because another elimination
site remains available. All five conditional preferences match.
Ten steps on seven matching paths passed independent electron checks.
3d, 4b and 4d remain misses. No major-product score.

`aldol_order.py`: 120 generated requests, 315 paths and 710 balanced
steps over shuffled SMILES. Chemistry Steps 300 triples unchanged,
138 plans, 573 steps, 21 supplemental matches. Challenge CSV
byte-identical. CHMB41 47/47, CHMB42 65/68. CHEM 360 and Portland
State post-key unchanged. Levy ch. 4 remains 5/5 included, 4/5 equal.
Preview guide: 177 nonblank pages. 171 wheel modules match source
AST; no PDFs or phase67b files in either distribution.

## Phase 66 · intermediate reactivity, 2026-12-18

`phase65c/development.py` verifies the frozen lock, then uses the original
inputs against source. Levy **0/5 frozen → 5/5 included, 4/5 equal after
key inspection**. No new blind coverage (431 screened). Both arms of
7l remain candidates. Only the matched-arm closure comparison prefers
bromide departure. No overall major or stereochemistry score. Eight
steps across five keyed paths passed independent electron accounting
and continuity; endpoint checks also passed. These are formal replays,
not proof of the experimental mechanism or product preference. In
particular 7m illustrates direct attack, not the key's ionization sketch.

Consulted Carey & Sundberg A p. 421 (tether-dependent participation),
B pp. 5 and 109 (hydride bases and alkoxide follow-up), Savin p. 130
(internal displacement and acid–base context), and Levy pp. 213–217.
Used these analogies qualitatively, without transferring measured
kinetics between different substrates or media. Independent review
found and prompted fixes for vicinal tertiary alcohol closure at a
primary halide and inconsistent intermediate metadata. Added 28 tests.

`build/phase66*.json` McMurry and supplemental answers match phase 65;
challenge CSV byte-identical. CHMB41 47/47, CHMB42 65/68. CHEM 360
post-key 21/23, 4/4 stereo, 3/9 sole favored; Portland State 3/3, 2/3
equal and 1/1 sole favored. Chemistry Steps all 300 result/rank/stereo
triples unchanged; 138 plans, 573 steps, 21/21 supplemental. Existing
gaps persist.

2,244 source tests passed. Clean `build/phase66-dist` wheel and sdist:
739 tests each, pip check and Chrome/JupyterLab passed, including KH,
KF, competing NaOH closures and RLi replay. Existing PyZMQ/RDKit
warnings. All 169 wheel modules match source AST. No PDFs or phase65c
assessment files in either distribution. Guide 176 nonblank pages,
189 functions and 51 links. Executed the Markdown example. Local only.

## Phase 65c · four local references, 2026-12-18

[Levy ch. 4](phase65c/README.md): 14 locked, seven automatic and two
additional short-SMILES overlap exclusions. Phase 65 wheel reproduced;
0/5 included, 0/5 equal, stereo and sole major N/A. Total 431 screened.
Lock SHA-256 `220f588c7abfca1a67f389baab3e468de5ccc92060be17b751cea5cd54fddfa8`.
No new mechanism scores or engine changes.

## Phase 65b · two synthesis books, 2026-12-18

[First sample](phase65b/README.md): 426 screened subparts, 574 short.
Carruthers & Coldham ch. 7 frozen 0/4 included, 0/4 equal, 0/2 stereo
included, 0/1 sole major. Lock SHA-256
`20976959453f0c8c08b3da57fec733bc2b78062e11a341c0ab93c40a31ab5d56`.
Warren & Wyatt ch. 18: two generated exact-stock searches with replay
passed separately. No engine edits or post-key gains in this batch.

## Phase 65 · local development, 2026-12-18

`hydride_order.py`: nine supplied substrates, six atom orders each,
two reagent profiles, **108 requests and 294 replayed paths**. Identical
product/rank sets across orderings; every path passed the independent
electron count. Excess product sets matched RDKit stereoisomer enumeration
from nine separately supplied alcohol endpoints. This checks consistency
and stereochemistry, not rates, isolated products or fresh textbook coverage.
The formal ledger uses one donor per transfer and later protonation.

Independent review found an anhydride sharing oxygen, a vicinal diketone
that defeated simple site preference, and a missing relative ring pair.
Regression checks now cover each, including replay of both ring products.
The first-site comparison assumes mild conditions; branching and adjacent
carbonyls can leave the preference unresolved.

`phase65-final` McMurry and supplemental answer dictionaries equal phase
64 (113/154 inclusion, 86/154 exact connectivity, 5/9 favored). Challenge
CSV byte-identical. CHMB41 47/47, CHMB42 65/68. CHEM 360 post-key 21/23,
4/4 stereo, 3/9 sole favorites; Portland State post-key 3/3, 2/3 equal,
1/1 sole favorite. No new blind questions; 422 screened. Existing gaps
persist. Preview guide: 175 nonblank pages, carbonyl comparison on p. 19.
All 166 wheel modules match source AST; neither distribution includes PDFs.

Chemistry Steps: 300/300 result/rank/stereo triples unchanged on 13 pages,
37/41 reverse, 13/13 forward, 138 plans, 573 steps, 21/21 supplemental.
20 uncovered, five operation misses and four reverse misses remain.
After fixing the missing selected-site index in Stereo Studio, 2,213
source tests passed. `build/phase65-final-dist`: clean wheel and sdist
each passed dependency checks, 711 tests and Chrome/JupyterLab workflows,
including the new four-step reduction. Both Python runners confirmed
exit 0 after PowerShell treated Jupyter stderr as an error. Local only.

## Phase 64 · local development, 2026-12-18

**422 screened subparts**. [Portland State](phase64b/README.md) retained
three of 12 locked requests after nine overlap exclusions. Reviewed all
three answer diagrams and checked their hashes. Frozen phase 63: 2/3
included, 1/3 equal groups, 1/1 sole favored, stereo N/A. After recognizing
HNO2/HCl as cold diazotization, `phase64b/development.py` gives 3/3,
2/3, 1/1. The extra hydration orientation remains. This small sample
does not estimate overall accuracy.

CHEM 360 `phase62b/development.py`: **21/23 included, 4/4 exact stereo
included, 3/9 sole favorites** after inspection, versus the immutable
5/23, 1/4 and 0/9. 95b reaches a charged quaternary amine. 101g compares
two ester copies and assumes acid workup to show the neutral product;
the base-stage enolate is shown separately. `phase62b/workups.py` passes
two guided checks for 88i and 94b with added acidification, isolation
and drying. Both original requests still miss. No autonomous or
electron-replay credit for these net endpoint checks.

`phase64-final` McMurry and supplemental answers match phase 63 exactly;
challenge CSV byte-identical. CHMB41 47/47, CHMB42 65/68 (same IR and
aromaticity gaps). Chemistry Steps 300/300 result/rank/stereo triples
unchanged, 138 plans, 573 steps, 21/21 supplemental. Prior gaps persist.

2,200 source tests passed. `build/phase64-dist`: both clean installs
passed pip check, 698 tests and live Chrome/JupyterLab including the
Claisen example. Existing PyZMQ and RDKit warnings. All 165 wheel
modules match source AST; neither artifact includes PDFs. Guide verified
175 nonblank pages, 189 functions, 51 links. Local only.

## Phase 63 · local development, 2026-12-18

CHEM 360 post-key: **19/23 included, 4/4 exact stereo included, 3/9
sole favorites**. Frozen scores remain 5/23, 1/4 and 0/9. 78b now shows
two alpha substitutions; 88k includes ring cleavage alongside benzylic
oxidation without ranking. 16e gains a preference under sufficient
aqueous Jones oxidation. Independent checks reconstruct endpoints, not
electron transfers or experimental dominance. Remaining misses: 88i,
94b, 95b and 101g. No new blind subparts.

Phase 63 McMurry and supplemental answer dictionaries equal phase 62.
CHMB41 47/47, CHMB42 65/68 with the same three misses. Challenge CSV
byte-identical. Chemistry Steps: 300/300 result/rank/stereo triples
unchanged across 13 pages, 138 plans, 573 steps, 21/21 supplemental;
prior gaps and search limits persist.

2,187 source tests passed. `build/phase63-dist` wheel and sdist each
passed dependency checks, 689 tests and Chrome/JupyterLab, including
ordered bromination steps. Existing PyZMQ and RDKit warnings. All 164
wheel Python modules matched source AST. Neither archive contains PDFs.
Preview guide 175 nonblank pages, 189 functions and 51 links. Local only.

## Phase 62 · local development, 2026-12-18

**419 screened subparts**, 581 short of 1,000. The additional 23 come
from [CHEM 360](phase62b/README.md); 20 prior matches excluded. Question
and key PDF hashes verified locally. `phase62b/score.py` checks the original
lock; `phase62b/development.py` uses current source after key inspection.

| CHEM 360 | Frozen phase 61 | Post-key phase 62 |
|---|---:|---:|
| Feature product included | 5/23 | 17/23 |
| Exact stereo included | 1/4 | 4/4 |
| Sole favorite | 0/9 | 2/9 |

The two favorites are simple lactone reductions under the sufficient
hydride assumption. Remaining misses: 78b, 88i, 88k, 94b, 95b, 101g.
88k has competing benzylic oxidation. 101c permits competing protection
paths; inclusion is not a selectivity claim. The original MIT practice
requests now give 5/6 post-key, 0/3 sole favorites. F.1b omitted the one
equivalent condition in the frozen input. Explicit `1 equiv CH3MgBr`
recovers the carboxylate separately, without credit on that request.

McMurry `build/phase62-review.json`: 96/131 included, 76/131 equal sets,
four eligible errors. Supplemental `build/phase62-review-supp.json`:
17/23 and 10/23. Combined **113/154 and 86/154**, previously 108 and 83.
No inclusion or equal-set losses. Same 10/18 stereo included, 9/18 exact
sets, 5/9 favored, 19/30 autonomous. Double HX and ketal formation gained
exact sets; two hydrogenations gained inclusion only. 19-57.1e still
disagrees (dimethyl acetal versus hemiacetal); 11-27b now abstains on
preference but still misses the keyed diene. The original McMurry
`first.json` hash remains `d92aac0135f5845d2745e3724e981db8455c1228480bf1f32be92116a11096d7`.

CHMB41 47/47, CHMB42 65/68 (2013 Q4 and Q6 positive IR bands,
Tutorial 1 Q1a aromatic flag). Challenge CSV identical to phase 61.
Preview guide 173 nonblank pages, 189 functions, 51 links. Wheel Python
modules 164/164 match source AST. Local version remains 1.11.0.

Source suite 2,176 passed (Windows PyZMQ warning); one later stereo and
formula check passed in the 18-test extent suite. Chemistry Steps matched
the phase 22 result, rank and stereo columns for all 300 rows across 13
pages. Forward 13/13, reverse 37/41, 138 strict stock plans, 573 steps,
21/21 supplemental. Still 20 uncovered rows, five operation misses and
four reverse misses. One forward and eight reverse searches reached limits.

`build/phase62-dist`: wheel and sdist each passed `pip check`, 680 tests
and Chrome/JupyterLab, including the two enolate face alternatives.
Initial browser runs matched both the navigation shortcut and form button.
Both clean reruns passed with an exact accessible button name. Existing
RDKit deprecation and Windows PyZMQ warnings. No PyPI release or check.

## Phases 54–61 · local development, 2026-12-18

`build/phase61-dist`: clean wheel and source installs each passed `pip check`, 661 tests
and the Chrome/JupyterLab dashboard gate, including the Suzuki comparison.
Existing RDKit stereoisomer and Windows PyZMQ warnings. Local artifacts
retain the 1.11.0 version; no publication or PyPI gate.

**396 screened subparts**, 604 below the 1,000 goal. Includes 22 with
reviewer-derived keys. No addition for generated molecules, repeated
requests, training measurements or retrosynthesis fixtures.

* [MIT S05 exam 1](phase60/README.md): 3/5 frozen. The bridge symmetry
  decision was unresolved; a reversed rear tag in one manually entered
  Newman diagram cost another point. Correcting the input after grading
  gave 4/5. The extra meso case matched a prior substrate and was held out.
* [MIT S03 practice](phase60b/README.md): 0/6 frozen, 4/6 post-key
  (`phase60b/development.py`), 0/3 sole major both times. A second visual
  review checked the three substitution diagrams and three final-practice
  prompts against their keys. The two remaining misses involve explicit
  one-equivalent Grignard neutralization and staged enolate alkylation.
* Existing 350 development cohort: 108/154 product inclusion (was 103),
  83/154 equal sets (was 79). In the 306 McMurry subset, 66/78 supplied
  templates and 25/53 profile requests include the answer. Gains: 11-50c/e,
  21-48e/f, 21-53c. The extra E2 alternative at 11-50e prevents set equality.
  Of 53 profile requests, 6 raised errors, 18 abstained, 23 returned
  unranked products and 6 ranked products. Of those 29 nonempty results,
  four missed the key (11-27b, 14-27a, 19-63e, 9-30a). Resolving a reagent
  label without finding the expected product earns no inclusion credit.
  Across the 49 candidate rows, the independent endpoint model returned
  27 partial and 22 unknown. There were 21 matching polar histories on
  14 requests, three sampled 3D checks and four unresolved 3D checks.
  In particular, 11-27b replayed acetate substitution but the reference
  requires a diene. Recheck conditions in the original question before
  changing an allylic competition rule. An internally consistent path is
  not evidence of dominance. The two H2/Pd misses report single-site
  products; investigate the extent of reduction separately.
  Six eligible errors remain: HOAc, DCl, two intramolecular aldols and two
  excess hydrogen halide additions. Supplemental predictions identical.
  No improvement in combined stereo (10/18 included, 9/18 exact), favored
  (5/9), or autonomous targets (19/30). McMurry 34 recorded stock routes
  replayed exactly over 86 steps to 18 targets. Synthesis challenge CSV
  identical to phase 53. [Dithiane tests](../../ROUTE_BRIDGES.md) are
  separate development targets, not new blind measurements.
* CHMB41 47/47: restoring inversion review for symmetrical ring paths fixed
  p5 NaSMe. CHMB42 65/68: same two IR and one aromatic discrepancy. Both
  existing MIT S05 product batches unchanged. Soderberg development 22/22,
  generated graph 640/650, overlapping alkene review 10/10. The discovery
  panel retained 30/30 inclusion and 29/30 literal matches over 116 paths.
* [Assignment audit](assignment_audit.py): all 96 ester-exercise candidates
  now finish without a search cap (previously 91 limited). Exhaustive
  enumeration matched all 96 optimum penalties under both partial and
  complete peak assumptions, 1,656,119 possible assignments per mode.
  This validates the optimizer with shared 1D costs, not the accuracy
  of predicted spectra. Ethyl acetate scored zero; nearest other scores
  were 10.4 partial and 13.4 complete.
* [Suzuki screen](../../EXPERIMENTAL_RANK.md): improved pair ordering
  62.30% to 68.07% on 960 held-out measurements, but single top hits
  declined 23.75% to 23.13%. Keep this comparison separate from predictions.
* CHMB41 and CHMB42 checks ran via `run()` and `run(False)`, with no
  baseline writes. All 300 Chemistry Steps result/rank/stereo triples
  matched phase 22 across 13 pages: 37/41 reverse, 13/13 forward,
  138 stock plans and 573 steps, 21/21 supplemental. The 20 uncovered
  rows, five operation misses and four reverse misses persist.

## Phases 45–53 · local integration, 2026-12-18

Final local distributions: `build/phase53-final`. Source: 2,127 tests passed.
Clean wheel and source installs each passed `pip check`, 640 tests and live
Chrome/JupyterLab checks including drawing transfer, formula generation,
electron mapping, discovery, energy comparisons and 3D approach. All 162
wheel Python modules matched source AST. No PyPI release or PyPI gate.

The two new [MIT exam 3](phase53/README.md) and [exam 2](phase53b/README.md)
batches add 8 and 5 externally keyed subparts from six questions. Seven
overlap holds are excluded. Total **385 screened textbook/exam subparts**
including 22 reviewer-derived Soderberg checks. **615** more are needed
to reach 1,000. The original 34-subpart panel, generated structure checks,
and development-only reruns are separate.

| Frozen comparison | Exam 3 | Exam 2 |
| --- | --- | --- |
| Required products included | 3/3 | 5/5 |
| Sole favorite matches key | 2/3 | 0/2 major requests |
| Complete sets on the exam 2 set tasks | — | 3/3 |
| Binary aromaticity | 3/5 | — |

The exam 3 favorite figure describes output even where the prompt does
not ask for a major product. It is not a combined major-product accuracy.
Exam 3 Q7b was unranked. Exam 2 Q7b and Q7c retained alternatives. No
image-reading or mechanism credit. After grading, the integrating reviewer
checked prompt and key diagrams and reproduced the nine input tetrahedral
tags from the wedge directions using [mit_diagrams.py](mit_diagrams.py).
Ring-face comparisons confirmed cis methyl/azide, cis dimethyl, OH cis to
tert-butyl and trans to methyl, and methyl cis to ethyl in both epoxides.
The retained exam 3 diagrams match despite different key numbering.

**Post-key only**: `phase53/development.py` retained all three product
rows and changed binary aromaticity to 5/5. Trigonal B contributes an
empty p orbital to a six-electron circuit in the planar teaching model.
An O or S lone pair in a planar seven-membered triene would give eight;
the flexible ring is assumed nonplanar. As a separate check, eight MMFF94
optimizations of the sulfur example (ETKDG seed 42) gave ring RMS distance
0.323 Å from the best plane. This is not experimental aromaticity evidence.
`phase53b/freeze.py` reproduced all eight original outputs.

**Offline integration panel**: run `python -B benchmarks/v1120/reasoning_panel.py`.
All 131 reagent examples serialized; 140 contributor drawings retained
mapped element, isotope and net charge. 29 of 785 input atom entries lack
supported partial charges. These are integrity checks, not accuracy grades.
With the example ester shortlist removed, Elucidation generated 96 C4H8O2
connectivities. Ethyl acetate scored zero. The joint assignment cap affected
91 alternatives. Removing all 2D correlations gave a minimum penalty of
10.4 for any other structure with no capped assignments. Because links
only add penalties, the cap cannot reverse this example's lead. It can
still affect lower ranks and other examples. This does not establish identity.

**Discovery stress test**:
All 30 matching single-profile rows from `chemistry_steps/cases.txt` use
explicit active species, no solvent, three moves, 60 states. This reuses
inspected depicted, inferred and simplified rows. Count a component in
any state, including intermediates. The initial search included 24/30
connectivities and 23/30 literal isomeric SMILES. After adding sulfonate
loss, free azide, selected cyclic water loss, trans-diaxial filtering and
assigned anti-E2 geometry: 30/30 and 29/30. Three keys specify stereo;
0:6-H still lacks alkene geometry. 116 paths passed ledger and replay,
none truncated or rejected in this panel. These checks do not measure
exact sets, predominant outcomes or broad autonomous mechanism success.

Local analogue exercise: 16 unambiguous, positive one-step examples before
excluding every example with the query substrate connectivity. 26 queries
had positive votes. First breadth-first path contained the literal component
on 5/26; the sole highest vote did so on 14/26 (15/26 including ties).
The example pool uses these same reviewed tasks; this is a diagnostic
comparison with enumeration order, not blind validation or calibrated confidence.
The vote never added or removed a candidate. Local xTB was unavailable;
only the absent-executable path has been tested against the local installation.

**Regression checks**: all 300 permanent Chemistry Steps result/rank/stereo
triples matched phase 22 across 13 pages. Strict reverse 37/41, forward
13/13, 138 stock plans and 573 steps; supplemental 21/21. Twenty uncovered
rows, five operation misses and four reverse misses remain. The synthesis
challenge CSV matched phase 22 byte for byte. Course panels stayed 46/47
and 65/68 with the same four discrepancies listed below. The McMurry and
supplement request/answer records matched phase 44 exactly (16 eligible
McMurry errors still present); 34 exact routes, 86 steps, 18/26 targets.
Soderberg development 22/22; generated graph agreement 640/650 and overlapping
alkene review 10/10. No changes to the original frozen grades.

## Phase 12: assigned experimental NMR

Use the local [V2 training inputs](../v190/shifts.md) and
[shell extension](../v1110/shifts.md). Run from the checkout with the
development package installed:

```powershell
python benchmarks/v1120/shifts.py "test problems + data/Spectra"
```

The script checks both input hashes. It creates `shift-model-v2-paths.json`
exclusively; use a fresh data directory with the two inputs for a repeat.
Keep the SD and fitted JSON files local. In Spectroscopy choose **Load path
model**, then V2 pooled or the appropriate solvent. Only the local comparison
uses these coefficients; `solve_spectra` below uses the standard rules.

Out of 64,723 records, the frozen split yielded 33,374 training and 8,279
test structures. It deduplicates by non-isomeric canonical SMILES and holds
out one hash bucket of five. The split is reused from earlier model
development, not a new prospective trial. Fit residuals against the extended
V2 predictions using paths of two through four bonds from each assigned
carbon. Retain path multiplicities, require 15 training structures per
feature, and fit a robust ridge model separately by nucleus. The base
estimate is required. No test assignments enter fitting.

| Shared assigned positions | Extended V2 MAE (ppm) | With paths | Terms | Omitted by both |
|---|---:|---:|---:|---:|
| ¹H 20,650 | 0.26794 | 0.25694 | 7,469 | 8 |
| ¹³C 69,076 | 3.06488 | 2.82770 | 22,231 | 34 |

The [original scorer](../v190/shift_compare.py) sorts paired assignments
and repeats the median if counts differ. Both models split 204/708 distinct
proton pairs. Acetone-d6 proton error worsened (sum 2.775 to 3.133 ppm on
16 adjusted positions). Position errors do not measure multiplicity,
stereochemical assignment or structural identification accuracy.

## Phase 13: synthesis canvas

The original canvas is now the Linear layout of Synthesis Studio.
Run `python -m pytest -q tests/test_dashboard_install.py::test_synthesis_studio`.
The editable example uses a known first operation and a two-reagent
shortlist. Its complete chain is a constrained inference, not an autonomous
route. The test inserts and removes an arrow, checks exact structures,
replays matched electron flow, builds a PDF and changes the target to
force a mismatch. The browser gate also transfers a new drawing to M2.

## Phase 14: predictions saved before answer review

```sh
python benchmarks/v1120/score_blind.py
python benchmarks/v1120/score_blind.py --retest
```

First-pass files are exclusive-create and checked by SHA-256 with CRLF
normalization. The retest reads the original prompts and never updates
the first-pass files. Scores are for the selected task only.

### University of Colorado, CHEM 3311, Fall 2019 exam 4

[Paper](https://orgchemboulder.com/Examarchives/11JRF19/11JRF19ex4.pdf)
page 2, Q1a–j. [Inputs](blind.py) and [predictions](blind-first.csv)
were saved before retrieving the [key](https://orgchemboulder.com/Examarchives/11JRF19/11JRF19ex4k.pdf).
The previously considered Spring 2018 panel overlapped earlier work and
was not used. The task is product connectivity, excluding redox labels.
Manually entered structures, acid methanol opening template for a,
NaOMe as a methoxide proxy for KOMe in e, Jones for chromic acid,
neutral workup where required, no counterions. No stereo score requested.

| Panel | All expected groups included | Exact candidate set | Exact favored set |
|---|---:|---:|---:|
| Exam first pass | 4/10 | 3/10 | 1/10 |
| Exam development retest | 9/10 | 6/10 | 3/10 |
| Bruice 16.54 inferred reference, first | 5/7 | 5/7 | 0/7 |
| Bruice 16.54 inferred reference, retest | 7/7 | 7/7 | 0/7 |

The exam retest adds terminal methoxide and symmetric alkylcuprate opening,
accessible endocyclic/exocyclic E2 paths and dichlorocarbene capture.
For a, e and f alternatives remain alongside the keyed preference.
For d the key depicts allyl alcohol plus isobutane from base-induced
epoxide elimination. Generic organolithium addition does not model that
path. The nonprediction remains a miss. Unranked results receive no
favored-set credit. These checks do not verify electron flow.

### Supplied Bruice 8e

**14.44 a–d**, printed pp. 660–661: [rounded readings and explicit
shortlists](nmr_blind.py) and [frozen leaders](nmr-first.csv) saved before
reading the answer diagrams on ANS-7 (PDF p. 1302). Exclude TMS.
The keyed connectivity was a leader on 4/4, sole leader on 2/4 (a,d).
Four leaders tied for b and two for c. Interpret b as para-bromoethylbenzene
(ethyl and bromine para on the ring), using the formula to resolve the
printed order of the ethyl labels. No E/Z distinction for d. This tests
ranking supplied candidates, not unrestricted structure generation.

**16.54**, printed p. 792: no answer to this exercise in the supplied
selected answers. The independent chemical expectations in
[the scorer](score_blind.py) are therefore a development check, not a
keyed blind score. Include both enantiomers for c and both alcohols
together for e. Assume excess ethanol and acid in a, primary amine
formation in h. The retest adds those two operations. The original g
prediction is preserved but excluded: a direct cyanohydrin template
alone cannot resolve conjugate versus carbonyl addition on the enone.

### Regression runs

All 300 Chemistry Steps rows retained result, rank and stereo fields.
The integrated run replayed 138 routes (571 steps before the final
glycol deduplication). Rechecking the affected `0:2-endpoint` gave
7/7/8/8/8 steps, restoring 573 total; the top route traced 14/18
carbons from stock. See [the audit](phase89.md) for unresolved cases.
The 12 positive and four negative frozen synthesis challenges retained
all outcome and replay fields. Only `B16.93a` changed nodes expanded,
from 44 to 43.

## Phases 15–22: local integration

The permanent Chemistry Steps panel was run in a separate build directory.
All 300 rows across 13 pages kept their phase 14 result, rank and stereo
fields; only one expansion count changed. Strict reverse 37/41, forward
13/13, 138 stock routes and 573 replayed steps. The 20 uncovered rows,
five operation misses and four strict reverse misses remain. See the
[operation audit](phase89.md). The frozen synthesis challenge rerun
matched every saved field except B16.93a's expansion count (44 → 43).
All 12 positive targets passed guided and autonomous checks, 17 returned
routes replayed and four negatives were withheld.

The separate supplement initially failed in Gilman acylation. The terminal
epoxide filter returned a list instead of a mapping for unsupported
cuprates, interrupting the other templates. After fixing the empty return
and adding the benzylcuprate regression in `tests/test_phase14.py`, the
supplement matched all 21 historical rows. This was a development retest,
not an additional blind success.

For the new assessment see the [34 frozen subparts](holdout/README.md)
and [atom-count checks](holdout/audit_keys.py). Whiteboard, projection,
arrow, spectroscopy and tutor exercises are software and chemistry
controls; they are not counted as new textbook questions.

Final local suite: 1,875 passed. Clean wheel and source installs each
passed dependency checks and 381 tests with two warnings. Both installed
Chrome/JupyterLab runs verified drawing transfer, result clearing, canvas
replay and PDF link, drag/undo, gap filling, route suggestions, Retro
transfer, arrow clicks and product grading, EI comparison, two tutor hints,
stereo controls and inline plots. These checks used local builds, not PyPI.

## Synthesis Studio follow-up

`python -m pytest -q tests/test_whiteboard.py tests/test_dashboard_install.py::test_synthesis_studio`
exercises the unified editor. The example controls use editable SMILES,
operations and formula clues. They do not read the test answers. The six
advanced teaching cases reuse supported reaction families and known route
motifs, so they are development checks, **not** new holdout measurements.

| Advanced project | Checks |
| --- | --- |
| E/Z fork | But-1-yne and hex-3-yne, then Lindlar for Z and dissolving metal for E on separate portions |
| Double Grignard | TBS ether, transient methyl ketone, protected tertiary alcohol and free diol |
| Protect and extend | Ketal, arylmagnesium bromide, two-carbon extension and restoration of the meta-substituted ketone |
| Masked aldehyde | Acetal, magnesium insertion, addition to acetaldehyde and hydrolysis |
| Build a biaryl | Aryl pinacol boronate then biaryl with nitrile and methoxy substituents intact |
| Convergent ketone | Propan-1-ol and propanal on one branch; ethylmagnesium bromide on the other; pentan-3-ol and pentan-3-one after joining |

The checks compare the intermediate and product identities again after
copying the solution and changing layouts. They do not verify practical
isolation, yields or selectivity. The graph records dependencies, not
amounts, and the two Grignard additions to the ester are formal steps.

## Phases 23–32

### Reaction and route checks

Run from the repository root with the local package:

```powershell
python -m pytest -q tests/test_reaction_audit.py tests/test_blind_chemistry.py tests/test_blind_studio.py
python -B benchmarks/v1120/holdout/score.py
python -B benchmarks/v1120/recheck_products.py
python -B benchmarks/v1120/blind350/score.py
python -B benchmarks/v1120/replay_search.py
```

The first three test files cover whole-ion matching, local reactive sites,
grouped cleavage, deuteration, inversion independent of CIP labels, selected
charge/atom changes, verified arrow steps, and explicit excess endpoints.
The tests distinguish a meso product from two enantiomers and reject a
deliberately wrong displacement even when the formula matches. The route
test checks an epoxide bridge, an excluded operation, the opposite hand
and transfer of constrained conditions into Studio. These are authored
regression controls. They are not new textbook coverage.

| Earlier 34-subpart panel | Frozen | Current development |
| --- | ---: | ---: |
| All requested connectivities included | 21/34 | 33/34 |
| Equal connectivity sets | 14/34 | 21/34 |
| Alkene recovered from overall favored groups | 2/14 | 7/14 |
| Exact stereo inclusion | 2/6 | 5/6 |
| Equal stereo sets | 1/6 | 3/6 |

The [original key](holdout/README.md) was already known during development.
The printed S15.1a reading still loses a carbon. The carbon-conserving
alternative gives 34/34 connectivity and 6/6 stereo inclusion, without
changing set equality. The other unequal stereo sets are F17.6d and F17.6e.

The first integration grouped the best elimination candidate with competing
substitution and scored 13/14 on the original alkene check. This mislabeled
both paths as favored in Chemistry Steps SN-b. The final model withholds
overall preference in these cases. Seven earlier alkene prompts now need
the separate `preferred_elimination` result. Reading that field when present
and otherwise using overall preference gives **14/14 within-elimination**
on the development set. This is a different check, not an improvement to
the frozen score. In B9.23c even the substitution product has a C=C bond;
filtering by presence of an alkene alone cannot identify the mechanism.

### New first-pass evidence

See the [McMurry screening and per-topic report](blind350/README.md).
All 350 response records matched on a separate development run after the
ranking change. Of 131 eligible positive product questions, 78 supplied a
reaction template (66 included, 55 equal sets); 53 used reagent strings
(17 included, 11 equal sets, 20 unsupported). This gap is a priority for
future development. The 16 negative controls receive no credit for silence.

The separate [route replay](replay_search.py) reads the locked responses,
ignores planner success labels and checks each step against the current
forward engine. Starting with only the specified molecule, it verifies the
ordered inputs, rejects cycles, blocked or incomplete outcomes and unused
intermediates, and requires exact product identity. **34 routes, 86 steps,
18 of 26 targets** replayed. This tests the saved search results, not an
independent chemical oracle or a prediction of experimental yield.

The earlier synthesis challenge panel matched phase 22 in every CSV field:
12 positive targets reached, 17 routes replayed, four negatives withheld.
The Blind Test Studio example round-trip was exercised in Chrome/JupyterLab.
All 123 reagent examples produced serializable predictions; 55 included at
least one verified arrow path. This is a workflow check, not a mechanism
accuracy estimate.

### Regression and installation results

The E2 check now runs before template outcomes enter the stock-side index.
Two acyclic epimers give opposite alkene geometries. One cyclohexyl example
rejects the double bond that lacks a trans beta hydrogen. The same acyclic
inputs under E1 conditions retain unresolved geometry. See
[mapped stereo checks](../../tests/test_exam_stereo_variants.py).

All 300 Chemistry Steps rows across 13 pages retained their phase 22 result,
rank and stereo fields. Only `1-endpoint` changed expansions (363 to 364).
Strict reverse 37/41, forward 13/13, stock replay 138 plans and 573 steps,
separate supplement 21/21. The 20 uncovered rows, five operation misses
and four strict reverse misses remain [documented](phase89.md).

Final source suite: 1,925 passed. Clean local wheel and source installs:
441 passed each, including the E2 tests, with dependency checks and live
Chrome/JupyterLab dashboard checks for both. These include locking the
prediction, entering a key, exporting a PDF and retaining session history.
Warnings: Windows PyZMQ event loop and installed RDKit stereoisomer API
deprecation. The local preview guide has 164 pages, 189 functions and 47
links. No PyPI publication or new published-package results are implied.

## Phases 33–38 — post-key development comparison

The frozen first attempts still stand. The new McMurry rerun gained inclusion
and exact connectivity on 17-46b, 21-48c and 21-49c. No other scored fields
changed; the supplemental comparison reported no changed answers. Of 306
eligible McMurry prompts, 16 still returned errors. Supplied templates
included 66/78; reagent requests included 20/53, previously 17/53.

Across the 350 eligible subparts: direct 89/112, inclusion 103/154, exact
connectivity 79/154, stereo inclusion 10/18, exact stereo 9/18, favored
5/9, precursor inclusion 19/38 and autonomous targets 19/30. These gains
are development evidence, not a new blind sample. The older 34-part panel
retained 33 literal inclusions, 21 exact connectivity sets, 7/14 overall
alkene preferences, 5/6 stereo inclusions and 3/6 exact stereo sets.
The 16-row synthesis challenge CSV matched phase 22 byte for byte.

The original `phase38-dist` wheel and source installs each passed 521 checks
and failed two keto-acid checks. Both failures arose from treating hydride
consumption as a categorical exclusion. The corrected model retains possible
ketone reductions under the stated excess-hydride and workup assumptions,
with no preferred product. Both carbonyl faces are tested. The replacement
build is `phase38-fixed`; the original failed builds are not release candidates.

After correction, 2,015 source tests passed and clean wheel and source
installations each passed 523 tests plus live Chrome/JupyterLab gates.
All 151 wheel modules matched the source AST. The phase 38 Chemistry Steps
run matched phase 22 on all 300 result, rank and stereo triples. Strict
reverse 37/41; stock replay 138 routes, 573 steps; supplemental 21/21.

## Phases 39–44 and course Studio projects

The 350-subpart development scores above were unchanged after the signal
model update. [Expansion](expansion/README.md) reports the 22 new textbook
subparts and separate 650 generated checks. Six overlap holds were excluded.
The 22 new answers are reviewer-derived. The 1,000-subpart textbook/exam
target remains open. The new development grades do not replace first results.

The default route ranking retained the phase 22 challenge CSV byte for byte.
All 300 Chemistry Steps result, rank and stereo triples matched phase 22.
The independent endpoint review covered 72/210 example paths partially;
138 had no applicable endpoint model. The independent electron inventory
agreed on 273 default replay steps and was inconclusive on six.

The CHMB41 and CHMB42 offline panels retained 46/47 and 65/68 matches.
Review items: CHMB41 p5 NaSMe exact, CHMB42 2013 Q4 and Q6 IR positive
bands, and Tutorial 1 Q1a aromatic flag. Studio exercises are teaching
projects, not new blind cases. All 27 ran through the dashboard. Applying,
serializing, reopening and resolving each answer in both layouts preserved
the node structures in 36 CHMB41 and 46 CHMB42 round trips.
