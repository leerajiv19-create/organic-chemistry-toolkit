# Textbook validation

For the latest local comparison see [Phase 4 spectroscopy](#phase-4-spectroscopy).
The historical scores below describe their respective snapshots.

## Phase 2 · Clayden chapters 2–42

The [current index](phase2-index.csv) covers all 444 problem numbers. **443 have
selected probes.** The exception is 14.3, a conceptual question about the
optical activity of a shaped glass object without a molecular structure.
Of the sampled problems, 30 have only equation balances, 169 only the
supplied-input category and 124 only guided operations. These are not 443
independently solved problems.
Prompt cues are automatic keyword tags from the question before the purpose
and solution sections. Tags overlap, can miss diagrams and are not test results.

The `evidence` column lists the kinds of executable checks per problem.
`balance` supplies both sides; `supplied input` includes structure properties,
spectral checks on known molecules, rule calculations and other partial tests.
`guided` supplies the operation, often with intermediates. `candidate` checks
inclusion and `favored` checks a preference. `connectivity` ignores stereo.
`arrows` ranges from individual moves to verified paths; `stock plan` requires
exact replay. `inference` includes missing reagents or automatic spectral
leaders. `abstention` tests a scope limit. Only rows with a measured match or
disagreement count; unavailable operations alone cannot establish coverage.

| Panel (earlier snapshots retained) | Before | After |
| --- | ---: | ---: |
| Chapters 2–4 plus the existing 40.9 vinyl question | [35/51](phase2-baseline.csv) | [51/51](phase2-results.csv) |
| Chapters 5–6 | [16/28](carbonyl-baseline.csv) | [28/28](carbonyl-results.csv) |
| Chapters 7–12 | [53/81](chapters7-12-baseline.csv) | [79/81](chapters7-12-results.csv) |
| Chapters 13–18, original snapshot | [66/83](chapters13-18-baseline.csv) | [81/83](chapters13-18-results.csv) |
| Chapters 13–18, corrected inputs and scoring | — | [84/87](chapters13-18-audited-results.csv) |
| Chapters 19–21 | [50/51](chapters19-21-baseline.csv) | [51/51](chapters19-21-results.csv) |
| Chapters 22–24 | [37/44](chapters22-24-baseline.csv) | [44/44](chapters22-24-results.csv) |
| Chapters 19–21, audited | [54/57](chapters19-21-audited-baseline.csv) | [55/57](chapters19-21-audited-results.csv) |
| Chapters 22–24, audited | [47/53](chapters22-24-audited-baseline.csv) | [47/53](chapters22-24-audited-results.csv) |
| Chapters 25–27, matched inputs | [43/69](chapters25-27-corrected-baseline.csv) | [51/69](chapters25-27-corrected-results.csv) |
| Chapters 25–27, audited atom index | — | [52/69](chapters25-27-audited-results.csv) |
| Chapters 28–30 | [51/62](chapters28-30-baseline.csv) | [54/62](chapters28-30-results.csv) |
| Chapters 19–21, final | [55/57](chapters19-21-final-baseline.csv) | [56/57](chapters19-21-final-results.csv) |
| Chapters 22–24, final | [47/53](chapters22-24-final-baseline.csv) | [49/53](chapters22-24-final-results.csv) |
| Chapters 25–27, revised | [52/70](chapters25-27-revised-baseline.csv) | [55/70](chapters25-27-revised-results.csv) |
| Chapters 28–30, revised | [54/62](chapters28-30-revised-baseline.csv) | [55/62](chapters28-30-revised-results.csv) |
| Chapters 31–33 | [42/69](chapters31-33-baseline.csv) | [50/69](chapters31-33-results.csv) |
| Chapters 34–36, audited | [56/73](chapters34-36-audited-baseline.csv) | [64/73](chapters34-36-audited-results.csv) |
| Chapters 37–39, corrected partner order | [59/75](chapters37-39-ordered-baseline.csv) | [72/75](chapters37-39-ordered-results.csv) |
| Chapters 40–42, audited | [59/78](chapters40-42-retained-baseline.csv) | [67/78](chapters40-42-retained-results.csv) |
| Original paired checks | 181/185 | 182/185 |
| Original extension | 37/41 | 38/41 |

The first baseline used the checkout before the chemistry changes, the second
the published 1.5.8 wheel. Fifteen baseline rows lacked machine-readable atom
details; this does not mean their original diagrams were incorrect. The 40.9
doublets overlap with the extension. Do not sum these panels. These cases guided
the changes and do not measure success on unseen problems.

**What counts:** SMILES are supplied manually, sometimes as representative
fragments (2.3, 2.4) or examples satisfying a formula (2.10). Group tests check
inclusion. Carbon counts test graph symmetry, not assignment of every shift.
3.5 derives reduced mass in the runner from rounded toolkit isotope masses.
4.1, 5.3–4, 5.9, 6.5 and 6.9 only check balance of supplied equations, not
feasibility. 4.3–4 check electron counts, not MO diagrams. 5.8 counts sulfur
lone pairs, not orbital energies. 5.5 and 6.3 test individual arrow moves;
6.3 sets R to methyl. 6.4 uses two successive prediction passes and compares
the union, not a single prediction of exhaustive reduction. 6.6 checks a
supplied cyclic form against a broad carbon range, not equilibrium. 6.8 starts
with chloral after dehydration. Candidate tests check inclusion only.

### Chapters 7–12: scope and discrepancies

The [cases](chapters7_12.py) compare the checkout immediately after chapters
2–6 with the updated engine. Nine rows originally had image-only output.
All 53 earlier matches were retained. The fused-ring change also resolves
the caffeine classification in the original panel (42.1).

- Chapter 7: sizes of connected conjugated regions, contributor counts,
  aromatic classifications and bromination connectivity. These do not
  validate complete arrow diagrams or measure planarity.
- Chapter 8: estimated acidity order, site identity, dominant species
  (supplied cysteine pKa values in 8.9), tautomer inclusion and carbon
  symmetry. The supplied charged forms in 8.7 omit deuterium labels.
- Chapter 9: supplied partners, representative additions and guided
  sequences. **9.6** deliberately scores two different questions. The
  toolkit flags a terminal alkyne that can consume Grignard reagent, so
  it passes the caution check but withholds the book's proposed alcohol.
  These opposing checks cannot both pass under the current single-output model.
- Chapter 10: group and ionization checks, guided substitutions and a
  lactone double addition. In **10.10** the drawing shows 2,6-dimethylaniline
  while the sentence says 2,5; the check follows the drawing. In **10.12**
  the drawn diol C5H10O2 has nominal mass **102**, not the printed **134**.
  Its monobenzoate agrees at 206. The printed value remains a review row.
- Chapter 11: functional groups, reactivity, selective hydrolysis and
  supplied transformations. Chapter 12: resonance contributors, attack
  arrows, a donor site and guided products, not rate or solvent predictions.
  The 10.11, 11.9 and 12.2 balance checks use supplied structures; 12.2
  represents the neutral net equation after workup.

### Chapters 13–18: what the checks measure

The original panel retained all 66 baseline matches. Eleven checks originally
lacked an option or structured output. The [audited cases](chapters13_18.py)
replace that panel in the coverage index. The new total is a changed test set,
not a before/after improvement. Three checks need review:

- **15.10:** the manual describes an exceptional inversion at a tertiary
  alpha-bromolactone. The normal azide substitution rules exclude tertiary sites.
- **16.2:** the sampled force-field minimum for bromocyclohexane puts Br axial,
  with the two chairs nearly tied. The book prefers equatorial. This overlaps
  with the original extension.
- **18.2:** five predicted proton environments versus four observed groups.
  Two aromatic environments overlap in the measured 3H multiplet.

The audit corrected the lactone methylene sites in 18.5, the Z-ochtodenol
connectivity and geometry in 18.11, and the drawn configurations in 15.5,
15.11, 17.4 and 17.9. It also tests both ketal configurations in 16.5 and
uses explicit OD in 18.6. Balance and mass alone cannot verify stereochemistry.
18.14 follows the 195.6 ppm drawing rather than 196.6 in the preceding text.

Chapters 13 and 18 test supplied candidates against selected spectral evidence,
not automatic structure discovery. Equal-J checks supply the equal-coupling
assumption. Chapter 14 compares explicit stereoisomers, counting mirror pairs
separately (nine inositol forms, one pair). In 14.2 the starting path and
concentration are normalized to one; half concentration gives only two
distinct readings modulo 360°, a quarter gives three. The
macroscopic glass-shape question 14.3 remains unsampled.

Chapters 15–17 include product inclusion, supplied product symmetry, a net
balance (15.5), and individual guided steps. 15.2 probes steric exclusion and
an accessible substitution, not a rate order. 16.6 tests connectivity only.
The neopentyl result in 15.2 means no prediction, not impossibility.
15.11 and 17.4 include competing products; 16.5 does not compare stability,
16.7 probes the triol, and 17.2 does not score E/Z ratios.
16.4 and 17.9 use a supplied atom pattern and a runner threshold of 145° for
an approximately anti torsion in the lowest sampled conformer. This does not
predict a barrier. 17.10 inspects one sampled chair when a flip is unavailable.

### Chapters 19–24: interpreting the matches

The original [19–21](chapters19_21.py) and [22–24](chapters22_24.py) panels used the
same pre-change engine. All 87 original matches were retained on identical
inputs and expected values. Of 95 checks, 30 supply reaction operations,
27 test candidate inclusion, two check connectivity without stereo and eight
check net stoichiometry only. The remaining checks include supplied structures,
spectral evidence, tautomer enumeration and one model abstention.

- 19.7 checks a cyclic ether alongside competing dibromination. No product
  ratio or stereochemical outcome is required. The 20.3 spectrum uses the
  static dimethyl ether, and 21.1 uses isolated ring models.
- 22.7 supplies ammonia as the simplest amine; 22.9 tests nitro-activated
  substitution, not the alternative benzyne problem. 22.10 checks a possible
  conjugate reduction followed by a separate direct reduction. No prediction
  on the isolated alkene is a scope check, not experimental evidence.
- 23.3 assumes a proton donor and tests inclusion of the drawn Birch dienes.
  Carbonyl survival and exclusive regioselectivity are not established.
  23.7 tests ketal placement, not subsequent facial selectivity. 24.1 uses
  the ethyl ester drawn just before reduction despite an earlier methyl ester.

The audit tests the intact fused system in 21.1 and distinguishes the initial
ketone in 20.4 from the conjugated product, now included separately. The
final NMR rules recover the 3.68 ppm proton in 21.7, the 164 ppm carbon in
22.5 and the allylic thioester methylene in 22.11. Remaining misses are exact
cyclic ether stereo (19.7) and four shifts or splittings in 22.11. The latter
includes resolved OH coupling; the default assumes exchange. The drawing and
balance require C5H8O2S rather than printed C5H8OS. The spectrum lists the
methyl at 2.28 ppm despite an apparent 3.38 label.

### Chapters 25–30

The [25–27](chapters25_27.py) and [28–30](chapters28_30.py) batches retained
all 94 baseline matches and gained 11 on identical questions. In 27.2 the
beta carbon is atom 4, not bromine at index 3. The extra audited match is
a scoring correction. The earlier [first snapshot](chapters25-27-baseline.csv)
also predates correction of the 27.8 starting diastereomer. With both R groups
modelled as methyl the supplied configuration gives Z under basic conditions
and E under acidic conditions.

Guided steps receive operations and often intermediates. The frozen Phase 2
Wittig replay omitted geometry even when the separate reagent predictor
favored the drawn isomer. See [Phase 3](#phase-3-wittig-geometry) for the fix.
All six separate Wittig preference checks match. The revised panels
add the controlled acid chloride route in 26.10 alongside a crossed ester
proxy, recover the two vinyl splittings in 27.12 and omit unsupported starting
C=N geometry in 30.3. Both hydrazone shifts are now present by connectivity;
30.3 still misses geometry. All 22 misses in the frozen panels involve
stereo. Problems 29.3 and 29.5 test
only supplied balances. In 29.7 we follow the solution's N-propyl structure
and C8H11N3O2; in 30.3 we supply the ring nitrogen implied by the final amide.

### Chapters 31–42 · final comparison

The last four panels add 150 problem numbers. They use the frozen 395-template
engine as their starting point. The same 295 checks improved **216 → 253**,
with no lost matches. Seven baseline checks used operations then unavailable.
Of 42 remaining misses, 27 contain the correct connectivity but miss exact
stereo. These diagnostics never change a strict match. Scores by evidence:

| Check type | Matches |
| --- | ---: |
| Guided product replay | 90/121 |
| Reagent candidate inclusion | 16/18 |
| Connectivity only | 7/9 |
| Individual arrow moves | 3/3 |
| Supplied equation balances | 25/25 |
| Other supplied inputs, including symmetry, spectra and conformation | 112/119 |

None of these four panels scores autonomous search, complete mechanism
generation or unique product preference. The active snapshot names are in
[panels.py](panels.py). Earlier trial baselines remain archived separately.

- [31–33](chapters31_33.py): 31.1 counts configurational pairs, not preferred
  conformations. The eleven anti checks use one sampled minimum; in 31.3 a
  nearby conformer can change the answer. The two patterns in 31.10 are
  reversed by the signal model. Other gaps include nonequivalent methylene
  protons, bromoamination, alkene migration and facial selectivity. Both
  32.9 epoxides give both opening sites (see the separate Phase 3 ranking
  check below). 31.4 checks the apparent loss of
  an untouched double bond; 32.2 follows the text for reduction. In 33.6
  ester opening precedes hydrolysis; 33.9 reads the unlabelled C6 wedge as H.
- [34–36](chapters34_36.py): 34.3 tests conjugation only. Electron counts
  and excitation modes are supplied. The ring-opening model considers both
  thermal conrotatory senses; 35.10 tests cyclobutene constitution before
  checking both diene geometries separately. The nine-membered precursor
  in 35.7 is aromaticized by RDKit. Remaining gaps include the 35.12 Cope
  pathway, ketene oxidation, aryl migration in 36.8 and rearrangement in
  36.20. Supplying the anti oxime tests Beckmann migration, not oxime
  formation. The audited 36.3 input specifies both drawn Z bonds.
- [37–39](chapters37_39.py): 37.3 supplies the radical after H abstraction
  and checks both ring sizes after H transfer. 38.2 tests tethered capture
  without facial selectivity. The remaining misses are the unusual 5.00 ppm
  bromomethylene assignment in 37.12, trans fusion from a seven-membered
  alkene in 38.6 and metathesis geometry in 38.11. Its Grignard step uses
  the organometallic first. In 39.3 X is H and migration is checked instead
  of inferring the rate law. The 39.10 pyridine ranges use the supplied
  trends for teaching estimates; they are not a held-out Hammett analysis.
- [40–42](chapters40_42.py): 40.6 retains the drawn Z enol ether. All eleven
  remaining misses are in chapter 41. In 41.1 the drawing is Z by CIP. The
  literal 41.3 target implies retention at the attacked epoxide carbon;
  the methylcuprate template rejects free OH and differs from the source's
  reagent. In 41.4 the original automatic retention gave the wrong isomer;
  the planar enolate now leaves that site unspecified. For 42.2 follow R,R
  cystine over the caption; for 42.4 follow the benzoate explanation. In
  42.7 the baseline uses default enumeration; the new check explicitly
  requests `retain_stereo=True` to preserve supplied tetrahedral tags without
  assigning new ones. In 42.14 one alkene is inferred from the mechanism
  because the drawing repeats another. See the case comments for the inputs.

### Reproduction

To rerun the active panels without writing files, use:

```sh
python -X utf8 benchmarks/textbooks/phase2.py --verify
```

Add `--batch chapters19-21` to verify just one panel. Verification fails on
changed question counts, ordering, references, metrics, inputs, expected answers
or lost matches. New matches are reported. For a new panel, add its name and
snapshot label to `panels.py`, then run it with `--baseline` before modifying
the engine. Normal result writes check the baseline and any existing results
first. Give a corrected question set a new label so the old CSVs stay intact.

To regenerate current results from the project root with the development package installed:

```sh
python -X utf8 benchmarks/textbooks/phase2.py
python -X utf8 benchmarks/textbooks/phase2.py --batch carbonyl
python -X utf8 benchmarks/textbooks/phase2.py --batch chapters7-12
python -X utf8 benchmarks/textbooks/phase2.py --batch chapters13-18
python -X utf8 benchmarks/textbooks/phase2.py --batch chapters19-21
python -X utf8 benchmarks/textbooks/phase2.py --batch chapters22-24
python -X utf8 benchmarks/textbooks/phase2.py --batch chapters25-27
python -X utf8 benchmarks/textbooks/phase2.py --batch chapters28-30
python -X utf8 benchmarks/textbooks/phase2.py --batch chapters31-33
python -X utf8 benchmarks/textbooks/phase2.py --batch chapters34-36
python -X utf8 benchmarks/textbooks/phase2.py --batch chapters37-39
python -X utf8 benchmarks/textbooks/phase2.py --batch chapters40-42
python -X utf8 benchmarks/textbooks/index_manual.py
```

Only the last command needs Poppler and the local PDF. The new runners use
exclusive creation for `--baseline`. The index builder writes `phase2-index.csv`
and preserves the original `manual-index.csv`.

## Historical snapshot · V1.5.8

The [paired results](results.csv) improved from **163 to 181 matches out of
185 checks**. All 163 previous matches were retained. The [extension](extension.csv)
matched **37/41** on a separate set added after the changes. These are checks
of specific capabilities. A row may be one part of an exercise or one example
from a table, and a single exercise can supply multiple rows.

| Source (one-based PDF pages) | Before | After | Separate extension |
| --- | ---: | ---: | ---: |
| B · Bruice, Organic Chemistry, 8th ed., CHMB41/42, 1,340 pages | 97/106 | 105/106 | 27/27 |
| C · Clayden et al., Organic Chemistry, 2nd ed., CHMC42, 1,265 pages | 23/27 | 26/27 | — |
| S · Clayden solutions manual, 2nd ed., 519 pages | 43/52 | 50/52 | 10/14 |

The [manual index](manual-index.csv) locates 444 numbered problems across
chapters 2–42. **25 problems have selected checks; 419 are untested.**
The CHMC42 textbook is scanned. Structures were transcribed by hand; the
toolkit was not asked to read PDF images. This selection is for development,
not a held-out estimate of exam performance or an answer key.

## Read the evidence

- `S18-19 3.7b` means manual PDF pages 18–19, chapter 3 problem 7b.
  The manual contains both prompts and suggested answers. The index gives
  the **start** of the problem, which can precede the solution page.
  `C` references are worked diagrams or explanations in the textbook itself.
- Bruice has selected answers on PDF pages 1296–1305. `key` marks specific
  answer-page comparisons. Other checks use text examples, tables or
  independently derived expectations. For example, B608 verifies supplied
  formulas against nominal masses, not the inverse problem. Appendix VI
  names use modern locants. The alkane counts use the search pool size,
  not the spectral ranking. The 15 sugar rows test a lookup table.
- `candidate` tests inclusion, `unique favored` requires exactly one favored
  product, and `connectivity` ignores stereo. A path endpoint requires verified
  electron transfers and the target fragment in the final state. It does not
  assess the completeness of a written explanation. The derived missing-reagent
  puzzle has three supplied choices.
- Guided steps have their operations supplied. Stock plans have the starting
  materials supplied but search for their own steps, with a limit of three
  steps and 100 nodes. The first route must replay from inventory to the
  exact target. An alternative route can pass; the test does not require
  selecting the book's particular disconnection.
- Automatic spectral searches use formula and peaks. Shortlists in S3.7
  contain all four answers; S40.9 uses supplied formulas and hand-built
  alternatives. A sole leader can still have conflicting assignments.
  The S40.9 checks do not solve the full reaction sequence.

## What changed

The new search considers two degrees of unsaturation in small C/H/O molecules.
Each S3.7 spectrum now selects its own structure from 167 graphs without a
shortlist. The search includes alkynes, two double bonds, and one ring plus a
double bond. It omits bicyclics, peroxides and stereo. IR estimates distinguish
strained cyclic carbonyls; carbon shifts distinguish several oxygenated sites.

Other improvements include aldehyde/ketone hydride arrow replay, single HBr
addition to alkynes, secondary alcohol substitution candidates, a benzylic
tie-break for simple aryl alkenes, haloacetic acid comparisons and an expanded
895-structure offline naming library. The paired checks include 48 names,
8 verified mechanism endpoints, 5 exact stock replays, and 8 separate unique
preference checks (5 matched). The 12 Molfile checks test the naming backend,
not interactive mouse drawing.

## Coverage and remaining gaps

Bruice chapters 1–10 cover valence, acidity, structure, stereochemistry,
unsaturation, addition, aromaticity and substitution. Chapters 11–19 cover
organometallics, radicals, spectra, carbonyls, naming and heterocycles.
Chapters 20–28 include Fischer projections, amino acid pI, ester hydrolysis,
nicotinamide, carbon count, lipids, bases, monomers and electrocyclic rules.
The biological and polymer examples are fragment, formula or accounting
checks, not simulations of pathways or polymerization.

| CHMC42 topic | Selected evidence | Limitation |
| --- | --- | --- |
| Retrosynthesis | C722–723, S28.1 | Five targets; explicit stock |
| Chemoselectivity/protection | C556, S23.1–2 | Guided acetal sequence; R chosen as methyl |
| Polar and radical selectivity | C590, C998, S19.1 | Peroxide HBr gives the expected candidate but no unique rank. For 3-methyl-1-butene + HCl the model flags rearrangement risk. |
| Cyclic stereochemistry | S17.8, S32.8, C877 | E2 geometry correct; sampled bromocyclohexane energy order reversed by about 0.009 kcal/mol. C877 checks connectivity only. |
| Acyclic stereochemistry | S33.1, S33.7 | Diol sets and both faces, not a favored Felkin–Anh product |
| Pericyclic reactions | C905, C937, S34.1, S34.9, S35.2 | Diels–Alder connectivity present but no unique regioselection; Claisen geometry unspecified |
| Organometallics | C1098, S40.9 | Formal electron counting and assisted spectral ranking; vinyl doublets unresolved |

Two other paired checks remain open: secondary alcohol + HBr (B498) is
unranked, and the explanatory ring model abstains on fused caffeine (S42.1).
The extension intentionally preserves all four misses independently.

## Reproduce the historical panels

From the repository root, using the editable development install:

```sh
python -X utf8 benchmarks/textbooks/run.py
python -X utf8 benchmarks/textbooks/extension.py
python -m pytest -q
```

Both runners work offline without PDFs. Compare [baseline.csv](baseline.csv)
with [results.csv](results.csv) by reference, metric and input. `--baseline`
uses exclusive creation; the snapshot is the local preview immediately
before these textbook changes, not the published package. To rebuild only
the coverage index, run `python benchmarks/textbooks/index_manual.py` with
Poppler's `pdftotext` installed and the supplied manual in `test problems + data/`,
or append its path. Neither the books nor extracted pages are distributed here.

## Phase 3: directed epoxide opening

Clayden 32.9 (solutions PDF p. 360) supplies two trans-decalin epoxides
and cyanide. The [baseline](phase3_epoxides-baseline.csv) and
[current replay](phase3_epoxides.csv) compare the same two drawn targets.
Run `python -X utf8 benchmarks/textbooks/phase3_epoxides.py --verify`
to compare without writing either file.

| Check | Before | Now |
| --- | ---: | ---: |
| Exact candidate included | 2/2 | 2/2 |
| Expected product uniquely favored | 0/2 | 2/2 |
| Verified two-step path reaches exact product | 0/2 | 2/2 |

The oxygen face switches between the examples, so the preferred attack
switches from C[10] to C[9] in the supplied atom order. The model uses
the fixed chair to favor trans-diaxial opening and retains both sites.
The second arrow step represents protonation at workup. These are new
checks on an existing problem, not additional textbook coverage or
autonomous synthesis results. The Phase 2 anti checks use supplied products.

## Phase 3: Wittig geometry

The [eight guided cases](phase3_wittig-baseline.csv) use the active
25–27, 28–30 and 40–42 snapshots. The [runner](phase3_wittig.py) replays
supplied operations, including oxidation before olefination in 41.7.
Run `python -X utf8 benchmarks/textbooks/phase3_wittig.py --verify`
to check the [current results](phase3_wittig.csv) against the baseline.

| Check | Before | Now |
| --- | ---: | ---: |
| Guided connectivity | 8/8 | 8/8 |
| Guided exact product included | 0/8 | 8/8 |
| Reagent predictor includes exact product | 7/8 | 8/8 |
| Expected product uniquely favored | 7/8 | 7/8 |

The two 27.6 checks use separate supplied substrates. The second requires
preserving an existing E alkene while forming a Z alkene. In 28.6 the
formyl group outranks methyl, and the manual draws E. It supplies no
product ratio, so the methyl/formyl ylide has two unranked candidates.
The unspecified drawing supports connectivity replay only. These are
inclusion checks with supplied reagents, not evidence of autonomous search
or a unique synthetic outcome. Compared with the frozen Phase 2 panels,
chapters 25–27 gain six matches, 28–30 one and 40–42 one.

## Phase 3: ketone reductions

The [baseline](phase3_reductions-baseline.csv) retains the original
inputs from 32.3, 32.6, both 33.2 reductions, 33.8, 41.6 and 41.7.
The [runner](phase3_reductions.py) checks two reagent predictions and
five guided routes, including oxidation before reduction in 32.6.
Run `python -X utf8 benchmarks/textbooks/phase3_reductions.py --verify`
to check the [results](phase3_reductions.csv). Connectivity stays at 7/7.
Exact inclusion rises from 0/7 to **6/7** (two reagent and four guided).
The unspecified representation remains available for guided replay.

The supplemental check uses `generate_mechanism` with NaBH4 and
`enumerate_faces=True` on each ketone. All seven expected structures
occur at verified endpoints, including the other face as an alternative.
Only the two original NaBH4 prediction cases test a favored face (2/2).
These formal transfers do not model metal coordination, catalyst cycles or
the actual reducing conditions in every exercise.

| Exercise | Face giving the target | Supplied structures and limitations |
| --- | --- | --- |
| 32.3 | Si | R¹ = Me, R² = Et. A free hydroxymethyl group can bind boron and direct delivery, favoring a trans OH. |
| 32.6 | Si | One representative of a racemic series. Oxidation erases the alcohol configuration. The spirocentre survives; steric shielding is not ranked. |
| 33.2 | Si, then Re | Selected R starting configuration and R group = Me. The manual uses zinc borohydride chelation; both generic steps are unranked. |
| 33.8 | Re | The supplied S alpha-chloro centre selects one series. Polar Felkin–Anh control is limited here to simple unbranched chains. |
| 41.6 | Si | The supplied major ketone is reduced with sodium in isopropanol/toluene in the manual. The preceding ketone ratio is not a facial preference. |
| 41.7 | Si | The original net operation lacks the chiral CBS catalyst. The default leaves configuration open. Explicit enumeration includes R and S without ranking them. |

## Phase 3: enolate and aldol stereochemistry

The [runner](phase3_enolates.py) selects all active guided checks ending
in enolate alkylation, aldol addition or aldol dehydration. The [baseline](phase3_enolates-baseline.csv)
matches connectivity in 30/30. Matching the target as drawn gives 9/11
alkylations, 4/6 additions and 4/13 dehydrations. A drawing with no specified
configuration tests inclusion of that representation, not facial selectivity.
In particular, the starting configuration at the reacting carbon in 41.4
cannot simply be carried through the planar enolate.

The [current run](phase3_enolates.csv) retains 30/30 connectivity and
reaches **29/30 as drawn** (10/11 alkylations, 6/6 additions, 13/13
dehydrations). The four 26.4 enals are Z by CIP even though the larger
alkyl groups are opposite. The result for 26.5 does not transfer the
phosphorus route's preference to the aldol route.

The targets for 33.5 (R = Me) and 33.11 are syn. The supplied neutral
ketones do not encode the lithium enolate geometry. Neither syn control in
a closed chair nor the reported anti-Felkin result in 33.11 establishes a
general face preference. Likewise the 33.4 chelated dianion and 41.4 cyclic
lithium enolate are not explicit inputs. In 41.4, `enumerate_faces=True`
includes the drawn product, but the default leaves the reactive centre
unspecified. A coincident CIP label would not establish retention.

## Phase 3: electron-flow checks

[Eight paths](phase3_paths.py) compare the [baseline](phase3_paths-baseline.csv)
with the [current run](phase3_paths.csv). Inclusion rose from 6 to 8,
verified paths from 4 to 8, and unique preferences from 0 to 2. Each path
must include the named action, continuous intermediates, conserved electron
count and the exact endpoint among the final fragments. Peroxide HBr starts
with a bromine radical and covers propagation only. The two supplementary
shifts test possibilities, not major-product answers.

The ranked examples are C998 peroxide addition and CHMB41 review 27a
(unheated methanol, tertiary benzylic cation after migration). Direct
substitution of 2-butanol does not resolve competition with elimination.
S189 shows the direct orientation but a hydride shift is possible. CHMB41
review p. 7 includes direct capture and elimination alongside migration;
p. 13 has two equally substituted alkenes. Neither has a unique ranking.

## Phase 3 results

All twelve active Phase 2 panels retained their matches. The first six
panels and chapters 37–39 were unchanged. Totals for the later panels:

| Chapters | Phase 2 | Phase 3 |
| --- | ---: | ---: |
| 25–27 | 55/70 | 67/70 |
| 28–30 | 55/62 | 59/62 |
| 31–33 | 50/69 | 59/69 |
| 34–36 | 64/73 | 71/73 |
| 37–39 | 72/75 | 72/75 |
| 40–42 | 67/78 | 69/78 |

In 34.4 a defined diene end now gives both face choices. The 35.7
thermal closure handles the localized N-substituted azonine; 35.12 stops
at the dearomatized Cope intermediate. Both oxime geometries in 36.2
can feed Beckmann migration. The 36.4 oxygen transfer stops at the proposed
transient alpha-lactone. The 36.8 aryl aldehyde gives acid and aryl formate
without ranking. In 36.20 the pinane-like epoxide opens to a cation
before methylene-bridge migration and simultaneous bromide capture.
The supplied structure tests connectivity only. The remaining 34–36
misses are imine reduction stereo (34.6) and conjugate addition stereo (35.1).

**Legacy regression:** the original paired comparison changed from
182 to **181/185**. C998 gains the peroxide preference, but both 26.1
aldols now give E, Z and an unspecified drawing rather than only the
unspecified drawing. The two strict singleton checks fail. The separate
[read-only verifier](verify_legacy.py) also requires the original drawing
and a single correct connectivity. The extension changed from 38 to
**39/41**: complementary ether donation and carbonyl activation give the
34.1 regioisomer without an endo prediction. The 35.2 E tendency does
not satisfy the exclusive trans test. The chair energy ordering in 17.8
still disagrees with the text.

Run `python -X utf8 benchmarks/textbooks/verify_legacy.py` and
`python -X utf8 benchmarks/textbooks/phase2.py --verify`. Run each of
`phase3_epoxides.py`, `phase3_wittig.py`, `phase3_reductions.py`,
`phase3_enolates.py` and `phase3_paths.py` with `--verify` in this directory.
The panels overlap. Do not sum them or treat guided replay as autonomous search.

## Phase 4 spectroscopy

Run `python -X utf8 benchmarks/textbooks/phase4_nmr.py --verify` to compare
the [baseline](phase4_nmr-baseline.csv) and [current snapshot](phase4_nmr.csv).
The [runner](phase4_nmr.py) separates default predictions from fits supplied
with resolved coupling or overlap evidence. An unavailable coupling input
was counted as unsupported in the baseline.

| Check | Baseline | Current |
| --- | ---: | ---: |
| 31.10 integral patterns | 0/2 | 2/2 |
| 22.11 splitting from structure alone | 1/4 | 1/4 |
| 22.11 splitting with specified J pairs | 0/4 | 4/4 |
| 18.2 raw predicted sites versus observed groups | 0/1 | 0/1 |
| 18.2 supplied B, proton envelope compatibility | 0/1 | 1/1 |

- **31.10:** A fixed acetal H and substituent constrain exchange of the two
  ring paths. Testing direct and mirror symmetry in an achiral medium
  reproduces both patterns. This does not replace the NOE experiment.
- **22.11:** The drawn enol is C₅H₈O₂S. The printed reaction formula omits
  one O. The question gives 2.28 ppm for the acetyl methyl, but the solution
  drawing gives 3.38. The splitting checks do not use either methyl shift.
  The resolved example supplies J₄₅ = 8, J₅₆ = J₆₇ = 6 Hz, including OH
  coupling; default OH exchange remains conservative.
- **18.2:** Five graph environments can give four observed groups. Two
  partitions fit the 3H and 2H aromatic multiplets. With the supplied
  spectra and drawings A/B/C, B and C both score zero; A scores 12. The
  broad vinyl ranges do not discriminate the two leaders. Do not report
  unique identification of B.

Against [Phase 3](#phase-3-results), the twelve active panels gained three
matches and lost none: chapters 22–24 now **50/53** (enol OH range) and
31–33 **61/69** (both symmetry cases). Paired 181/185 and extension 39/41
are unchanged. Other unresolved cases include diastereotopic CH₂ groups
and the unusual bromomethylene assignment in 37.12. The [CHMB42 IR
supplement](../chmb42/ir_evidence.py) is separate.

The comparison uses one-to-one signal matching with optional unlisted
environments. A mismatched DEPT phase, unsupported graph correlation or
explicitly absent IR pattern adds three penalty units; neutral mass outside
tolerance adds five. For conflicting links the solver tries alternative
assignments, bounded at 128 constraint sets per structure. Multiple aromatic
envelopes are partitioned across up to eight whole aromatic environments.
If links accompany ambiguous partitions, one partition is tried and marked
limited. Compatible graph paths need not produce observable cross-peaks.
No penalty is an experimental probability.
