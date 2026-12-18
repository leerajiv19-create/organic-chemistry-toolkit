# Phase 21 — first-pass product checks

34 manually encoded subparts from ten numbered problems. This is a selected
sample, not a random test of all reactions. I read the original questions,
ran `freeze.py` with the local `src` package, then downloaded the two exam
keys and opened the Bruice appendix. The script creates `predictions.json`
and `sha256.json` exclusively. Prediction SHA-256:
`23dc5f35029f718239cac8ef988fe2885622fb926c4bee8b94ba820c1ddc7e3a`.
The hashes check file integrity; they do not independently timestamp the run.
No post-key prediction edits or retries.

Run `python -B benchmarks/v1120/holdout/score.py` with RDKit to verify the
frozen inputs and recompute these results without importing the current
toolkit. `--save` creates [scores.csv](scores.csv) only if absent. The
[requests](freeze.py) include all supplied structures, partners, solvents and
formula hints. The [manifest](sha256.json) records versions and selected
source hashes. Use a separate empty copy of this benchmark directory under
the same repository layout for any future development run.

| Panel | All keyed connectivities included | Same connectivity set | Favored alkene | All exact stereoisomers included | Same exact set |
|---|---:|---:|---:|---:|---:|
| Bruice | 19/22 | 13/22 | 1/9 | — | — |
| Spring 2015 | 1/5 | 1/5 | — | 1/4 | 1/4 |
| Fall 2017 | 1/7 | 0/7 | 1/5 | 1/2 | 0/2 |
| **Total** | **21/34** | **14/34** | **2/14** | **2/6** | **1/6** |

## Scope

- Count each subpart once. `|` separates distinct products or alternatives;
  `.` requires co-products together in one outcome. Connectivity drops stereo
  but retains isotopes. Set equality penalizes every additional candidate,
  including plausible minor products omitted from a major-only key. It
  measures agreement with the answer list, not chemical impossibility.
- Score exact sets only where the key specifies stereo. Require both members
  of each enantiomer pair. No credit for unspecified stereo or inferring
  configurations from an unannotated structure. The skill's SMILES verifier
  and RDKit were used for input and answer checks; the former omitted D in
  its formula, so RDKit independently checked both S15.1b products as C10H12D2.
- Major-alkene prompts only: require the keyed alkene as the sole favored
  alkene by connectivity, without demanding a ranking against substitution.
  No favored output means no credit. Both successes (B9.22a and F17.6d) were
  also sole overall leaders; F17.6d had the keyed spatial configuration.
  No preference scored for an unranked answer list. No mechanism, relationship
  naming, diagram reading, autonomous search or reagent-selection credit.
- Profiles used `enumerate_faces=True`; no substitution of a supported
  reagent for an unsupported one. B9 uses NaOH for hydroxide, no added heat
  or solvent. B10.31 assumes aqueous peroxide workup; B16.5 supplies MeMgBr
  and assumes acid workup; B16.20 assumes protonation after reduction.
  B15 alone uses supplied templates: acid hydrolysis (including lactone
  opening), or acid-catalyzed alcohol exchange with excess incoming alcohol.
  B15.23a requires both fragments; B15.25 checks only the ester as listed.
  Those four template rows were 4/4 for both connectivity metrics; the
  other 30 profile requests were 17/30 included and 10/30 equal.

## Sources and discrepancies

One-based PDF pages. Bruice *Organic Chemistry* 8e, supplied `CHMB41 + 42
text.pdf`, diamond problems only:

| Problem | Prompt → selected answers | Observation |
|---|---|---|
| 9.22a–c, 9.23a–f | 450, 453 → 1300 | Six inclusions with extra alternatives. 9.23d/f fluorides and 9.23e bromocyclohexene gave no prediction. The key favors the less substituted alkene for the fluorides and conjugation for the ring. |
| 10.31a–b | 519 → 1301 | Both diol connectivities matched; no stereochemical specification in key. |
| 15.23a,c; 15.25a–b | 740 → 1302 | Four template matches. |
| 16.5a–c; 16.20a–d | 782, 788 → 1302 | Seven connectivity matches. No cis/trans preference inferred for the tert-butylcyclohexanol. |

CU Boulder CHEM 3311, J. Richardson:

- Spring 2015, exam 2, [paper](https://www.orgchemboulder.com/Examarchives/11JRS15/11JRS15ex2.pdf)
  and [key](https://www.orgchemboulder.com/Examarchives/11JRS15/11JRS15ex2k.pdf)
  p. 2, Q1a–e. E alkene (phenyl opposite terminal methyl) in a,b,d,e.
  **Disputed 1a:** literal key shows H instead of methyl at the alcohol
  center, losing a carbon (C10H12 → C9H12O). The main table uses that drawing.
  With the carbon-conserving methyl retained as in 1d, the favored connectivity
  matches but extra regioisomer and missing stereo remain: inclusion would
  be 22/34, other metrics unchanged. Excluding 1a gives 21/33 included,
  14/33 equal, 2/5 exact included and 1/5 exact equal.
  1b D2/Pd-C unsupported; 1c each candidate cleaved just one double bond
  instead of both; 1d aqueous oxymercuration gave no prediction. 1e syn
  hydroboration/oxidation matched the full enantiomer pair.
- Fall 2017, exam 3, [paper](https://www.orgchemboulder.com/Examarchives/11JRF17/11JRF17ex3.pdf)
  and [key](https://www.orgchemboulder.com/Examarchives/11JRF17/11JRF17ex3k.pdf)
  pp. 2, 4. Q2a,b supplied C8H16O as printed; no prediction for primary
  intramolecular ring closure or hindered secondary elimination. Q6a,c–e
  have cis methyl and Br wedges; 6b has geminal methyl groups. 6a MeOH
  gave no prediction (key shows rearranged ether and alkene); NaOPr in
  6b,e and NaCl in 6c unsupported. 6d favored the keyed less-substituted
  alkene with methyl orientation retained but included the other regioisomer.

Prior benchmark searches found no matching problem IDs. An adjacent-column
scan of benchmark CSVs and Chemistry Steps `cases.txt` using canonical
substrate and literal operation found B15.23b already represented; omitted
before freezing. Also avoided F17 Q4 (same dichlorocarbene case as Fall
2019), 16.21 (overlaps 16.54a–h panel), and Spring 2015 Q3 (familiar
rearrangement substrate). This does not exclude equivalent aliases,
non-tabular examples, earlier informal exposure or familiarity with the
reaction classes. The holdout is at the question level.

## Post-scoring review of the CU answer keys

Run `python -B benchmarks/v1120/holdout/audit_keys.py` to check changes in
element and isotope counts for each keyed alternative against the starting
material. This checks net organic product composition, not mechanism or yield.
Only S15.1a fails among these 12 subparts. Reinspection of the two drawings
shows an explicit H in place of the benzylic methyl in each. Hydration gives
racemic 2-phenylbutan-2-ol (C10H14O), consistent with part d. The exam-only
inclusion score changes from 2/12 to 3/12 under this interpretation. Equal
connectivity sets remain 1/12. Exact stereo inclusion remains 2/6.

For Spring 2015, b and e show syn additions from opposite faces and c
requires cleavage of **both** double bonds. For Fall 2017, Q2 contrasts
six-membered ether closure at a primary iodide with elimination at a
crowded secondary site. Q6 asks for the major alkene only. The rearranged
substitution products in a and c are consistent with a hydride shift,
but the exact balance of solvent capture, chloride capture and elimination
is not established by the prompt. These keyed products are teaching
expectations, not experimental selectivity data. Neither a balanced formula
nor a toolkit disagreement alone validates or invalidates a key.
