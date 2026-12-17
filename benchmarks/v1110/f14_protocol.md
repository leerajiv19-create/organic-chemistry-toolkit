# Fall 2014 independent evaluation

Select all three 51ZTF14 papers (21 pages) before inspection. Reserve
the four Fall 2010 pairs. Run `blind_f13.py --term 51ZTF14 f14_first.json`
in this directory's parent project with the script and output paths
prefixed by `benchmarks/v1110/`. Record source and runner hashes. Do not
open keys until the dashboard output is frozen. No manual input, crops,
preview selection or question-specific tuning during this run.

As in Fall 2013, use each independent forward-product blank with printed
inputs and conditions as one unit. Include unsupported chemistry and missed
rows. List dependent blanks, conceptual tasks, mechanisms, synthesis and
other task types separately. Index hints are navigation, not answers.
Map detections by page and position, report unmatched rows. Check substrate
identity with stereochemistry, complete profiles, all keyed products,
exact full sets, exact displayed sets and explicit favored sets separately.
Require a correct substrate for product credit. Preserve printed isotope,
stereo and stoichiometry, expanding explicitly indicated enantiomer pairs.
Score supplied inputs separately. Do not adjust keys to fit predictions.

## Frozen results

`f14_first.json` SHA-256
`b17150a2b95bbbee1fdab4c33f35e7fe37499ef0f42532f759269abbf59560cf`.
All six archive hashes checked. The papers are labelled Chem 3351.
`python benchmarks/v1110/f14_score.py --supplied` checks the frozen file
and runs the current predictor separately. `f14_scores.csv` records the
original results. The key file is a human transcription after the freeze.

| Exam | Independent blanks | Outside product score |
|---|---|---|
| 1 | 8B, both arrow-guided reactions | Lewis structures, resonance, acid/base ranking, carbon types, hybridization, Newman projections, orbitals, isomers, naming, 8A electron flow |
| 2 | 5A–F | Drawing, conformations, stereochemical relationships, reverse synthesis 4A–C, mechanisms 6A–C |
| 3 | 7A combined product, B–C first boxes, D, E, H, I | Drawing, redox, acidity, H bonding, carbocations, substitution ranking, missing reagents A/F/G, dependent B/C second boxes, synthesis and mechanisms |

Four detections (2-5B/E/F, 3-7E), no unmatched rows, three correct
substrates, one withheld, no wrong fills, no complete conditions and
zero automatic answers in 15 prompts. With supplied inputs, 10/15
inclusions, 9/15 exact sets and 2/3 exact ranked sets. This diagnostic
counts absent profiles as misses. 1-8B1 uses methoxide as represented by
NaOMe; the key requires methanol and bromide alongside propene. 1-8B2
and 3-7A lack matching profiles (hydroxide addition to trimethylborane
and coupling sodium phenethyl alkoxide with ethyl tosylate). In 2-5E
the key specifies the new center but leaves the ring junctions open;
unassigned hydration stereochemistry gets no credit. 3-7E includes
the E alkene and a terminal alternative. 3-7I lacks the rearranged
alcohol. Semicolons separate product groups, dots separate coproducts.
Page topics and supplied examples receive no automatic product credit.

## Development retest after reading the keys

`python benchmarks/v1110/f14_score.py --retest benchmarks/v1110/f14_shafts.json --supplied`
replays scoring using the dashboard's normal rows followed by recovered
PDF rows (so 2-5D is third on its page). The intermediate `f14_boxes.json`
had 9 detections and 6 exact answers before recovering the two missed
shafts. `f14_shafts_scores.csv` records 11/15 detections, 11 complete
condition tuples, 10 correct substrates, zero wrong, 8 inclusions, 8 exact
full and displayed sets, 1/2 favored matches and zero unmatched rows.
Misses: both arrow-guided problems, 2-5A and 3-7A. 3-7E still needs manual
stereochemistry. 2-5E and 3-7I remain chemistry misses. No remaining
Fall 2010 paper or key was used.

## Curved arrows and numbered questions (development only)

Run `blind_f13.py --term 51ZTF14 --questions <fresh.json>` then
`f14_score.py --retest <fresh.json> --supplied` from this directory's
project root with script paths prefixed by `benchmarks/v1110/`.
`f14_arrows.json` and `f14_arrows_scores.csv` retain derived answers,
not the exam prose. The runner calls **Find exam questions**, loads each
complete draft without editing and opens it, then runs the product-row
workflow. The source-verified final replay reproduced all exam records.

* Eleven product rows and two arrow exercises detected; 13 correct
  substrates, no incorrect fills, all 13 with the indicated conditions
  or donor and move. 13/15 inclusions, 10/15 exact full and displayed
  sets, 3/3 exact favored sets. The two arrow exercises use the displayed
  coproducts rather than a reaction picker. Neither asserts preference.
  Reversing or erasing any of the four arcs blocked the affected answer.
* The profile-only diagnostic still uses NaOMe for 1-8B1 and lacks a
  borane profile for 1-8B2. It includes 12/15 and matches 9/15 exactly.
  Arrow replay has extra input evidence; these are distinct workflows.
* 2-5E now includes both specified new centers, leaving junctions open.
  3-7E resolves both centers from printed wedges and hashes; 3-7I now
  includes hydride migration. All three keep extra candidates. 2-5A
  and 3-7A are undetected.
* 29 extracted text prompts are navigation records, not 29 answers.
  The separate exam 3 question 3 aqueous acidity check verifies all
  four printed structures in order and the key's increasing acidity
  sequence. No other text prompt received automated concept credit.
  This is not a whole-exam grade. Frozen first-pass data are unchanged.

## Joined and chiral rows (development only)

Use the replay instructions above with [f14_joined.json](f14_joined.json)
and [f14_joined_scores.csv](f14_joined_scores.csv). The new records are
appended to page 4 of exams 2 and 3. All prior page records match the
curved-arrow replay. No extra detections. The 15 product prompts now
have 15 correct automatic readings, 15 complete conditions, 15 inclusions,
12 exact full and displayed sets, and 3/3 exact favored sets. The separate
supplied-profile diagnostic has 13 inclusions and 10 exact sets.

- **2-5A:** H₂ and Pd/C reduce the vinyl group to ethyl. The starting
  stereocenter is S; the product has two identical ethyl groups. Mirror
  and substituent-swap controls distinguish a correct reading from a
  fortuitously correct achiral product.
- **3-7A:** The upper intermediate is sodium phenethyl alkoxide. The lower
  one is ethyl tosylate. The reference CSV retains the historical lower
  substrate and blank profile. The scorer separately requires the upper
  anion, `alkoxide/OTs` and no transferred solvent. THF belongs to the
  upper preparation. The product score counts the ether only. Mechanism
  replay conserves atoms and charge including tosylate, omitting spectator
  sodium on both sides. Erasing either charge, a bracket hook, the final
  arrowhead, the ester linkage, a sulfonyl oxygen, an aromatic inner bond,
  a methyl subscript, an alkoxide chain subscript or the lower incoming
  arrow, or marking the answer box, each blocked the paired reading.
- Preparation suggestions do not count as scored product answers. The
  handwritten upper reagent looks like sodium metal. NaH is an alternative
  way to generate the alkoxide. The lower branch uses TsCl/pyridine.

Run `python benchmarks/v1110/joined_controls.py` with the local paper to
repeat the image checks and 42 synthetic chain combinations. These checks
are separate from exam scoring. Final dashboard JSON SHA-256:
`3d5d89665f6c59791f5f3683322337d50ea21ee5c9af55bb741809332ae6f6d7`.
