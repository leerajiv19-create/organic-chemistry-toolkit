# Small-target external route test · 2026-12-21

Predeclared before search or route inspection. [PaRoutes v2 n1](https://zenodo.org/records/7341155/files/ref_routes_n1.json?download=1),
Genheden & Bjerrum, [PaRoutes](https://doi.org/10.1039/D2DD00015F).
Save the file as `paroutes-v2-n1.json` under `%TEMP%/opencode`. Run
`capture.py prepare`, then `capture.py first.json`. Zero-based source indices.

First 36 by heavy atom count then dataset order, at most 14 heavy atoms,
2–4 reference transformations, neutral connected ordinary organic targets
and leaves, no radical, isotope or charged atoms. Require enough leaf
carbon in aggregate and no target connectivity in stock. Hold duplicate
targets and stereo-stripped SMILES matches in project text (see script).
This cannot exclude prior images, paraphrases or scaffold familiarity.
Only the root and sorted terminal inventory go to the planner. Intermediate
structures, reagent choices and reference order stay hidden until freeze.
Repeated stock use permitted. No intermediate, mandatory start or waypoint.

Score each target once in each arm, including exceptions and capped misses.
Five steps, 60 nodes, forward depth two, first two displayed routes. Require
exact isomeric target, available inputs at each step and exact forward replay.
Structural arm allows carbon from named reagents. Full tracing arm requires
every final carbon to resolve to a stock carbon, with `carbon_stock=True`.
Report the two searches separately. Record reference consistency after
freeze, including missing atoms and stock gaps; never silently remove a miss.
An alternative route can pass. No credit implied for selective isolation,
operational feasibility or mechanism. This is a small-target stress test
with per-target stock, not a standard PaRoutes leaderboard or a course grade.

## Intake

436 pool records passed the size, step, structure and supply filters.
The first 36 had no target hits across 1,506 screened files. Manifest
SHA-256 `a5cca4f61eb4b9c5cb6d34f992e4b884de467cac39659b0a8e8f55fe24460301`.
14 targets have nine heavy atoms and 22 have ten. 28 contain nitrogen,
18 have aromatic atoms, 12 have aromatic heteroatoms, 16 have halogens,
and five specify tetrahedral configuration. 19 inventories have two leaf
entries and 17 have three. These are overlapping descriptors and a
purposive sample, not 36 independent reaction families.

## Frozen first pass

`first.json` SHA-256 `64263a5699538602c97b542cf1da1a54568582003151a0467ece2bafc1b5d4fe`.
Python 3.11.18, RDKit 2026.09.2, local V1.12 development source
`83150b72d9de6a043967583d6cfcb9147d0a0931c3c46c491bae170f705ddf40`
(version string 1.11.5). Run `python score.py first.json` to replay the
saved routes. This uses the current checkout; source changes are flagged.

| Search arm | Exact replays | Limited searches | Exceptions |
|---|---:|---:|---:|
| Structural | 19/36 (52.8%) | 26/36 | 0 |
| Require stock carbon | 17/36 (47.2%) | 26/36 | 0 |

Both arms solved 3677, 4382, 5354, 5670, 5672, 8619, 9761, 2269, 2719,
2881, 3178, 3806, 3862, 5176, 6280, 6414 and 8197. Structural only:
5545 and 7257. The nitrile templates introduce a carbon even though HCN
appears in stock. HCN cannot simply be relabeled as a cyanide salt.
One caution: 3862 loses a specified center and regenerates an epoxide
candidate; the correct enantiomer appears but selectivity is unproven.
Heteroaromatic substitutions also require condition and site review.

After freezing, `python reference.py` compared the source edges to all
488 templates using the supplied reactant count and order permutations:
40/94 exact product inclusions, 2/36 complete sequences (3849 and 4681),
no step with more product carbon atoms than total input carbon atoms.
This last check is necessary but insufficient for atom provenance. Extra
reagents, omitted operations or different granularity can prevent an edge
match. The source does not supply experimental conditions for this test.
Both complete reference sequences were missed by autonomous search.

The structural arm returned 36 displayed routes and the stock-carbon arm
32. All passed exact replay. Of the 17 and 19 misses respectively, 13
and 15 were search-limited. A cap does not establish the cause of failure.

## Follow-up by source index

| Indices | Reference chemistry to investigate |
|---|---|
| 3849, 4681 | Connect stock Cbz removal with amidation/reduction or selective N-alkylation and final Boc removal. |
| 1419, 3979, 4595, 4959 | N-benzyl or benzhydryl removal, amine protection and carbonyl chemistry. |
| 4583, 4971, 3270, 7488 | Heterocycle construction, including two thiourea condensations. |
| 6177 | Chiral auxiliary removal to a primary alcohol with configuration retained. |
| 7102, 3941, 6561 | Heteroaryl substitution and protecting groups; distinguish ether cleavage from loss of an entire methoxy group. |
| 9799 | Aldehyde condensation with malonic acid and decarboxylation. |
| 4126 | Lactam N-alkylation with a ketal present. |
| 6543 | Explicit donor mapping after nitrile alpha alkylation. |

These are candidate gaps from reference inspection. They do not rule out
alternative valid routes. For example, 3941 loses the entire aryl methoxy
substituent in the last recorded step; verify the underlying patent before
treating this as ordinary deprotection.

## Paired development replay

`python score.py first.json amines.json` checks both captures against the
current forward engine. `amines.json` SHA-256
`51e8245137a7962795f87fc9a68b9a58ae55f027bc244e8764f730cb36d6c94d`.
Same stock, limits, stereo and scoring. Structural **19 → 21/36**,
stock-carbon **17 → 19/36**; gains 3849 and 4681 in each, no losses,
26 limited searches per arm. These are post-reference development gains.

- 3849: amidate the available nitrogen, remove Cbz, reduce the amide.
  Four carbons from protected piperazine and four from cyclopropanecarboxylic
  acid. Structural/traced expansions 60/40 (originally 60/39).
- 4681: remove Cbz, perform reductive amination with formaldehyde, remove
  Boc. Six carbons from the protected starting amine and one from
  formaldehyde. Expansions 51/51 (originally 46/35). The named methylation
  alternative does not itself trace the methyl donor.

## Ring chemistry and reductive deamination

`python score.py amines.json rings.json` compares identical questions and
limits. SHA-256 of `rings.json`:
`c8a88a73dbd51b80136f08a237ca6dff77b706d4b0ac2ef37d32aef4490980ea`.
Post-reference structural **21 → 25/36** and traced **19 → 23/36**.
Four gains in both arms, no losses. Limited searches increased from 26
to 27 per arm. The original independent result remains 19/36 and 17/36.

| Index | First traced route | Target carbons | Expansions (structural/traced) |
|---|---|---|---|
| 4126 | Lactam N-alkylation, ketal hydrolysis | 6 from masked lactam, 1 from methyl iodide | 20/20 |
| 4583 | Aminothiazole formation, bromination, diazotization, reduction | 5 from haloketone, 1 from thiourea | 49/45 |
| 6561 | Amide hydrolysis, diazotization, reduction, benzylic bromination | 7 from the substituted acetanilide | 60/60 |
| 7488 | Fused aminothiazole formation, amide hydrolysis | 5 from cyclic haloketone, 1 from thiourea | 60/60 |

Direct reference-step inclusion rose from 40 to 43/94; 4/36 reference
sequences now replay at recorded arity. 4583 and 6561 use separate
diazonium steps where the source records one operation. 4583 is a formal
heteroaryl route: check diazonium chemistry and bromination conditions
before inferring selectivity. The new net coupling templates do not
establish elementary arrow sequences.

## Explicit nitrile donors

`python score.py rings.json donors.json` compares the same stock and search
limits. `donors.json` SHA-256
`49f7eed60e3647105fee2f84ad95d44d3bc3eea35541745d47f661936b0f98a1`.
Post-reference structural **25 → 26/36**, traced **23 → 26/36**, no
losses. Both arms had 27 limited searches. All 49 structural and 48
traced displayed routes replayed. All three gains used 60 expansions
per arm. These counts are separate from the original blind results.

| Index | Gain | First traced route and alternatives |
|---|---|---|
| 5545 | Tracing | Seven carbons from the bromophenol, one from HCN. The direct aryl coupling needs metal compatibility review. The alternative protects the phenol as its acetate and hydrolyzes it afterward. |
| 6543 | Both | Four carbons from the original nitrile, three from the dihalide and one from HCN. The two orders of alkylation and cyanation are candidates, not a prediction of halide selectivity. |
| 7257 | Tracing | Seven carbons from the ester and one from HCN. Both routes reduce the ester and substitute a derived chloride or bromide. |

Each credited route explicitly deprotonates neutral HCN before using the
ion. The base, counterion and metal catalyst are not tracked structural
inputs. The database's neutral notation does not establish which donor
or conditions were actually used. Subsequent corrections to isotope and
charge handling passed replay of the saved routes and a fresh traced search
for these three targets (six displayed routes).

## Oxadiazoles and N-benzyl groups

`python score.py donors.json heterocycles.json` gives **26 → 29/36**
in both arms, no losses, 27 limited per arm. SHA-256 of `heterocycles.json`:
`c32b5c351f735520ebb0b378d01bb7ee40b50c9eaaa59b62f400256c466d33e1`.
All three gains used 60 expansions per arm. Direct edge coverage is
45/94 and six complete reference sequences.

- 4595 retains six carbons from the cyclic ester. The first route
  hydrolyzes the ester and amidates before removing both benzyl groups.
- 4959 retains six carbons from the ketone and two from ethylamine.
  Reductive amination followed by hydrogenolysis is an alternative to
  the reference protection sequence. No stereoselectivity is inferred.
- 4971 retains three carbons from the protected amino acid and two from
  acetohydrazide. The first route keeps Boc through ring closure; verify
  compatibility with the chosen dehydrating agent.

These are post-key results. See the [separate 12-target transfer
check](transfer12/README.md) for fresh predictions and subsequent replay.

## Sulfur oxidation and ammonia

`python score.py heterocycles.json sulfur.json` gives **29 → 30/36** in
both arms, no losses and 27 limited searches per arm. SHA-256 of
`sulfur.json`: `5e0a7d4b29d679a917341b9c5d2415611c288dad4b8069c4c7511d365c006a09`.
The gain, 1419, used 60 expansions per arm. Reductive amination with
stock ammonia followed by N-debenzylation retains seven carbons from
the protected ketone. The alternate route temporarily reduces the ketone
before deprotection, then oxidizes the alcohol and aminates. Neither
establishes selective isolation. Direct reference coverage: 46/94 edges
and six complete chains. These are post-reference results.

## Imide substitution and cleavage

`python score.py sulfur.json imides.json` retained **30/36** in both
arms with no gains or losses. Limited searches increased from 27 to 28
per arm. Direct reference matches reached 47/94 and six complete chains.
SHA-256: `124e17968caa07b7bfa15f4cb8832591a62cc68196e51fa8dd2289d15fa3e03d`.

## Chloroazines and Doebner condensation

`python score.py imides.json azines.json` reached **32/36 in both arms**
after reference review, gaining 7102 and 9799 with no losses. Both gains
used 60 nodes per arm; 28 searches per arm remained limited. Direct
matches were 50/94 with seven complete reference chains. SHA-256:
`8ca2bbcf31c24b9ae5990b66c4d6b29325c81c3b7928315b8cc2aa52b56c3f7e`.

- 7102: substitution before hydrogenolysis retains four carbons from
  the chloroazine and one from methylamine. The benzyl group leaves as
  toluene. Catalyst tolerance and tautomer populations remain open.
- 9799: the shorter plan condenses the aldehyde (five carbons) with
  malonic acid (two retained, one in CO₂), then forms the acid chloride.
  E/Z selectivity is unresolved. An alternate longer plan adds HX and
  later eliminates it; its final base treatment needs review for competing
  attack at the acid chloride. Both are scored only for structural replay.

See [holdout12](holdout12/README.md) for the next predeclared test.

`strecker.json` retained **32/36 in both arms**, 28 limited per arm,
with no gains or losses. The alternate 9799 elimination across an acid
chloride is no longer proposed. SHA-256:
`fd335ac176f515bfb1396524d08ed7cd14466325f71e7349afaed937f919f21a`.

The verifier now checks the recorded reagent for dehydrohalogenation,
sulfonate elimination and halide conversion to alcohol or nitrile.
Rechecking `azines.json` rejects the second 9799 route in both arms
under KOtBu; the direct route still passes. All three `strecker.json`
captures passed this check. The new longer 9799 route still makes an
unnecessary hydration/dehydration detour that loses specified geometry.

`sulfonyl.json` (SHA-256 `ba290c65d40f740c38eac1ca8eaa3dc1bbb8b21e90d72005873a36a0aea60fe0`)
retained 32/36 in each arm with 28 limited searches each and no
invalid displayed routes. Direct reference coverage remained 50/94
and seven complete chains. Both arms now show only the two-step
9799 route. A shorter route must independently pass all constraints
and include the longer route's explicit isomer before the planner
discards a linear excursion back to its unspecified drawing.

`vinyl.json` (SHA-256 `301f392cf087be2c2e6db3b763965aaffe7a2842f57ed37d86981317fc8d68b3`)
retained 32/36 in each arm, 28 limited per arm, no invalid displayed
routes. Direct matches reached 51/94 with seven complete chains.

`alkene-h.json` retained 32/36 in both arms, 28 limited per arm, no
invalid displayed routes. The reverse alkene cuts in 4595 no longer
emit valence errors. SHA-256:
`3a951c606ee9c98c89e9fb9693e7480aa3df9e149778f054c75c91daa6f3f0c9`.

`aromatic-sites.json` retained 32/36 structural and 32/36 traced.
No gains, losses or invalid displayed routes. Limited searches fell
from 28 to 27 per arm. Direct matches remained 51/94 with seven
complete chains. SHA-256:
`1943dd67c9fe765e7ae020514ac9790ce90fbbb22f797c73479337cda82ec25d`.

### Post-review auxiliary and protecting-group search

`auxiliary.json` (SHA-256 `2fc4d6fe916876cc95b66fb09b561af6a6ae848a975d78125a5c452a896fe5e3`)
reached **34/36 structural and 34/36 fully traced** at unchanged limits.
Both arms gained 3979 and 6177 without losses; 27 searches per arm were
limited. All 126 displayed routes replayed. Direct reference coverage was
53/94 edges and eight complete chains. The blind baseline remains 19/36
and 17/36. The remaining misses are 3270 and 3941.

- 3979 (60 nodes): the first route reduces the nitrile and uses two
  portions of formaldehyde in successive reductive aminations before
  hydrogenolysis. Four carbons come from the nitrile substrate and two
  from formaldehyde. This is an alternative to the reference's single
  methylation edge. Earlier deprotection exposes a competing amine.
- 6177 (45 nodes): four carbons come from the acyl chain and one from
  methyl iodide. Alkylation includes both faces; the requested configuration
  survives reductive cleavage and oxidation. Exact replay does not establish
  which diastereomer predominates.

`sulfide.json` retained 34/36 in both arms, 27 limited per arm, no
losses or invalid displayed routes. Direct coverage remained 53/94
with eight complete chains. SHA-256:
`7510f67cf92f1b60ea6f0ca2604ed62ad368b88e22bbb99ab77657f066e43d29`.

`ring-donors.json` retained 34/36 both arms, 27 limited per arm and
126 valid displayed routes. Direct coverage rose to 56/94 with nine
complete chains (6414 C5 nitrosation and reduction, 6561 explicit NBS).
SHA-256: `0a30a5d9063e01b0284b49607c78318da595b3aee83dca97fee278713b3081d8`.

### Four-panel checkpoint

| Panel | First structural / traced | Reviewed structural / traced | Latest file |
| --- | --- | --- | --- |
| Original | 19 / 17 of 36 | 34 / 34 of 36 | `ring-donors.json` |
| [Transfer](transfer12/README.md) | 7 / 6 of 12 | 10 / 10 of 12 | `transfer12/ring-donors.json` |
| [Holdout](holdout12/README.md) | 7 / 6 of 12 | 10 / 10 of 12 | `holdout12/heterocycles.json` |
| [Prospective](prospective12/README.md) | 6 / 6 of 12 | 12 / 12 of 12 | `prospective12/heterocycles.json` |

The four **reviewed** runs share one source fingerprint, 66/72 matches
in each arm and 243 displayed routes passing replay. The first passes
used different development versions. Neither column measures a fresh
blind run of the current engine. Remaining misses: 3270, 3941, 8589,
9234, 9736 and 2130.
