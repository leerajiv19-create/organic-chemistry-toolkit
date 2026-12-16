# Chemistry Steps challenge

## 1.6.0 development preview

### Phase 5 autonomous synthesis

An isolated rerun retained **37/41** strict reverse targets, **13/13**
forward searches, all 21 supplemental matches and all other fixed-panel
scores. All **138** displayed stock plans replayed (**573** steps).
Only expansion counts changed in the 300 case rows: 3-endpoint 309 → 307,
4-endpoint 364 → 363 and arene-l 190 → 191. Seven replay rows differed
from the archived preview: the four Phase 3 differences below, two more
2-endpoint alternatives and the caution count for benzene-c. The archives
remain intact. See the [separate challenge panel](../phase5/README.md).

Problems 2 and 4 matched exactly. Problems 1, 5 and 6 still require the
separate extra-stereo option. Problem 3 remained unsolved with either
junction (307 and 291 expansions, both limited). The revised supplied
tail still replays. The planner can now reach **1-naphthoic acid** in five
steps with all 11 carbons traced, using tetralin aromatization. This is
a precursor result only: the proposed cycloaddition would consume an
aromatic bond. The ordinary alkene model still rejects it.

```python
import organic_chemistry_toolkit as octk

r = octk.plan_retrosynthesis(
    "O=C(O)c1cccc2ccccc12", ["c1ccccc1", "C=CCCC(=O)Cl"],
    max_steps=5, max_nodes=180, carbon_stock=True, show=False,
)
print(r["steps"].query("route == 1")[["reaction", "product", "check"]])
```

### Earlier preview

Phase 3 rerun in an isolated directory: all 300 case rows and 21 supplemental
rows matched the saved preview. All 138 plans replayed (573 steps). Four
replay rows gained one competing step: 2-endpoint route 3, arene-d routes
4 and 5, and arene-i route 5. The two arene-d routes exchanged order.
The archived files below retain the earlier route order and counts.

The [preview results](results-1.6.0-preview.csv) use the same 300 rows and
per-case budgets as the previous releases. The offline planner found **37/41**
inventory-constrained routes (90.2%), including **2/6** numbered targets
(problems 2 and 4). All 37 previous preview successes were retained.
Six successful and two unsuccessful reverse searches reported a limit.
Reported routes are structural matches; the stock test allows atoms introduced
by reagents. It does not require every listed material to be used. The stricter
`carbon_stock=True` option is separate. No AI or ZINC proposals enter these scores.

Forward search found **13/13** paths, up from 12/13. One successful search
reported a limit. The other fixed-panel measures below match 1.5.0.
The [separate supplemental probes](extensions-1.6.0-preview.csv) matched 21/21.
These are development cases, not unseen exam questions. To repeat with the
editable checkout and keep the historical CSV files intact:

```sh
python -X utf8 benchmarks/chemistry_steps/run.py --preview
```

### Double-bond position versus geometry

For `5:practice-a`, the migration template moves the double bond in but-1-ene
one position. It produces both (E)- and (Z)-but-2-ene as unranked candidates.
The forward search can find the requested E structure; it does not establish
that the reaction gives only E or that it is the major product.

For `0:5-I` and `0:6-H`, the elimination models predict the double-bond
position but leave the geometry unspecified. `geometry_options` illustrates
the alternatives for single-step eliminations. These drawings are excluded
from `observed`, the exact stereo score, ranking and subsequent search steps.

### Replay from stock

The [strict replay report](replay-1.6.0-preview.csv) includes each displayed
route, so several rows can belong to one problem. The runner works backwards
to check that all steps contribute to the target, then rebuilds the inventory
in forward order. It reruns the toolkit's forward templates and requires the
exact product at each step. This checks the plan against the same chemistry
model; it does not independently establish experimental feasibility.
All 573 steps across 138 displayed plans replayed exactly. Of those plans,
41 across 17 problems traced every target carbon to explicit inventory.

`stock_carbons` counts target carbon positions traced to an explicit starting
material. For example, cyclopentylation of benzene adds five carbons from
the implicit reagent. This passes the usual inventory check but fails the
stricter all-carbon requirement. `all_carbon_traced` describes the displayed
route, not the result of a new search with that requirement enabled.

**Worked example: page 12, problem 3-d.** The first route installs the
cyclopentyl ring, brominates and nitrates the arene, then uses benzylic
bromination and elimination to introduce the alkene. This order avoids
exposing the final double bond to the aromatic substitution conditions.
Six of eleven carbons trace to benzene. The search reached its 45-structure
limit, so the routes shown need not exhaust the alternatives. Check the
competing substitution sites and elimination geometry before choosing one.

### Separate review of additional stereochemistry

The [six-target review](variants-1.6.0-preview.csv) uses the same starting
structures, eight total steps and 500-expansion budget. It separately asks
whether a product specifying **more** stereochemistry than the drawing could
fit all the drawn constraints. The planner must reproduce every intermediate
exactly. It cannot omit a requested configuration, substitute its opposite,
or assume a connectivity match is sufficient. This review does not modify the
strict CSV, the expectations or the original 300 rows.

| Numbered target | What the review found |
|---|---|
| 1 | Additional stereochemistry on the final cycloadduct |
| 2 | Exact structural match |
| 3 | No complete route within budget |
| 4 | Exact structural match through a double ring-forming alkylation |
| 5, 6 | Additional bridge stereochemistry; dienophile geometry remains unspecified |

“Exact” refers to the drawn structure, not to experimental selectivity.
Inspect `actual` and `cautions` in the CSV. The illustrated stereoisomers
are candidates, not assignments of a major product. Target 4's acid-promoted
ring closure, for example, can compete with elimination and rearrangement.

```sh
python -X utf8 benchmarks/chemistry_steps/run.py --preview --variants
```

### Problem 3: ring junction review

In the [public drawing, problem 3](https://www.chemistrysteps.com/organic-chemistry-multistep-synthesis-practice-problems/),
follow the ring junction bearing the carboxyl group and later the imine
side chain. It bonds directly to a benzene fusion atom. The frozen transcription
places that junction next to the nonaromatic double bond instead. These are
constitutional isomers, not stereochemical variants.

The [separate review](junction-review.csv) compares the original and revised
targets for `3-G`, `3-H`, `3-tail` and `3-endpoint`. It uses the same operations
and limits. It is an independent reading of the drawing, not an official answer.
Both individual product checks and the supplied three-step sequence matched.
The autonomous search found no full route within the eight-step, 500-structure
limits. Reproduce with `python -X utf8 benchmarks/chemistry_steps/review_junction.py`.

For the revised acid, one reverse Diels–Alder cut gives 1-naphthoic acid
and butadiene. That cut restores aromaticity. The ordinary forward template
cannot use this aromatic bond as an isolated alkene. A match for the final
three supplied transformations alone cannot validate that earlier step.

## 1.4.0 vs 1.5.0

The 1.5.0 development build reran the **same 300 rows** as 1.4.0.
These exercises guided development, so the improvements measure regression
coverage rather than performance on unseen questions.

| Measure | 1.4.0 | 1.5.0 |
|---|---:|---:|
| Connectivity present with a reagent profile | 52/65 | 65/65 |
| Reference is the only favored reagent group | 24/65 | 27/65 |
| Named template connectivity | 95/103 | 100/103 |
| Supplied sequence connectivity | 53/55 | 53/55 |
| Explicit stereo target present | 16/19 | 17/19 |
| Expected mechanism family present | 30/36 | 36/36 |
| Negative controls withheld | 2/3 | 3/3 |
| Forward paths found | 12/13 | 12/13 |
| Stock-only reverse routes found | 11/41 | 11/41 |
| Six numbered targets (subset of reverse routes) | 0/6 | 0/6 |

[1.5.0 output](results-1.5.0.csv) · [Supplemental operations](extensions.txt) ·
[Supplemental output](extensions-1.5.0.csv)

The epoxide now opens to the trans diol and the defined cis halohydrin no longer
closes. Both eliminations still omit E/Z. Of the 65 profile cases, 36 remain
unranked, one has a shared preference and one favors a different group.
The strong donor in the competing acylamino/cyano example now directs toward
both open ortho/para sites while the crowded site stays outside the favored set.

**Separate coverage check:** the `~` rows document the original manual review.
The runner keeps them fixed for comparison. With the new operations it also runs
21 supplemental probes using the same reference products: 17 of the 20 gaps plus
four cases that require a different template or partner. All 21 reached the target
connectivity. For example, the six-membered acetal needs 1,3-propanediol, and the
symmetric anhydride needs two acid molecules. A carbonyl Grignard step cannot
stand in for nitrile addition, and a sulfonate is not a halide. The remaining
manual gaps are cuprate preparation, phenethylation and the puzzle's selective
alpha bromination/elimination sequence. The secondary-halide acetylide case
still abstains. All counts below describe the original 1.4.0 run.

## 1.4.0 baseline

**The toolkit is much better at checking a proposed sequence than at inventing one.**
With the transformations supplied, 53 of 55 sequences produced the requested connectivity
somewhere in the output. With only a target and a starting-material inventory, the reverse
planner found no complete route for any of the six numbered syntheses on the main page.
These are different tasks on different sets of examples.

[Case definitions](cases.txt) · [Row-by-row results](results-1.4.0.csv) · [Offline runner](run.py)

## What was tested

300 checks from 13 public articles: 280 executable cases and 20 manually identified
coverage gaps. These are **not 300 independent exam questions**. A scheme can supply
several intermediate checks, alternative products, a replay and a separate search.
The dataset samples the public figures; it does not cover every subpart or use private
answer keys. Repeated figures are represented once where possible. The runner rejects
identical input/operation/expected triples.

| Test | Result | Interpretation |
|---|---:|---|
| Reagent prediction | 52/65 | Expected connectivity among candidates; 12 empty, one wrong connectivity |
| Named template | 95/103 | Expected connectivity among candidates; six empty, two wrong connectivity |
| Supplied sequence | 53/55 | At least one branch reached the requested connectivity |
| Forward search | 12/13 | Returned a path; eight of the 13 tasks allow only one step |
| Inventory-constrained reverse search | 11/41 | Returned a complete graph path, including one chemically poor aromatic suggestion |
| Negative controls | 2/3 | Withheld the unwanted product |
| Coverage review | 20 | No suitable direct operation identified; not executed or counted as prediction misses |

Additional checks overlap those rows:

- **Stereochemistry:** 16/19 targets with explicit stereochemistry appeared as exact
  isomeric SMILES after canonicalization. Two eliminations (`0:5-I`, `0:6-H`) gave
  unspecified alkene geometry. `4:wheel-anti-diol` gave the wrong relative configuration.
  Both sulfonate-to-nitrile pathway traces reported spatial inversion. Finding one
  enantiomer does not establish the full product distribution or enantiopurity.
- **Mechanisms:** `generate_mechanism` included the independently expected family
  in 30/36 cases. Nine of those also included a competing family. Five gave no steps;
  `0:hydrolysis-d` treated the enamine as an ordinary alkene. This measures family
  inclusion, not arrow-by-arrow correctness, dominance or a unique mechanism.
- **Ranking:** Of 65 reagent predictions, 24 placed the reference in a sole favored
  group, one in a shared favored set, one outside, 27 gave candidates without a
  preference and 12 gave none. For scored template outputs, `highest_score` records
  whether the reference tied for the highest numeric score (19/26). Some references
  are deliberately minor products or disfavored sites, so this is not a top-1 accuracy.

## Source-by-source results

Each cell is matches/tests. P = reagent prediction, T = named template, S = supplied
sequence, F = forward search, R = reverse search, N = negative controls. Gaps are counts.
Source numbers match `page` in the CSV. The site’s diagrams and worked examples are
linked rather than redistributed.

| Source | P | T | S | F | R | N | Gaps |
|---|---:|---:|---:|---:|---:|---:|---:|
| 0 [Main synthesis problems](https://www.chemistrysteps.com/organic-chemistry-multistep-synthesis-practice-problems/) | 22/29 | 44/49 | 26/27 | — | 3/27 | 0/1 | 10 |
| 1 [Acids and derivatives](https://www.chemistrysteps.com/carboxylic-acids-and-their-derivatives-practice-problems/) | 3/7 | 7/8 | 3/3 | 7/7 | — | — | 7 |
| 2 [Acetal protection](https://www.chemistrysteps.com/acetals-as-protecting-groups-for-aldehydes-and-ketones/) | — | 1/1 | 4/4 | — | 1/2 | 1/1 | 0 |
| 3 [SN2 and SN1 synthesis](https://www.chemistrysteps.com/choose-molecules-for-doing-sn2-and-sn1-synthesis/) | 5/6 | 2/3 | 1/1 | 1/1 | 2/2 | — | 0 |
| 4 [Alkene reactions](https://www.chemistrysteps.com/alkene-reactions-practice-problems/) | 8/8 | 2/2 | 1/1 | — | — | — | 2 |
| 5 [Moving a double bond](https://www.chemistrysteps.com/changing-position-double-bond/) | 4/4 | — | 1/1 | 1/2 | — | — | 0 |
| 6 [Moving a leaving group](https://www.chemistrysteps.com/changing-position-leaving-group/) | 1/1 | 1/1 | 1/1 | 1/1 | — | — | 0 |
| 7 [Alkene sequences](https://www.chemistrysteps.com/alkenes-multi-step-synthesis-practice-problems/) | — | 1/1 | 4/5 | — | — | — | 0 |
| 8 [Alkyne synthesis](https://www.chemistrysteps.com/alkyne-synthesis-reactions-practice-problems/) | 4/4 | 4/5 | 6/6 | 1/1 | — | 1/1 | 1 |
| 9 [Radical halogenation](https://www.chemistrysteps.com/radical-halogenation-organic-synthesis/) | 3/3 | 7/7 | 2/2 | — | — | — | 0 |
| 10 [Grignard synthesis](https://www.chemistrysteps.com/grignard-reaction-in-organic-synthesis/) | 2/3 | 4/4 | 3/3 | 1/1 | 5/6 | — | 0 |
| 11 [Aromatic directing effects](https://www.chemistrysteps.com/ortho-para-meta-electrophilic-aromatic-substitution/) | — | 14/14 | 1/1 | — | — | — | 0 |
| 12 [Multiple substituents](https://www.chemistrysteps.com/orientation-in-benzene-rings-with-more-than-one-substituent/) | — | 8/8 | — | — | 0/4 | — | 0 |

## Six numbered syntheses

These are endpoint reconstructions, not automatic completion of the original blanks.
The benchmark supplies plausible missing coupling partners where needed. The toolkit
may choose a different path. The first experiment at 45 structures found 0/6; five
searches reported a limit. The CSV uses the largest supported budget: eight total steps
across all branches, 500 structures and an internal state cap. Some drawn sequences
already exceed eight operations. A missing route is not proof of impossibility.

| Problem | Forward-compatible initial cuts | Structures expanded | Limit flag | Diagnostic from the component checks |
|---|---:|---:|---|---|
| 1 | 9 | 202 | Yes | A–F replay works; missing specific Friedel–Crafts operations and E1cb loss |
| 2 | 6 | 114 | No | Acetal template makes a five-membered ring instead of the drawn six-membered ring |
| 3 | 13 | 153 | No | Reduction, oxidation and imine formation replay; ring construction remains a gap |
| 4 | 5 | 150 | Yes | Grignard addition works; TBAF profile misses the trimethylsilyl ether |
| 5 | 3 | 6 | No | Cuprate formation/acylation gap; dehydration leaves E/Z unspecified |
| 6 | 7 | 53 | No | Both adduct connectivities can be generated; the preceding elimination loses E/Z |

Initial cuts come from `retrosynthesis` with forward checks. They need not be stock
compatible. The limit flag records the planner's own truncation signal; “No” still
includes the depth and template restrictions. RDKit logged valence warnings during
search; these concern generated candidates. All benchmark structures parsed and the
runner completed without a case exception.

## Highest-priority findings

1. **Reject implausible stereochemistry.** The cis bromohydrin in `0:SN-y-cis`
   was allowed to close even though it cannot adopt the required trans-diaxial
   arrangement. The trans control produced an epoxide as expected. For
   `4:wheel-anti-diol`, epoxidation followed by hydrolysis returned the same cis
   pair as syn dihydroxylation. These are more consequential than a blank result.
2. **Use selectivity when accepting a route.** `0:arene-a` reaches 3,5-dibromocumene
   by brominating cumene twice. Both required sites are labeled minor by the toolkit's
   own forward scorer. `6:worked-auto` uses radical bromination then halide reduction
   rather than the article's elimination/addition logic. A graph path alone is weak
   evidence of a practical synthesis.
3. **Connect reagent profiles to multistep chemistry.** `10:0-ester` gave no product
   with the Grignard profile, yet `10:0-ester-guided` reached the tertiary alcohol.
   Nitrile additions and acyl derivatives also gave repeated misses. The symmetric
   anhydride question `1:acyl-f` produced a mixed acetate instead.
4. **Improve backward planning.** `2:worked-aldehyde` replays protection, ester
   reduction and deprotection, but `2:worked-automatic` cannot reconstruct it.
   In contrast `2:practice-b` finds TBS protection, Grignard addition and deprotection.
   Add reverse steps for demonstrated forward chemistry and report which branches
   cannot reach stock before simply increasing search size.
5. **Separate possible products from preferences.** `9:6-tertiary` lists four
   bromides without preferring the tertiary site. The public nitration examples
   favor ortho for phenol and para for anisole. The template scores para highest
   for both, labeling both sites major. It correctly prefers meta for nitrobenzene.
   In `12:0-crowded` the crowded position appears but is correctly disfavored.

## Reproduce and interpret

Run from the repository root in an environment with the released toolkit and RDKit
installed. The recorded run used Python 3.14, toolkit 1.4.0 and RDKit 2026.09.3.

```sh
python -X utf8 benchmarks/chemistry_steps/run.py
```

The runner uses the imported package and writes `results-<version>.csv` alongside
itself. It needs no network access. A zero exit means the checks executed, not that
all chemistry passed. Keep the baseline CSV before rerunning an edited build with
the same version.

- `cases.txt` uses `page|case|basis|inputs|operation|expected`. `D` (145) means a
  drawn target or worked example, not necessarily a published answer. `I` (138)
  means independently inferred; `S` (17) is a simplified probe, e.g. substituting
  an acid for an activated derivative or omitting stereochemistry. Labels and
  figure indices locate examples within each page. `prefix` checks only part of
  a scheme. Unspecified partners, conditions, temperatures and inventories are
  modeling choices, not necessarily specified by the source.
- `@` requests a reagent profile, optionally `:temperature:solvent`; `+` adds a
  partner, `;` orders supplied steps, `!` checks for an unwanted product, `~` lists
  a manual coverage gap. A no-candidate result can reflect template scope or
  appropriate restraint, e.g. secondary-halide acetylide alkylation (`3:1-5`).
- `?n` uses stock-only reverse search with up to n steps, 500 structures for page 0
  and 45 elsewhere. `>n` uses forward search with 150 structures. Commas separate
  inventory items or forward partners. `observed` shows the first route, not every
  route. In the baseline, `10:5-auto` found a partial-search path; `5:practice-a` reached the limit
  without one. Stock choices constrain the comparison, particularly on page 10.
- RDKit compares canonical structures, ignoring stereo for `result`. Dot-separated
  expected fragments must occur together with the correct multiplicities. Extra
  products are allowed. Supplied sequences explore all output branches, including
  minor ones, passing individual molecules to the next step. `stereo` separately
  requires an exact isomeric match when the target specifies stereochemistry.
  `rank` uses the toolkit's favored groups, not list order. `observed` for product
  checks is sorted for reproducibility, not preference.
