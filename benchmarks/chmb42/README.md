# CHMB42: Winter midterms, tutorials and lecture examples

## V1.6.0 Phase 4 · inspected IR patterns

The current offline rerun matches **65/68**, excluding four online checks.
The original positive-band cases still tie on 2013 Q4 (B/C) and Q6 (B/D).
The raw aromatic flag on Tutorial 1 Q1a remains a separate discrepancy.
The [read-only supplement](ir_evidence.py) checks that the positive matches
are unchanged, then adds a manually inspected absence from the midterm
diagrams on PDF pp. 3–4. With no convincing terminal-vinyl pattern in Q4,
only B has no conflict; with no convincing aromatic stretch pattern in Q6,
only D has no conflict. Both supplemental checks pass. These are tentative
readings, not automatic image analysis or two extra original-panel matches.

Run `python -X utf8 benchmarks/chmb42/ir_evidence.py`. To explore the
alternatives, open **Spectra → Compare unknowns** and load the CHMB42
alcohol or aldehyde investigation. Compare first with no absent patterns,
then add the relevant feature and repeat.

## Extended Phase 7 results

The [extended preview](results-1.6.0-preview-extended.csv) matched **67/72**
checks. All 56 earlier matches were retained. The same cases guided development:
this measures regression and targeted improvement, not accuracy on unseen exams.

| Capability | Original preview | Extended preview |
|---|---:|---:|
| Identify unknowns without supplied structures | 0/4 | 4/4 |
| Identify unknowns with supplied structures | 3/4 | 4/4 |
| Unique most downfield site | 0/2 | 2/2 |
| IR comparisons including midpoint estimates | 3/7 | 5/7 |
| Acidity comparisons | 0/2 | 2/2 |

With manually entered formulas and peaks, all four working structures were
unique first choices. The searches considered 5 haloalkanes, 39 amines,
694 two-benzene-ring structures and 19 single-benzene-ring structures,
respectively. A single multiplet integrating to the full aromatic H count
can now represent multiple environments. Alternative ring systems remain
outside those searches. The IR shifts and acidity ranges are teaching
estimates; midpoint ordering does not prove experimental separation.

Five checks still need review: aryl Gilman coupling, the acylation proxy,
two IR choices ambiguous from positive bands alone, and the raw RDKit
flag for [10]annulene. `aromaticity(..., return_details=True)` now explains
the usual nonplanar [10]annulene separately. `mass_spec(..., fragments=True)`
proposes formal EI fragments and possible alcohol dehydration. Neither
new feature changes the frozen flag or mass checks. Base-peak intensity
prediction is still outside scope.

## Historical baseline (before the extension)

The **original 1.6.0 preview matched 56 of 72 checks**, compared with **47 of 72
for 1.5.0**. The preview gained nine matches and retained all 47 baseline
matches. Both versions were run with Python 3.14.7 and RDKit 2026.09.3.

These are checks of individual capabilities, **not exam marks**. For example,
finding a molecular mass does not identify a fragment, and a product match
does not establish a mechanism. Unsupported tasks outside the checks are
listed below. The references are independent readings of the supplied material,
not an official answer key. Handwritten answers were checked against the diagrams.

| Measure | [1.5.0](results-1.5.0.csv) | [1.6.0 preview](results-1.6.0-preview.csv) |
|---|---:|---:|
| Autonomous synthesis from benzene | 0/2 | 2/2 |
| Missing-reagent sequence | 0/1 | 1/1 |
| Product inclusion from reagent profiles | 1/6 | 6/6 |
| Unique favored product, including one proxy | 0/2 | 1/2 |
| Guided transformations | 5/6 | 5/6 |
| Grignard partner choices | 4/4 | 4/4 |
| Name to structure via PubChem | 4/4 | 4/4 |
| Proton signal counts and first-order splitting | 6/6 | 6/6 |
| Unique most downfield site | 0/2 | 0/2 |
| Spectral identification without supplied structures | 0/4 | 0/4 |
| Spectral identification from supplied structures | 3/4 | 3/4 |
| IR band comparisons and range-based estimates | 3/7 | 3/7 |
| Nominal masses, isotope patterns and composition | 9/9 | 9/9 |
| Binary aromatic flags | 11/12 | 11/12 |
| Ring activation and acidity comparisons | 1/3 | 1/3 |

### Synthesis results

Both searches started with benzene alone, at most five total steps and 150
structures. Reagents could supply carbon as permitted by the questions.
No intermediate or step order was provided. The runner replays the first
route in order against the same forward chemistry model.

- **2013 Q15:** benzene → toluene → 4-nitrotoluene → 4-nitrobenzoic acid.
  Nitration precedes oxidation, so methyl directs ortho/para. The para
  product must be separated from other isomers.
- **2025 Q4:** benzene → acetophenone → 3-bromoacetophenone → 3-bromophenyl
  acetate → 3-bromophenol. The acetyl group directs bromination meta.
  Baeyer–Villiger oxidation requires aryl migration rather than methyl
  migration. The second route also recovered the annotated sequence through
  nitrobenzene, 3-bromonitrobenzene, 3-bromoaniline and the diazonium salt.
- **2025 Q3d:** with three blank arrows and no choice list, the preview
  returned nitration, nitro reduction and diazotization in order.

The other six gains were reagent-profile checks: 2013 Q14b, Q14c and the
product of Q16; 2025 Q3e (inclusion and preference); Tutorial 1 Q3.
Missing profiles in 1.5.0 do not imply the corresponding named template
was absent. Q3b uses cyanide substitution with NaCN as the model for KCN.

### Spectral unknowns before the extension

| Question | Independent working structure | Result with a shortlist |
|---|---|---|
| 2013 Q10 | 1,1,2-Trichloropropane | First of five; the 5.85 ppm proton falls outside the generic C–halogen range |
| 2013 Q11 | Triethylamine | First of five; supplied C6H15N and scaled the 2:3 ratio to 6:9 |
| 2025 Q15 | 1,3-Diphenylpropan-1-one | Third of five; the model preferred 3,3-diphenylpropanal despite no reported aldehyde proton |
| 2025 Q16 | 2-Phenylethanol | First of six with conflicts; the six carbon shifts and exchangeable proton provide useful constraints |

The automatic generator accepts only small acyclic C/H/O structures with
at most seven heavy atoms, two oxygen atoms and one unsaturation. All four
questions exceed that scope. The shortlists are analyst-supplied, not
exhaustive. Peak values taken from graphs are approximate.

**Why Q15 failed:** the two 2H triplets fit the expected adjacent methylenes.
The observed 10H aromatic multiplet spans several distinct proton environments.
The matcher pairs one observed signal to one predicted environment and charges
missing-peak penalties for the rest. The expected ketone scored 19 versus 16
for the aldehyde (lower is better). Both have conflicts. Q16 has a similar
overlap for its 5H aromatic envelope. An overlap-aware matcher is the most
direct follow-up to test against these two cases.

### Original coverage and limitations

The source folder was `test problems + data/CHMB42`. The two midterms,
two tutorials and ten lecture PDFs were reviewed for examples. Page numbers
refer to PDF pages. The runner uses chemical inputs transcribed from the
figures; it does not test automatic PDF or spectrum-image reading.

- **2013 Q1–6 and 2025 Q6–11:** the mass checks verify proposed structures,
  not automatic inference from low-resolution peaks. In 2013 Q3A,
  1-bromobutane gives 136:138 at about 100:97.35. The toolkit does not rank
  EI fragmentation pathways or infer base peaks. The two ether spectra share
  nominal mass 88 but have different base peaks. For 2013 Q4 and Q6 the
  entered positive IR bands leave two choices each. Absent bands and
  spectrum shape matter. The 2025 Q9 comparison uses functional-group
  regions, not the entire fingerprint. Q10 gives B < C < A by range
  midpoints, but those ranges overlap.
- **2013 Q7–11 and 2025 Q12–16:** 2025 Q12 has three environments for
  1,3-dibromobenzene, not four; two of the four aromatic H are equivalent.
  The toolkit ties F–CH2 and Br–CH2 in 2013 Q8, and both oxygen-adjacent
  sites in 2025 Q13. The Q14 doublet is a simplified neighbor count;
  the adjacent stereocentre can make the CH2 protons diastereotopic.
- **2013 Q12–16 and 2025 Q1–5:** aromatic flags cannot separate
  antiaromatic from nonaromatic compounds. Only Q12c/d of the 2013 ring set
  were tested. The printed 2013 Q14a alkyl chloride notation is ambiguous.
  Q14d returned no product: the Gilman substitution model is limited to
  methyl/primary electrophiles. The Q16 mechanism viewer starts at the
  acylium ion; full catalyst activation and workup were not scored.
  The rearrangements in 2025 Q3a/c were not predicted; only oxidation
  after supplying the rearranged Q3c intermediate was checked. Q5 uses
  acetic anhydride, whereas the available acetylation template assumes
  acetyl chloride. This **proxy** returns both ortho and para as major;
  it is not a successful prediction of the requested full reaction.
- **Tutorial 1:** Q1–2 binary flags and Q3 product were checked. The
  graph flags [10]annulene as aromatic without assessing planarity.
  Q4 bond-length ordering was not scored. **Week 3 MS tutorial:** Q2–4
  nominal masses were checked, not Q1 fragment drawings or peak intensities.
- **Lectures:** sampled L1 p16 (naphthalene only), L2 p27 (activation
  proxy), L3 p17 (candidate mass), L4 p20 (halogen effects on carbonyl IR),
  L5 p12 (symmetry), L6 p21 (acid chloride hydrolysis, not relative rates),
  L7/8 p24 (all four reagent pairs), L9 p10 (carbon acidity), L10 p8
  (Claisen product) and L11 p13 (amine acidity). The simple acidity model
  groups distinct carbonyl sites together and misses the charged nitrogen
  comparison. For L5 p12b the two identical para ethoxy groups give three
  proton environments overall, including one symmetry-equivalent aromatic set.

## Reproduce

Run the first command in a clean environment with the published package.
Run the second from the project root with the preview installed editable
or with `PYTHONPATH` set to the absolute `src` directory.

```sh
python -X utf8 benchmarks/chmb42/run.py --online
python -X utf8 benchmarks/chmb42/run.py --preview --extended --online
```

`--online` resolves four chemical names through PubChem. Omit it for 68
offline checks written to separate files. The [runner](run.py) records
each expected and observed result. `review` includes ties, missing features,
scope limits and wrong rankings. No original PDF is needed to rerun it.
