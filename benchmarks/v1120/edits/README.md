# Phase 2: bond edits and product reconstruction

Protocol before training: use the Phase 1 frozen encoder and extend the
training sample to 100,000 distinct reactions through 2012. Reserve 2,000
2014 validation and 3,000 2015–2016 test records. Exclude the Phase 1
validation and test patents, inputs and products, and PaRoutes n1 reaction
patents and products. Retain Phase 1 mapping and deduplication rules. Keep
all accepted rows, including missed candidate sites, invalid reconstructions
and ambiguous mappings. No agent field or product-derived features.

Rank up to twelve atoms by Phase 1 scores, and classify each unordered
pair among them as unchanged, deleted, single, double, triple or aromatic.
Do not force true sites into the candidate set. Compare the best single
edit with combinations from the same model. Report candidate coverage,
exact typed edit sets, precision/recall/F1, valid product coverage, and
top-1 and top-5 connectivity and isomeric SMILES inclusion separately.
Products are proposals; matching unspecified stereo is not evidence for
selective formation. Freeze predictions before scoring.

## Try a prediction

From the project root, pass a dot-separated list of reactants:

```sh
python -I benchmarks/v1120/edits/predict.py "CC(=O)Cl.CCN"
```

Indices start at zero in RDKit's parsed input. For this example, look for
loss of the carbonyl carbon–chlorine bond (1–3) and addition of the
carbonyl carbon–nitrogen bond (1–6). Order 0 means absent, 1 means
single, 1.5 aromatic, 2 double and 3 triple. The raw first edit set
can differ from the first valid product. Rank is not a yield or a claim
of major-product selectivity. The experimental scripts use NumPy and RDKit
for inference, without PyTorch, a GPU or a network call.

## Method and limits

The frozen [Phase 1](../centers/README.md) encoder supplies atom features,
embeddings and logits. The second network combines the sum and absolute
difference of two projected vectors with bond order and graph distance.
Disconnected pairs can form new bonds. The classifier is symmetric with
respect to the two endpoints. Only reactant structures are model inputs.
Phase 1 scores rank up to 12 sites; ties at that boundary can depend on
input order. A missed site is a miss even if the product would be plausible.

Train with sixfold loss weight for edited pairs. Select epoch and change
threshold by validation edit F1. During decoding, exclude unchanged bond
orders. The single-edit baseline tries up to 64 ranked individual edits.
The combination search keeps 64 partial sets, considering two changes per
pair for the 16 highest-ranked pairs, up to six edits. Raw edit metrics
use the first set **before** validity checks. Product metrics use up to
five distinct RDKit-sanitized proposals after excluding unchanged inputs.

The decoder keeps the largest connected component touching every edit,
recalculates hydrogens and handles a limited set of anionic nucleophiles.
It clears tetrahedral tags at edited atoms, retaining remote stereo where
possible. It has no learned stereochemical or proton-transfer head and no
reagent or workup conditions. Sanitization tests graph validity, not
experimental feasibility. A match ignoring stereo still requires charge
and isotope identity. Patent atom assignments can be wrong.

With **recorded** edits on a seeded 1,000-record Phase 1 training sample,
the decoder recovered 889 exact products and 44 additional connectivity
matches, with 37 other structures and 30 invalid results. This diagnostic
is separate from the held-out prediction metrics.

## Reproduce

Use the source and local partitions described in the Phase 1 instructions.
Keep raw patent data outside the repository. In a fresh working copy with
Phase 1 artifacts and an unused output directory, run:

```sh
python -I benchmarks/v1120/edits/dataset.py
python -I benchmarks/v1120/edits/check.py
python -I benchmarks/v1120/edits/train.py
python -I benchmarks/v1120/edits/evaluate.py capture first.json
python -I benchmarks/v1120/edits/evaluate.py score first.json
```

The training partition spans 37,158 patents; validation and test use
1,009 and 1,645 different patents respectively. Each split has unique
reactant sets and products. Related patent families and common scaffolds
can recur. The comparison is paired by reaction; bootstrap intervals
resample patent IDs together, not individual atoms or bonds. These intervals
do not measure seed variability. Model and prediction files are exclusive.

## Training and portable inference

The 12-site shortlist covered 224,015/256,135 training edits and
4,354/5,030 validation edits. Validation selected epoch 8, logit margin
1.25 (typed edit F1 54.21% before reconstruction). Feature preparation
and training took 132.34 seconds on CPU. The 43,396-byte pair head uses
the 218,400-byte frozen Phase 1 encoder. Maximum validation logit deviation
after NumPy export was 0.000006. Pair head SHA-256:
`3e6d6ddfdef0b46cf05d3941c406359ff3c6eb51f35be0023a2fc2e104844473`.

The documented example returned `CCNC(C)=O` first in six reactant and
atom orders without importing PyTorch. Lower proposals included `CC=O`:
implicit hydrogen completion can give a graph that would require an
unsupported reduction. Do not present the list as verified chemistry.

## Frozen Phase 2 results

`first.json` SHA-256 `c871871e48fdf3ffb27d2123f7d2aa3d71bd84a2b8e39810f0db85bd87afb572`.
All 3,000 reactions scored, including 14 with no valid multi-edit proposal.
CPU prediction took 37.57 seconds in one run. Both modes use the same
weights; only 427 references required a single edit.

| Metric | Single edit | Multi-edit |
| --- | ---: | ---: |
| Typed edit precision | 68.80% | 59.34% |
| Typed edit recall | 26.29% | 50.01% |
| Typed edit micro F1 | 38.05% | 54.28% |
| Exact raw edit sets | 240 | 766 |
| At least one sanitized product | 3,000 | 2,986 |
| Connectivity top 1 | 273 (9.10%) | 975 (32.50%) |
| Connectivity top 5 | 413 (13.77%) | 1,665 (55.50%) |
| Isomeric top 1 | 259 (8.63%) | 939 (31.30%) |
| Isomeric top 5 | 389 (12.97%) | 1,592 (53.07%) |

Multi-edit gained 1,305 top-five connectivity hits and lost 53. The
paired 95% patent bootstrap interval for the net gain was 39.70–43.81
percentage points. The shortlist covered 6,851/7,850 reference edits
and all endpoints for 2,487 reactions. Of 1,335 top-five misses, 822
had all required sites shortlisted. A product may match through different
edits because of equivalent atoms or discarded fragments. Screening more
sites alone cannot resolve all misses.
