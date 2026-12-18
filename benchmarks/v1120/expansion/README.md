# Phase 44 — first-pass expansion, 2026-12-17

**22 screened textbook subparts from three exercises; 650 separate generated
structure tasks.** The prior [350](../blind350_supplement/README.md) become
**372 textbook/exam subparts**, still **628 short** of 1,000. The original
350 include negative controls. The new keys are reviewer deductions, not
publisher-confirmed answers. If publisher keys are required, keep the prior
350 unchanged. Do not count the 650 structures toward either textbook total.

| Source / check | Executed | Held | Exact agreement on retained rows |
|---|---:|---:|---:|
| Soderberg P5.2, carbon signal count | 20 | 1 | 17/19 |
| Soderberg 5.16, carbon signal count | 4 | 3 | 1/1 |
| Soderberg 5.3.1, proton signal count | 4 | 2 | 1/2 |
| NCI graph partitions, some equivalent carbons | 434 | 0 | 433/434 |
| NCI graph partitions, all carbons distinct | 216 | 0 | 216/216 |

## Textbook provenance

Tim Soderberg, *Organic Chemistry with a Biological Emphasis*, LibreTexts:
[end problems](https://chem.libretexts.org/Bookshelves/Organic_Chemistry/Book%3A_Organic_Chemistry_with_a_Biological_Emphasis_v2.0_(Soderberg)/05%3A_Structure_Determination_Part_II_-_Nuclear_Magnetic_Resonance_Spectroscopy/5.0E%3A_5.E%3A_Structure_Determination_(Exercises)),
[carbon exercise](https://chem.libretexts.org/Bookshelves/Organic_Chemistry/Book%3A_Organic_Chemistry_with_a_Biological_Emphasis_v2.0_(Soderberg)/05%3A_Structure_Determination_Part_II_-_Nuclear_Magnetic_Resonance_Spectroscopy/5.07%3A_13C-NMR_Spectroscopy),
[proton exercise](https://chem.libretexts.org/Bookshelves/Organic_Chemistry/Book%3A_Organic_Chemistry_with_a_Biological_Emphasis_v2.0_(Soderberg)/05%3A_Structure_Determination_Part_II_-_Nuclear_Magnetic_Resonance_Spectroscopy/5.03%3A_Chemical_Equivalence).
No earlier benchmark citation found. I inspected the prompts before running,
not the solution manual. The [selected solutions](https://digitalcommons.morris.umn.edu/chem_facpubs/4/)
PDF returned HTTP 403 after locking. The Minnesota book PDF was also blocked;
the linked HTML exercises were readable. I screened ChemBench prompt metadata
and sample inputs but used no ChemBench rows or keys. No source pages retained.

- P5.2 locators use single-letter codes. Supplied RDKit free L amino acids
  in neutral form, including one histidine tautomer. 5.16 uses manually
  supplied structures from the names. 5.3.1 uses row-major diagram positions
  in LibreTexts image 141336 revision 1 (SHA-256
  `f3d0b8f1238a847156a488bae1b38b61a1057302af98aede137e3e65827436fe`).
  Omitted positions 4–6 before freezing due to detached labels/bonds. No
  name conversion, drawing recognition or spectrum interpretation graded.
- Count ideal chemically distinct sites in an achiral medium with rapid
  conformational averaging including phenyl rotation, no accidental overlap.
  Leucine and valine methyls are diastereotopic given the existing alpha
  stereocenter: expected 6 and 5, emitted 5 and 4. In 3-chloropentane,
  replacing one methylene H by D makes both its carbon and the central
  carbon stereogenic (four configurations, two enantiomer pairs). Thus two
  methylene environments plus methyl and methine, versus three emitted.
  RDKit isotope-substitution enumeration independently gave 2, 2 and 4
  configurations, respectively. A simplified introductory convention may
  merge these environments; this is a reviewer-level discrepancy.
- [Screen](screen.json): 372 benchmark and 143 test files, canonical SMILES
  tokens without stereo, ±3 lines for spectral cues (including quoted C/H).
  Held all six matches even if incidental. P5.2.C, 5.16.a–c and 5.3.1.1/7
  earn no credit. Unique structures across the 678 rows. Heuristics can
  miss synonyms, drawings, nonliteral structures and separated references;
  lack of a match does not prove absence from earlier practice or training.

## Generated graph stress, independent of the textbook count

Inputs from RDKit's [NCI first_5K.smi](https://github.com/rdkit/rdkit/blob/master/Data/NCI/first_5K.smi),
local RDKit 2026.09.2, LF SHA-256
`91e71c015f14939837f2943dcc904f7c87e5a3a0124d82b05c28ad2f23004def`.
IDs use its second column. The questions, not the molecules, are generated.
Hash-sort lines; require 7–35 atoms, a branch, neutral connected closed-shell
structures, no perceived potential stereo or nonaromatic ring atoms, restricted
elements (see `sample`). Skip any book molecule or prior structure token
regardless of operation (25 prior leads before stopping). Require distinct
full unlabeled heavy-atom graphs, including side chains, and pairwise Morgan
radius-2/2048-bit Tanimoto below 0.60. Rechecked 650 distinct generic graphs,
maximum 0.596154. These filters reduce close analogues but do not ensure
distinct core scaffolds or independence from shift model training.

`score.py` uses NetworkX VF2 automorphisms of the RDKit-parsed graph, preserving
element, attached H and bond type, independent of toolkit symmetry/ranking.
Check the **entire** partition (atom indices, number of carbons and H per
carbon), one grade per structure. This tests graph equivalence only, not
experimental shifts, yields, reaction products, mechanisms or synthesis.
The **649/650** graph score obscures an important chemical limitation:

- NCI.1074 is a graph disagreement where the toolkit correctly splits two
  methyls on a double bond with unequal groups opposite.
- A **post-score** check (`alkene_review.py`) splits equivalent carbon arms
  across that motif and compares signal-size/attached-H multisets. Only
  **1/10** matches (1074). Undersplitting: 1084, 1272, 1333, 1341, 1345,
  2390, 3748, 4529 and 493. This subset overlaps the graph check. It is not
  a second blind panel. Restricted rotation and other stereotopic effects
  were not generally audited. Next: test these effects on independent keyed
  examples and seek new exam papers with separately accessible solutions.

## Reproduce from the repository root

**Post-key development:** `development.py` uses the frozen questions and
the same reviewer keys. The signal model now distinguishes entire equivalent
carbon arms at an alkene when the opposite substituents differ, selected
branched groups in a chiral molecule and paired methylene H environments.
The three textbook misses are corrected (22/22). The original graph-only
agreement therefore falls from 649 to 640/650. All ten disagreements are
the reviewed alkene cases, now 10/10 on the stereochemical size/H check
instead of 1/10. This is an overlapping sensitivity analysis, not an extra
ten independent successes. The reference graph test does not model spatial
relationships. `freeze.py compare` now reports 12 changed predictions.

```powershell
$py = "$HOME/.venv-synthesis/Scripts/python.exe"
$p = "benchmarks/v1120/expansion"
& $py -B "$p/score.py"
& $py -B "$p/alkene_review.py"
& $py -B "$p/freeze.py" compare
& $py -B "$p/development.py"
```

`freeze.py freeze` created the original files exclusively, before writing
either oracle. [Lock](lock.json) covers the generator, screen and
[first answers](first.json) with 155 source hashes; LF-normalized hashes
are integrity checks, not external timestamps. Python 3.11.18, NetworkX
3.6.1. The skill's SMILES verifier and RDKit agreed on heavy atom counts for
all 678 inputs. A second local run reproduced all answers. `compare` reuses
the frozen requests; `score.py` checks the lock and recomputes [scores](scores.csv)
without importing the current toolkit. Never regenerate the cohort against
an evolving checkout to replace the original results.
