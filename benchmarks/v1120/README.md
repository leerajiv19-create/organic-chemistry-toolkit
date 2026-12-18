# Development checks for 1.12

These exercises use manually reviewed structures. They measure selected
chemical operations, not recognition or complete exam scores. Runs through
phase 78 used the development checkout labeled 1.11.0 before the 1.11.5 release.
Keep the original CSVs
when running fresh comparisons.

| Check | Source and scope | Evidence |
| --- | --- | --- |
| Phases 23–30 | Reagent graphs, substitution/elimination, isotope and stereo checks, excess workups, routes and prediction locking | [Integration and development comparison](validation.md#phases-2332) |
| Phase 31 | OpenStax McMurry 10e: 306 screened subparts from 102 numbered problems | [Frozen assessment by topic](blind350/README.md) |
| Phase 31 supplement | 44 more eligible subparts: 16 Calgary and 28 McMurry; 350 total across 12 topics | [Combined scores and exclusions](blind350_supplement/README.md) |
| Phase 32 | Independent forward replay of saved autonomous plans without rerunning search | [Replay script](replay_search.py) |
| Phases 8–9 | Chemistry Steps drawings, reagent compatibility and carbon provenance | [Operation and stock audit](phase89.md) |
| Phases 10–11 | CHMC42, Bruice, course exam and geometry controls | [Rearrangements and chair checks](phase1011.md) |
| Phases 12–14 | Experimental shifts, synthesis canvas, CU Fall 2019 and Bruice | [Saved predictions, scoring and limits](validation.md) |
| Phases 15–16, 19 | Shared intermediates, bounded suggestions and exact route transfer | [Whiteboard checks](../../tests/test_whiteboard.py) |
| Phases 17–18 | Projection geometry and verified arrow endpoints | [Stereo](stereo_studio.md), [arrows](arrow_editor.md) |
| Phases 20, 22 | EI tie-breaking, error types and first-attempt scoring | [Evidence](../../tests/test_ei_tutor.py), [sessions](../../tests/test_exam_redesign.py) |
| Phase 21 | 34 independently keyed subparts; 21 included, 14 equal connectivity sets | [Frozen predictions and key review](holdout/README.md) |
| Polar addition and epoxide opening | CU3451 Fall 2010 exam 4, Q4a and g; Bruice 8e pp. 248–249, 514 | [Candidate inclusion, complete sets and electron flow](chemistry.md) |
| Carbonyl chemistry | Bruice 8e pp. 769–772 and supplied ketoaldehyde | [Protection, competition and reverse replay](acetal.md) |
| NMR | Bruice 8e 14.47, all six supplied drawings | [Signal-count tests](../../tests/test_v112_workspace.py) |
| Fischer projections | Local orientation and independent 3D reconstruction, not textbook coverage | [Stereochemistry checks](../../tests/test_general_fischer.py) |
| CU3451 1993 | Two original papers, selected structures, no official key assumed | [First predictions, retest and autonomous inventory audit](exam_panel.md) |
| Frozen synthesis challenges | Bruice and supplied controls from [1.11](../v1110/challenges.md) | [Rerun](challenges.csv): 12/12 exact autonomous targets, 12/12 guided, 17 routes replayed, four negatives withheld. Only RDKit metadata differs. |

### Signal counts

Expected ideal proton/carbon counts in drawing order: 5/7, 5/7, 4/5,
2/2, 3/2, 3/4. These are symmetry-based deductions from the diagrams,
assuming an achiral medium, fast conformational averaging and no accidental
overlap. The first four are comparison cases. In 5, a cyclopropane ring
distinguishes cis and trans H relative to chlorine. In 6, the substituents
opposite the methyl pair differ, so swapping the methyl positions is not a
symmetry operation. The two ends of the diene are equivalent. The two
changed predictions are development examples. All six pass. No measured
shift accuracy is inferred. The combined-spectrum exercise uses synthetic
observations and a two-structure shortlist.

Run the development tests from the repository root:

```sh
python -m pytest -q tests/test_v112_workspace.py tests/test_general_fischer.py tests/test_v112_chemistry.py tests/test_protection_replay.py
python benchmarks/v1120/exam_panel.py
python benchmarks/v1110/challenges.py --output build/new-challenges.csv
```

### Chemistry Steps regression panel

All 300 cases across the main page and 12 articles were rerun with
`benchmarks/chemistry_steps/run.py` redirected to a scratch folder. No
aggregate regression: 65/65 profile matches, 19/19 stereo candidates,
36/36 expected mechanism labels, 13/13 forward, 37/41 reverse, 138
strict stock replays (573 steps) and 21/21 supplemental matches. Label
inclusion is not arrow verification. Three negative controls were withheld.

Remaining gaps: 20 coverage rows without a template, main-page reverse
endpoints 1, 3, 5 and 6, and five missed or absent product sets across
templates (100/103) and sequences (53/55): `0:2-J`, `0:derivatives-k`,
`1:acyl-f`, `3:1-5`, `7:sequence-c`. Three expected candidates were outside
the preferred sets: `11:15-para`, `11:15-ortho`, `12:0-crowded`.
