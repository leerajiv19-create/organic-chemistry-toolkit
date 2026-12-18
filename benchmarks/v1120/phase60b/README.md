# Phase 60b — MIT 5.12 Spring 2003 practice papers (2026-12-18)

**0/6 candidate inclusion; 0/3 sole correct favorites** on the principal-product
subset. Five abstentions and one unsupported sequence, no affirmative wrong
product. This measures coverage with the supplied profiles. No stereo,
mechanism, reaction/no-reaction classification, search or exam-grade credit.

## Selection and blind boundary

Sarah Tabacco and Barbara Imperiali, [MIT OCW 5.12 exam index](https://ocw.mit.edu/courses/5-12-organic-chemistry-i-spring-2003/pages/exams/),
[CC BY-NC-SA](https://creativecommons.org/licenses/by-nc-sa/4.0/).
These are practice materials, not administered exams. Found no earlier S03
course URL in benchmarks or matching local exam among prior build files
checked. The earlier MIT panels used S05. Reviewed question diagrams only
before freezing; practice II concerned radicals or other non-target tasks.
Selected III Q3–4, Q13 (lettered here by row, left to right), IV Q4 and
final practice F Q1b–d,f,h–j. Other questions outside selection.

1. [Freeze](freeze.py) uses the Phase 53b literal SMILES screen across 547
   test/benchmark files. RDKit graph matches ignoring stereo, even in other
   roles, disqualified III.3, III.4, III.13c,d,f, IV.4 and F.1c,h,i,j.
   See [hits and corpus hashes](screen.json). Only primary substrates screened;
   names, drawings, generated inputs, prior unrecorded access and training
   data are not ruled out.
2. Copied source into ignored `build/phase60b-screen/` during concurrent
   development. [Lock](lock.json) records 163 module hashes, screen code,
   inputs and [responses](first.json) (SHA-256, text normalized to LF).
   Lock `d4078ffb08b481ebbe19cb76206bf1b9f28f907fd097e36f04d7add5a054bd17`
   recorded and all 18 items reproduced from the isolated copy before
   requesting any key. Local integrity check, not a trusted timestamp.
3. Requested only III and F solutions. Compared original diagrams manually
   (same reviewer); skill verifier and RDKit agreed on heavy atom counts
   for all encoded inputs, partners and scored answers. Original PDF hashes
   are raw SHA-256; no pages or extracted text included.

| Paper | Question PDF (hashes in `freeze.py`) | Solution PDF and SHA-256 |
|---|---|---|
| III | [Practice III](https://ocw.mit.edu/courses/5-12-organic-chemistry-i-spring-2003/bdaff3e18f5ed6850b3301d135bbfd56_Practice_Exam_3.pdf) | [Key](https://ocw.mit.edu/courses/5-12-organic-chemistry-i-spring-2003/f3ebe42fa0b76c650f2cd60ea2230c94_Practice_Exam_3_key.pdf) `31b082f21990ac4090cbd0ebd6145f215fd765bb45c5211d5e51d2ff8c237a9f` |
| IV | [Practice IV](https://ocw.mit.edu/courses/5-12-organic-chemistry-i-spring-2003/b3dece4c74e5fe2c6bcc47550a9abb20_Practice_Exam_4.pdf) | Entire selection held |
| F | [Final practice](https://ocw.mit.edu/courses/5-12-organic-chemistry-i-spring-2003/0e8ae2e972b14ebaca334b3922e4c9b9_prob_10.pdf) | [Key](https://ocw.mit.edu/courses/5-12-organic-chemistry-i-spring-2003/7c29894758005e771038d7fdca444483_sol_10.pdf) `c768fe95be3e563f408a5ec57f05e1d688c51ae3f26683b8ca187c8e8565778c` |

## Diagram audit and scoring limits

III p.6 vs key p.6: both conditions frozen per substrate. Score only the
condition for which the key draws a substitution product. EtOH was supplied
without a numeric temperature (missing glyph in question, heat in solution).
KI/acetone supplied literally; the snapshot's KI profile targets diazonium
salts, not alkyl halide exchange. No sodium salt substitution.

| Item | Interpretation |
|---|---|
| III.13b | tert-Butyl triflate → ethyl tert-butyl ether under ethanol capture; no elimination ranking inferred. |
| III.13e | Two methylenes between tert-butyl and mesylate O; terminal iodide. |
| III.13h | Homoallylic bromide; iodide replaces Br without double-bond migration. |
| F.1b (p.2/key p.1) | One equivalent MeMgBr consumed by acid; four methylenes and aldehyde preserved. Score carboxylate anion without MgBr counterion. Profile lacks explicit stoichiometry; blocking addition alone earns no product credit. |
| F.1d (p.2/key p.1) | Br displaced by benzylamine; both ortho and para nitro groups retained, one methylene between N and phenyl. |
| F.1f (p.3/key p.2) | Only enolizable side alkylated with n-propyl; no wedge assignment. Unsupported combined LDA/alkylation/workup request counts as a miss. |

Two additional post-key exclusions: III.13a draws direct bridgehead
ionization and ethoxy capture on a small bicyclo[2.2.1] scaffold;
the geometry makes ordinary SN1 questionable, so this is disputed rather
than ground truth. III.13g gives no reaction for a neutral ether; empty
predictions are not explicit no-reaction decisions. Both were abstentions.
Already-held III.13d also appears to gain carbon in the key and F.1i draws
an iminium rather than the neutral imine returned. No retuning.

```powershell
$py = "$HOME/.venv-synthesis/Scripts/python.exe"
& $py -B benchmarks/v1120/phase60b/score.py  # locked results
& $py -B benchmarks/v1120/phase60b/freeze.py # live comparison; --copy for local snapshot
```
