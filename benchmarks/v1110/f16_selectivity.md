# CU 3451 Fall 2016 — three selectivity controls

## Follow-up: ex3 Q2c (methylene transfer)

The source is the trans-fused cyclohexene in [3c](f16_key.csv), not a
free acyclic alkene. Bruice problem 91 (printed p. 286, course PDF p. 321) supplies
background on Simmons–Smith chemistry, not a measured face preference.
The projection places an angular methyl immediately beside the alkene.
The [retest](f16_stereo_scores.csv) favors syn delivery opposite this
methyl, retaining the other diastereomer. This is a steric estimate.

Independent geometry check: add explicit H to the reference substrate,
embed eight conformers (RDKit seed 42), and optimize with MMFF. All
converged to the same energy to 0.1 kcal/mol, so these are not independent
experimental observations. At points 2 Å from the C7=C8 midpoint along
the two normals to the C7/C8/C9 plane (zero-based input indices), the
angular methyl carbon C10 was 2.54 Å away on its own side versus 4.25 Å
on the other. These distances illustrate crowding, not activation energies.
The implementation checks ring-relative parity, not embedding, atom order
or the reference answer. Mirror inversion reverses the preferred product;
cis and unspecified fusion abstain. No yield or general facial rule follows.

Integration update: acid hydration now prefers the shifted connectivity
when the three migrating arms are symmetry-equivalent in the supported
acyclic model. HCl now follows the HBr preference only in CHCl3/CH2Cl2;
blank solvent in 1b still withholds ranking. Below is the earlier review.

Visually checked the local papers and corresponding `k` keys: `51DWF16ex1`
p4 Q3b,d and `51DWF16ex2` p3 Q2c. Inputs and conditions below were supplied
manually. These are forward-chemistry checks, not page-reader scores. Atom
indices refer to the **input SMILES, zero-based**; map numbers are the
toolkit's `sites` keys for the indicated candidate, with input number 0 omitted.

Source-tree snapshot (2026-12-16): `$HOME/.venv-synthesis/Scripts/python.exe`,
`src` first on `sys.path`, `predict_reaction(s, reagent, enumerate_faces=True)`,
blank solvent unless stated. Checked expected product inclusion against
`candidates.products` and compared whole sets. All three keys included; only
Q2c matched the whole set. All three reports were unranked (`favored=None`).
The two rearrangements need separate preference checks; Q2c calls for a pair,
not selection of one face. These observations are independent of the frozen
`archive-f16.csv` and may predate further source edits.

## Ex1 Q3b — HCl, hydride shift

`C=CC(C)C` → **`CCC(C)(C)Cl`** (2-chloro-2-methylbutane, C5H11Cl).
H goes to C0; C0=C1 becomes single. C1 initially bears secondary positive
charge. The C2–H bond migrates to C1, leaving tertiary C2 for chloride.
No C–C bond moves. C2 has two equivalent methyls; product achiral.
`HCl addition with hydride shift` maps `1→1, 2→0, 3→2, 4→3, 5→4`.
Direct capture `CC(C)C(C)Cl` and reversed `CC(C)CCCl` were also enumerated;
neither is the keyed major product.

**Ranking controls.** For this isolated terminal alkene under ordinary polar
HCl as printed, prefer the unique secondary-to-tertiary hydride shift. Bruice
uses this exact substrate with HBr, and a different HCl example with methyl
migration; the HCl hydride answer here comes from the key plus that mechanism.
The source also left HCl unranked in water and CH2Cl2. Same substrate with
HBr in CH2Cl2 favored `CCC(C)(C)Br`; blank HBr was unranked. `HBr/ROOR`
favored `CC(C)CCBr` without rearrangement. Keep radical addition, competing
aqueous trapping, conjugated systems, multiple sites and ambiguous or
non-improving shifts outside a simple preference rule. `C=CC(C)(C)C` with
HCl has no donor H at C2: Bruice's methyl-shift major `CC(C)C(C)(C)Cl`
was included but unranked. Do not label it a hydride shift.

## Ex1 Q3d — water, catalytic sulfuric acid

`C=CC(CC)(CC)CC` + `H2O/H+` → **`CCC(C)C(O)(CC)CC`**
(3-ethyl-4-methylhexan-3-ol, C9H20O). H adds to C0, C0=C1 becomes
single, and C1 is secondary cationic. Quaternary C2 has **no H** and three
equivalent ethyl arms (3–4, 5–6, 7–8). Move the electron pair of C2–C3 to
make C1–C3, retaining C3–C4. Water traps tertiary C2; deprotonation gives
C2–OH. The toolkit reported exactly those heavy-atom edits. `alkene hydration
with ethyl shift` maps `1→0, 2→1, 3→2, 4→3, 5→5, 6→7, 7→4`.

The key specifies connectivity only. C2 retains two identical ethyl groups;
**C1** becomes stereogenic during migration. Under achiral conditions expect
both `CC[C@@H](C)C(O)(CC)CC` (4R) and `CC[C@H](C)C(O)(CC)CC` (4S).
The toolkit supplied the unspecified structure only. Do not score it as two
exact configurations. Prefer the rearranged connectivity for this symmetric
case; the other returned alcohols `CCC(CC)(CC)C(C)O` and `CCC(CC)(CC)CCO`
retain the old skeleton. Plain `H2O` returned no prediction. Do not split
equivalent migrations, move a terminal methyl alone, or extrapolate a unique
winner to inequivalent migrating groups or non-carbocation hydration.

## Ex2 Q2c — H₂, Pt/C

The two ethyl groups outrank methyl and lie opposite: **E**
`CC/C(C)=C(C)/CC`. `H2/Pt-C` changes C2=C4 to single (`1→2, 2→4`),
adding one H to each from the same face. The key's two wedged methyls and
racemic annotation correspond to both enantiomers of 3,4-dimethylhexane
(C8H18). RDKit confirmed these assignments and the toolkit returned exactly:

- `CC[C@@H](C)[C@H](C)CC` (3R,4R)
- `CC[C@H](C)[C@@H](C)CC` (3S,4S)

Controls checked with the same Pt profile: **Z** `CC/C(C)=C(C)\CC` gave
only meso `CC[C@@H](C)[C@@H](C)CC` (3R,4S, equivalent to 3S,4R).
Unspecified `CCC(C)=C(C)CC` gave `CCC(C)C(C)CC` with both centers
unassigned. Neither result is an exact E answer. Do not infer a racemate
solely from two possible approaches when symmetry or existing chirality matters.

## Evidence

- Bruice, *Organic Chemistry*, 8th ed., §§6.5, 6.7, 6.13, printed pp. 245–246,
  248–250, 267–268 (local PDF pp. 280–281, 283–285, 302–303): acid hydration,
  direct versus shifted HX capture, and syn hydrogen addition from either face.
- Clayden, Greeves & Warren, *Organic Chemistry*, 2nd ed., ch. 36, printed
  pp. 940, 942 (local PDF pp. 967, 969): adjacent σ-bond donation into the
  vacant orbital and alkyl/hydride migration. Mechanistic analogies, not
  measured preferences for these exam conditions.
- Loaded `tooluniverse-organic-chemistry` via the skill tool. Bundled
  `chemistry_facts.py` covers Pd/C; used the paper for Pt/C and the texts
  for selectivity. Bundled `smiles_verifier.py` heavy-atom constraints passed
  for the structures above. RDKit independently checked formula, E/Z and
  stereocenters; atom count alone cannot establish stereochemistry or ranking.
