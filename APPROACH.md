# 3D approach · phase 47

Open **3D approach**, choose an **Example**, click **Load example**, then
**Analyze approach**. Change the SMILES, analysis or sampling settings and run
again. Everything runs locally. For example, compare the two chair examples:
when bromine is axial in the trans isomer, methyl occupies the neighboring
axial position. In the cis isomer that position holds a hydrogen.

## Editable inputs

| Field | What to enter |
| --- | --- |
| Substrate | One neutral, closed-shell SMILES, at most 40 heavy atoms, with explicit stereochemistry. Use `@`/`@@` and double-bond slashes where needed. No atom maps, salts or reagent fragments. |
| Analysis | E2 on a chair, E2 across a non-ring bond, carbonyl faces, or polar Felkin–Anh vs chelation. Changing this field preserves your substrate. |
| Conformers | Number of ETKDGv3 attempts, 1–128; default 32. Increase if only one chair appears. |
| Probe radius | Radius of a spherical incoming group, 0.5–2.5 Å; default 1.2 Å. Increasing it reduces clearance. It does not select a particular reagent. |

**Draw or recall · Substrate** opens the shared drawing and saved-structure
controls. **Open in Workspace** sends the current SMILES to the drawing
workspace. Recheck atom numbers after editing: they start at zero in RDKit
input order, with added hydrogens appended.

## Examples and interpretation

| Analysis | Substrate | What to inspect |
| --- | --- | --- |
| E2 · trans diaxial | `Br[C@H]1[C@H](C)CCCC1` | Trans: beta 7 aligns; beta 2 has no axial H in the axial-Br chair. |
| E2 · trans diaxial | `Br[C@H]1[C@@H](C)CCCC1` | Cis: beta 2 and 7 can both align. |
| E2 · acyclic anti | `CCBr` | One anti and two gauche C–H bonds per staggered conformer. |
| Carbonyl faces | `CCC(C)=O` | Butan-2-one: priority atoms O4, ethyl C1, methyl C3. Compare both paths; a single snapshot cannot establish face selectivity. |
| Polar Felkin-Anh vs chelation | `CO[C@H](C)C=O` | Polar model Si, chelation model Re under the assumptions below. Edit `@` to `@@` and both labels reverse. |

The dashboard uses private helpers. To reproduce the comparison in a local
development notebook:

```python
from organic_chemistry_toolkit._approach import _approach

result = _approach("CO[C@H](C)C=O", mode="compare", n=32, radius=1.2)
for pose in result["models"]:
    if pose["matches_model"]:
        print(pose["model"], pose["face"], pose["clearance_A"])
```

### Reading the measurements

- **id** identifies a converged conformer. Sampling uses seed 42 and MMFF94
  (UFF fallback), up to 500 optimization iterations. **ΔE** is relative to
  the lowest converged sample in kcal/mol. Samples can repeat; counts are
  neither populations nor probabilities. RDKit versions can change sampling.
- **E2** checks alkyl Cl, Br and I. **torsion_deg** is X–Cα–Cβ–H;
  **anti** uses an absolute angle of at least 160°. A missing beta H has no
  angle. Chair analysis retains the lowest sampled chair and its opposite
  flip when found, on one isolated cyclohexane. **Aligned** also requires
  both bonds to be axial on opposite faces. The acyclic check considers
  non-ring Cα–Cβ bonds. Neither check ranks products or rules out unsampled
  geometries.
- **Carbonyl** requires one aldehyde or ketone with three distinguishable
  ligands. Viewed from the probe, clockwise priority 1→2→3 is Re and
  counterclockwise is Si. These are face labels, not product R/S assignments.
  Check complex ligands independently because the priority helper uses legacy
  RDKit CIP ranking. **angle_deg** measures the constructed probe–C–O angle
  (107°), an assumed Bürgi–Dunitz path.
- **Clearance** is the smallest distance from the probe path to an atom
  center minus both radii (RDKit van der Waals radius and probe radius).
  **nearest** is that limiting atom, **distance_A** its center distance,
  **contacts** the number of negative clearances. For E2 the probe moves
  along the Cβ–H extension from 4 to 2 Å from H, excluding Cβ and H. For
  carbonyls it moves from 4 to 2.5 Å from C, excluding C and O. Compare
  paths at the same radius. Overlap is a steric warning, not a barrier.

### Two imposed models

Comparison supports an acyclic alpha-alkoxy aldehyde
`O=CH–CH(OR)–alkyl` with a specified alpha stereocenter and sp³ carbon on
the far side of the ether oxygen. Starting from the lowest sampled geometry,
rotate O=C–Cα–OR to ±90° for polar Felkin–Anh or 0° for a hypothetical
five-membered chelate. Inspect both faces of each pose. **oxygen_gap_A**
is the O···O distance. **Offsets** are angles between the approach vector
and each alpha substituent projected perpendicular to the C–Cα axis.

The polar match approaches approximately anti to Cα–OR (offset >150°)
on the H side rather than the alkyl side. The chelation match assumes
syn oxygens and attack closer in projection to H than alkyl. These are
conditional model matches, independent of the clearance calculation.
The poses are unrelaxed, with no metal or solvent. They do not establish
binding, select a mechanism or predict a yield, rate or major product.

## Installed dashboard check

Repeat from outside the checkout in each clean wheel and source-install
environment, with its own notebook kernel and dashboard dependencies.

1. Confirm `organic_chemistry_toolkit.__file__` points into that environment.
   Run the notebook example above, then open the installed dashboard.
2. Open the approach tab, load and run all five examples, and check the
   observations above. Edit the last example to reverse the stereocenter;
   the old output should clear and the next run should reverse the faces.
3. Open the substrate drawing control. Verify a real editable canvas,
   draw bromoethane and transfer it to Substrate. Select acyclic E2 and
   run. Confirm beta 0 for `CCBr` (beta 2 if serialized as `BrCC`).
4. Send the structure to Workspace, confirm the canvas contains it,
   save it, and recall it in the approach tab. A fallback text field
   alone fails this check.
5. Enter `CC(OC)C=O` in comparison mode. Verify an explicit stereo request
   replaces the previous result.
