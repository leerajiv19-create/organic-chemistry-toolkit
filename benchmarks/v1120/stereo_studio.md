# Phase 17 · Stereo studio

Local development controls, not additional textbook coverage. Run from the repository root:

```powershell
& "$HOME/.venv-synthesis/Scripts/python.exe" -X utf8 -m pytest -q tests/test_stereo_studio.py
```

12 focused tests passed. The diagram references are the toolkit Haworth projection,
the recorded Fischer orientations and the independent geometric checks below;
no external course diagram or measured energy was used.

| Exercise | Editable example and expected result |
| --- | --- |
| Newman rotation | `CCCC`, `0 1 2 3`, **Update stereo** → `180° · anti`. Set **Angle (°)** to `60` → `60° · gauche`. Looking from 1 to 2, atom 0 points right and 3 moves clockwise for a positive torsion. |
| Fischer orientation | `N[C@@H](C)C(=O)O`, `3 1 2`, **Update stereo** → `Top to bottom: 3 → 1 → 2`, COOH above and NH₂ left. **Rotate Fischer 180°** → `2 → 1 → 3`, CH₃ above and NH₂ right. Both swaps together preserve configuration. Blank backbone selects a chain; supply its indices to rotate. |
| Haworth and chair | `D-glucose`, `alpha`, `4C1` → `C1: down axial`. Click `beta` → `C1: up equatorial` (all five groups equatorial). Click `1C4` → `C1: up axial` (all five axial). |
| Chair flip | `CC1CCCCC1`, 32 attempts → **Update stereo** → `Opposite chairs`. Methyl #0 changes equatorial to axial on the same face; local MMFF94 gap 1.37 kcal/mol. |
| Conformation analysis | `CCCC`, 32 attempts, 298.15 K, 0.4 Å → **Update stereo** → `Retained conformers:`. Locally three retained, relative energies 0, 0.782 and 0.782 kcal/mol. Sample size, IDs and energies can vary by RDKit version. |

The Newman screen normal points toward the observer. Rebuilding both centers of
`F[C@H](Cl)[C@@H](Br)I` from the displayed vectors at −60°, 0°, 60° and 180°
recovers the input stereoisomer. The test checks signed rotation as well as
handedness: an unsigned angle alone would miss a reflected drawing. The
studio uses its own screen basis rather than the existing public Newman plot.
Indices refer to the input graph followed by added H atoms. Labels abbreviate
the attached atom; the fixed torsion is not reoptimized.

The sugar tests check drawn bond endpoints and directions against explicit
face lists and the existing Haworth drawing. D-mannose and D-galactose
differ from D-glucose at C2 and C4 respectively. L-glucose reverses all faces
at fixed anomer. The C5 hydroxyl becomes ring oxygen; the C5 group tracked
in the ring is CH₂OH. The 4C1 and 1C4 diagrams are schematic, with no
stability prediction. A separate local Agg render checked all 64 combinations
of aldohexose, series, anomer and chair for overlapping text within each panel.

The 3D exercises require a connected, stereochemically specified input where
stereo is possible. The sampled chair comparison requires an isolated saturated
six-carbon ring and opposite sampled puckers; added H indices are omitted
because equivalent H atoms need not correspond across embeddings. The sampled
gap is not a barrier. Conformer weights omit solvent, entropy and degeneracy
corrections. Tests exercise inline widget callbacks; installed browser validation
is separate.
