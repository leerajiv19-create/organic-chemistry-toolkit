# Stereo studio · phase 39

Open **Stereo studio**, choose **Exercise**, edit **SMILES** or use the
structure picker, then press **Update stereo**. Use one connected structure.
Count atoms from zero in input order, including branches. The examples below
use the typed SMILES order; check indices again if you redraw the structure.

## Meso recognition

Try `C[C@H](O)[C@H](O)C`. The two centers have opposite configurations,
but the decisive test is whether the **whole structure** matches its mirror.
The program reverses tetrahedral tags together while preserving double-bond
geometry and isotopes. Atom-map numbers are tracking labels, not substituent
differences. Replacing the final methyl with an ethyl breaks the symmetry.

`meso_check` keeps its three possible answers. `False` means not meso;
even a molecule with no stereocenters can return `False`. `None` means
unresolved. The studio identifies unassigned sites so you can correct them.
Relative/mixed stereo groups and disconnected inputs cannot establish one
absolute structure. The model requires at least two R/S centers and covers
RDKit-perceived tetrahedral and ordinary alkene stereo. It does not test
conformational or axial chirality.

```python
from organic_chemistry_toolkit import meso_check

assert meso_check("C[C@H](O)[C@H](O)C") is True
assert meso_check("C[C@H](O)[C@H](O)CC") is False
assert meso_check("C[C@H](O)C(O)C") is None
assert meso_check("C[C@H](O)C=C[C@H](O)C") is None  # missing E/Z
```

## Newman accessibility

Start with `CCCC`. **a b c d** = `0 1 2 3` means look from atom 1 toward
atom 2 and compare 0 with 3. Choose four consecutive bonded atoms across
a non-ring single bond between sp³ carbons. Added H indices follow the
input atoms. Specify all possible stereo before generating 3D structures.

* **Angle (°)** sets the drawing from −180 to 180; positive is clockwise.
  The drawing stays at that angle. Changing the slider reruns the comparison.
* **Attempts** (2–200, default 32) controls independent 3D embeddings.
  Converged MMFF94 minima, or UFF when needed, supply the comparison.
* **Within (°)** (1–60, default 15) is the allowed deviation on either
  side. A value of −179° is only 2° from +179°.

Try 180° (anti), 60° (gauche) and 0° (eclipsed). For butane, expect matches
near anti and gauche but usually none near 0°. A match reports the lowest
energy in the window relative to the lowest sampled energy. A miss reports
the closest angle. A missing minimum does not exclude a transient reactive
geometry. This check gives neither a rotation barrier nor a population.

## Carbonyl faces

**C=O carbon** is the carbonyl carbon index, not the oxygen. Compare
hydride delivery from opposite sides followed by protonation. The two
alcohol SMILES describe possible configurations. For supported acyclic
ketones, incoming H has priority 4 and points toward you, so clockwise
Re attack gives S, and Si attack gives R. Do not transfer this shortcut
to additions with different priorities.

| SMILES | C=O carbon | What to look for |
| --- | ---: | --- |
| `CC(C)=O` | 1 | Homotopic: identical alcohol. |
| `CCC(C)=O` | 2 | Enantiotopic: mirror products; no preference in achiral conditions. |
| `C[C@H](F)C(=O)CC` | 3 | Diastereotopic: the existing center stays in place; both products are unranked. |
| `O=C1CCC(C(C)(C)C)CC1` | 1 | Diastereotopic: compare cis and trans with the tert-butyl group equatorial. |

**NaBH₄ in methanol, ordinary conditions** is off by default. For the final
example only, checking it enables the existing anchored-chair model: axial
approach by small hydride can reduce torsional strain and give equatorial
OH, qualitatively favoring trans-1,4. Equivalent ring paths call for relative
cis/trans labels. The model gives no ratio. Other supported 4-alkyl chairs
remain unranked. The acyclic exercise accepts a single saturated dialkyl
ketone, optionally halogenated; it does not model chelation or catalysts.

## Local checks and installed browser gate

```powershell
& "$HOME/.venv-synthesis/Scripts/python.exe" -B -X utf8 -m pytest -p no:cacheprovider -o pythonpath=src -q tests/test_stereo_analysis.py tests/test_stereo_studio.py tests/test_stereo_spectra.py
```

For the installed browser gate, after the existing **Stereo studio** checks,
use `dropdown("Exercise").select_option(label=...)` and `click("Update stereo")`
for each row. Wait for visible status text and verify edits clear stale results.

| Exercise | Default status contains | Edit and verify |
| --- | --- | --- |
| Meso recognition | `Meso. Mirror matches` | Enter `CC(O)C(O)C`, update → `Unresolved` and `atom #1`. |
| Newman accessibility | `Sampled minimum within` and a Newman image | Set Angle to 0 → `No sampled minimum` and a redrawn image. |
| Carbonyl faces | `Diastereotopic faces` and `Re → S at #3` | Enter the tert-butyl example, carbon 1, update → `unranked`; check NaBH₄ and update → `Qualitative preference: trans-1,4`. |

These are local exercise controls, not textbook coverage or experimental data.
