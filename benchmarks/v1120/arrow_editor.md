# Phase 18 · Guided curved arrows

These are local teaching controls, not textbook or exam coverage. The editor
uses verified two-electron rows of `generate_mechanism(..., show=False)` and
retains zero-based atom identities across steps, including explicit H. Click
the accepting atom for a new bond, or the midpoint of an existing bond for
an order increase. The exercise checks the **displayed** endpoints, including
multiplicity, in any order within one step. New-bond orientation, charge,
valence and after-state come from the matched ledger; the editor does not
derive an unrestricted pathway or a stereochemical outcome from screen geometry.
Equivalent but differently indexed H atoms may require the representative H.
Radical and surface-only paths are excluded.

| Inputs and path | Manually specified arrows | Expected check |
| --- | --- | --- |
| `CCBr`, `NaOH`, 1 | `3>1; 1-2>2` | Hydroxide attacks as bromide leaves. Charge −1 throughout; `OCC` matches `CCO`, `COC` fails. |
| `CCBr`, `NaOH`, 2 | `1-2>2; 4-0>0-1; 3>4` | Concerted elimination; C–H pair goes to existing C–C bond. |
| `C=CC`, `HBr`, 1 | `4-3>4; 0-1>3`, then `4>1` | Protonation before bromide capture. Missing proton transfer or missing H–Br cleavage blocks advancement; `CC(C)Br` matches. |

`Product` compares the candidate's complete dot-separated product set using
canonical isomeric SMILES, ignoring atom maps. Omit ledger-only balance species
such as `[Br-]` in the substitution. A match is relative to the selected path.

## Reproduction

```powershell
& "$HOME/.venv-synthesis/Scripts/python.exe" -X utf8 -m pytest -q tests/test_arrow_editor.py
```

Local result: **10 passed**. Includes unavailable-anywidget fallback, stale
click rejection, undo, incorrect sources and destinations, changed path and
input invalidation, opposite stereo, and withholding `HBr/ROOR`. An isolated
Chromium check with the actual SVG and renderer and a mock widget transport
produced two quadratic paths. This is separate from the installed notebook gate.

Browser recipe: scope to `.octk-arrow-editor` (default `SMILES` = `CCBr`,
`Reagent` = `NaOH`, `Path` = 1, loaded automatically). Click `[data-site="3"]`,
`[data-site="1"]`, `[data-site="1-2"]`, `[data-site="2"]` in order. Wait for
two `path.octk-flow` and `Arrows` = `3>1; 1-2>2`. Click **Check step** and
wait for `Path complete`. Enter `CCO` in **Product**, blur, click **Compare
product** and expect `Exact product match: CCO`. **Load arrows** restarts after
input edits. For the HBr example use **Next step** after the first successful
check. The text field accepts the same pairs without JavaScript drawing.
