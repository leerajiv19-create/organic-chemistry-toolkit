# V1.10 strict endpoint valence trace

From the repository root run `& "$HOME/.venv-synthesis/Scripts/python.exe" -B benchmarks/v1100/valence.py`.
Append endpoint numbers to restrict the run. `--baseline` restores the three
old reverse SMARTS in memory only. The diagnostic imports local `src`, calls the
Chemistry Steps runner's `evaluate` on page 0's six `?8` endpoints (500 nodes,
stock only, default exact stereo), and records RDKit log events with the
calling template. Counts are warning events, including repeated matches, not
distinct substrates or failed routes. No benchmark CSV is written.

## Baseline

RDKit 2026.09.2 emitted 212 carbon valence 5 warnings at
`planning._syn_groups_scored` during `reactions.retrosynthesis` reverse
candidate sanitization. The invalid groups are discarded before forward checks.

| Endpoint | Found | Expanded | Limited | Warnings |
|---|---|---:|---|---:|
| 1 | no | 363 | yes | 0 |
| 2 | yes | 500 | yes | 124 |
| 3 | no | 307 | yes | 23 |
| 4 | yes | 363 | yes | 65 |
| 5 | no | 8 | no | 0 |
| 6 | no | 66 | no | 0 |

The per-rule rerun attributed 94 warnings each to Lindlar and dissolving
metal (62 each on endpoint 2, 32 each on 4). Failed atom maps 2 or 3 had
bond orders 3 + 1 + 1. Reverse Michael accounted for the other 24 (23 on
endpoint 3, one on 4 from `CC(=O)CCC(C)(C=O)O[Si](C)(C)C`). Map 5 had
bond orders 2 + 1 + 1 + 1. These three templates account for all events.

**In-memory trial: 212 → 0 warnings.** All six found flags, expansion counts
and limit flags matched the table. Only 2 and 4 were found. This check did
not compare complete route sets or rerun the 13-page panel. The checkout
was under concurrent development; rerun on the integrated tree.

## Integrated reverse patterns and controls

Only the left sides of the listed `_RETRO_TEMPLATES` in `reactions.py` changed.
Test raw matches as well as retained exact forward checks: inspecting the
returned cuts alone misses discarded invalid products.

* Lines 341 and 347, Lindlar and dissolving metal reductions: use
  `[CH;!r3;!r4;!r5;!r6;!r7:2]=[CH:3]` between the existing directional bonds.
  Both alkyne carbons must have room for the triple bond. With the carbon
  neighbors already required, each alkene carbon must bear one H. Per rule,
  `CC(=CC1OCCCO1)c1ccccc1` gave 4 raw matches and `CC(C)=C(C)C` gave 8;
  all failed sanitization. Trial: zero matches for each. Cyclohexene stayed
  excluded. `C/C=C\C` and `C/C=C/C` still gave `CC#CC` with an exact forward
  match only for Lindlar and dissolving metal respectively. The other rule
  gave `stereochemistry_mismatch`; `CC=CC` remained unresolved for both.
* Line 280, Michael addition: replace `[C:4][C:5]` with `[CX4:4][CX4;!H0:5]`.
  Restoring the acceptor double bond frees a bond at beta carbon 4 by breaking
  1–4; only alpha carbon 5 needs to lose H. `C=CCC1(C=O)C=Cc2ccccc2C1CC=O`
  produced two orientations, one invalid; the trial retained the same single
  sanitizable orientation. This alone does not establish a viable route.
  `CC(=O)CCC(C)(C)C=O` likewise went from two raw matches to one, retaining
  one exact forward check. Quaternary **beta** control `CC(=O)CC(C)(C)CC=O`
  retained both exact cuts. Registry 21b `CCOC(=O)C(C(C)=O)C(C)CC=O` retained
  four raw matches and two distinct exact cuts, including `CCOC(=O)CC(C)=O`
   plus `CC=CC=O`.

## Forward-search isotope control

The complete 13-page panel also encountered nine invalid proposals in the
forward search from `CC(C)C#C` with `CC[Mg]Br`. The intermediate
`[2H]C#CC(C)C` has a bonded isotope. The SMARTS hydrogen count includes
that atom, so a template adding implicit hydrogen or a new bond could leave
the explicit deuterium attached as well. The affected implicit-H templates
now require degree one at the terminal carbon. This withholds reaction at
that end rather than guessing the fate of the isotope. Tests on
`[2H]C#CCC#C` verify reaction at the other end and retention of the label.

The integrated rerun on RDKit 2026.09.2 recorded **zero explicit-valence
warnings** across the 13-page Chemistry Steps panel. All 300 case rows,
21 supplemental rows and 138 replay rows (573 steps) matched the run
immediately before the isotope fix.
