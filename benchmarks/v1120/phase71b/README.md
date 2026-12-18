# Phase 71b — four worked synthesis checks, zero blind questions

Warren & Wyatt, *Organic Synthesis: The Disconnection Approach*, 2e,
chapter 28, printed pp. 207–210 (local PDF pp. 219–222, one-based).
No prior chapter 28 panel was found in project records. The inspected
examples in chapters 10 and 28 interleave targets with solution cues.
Even cropped diagrams revealed cuts or neighboring analysis. These four
chapter 28 targets are **worked development checks only**. No blind credit.
The predictions were locked before reading the full corresponding schemes.
Diagrams were inspected locally with pypdfium2; no OCR input to the planner.

`replay.py` specifies the same assessor-supplied stock for every target,
chosen before full scheme review. It is a small teaching inventory, not the
authors' starting materials. Autonomous A* search used exact stock, strict
stereo, four total steps, 50 nodes, top five routes, no forward expansion,
no specified intermediates, reaction hints or AI. Only 24 specifies stereo:
cis ring junction, retained in the reference diol. Other unspecified
centers were left unspecified. Target formulas were checked with RDKit;
the skill SMILES verifier checked heavy atom counts.

`screen.json` records the phase67b screen: 614 benchmark/test files, zero
target connectivity hits after removing stereo. This token scan cannot
exclude unrecorded exposure, drawings or programmatically generated cases.

| Target → first reference intermediate | Nodes | Limited | Root proposals | Matching position |
|---|---:|:---:|---:|---|
| 1 → 2 | 50 | yes | 13 | absent |
| 14 → 15 | 50 | yes | 10 | 6 (lactonization) |
| 24 → 25 | 2 | no | 1 | absent |
| 34 → 35 | 45 | no | 9 | absent |

**0/4 complete routes; 1/4 first intermediates anywhere, 0/4 first-ranked.**
`score.py` checks for the exact reference structure among inputs of a
forward-matched root proposal. Positions are table order, not confidence.
For 1 and 34, dehydration of an already cyclic aldol does not recover
the open-chain carbonyl precursor. For 24, ketone oxidation does not
disconnect the acetonide. Search misses under this inventory and budget
do not establish synthetic impossibility. No mechanism or selectivity score.

From the repository root, with the retained `build/phase70-dist` wheel:

```powershell
& $HOME/.venv-synthesis/Scripts/python.exe -B benchmarks/v1120/phase71b/replay.py
& $HOME/.venv-synthesis/Scripts/python.exe -B benchmarks/v1120/phase71b/score.py
```

Replay reproduced `first.json` exactly as parsed. `lock.json` contains the
binary wheel and PDF hashes, RDKit version and LF-normalized SHA-256 hashes
of frozen files. The PDF is needed only for original capture. SHA-256:

- `lock.json`: `1891e0e3eaf4be778076f6cb6980f1b10c9a9979354c5c554125ec145da6b4de`
- Post-review `score.py`: `64a5ebe31b6f290d2c92c894a2212fc08a936129662302d51fa06672c7ea4d2a`
