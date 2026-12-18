# Phase 69b · Carruthers & Coldham, Modern Methods of Organic Synthesis, 4e

Chapter 6, printed pp. 402–403: **6.6** was the only hidden forward
endpoint among 6.1–6.8. Questions 1, 3, 5, 7 and 8 supply targets;
2 and 4 show products and ask about the pathway. Excluded 9–10 and
all of p. 484 because of earlier exposure. No answer page was opened
for this panel until after the freeze. Checked the key on p. 483 only.

The p. 403 input is `OCCC(=C)CO` (C5H10O2), Ag2CO3 on celite, benzene,
80 °C as an approximation to reflux. Phase 67b's connectivity screen
found no match in 606 benchmark/test files, including short SMILES
tokens (2–199 characters). This heuristic cannot exclude all prior
exposure. `screen.json` records the snapshot. Book, wheel, helper and
prediction hashes are in `lock.json`; its LF-normalized SHA-256 is
`dea515c5f652e378e33862ab59939649bf29656e51ef3bce4ec726e73eab7a5e`.

The single expected group is `("C=C1CCOC1=O",)` (C5H6O2). The diagram
places the exocyclic methylene next to the lactone carbonyl. Oxidizing
the allylic end first allows intramolecular hemiacetal formation and
further oxidation to this five-membered ester. No stereocentre or E/Z
choice exists. The scorer preserves group membership and multiplicity.

Phase 68 wheel and initial post-key source: unsupported reagent,
candidate and favored groups both `[]`. Inclusion **0/1**, exact set
**0/1**, sole favored match **0/1** (diagnostic only; no ranking asked).
Stereo N/A. No mechanism, route, yield or intermediate credit.

Phase 70 post-key: **1/1** inclusion, **0/1** exact set, **1/1**
sole favored diagnostic. The alternate lactone from oxidation of the
non-allylic end is retained. See pp. 386–387 for the relative reactivity
and lactol pathway. No new blind credit for this replay.

Run with RDKit from this directory:

- `python -B score.py` verifies the lock and scores the frozen predictions.
- `python -B freeze.py` replays the local `build/phase68-dist` wheel
  (verified byte-for-byte against the extracted files). Do not refreeze.
- `python -B development.py` scores the current source separately.
