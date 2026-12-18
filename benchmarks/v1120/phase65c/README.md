# Mechanism references and first Levy sample

Local copies under `test problems + data/`. PDF page counts include
front matter. The Carey & Sundberg volumes are **different editions**;
use the individual contents rather than cross-volume chapter references.

| Source | PDF pages | Starting points |
| --- | ---: | --- |
| Carey & Sundberg, Advanced Organic Chemistry A: Structure and Mechanisms, 5e | 1,213 | §2.5 stereoselectivity; §7.7 aldol addition and condensation |
| Carey & Sundberg, Advanced Organic Chemistry B: Reactions and Synthesis, 3e | 816 | §2.1.4 intramolecular aldol and Robinson annulation; ch. 5 reductions |
| Daniel E. Levy, Arrow Pushing in Organic Chemistry | 320 | Ch. 4 substitution; separate solutions in Appendix 2 |
| Kenneth A. Savin, Writing Reaction Mechanisms in Organic Chemistry, 3e | 499 | Ch. 2 mechanism construction; ch. 3 nucleophiles and bases; ch. 8 problems |

SHA-256 in table order:

```
ee15c58193cc37aa924cfb92bc90a58245aada503295b68443fdbf03cbd30387
37b1dfef4773c82f7e7dc32c062ca66458875a35155ea310d8c60cf679fe5827
11915dc0b5a90d5e62590d400e3afb79c90868d354e867d2c6af4e614cbe2d90
607d88739e8e5aadd9ad1df27dd8f58e37a6c7ebcf278b925e18a51e8d5b61e2
```

## Levy, printed pages 77–79

Read the drawings manually. Locked 14 forward requests from 6 and 7,
excluding the dependent 7j and 7o; no supplied intermediate structures.
`python freeze.py` reproduced the phase 65 wheel predictions before
opening the answer diagrams on printed pp. 212–217. `python score.py`
checks the hashes and scores independently of the PDFs and wheel.

The frozen screen checked 586 files and excluded seven requests by
substrate connectivity. A second check after locking found that `CI`
(methyl iodide) was shorter than the historical four-character cutoff.
Exclude both 7a and 7e, e.g. `tests/test_choice_rows.py:41`. Preserve the
initial screen unchanged. Future screens should include short substrates.
Do not treat the other questions on those solution pages as unseen.

**Five screened subparts, 0/5 included, 0/5 equal.** No candidates in
these five frozen traces. Score the final organic fragments together,
including charges, ignoring counterions and inorganic byproducts. No
stereo, major-product or arrow-replay credit. These are endpoint checks,
not five complete solutions or estimates of overall accuracy.

| Item | Check against diagram |
| --- | --- |
| 7f | Allylic displacement shifts the double bond. Retain trifluoroacetate as a separate anion. |
| 7g | Butyl attack opens the epoxide, then internal alkoxide displacement forms a five-membered ether. Nine carbons total. |
| 7l | Check the final oxetane with chloromethyl retained, not the initial alkoxide. |
| 7m | Replace the benzylic hydroxyl, retain the aryl methyl ether. Product alone cannot distinguish substitution pathways. |
| 7n | Check the carbon-centered phosphonate anion as drawn, without protonating it. |

These are the book's targets under its teaching assumptions. They do
not demonstrate exclusive experimental selectivity. The other three
books have been indexed only and contribute no scored questions.
