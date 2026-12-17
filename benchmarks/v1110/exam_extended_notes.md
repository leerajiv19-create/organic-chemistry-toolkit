# CHEM 3371 Q2 — extended key

Visually compared the local questions and corresponding `answer.pdf` files:
9 p. 3, 10 p. 4 and 11 p. 4 (one-based). The [CSV](exam_extended_key.csv)
records the printed key, including two disputed structures. `input` is the
first substrate. `;` separates structures required for a racemate, and `.`
joins coproducts or ions within one answer. These are reference data, not
prediction results.

## Discrepancies affecting scoring

- **9e — disputed bridge.** Furan reacts with `N#C/C=C(\C#N)C` (Z, both
  nitriles on the same side). The key draws an unlabeled bridge vertex,
  literally CH₂, giving C10H10N2 instead of the combined C9H8N2O.
  The atom-balanced interpretation retains the furan oxygen. Keeping both
  nitriles cis and endo, opposite the bridge, gives
  `C[C@@]1(C#N)[C@@H]2C=C[C@@H](O2)[C@@H]1C#N;C[C@]1(C#N)[C@H]2C=C[C@H](O2)[C@H]1C#N`.
  RDKit 3D embedding and MMFF optimization of this pair put both nitrile
  carbons farther from the bridge O than the methyl carbon.
- **10d — disputed chain length.** The substrate has four carbons before
  the OH label. The answer shows only three carbons beyond the benzylic
  alcohol center (C10H14O). Conversion to the bromide, then the Grignard
  reagent, followed by addition to benzaldehyde (`O=Cc1ccccc1`) should
  retain all four, giving C11H16O:
  `CCCC[C@H](O)c1ccccc1;CCCC[C@@H](O)c1ccccc1`.
  Report the two disputed cases separately from chemical prediction errors.
- **11e — unspecified stereo.** The key draws a plain C–OH bond without
  `rac`, matching `exam_transfer.py`. Score that reference for connectivity
  only. Reduction of the ketone under achiral conditions implies
  `C[C@H](O)CCC(=O)O;C[C@@H](O)CCC(=O)O`, an inference rather than
  printed stereochemistry.

## Other readings

- **9a–d:** Excess benzene (`c1ccccc1`) supplies the phenyl group in 9a.
  Symmetric hex-3-yne gives hexan-3-one in 9b. The same diene gives two
  distinct allylic chloride keys: 1,2 addition in 9c and 1,4 in 9d.
  For 9c, both the cold label and explicit irreversible conditions justify
  the kinetic comparison in Bruice §8.13 (course PDF pp. 385–390).
  Protonating one terminus puts positive charge at the internally
  alkylated carbon in a tertiary allylic contributor. Opposite-end
  protonation lacks that contributor. Proximity favors adjacent capture
  without selecting one face. The remaining alkene's stability is a
  different question. The rule leaves 9d, cold alone, terminal substitution
  and tied sites unranked. These are development examples, not new textbook
  coverage.
- **10a–c:** Bromination ortho to methoxy and meta to nitro in 10a.
  The long 10b input includes both methoxy groups; hydrolysis and
  intramolecular condensation give a six-membered cyclic imine. In 10c
  n-propylamine (`CCCN`) replaces aryl F through nitrogen.
- **10e:** The vinyl Br remains on the same side as the left methyl (Z);
  ethoxy replaces the tertiary Br.
- **11a:** The answer shows each product type once. Two ester cleavages
  require two sodium butyrates and one ethylene glycol. The CSV expands
  the earlier transfer reference to preserve stoichiometry and charge.
- **11b:** The up wedge and down dash on the zigzag chain give the meso
  diacid. Both methyls are wedges on the cis anhydride (S,R in CSV order).
  **11c:** The wedge and dash do not define a stereocenter: both ring
  paths are equivalent. Methylation occurs on the carboxylate oxygen.
  **11d:** Both benzyl alcohol and cyclopentanol are required.

RDKit and the `tooluniverse-organic-chemistry` skill's `smiles_verifier.py`
were used to check structures, atom counts and charge. RDKit checked stereo
and mirror pairs separately; formula checks alone cannot assign stereo.
