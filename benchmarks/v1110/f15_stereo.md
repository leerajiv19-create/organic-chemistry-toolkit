# F15 stereochemistry: supplied-input checks

Checked the original key diagrams for exam 2 p. 3 and exam 3 p. 8. These
are post-key checks of the mapped reaction rows, not new blind scores.

| Case | Supplied input | Expected and observed at the variant helper |
| --- | --- | --- |
| 2-2e | `CC1=CCCCC1`, HBr/ROOR | Four distinct C7H13Br products: cis and trans 1-bromo-2-methylcyclohexane, each with its mirror. |
| 3-5c | `C[C@@H](F)[C@@H](Br)c1ccccc1`, KOtBu in tBuOH | One C9H9F product, `F/C(C)=C/c1ccccc1` (E). Followed the three-carbon side chain drawn in both structures despite the “butane” wording. |

Br radical addition leaves the more substituted radical in 2-2e. H transfer
is a separate step; both relative configurations are candidates. Independent
RDKit stereoisomer enumeration of `CC1C(Br)CCCC1` gave the same four structures.
Only newly stereogenic alkene endpoints vary. The scope is a single neutral
hydrocarbon ring with one endocyclic double bond.

For 3-5c the sole beta H must be anti to Br. As an independent spatial check,
RDKit `AddHs` and `EmbedMolecule` (seed 42) followed by `SetDihedralDeg`
to set H–C–C–Br to 180° gave F–C–C–Ph torsions of −176° for the supplied
substrate and −175° for its mirror. Inverting only the F-bearing or Br-bearing
center gave +64° or −66°, respectively. Thus the retained groups project
to opposite sides for both mirrors and the same side for either epimer (Z).
These are rotated substrate conformers, not transition-state calculations.
The helper uses local neighbor parity, independent of CIP priorities. It
requires two specified acyclic centers and does not resolve E1 or CH2 donors.

`python -m pytest -q tests/test_exam_stereo_variants.py`: 16 passed.
Checks include reordered inputs, changed priorities, a sulfonate leaving
group, remote stereo and unsupported cases. No isomer ranking is inferred.
