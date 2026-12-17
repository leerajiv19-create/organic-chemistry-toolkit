# Fall 2015 condition-routing development replay

Replayed `_page(..., reaction_prompt=True)`, `_rows(..., with_hints=True)`
and `_conditions` on all 24 pages of `51DWF15ex1`–`51DWF15ex3`, using
only the papers. Compared in page order with the inventory and reagent /
solvent columns in `f15_inputs.csv`. This is a development retest after
reading the [failure analysis](f15_protocol.md), not a new blind score.

| Paper | Blank rows found | Complete condition tuples | Extra rows |
|---|---:|---:|---:|
| 1 | 1/1 | 1/1 | 0 |
| 2 | 7/7 | 7/7 | 0 |
| 3 | 7/7 | 7/7 | 0 |

The frozen pass had 13 rows and five condition assignments. These counts
do not measure substrate recognition, prediction, or product accuracy.

- Explicit methanol, split solvent lines, sodium methoxide and the
  diiodomethane / zinc–copper couple in ether mapped to existing profiles.
  The Mg/ether and water operations were independently read on consecutive
  lines above the arrow. The sequence requires explicit ordered labels.
- Both peroxide rows had a catalyst prefix and a separate di-tert-butyl
  peroxide drawing. One drawing yielded a blank and a peroxide reading,
  the other two peroxide readings. No contradictory graph was accepted.
  The skill's SMILES verifier confirmed C8H18O2, ten heavy atoms and zero
  formal charge. An unreadable lower line must not imply plain HBr.
- Both potassium rows had separate K labels, an isolated tert-butoxide
  reading plus a blank, and matching bond silhouettes above and below
  the shaft with an OH label below. Whole-solvent MolVec readings disagreed;
  this is a constrained diagram interpretation, not two agreeing molecular
  recognitions. RDKit emitted an oxygen-valence diagnostic during replay.
- The empty frame contained only a compound number. The amine had two
  methyl labels and two diagonal bonds to N–H. Both substrate readings
  matched the supplied stereochemistry by RDKit canonicalization. The other
  recovered row had paired numbers below the drawings; only one of its
  two substrate readings matched, so it still needed review in this check.

Synthetic tests cover filled frames and shown products, incompatible ions,
conflicting graph readings, incomplete stages, missing bonds and unrecognized
conditions. Layout recognition assumes clean horizontal schemes and small,
isolated printed numbers. The diagram checks are orientation-sensitive.

## Integration with substrate reading

The [initial integrated scan](f15_pathways_scan.json) and
[scores](f15_prephenyl_scores.csv) found all 15 rows and conditions, with
14 correct fills, no wrong fills and 8 exact sets. The previously missed
2-4b ring hashes and 3-2b pair of Br glyphs now select two resampling
scales from the pixels before recognition. Require matching structures,
the expected label count for dibromides, and specified stereochemistry.

The remaining 3-5c conflict included a phosphorus reading of an abbreviated
phenyl. Rendering an explicit ring over the label proved unreliable and
was discarded. Instead, a short down-right dashed bond, printed P shape
and separate OCR reading of `Ph` must agree before expanding a single
terminal P token at a specified stereocenter in the first pass. Preserve
the original bond and ligand order. The second reading must independently
contain the phenyl ring and match the full stereochemistry without token
replacement. A second P reading or a stereochemical conflict cannot
authorize filling. These thresholds were developed on the known crop.

The actual dashboard callback for 3-5c transferred the correct molecule,
KOtBu and tert-butanol from the PDF and returned the E alkene. The result
also matched the favored set. The Ph detector did not fire on any of the
39 prior substrate crops. The local OCR and MolVec dependencies are
optional. A missed or contradictory candidate should be reviewed manually.
