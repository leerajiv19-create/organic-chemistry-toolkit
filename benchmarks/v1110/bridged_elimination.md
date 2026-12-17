# Direct elimination on a norbornane cage

Checked `51DWF16ex3` and its key, page 4 Q2e (CU3451 archive, Fall
2016; the cover says CHEM 3351). The uninterrupted front bridge crosses
the rear bond. Reading Br down on the lower right gives the [3e input](f16_key.csv)
`Br[C@H]1C[C@H]2CC[C@@H]1C2`. The drawn base and solvent are sodium
tert-butoxide and tert-butanol. The key places the double bond on the
right, between the two non-bridgehead carbons: `C1=C[C@H]2CC[C@@H]1C2`.
Both bridgeheads retain their spatial configuration. The halogen-bearing
center becomes planar; the product is achiral. The bundled SMILES verifier
gave C7H11Br → C7H10, consistent with loss of HBr equivalents.

Bruice, *Organic Chemistry*, 8th ed., problem 8.108 (PDF p. 416) addresses
bridgehead strain. The other β carbon is a bridgehead: a double bond there
would force poor p-orbital alignment in this small cage. Exclude it as a
stable product under these conditions. This is a local use of Bredt's rule,
not a prohibition on all bridgehead alkenes. Section 9.10, p. 423, describes
the anti preference in E2 and the less favorable syn possibility. These
are textbook cross-checks, not additional scored answers.

RDKit embedding (explicit H, seed 42), followed by MMFF optimization,
gave Br–Cα–Cβ–H torsions of +7.6° and −114.0° at the methylene. Inverting
only Cα gave −3.6° and +118.2°. Neither is an anti pair. The cage permits
near-syn alignment, but ground-state geometry cannot establish base access,
a concerted mechanism, a rate or a major product. The exam supplies a
product, not mechanistic evidence.

`_bridged_products` returns the conditional direct-elimination candidate
for fully specified, otherwise unsubstituted 2-chloro-, 2-bromo- or
2-iodonorbornane. The opposite face, mirror and other leaving groups are
structural controls, not additional experimental outcomes. No assignment
for missing stereo, incompatible bridgeheads, bridgehead or short-bridge
halides, isotopic labels, substituted cages, fused rings or larger cages.
`tests/test_bridged_elimination.py`: 16 passed against source. The raw
`dehydrohalogenation` template produced both the key and a bridgehead
alkene; use the helper as an exact allow-list before reporting candidates.
No preference or ordinary anti-E2 explanation is justified.
