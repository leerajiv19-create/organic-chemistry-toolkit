# N-methyl aldimines: steric tendency versus product assignment

**E is a defensible steric prediction for the neutral imine, not an established
major or exclusive product.** For butanal plus methylamine under catalytic acid,
retain both geometries of CH₃CH₂CH₂CH=NCH₃. Propyl outranks H and methyl
outranks the nitrogen lone pair. E places propyl and N-methyl opposite each
other across C=N, reducing crowding relative to Z.

## Local evidence (PDF pages counted from 1)

- Bruice, *Organic Chemistry*, 8th ed., §16.8, printed pp. 760–762
  (PDF 795–797): primary amine addition, dehydration, pH dependence and
  reversibility. Problem 31, printed pp. 762–763 (PDF 797–798), establishes
  imine E/Z nomenclature and lone-pair priority, not a product preference.
- CHMB42, *Lecture 7,8*, printed slides 31 and 34 (PDF 38 and 41):
  acid catalysis, water removal and aqueous hydrolysis. Neither source
  establishes an E/Z ratio for this condensation.

## Independent geometry check

For ethanal through hexanal (straight chains), RDKit 2026.09.3 sampled 32
conformers per neutral N-methyl imine geometry (explicit H, seed 42, MMFF94).
In the lowest converged conformer of each set, the distance from the aldehyde
α-carbon to the N-methyl carbon was 3.72 Å for E versus 2.91–2.92 Å for Z
(butanal: 3.72 versus 2.92 Å). E had lower model energy in each pair.
These isolated-molecule minima illustrate crowding; they do not model
protonation, solvent, reaction rates or solution free energies. Avoid assigning
exact stereo from the reagents alone or extending this inference to ketimines
or other N-substituents.
