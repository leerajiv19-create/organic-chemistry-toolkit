# Boulder Q2 stereo and preference checks

Bruice, *Organic Chemistry*, 8th ed., printed pages (local PDF page = print + 35).
RDKit CIP assignments below use [the transcribed key](exam_key.csv).
Retest sources refer to `benchmarks/textbooks/`. The new executable
controls in `tests/test_reaction_rows.py` check selected transformations,
not entire numbered textbook problems.

- **13c** — §§6.8, 6.13, pp. 251–253, 271. Syn addition and oxidation give
  terminal CH₂OH. Only C2 becomes stereogenic; retain C3. The key contains
  (2R,3S) and (2S,3S), diastereomers with no established face preference.
  Retest `chapters19_21.py:21–23` (S195 19.8): connectivity only, no prior
  center. The pilot itself must check both configurations.
- **13d** — §6.7, pp. 248–249, first example matches this HBr reaction:
  a 1,2-hydride shift from C3 to C2 gives a tertiary cation. Favor
  2-bromo-2-methylbutane; direct 2-bromo-3-methylbutane is minor.
  Retest `phase3_paths.py:10–13`: S189 19.1 depicts direct capture with
  **HCl**, the supplemental shift tests possibility, and peroxide HBr
  follows a radical pathway. Do not generalize this ranking to those cases.
- **14b/c** — §16.8, pp. 760–764. Methylamine gives an imine (N lone pair
  lowest priority); the key draws E, without establishing exclusivity.
  Dimethylamine gives an enamine by α-deprotonation; the key includes E
  and Z without ranking. Retest `chapters25_27.py:36,79` (S258 25.8,
  butanal E-imine; S274 26.11, identical substituents preclude enamine E/Z)
  and `chapters28_30.py:115–116` (S326 30.5, Z-imine). Guided inclusion
  is distinct from preference; unspecified geometry is not an exact match.
