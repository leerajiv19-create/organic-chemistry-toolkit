# Stereo checks for the 1.10 preview

## Elimination candidates

The original Chemistry Steps rows `0:5-I` and `0:6-H` ask for E diaryl
alkenes. These are inferred structures. A prior model showed E/Z drawings
but did not return either as a product. The current model checks the
reacting atoms in Ar–CH₂–CH(X)–Ar: each must be outside a ring and have
an aromatic carbon neighbor. The adjacent CH₂ permits two anti alignments
by rotation. Dehydration through a benzylic cation also allows rotation.
The enumeration assigns the new double bond only.

| Row | Explicit candidates | Preference | Arrow check |
| --- | --- | --- | --- |
| 5-I | E and Z | Unranked | Template only |
| 6-H | E and Z plus substitution | Both E2 paths share the heated model's preference over SN2 | E2 to each geometry and SN2 replayed |

The unchanged benchmark compares candidate products, never the illustrative
`geometry_options`. Inclusion is not evidence for an E:Z ratio or for a
unique major product. See `tests/test_diaryl_elimination.py` for controls.

## Search after specifying additional stereo

Run `python benchmarks/v1100/explicit_stereo.py` with the toolkit installed.
This uses the three more specific products previously saved in
`benchmarks/chemistry_steps/variants-1.6.0-preview.csv`. It gives strict
search those structures, the original stock and the original budgets, then
replays each displayed plan with the existing stock audit.

| Endpoint | Routes replayed | Steps | Limited |
| --- | ---: | ---: | --- |
| 1 | 5 | 36 | yes |
| 5 | 5 | 32 | no |
| 6 | 5 | 35 | no |

These targets were selected by an earlier model. They carry additional
stereo labels, not necessarily complete configurations or experimentally
established assignments. This sensitivity check does not replace the
original three misses. See [problem 3](third.md) for the separate
connectivity and reaction-scope issue.
