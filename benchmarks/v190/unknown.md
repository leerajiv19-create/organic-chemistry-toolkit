# Offline unknown review — local V1.9.0

Run from the repository root in the test environment:

```console
python -X utf8 -m pytest -q -o pythonpath=src tests/test_unknown_review.py tests/test_spectral_evidence.py
```

2026-12-16: 24 passed (5 review checks and 19 existing evidence checks).
These are constructed examples and regression checks, not experimental
identifications or additional textbook coverage.

| Constructed observation | Expected and checked |
| --- | --- |
| C3H8O, partial 13C 65 ppm, DEPT-135 negative | Propan-1-ol and methoxyethane tie; propan-2-ol ranks third. Even at `top=1`, report the tie and suggest checking O–H by IR. |
| Propan-1-ol vs methoxyethane, partial 1H 3.5 ppm (2 H, splitting unknown) and 1.1 ppm (3 H, t) | Initial tie. The proposed COSY link from H peak 1 to 2 is vicinal only in the ether under these assignments. Adding it makes the ether sole leader. |
| Ethyl acetate, entered 1H/13C, COSY, HSQC, HMBC, IR 1735 cm⁻¹ and neutral 88.05243 Da | Report shifts, integration, splitting, numbered links, possible ester band and signed mass error. Single-candidate explanation only. |
| Propan-1-ol with incompatible mass, IR and incomplete carbon list treated as complete | Retain mass, unassigned band, explicitly absent broad O–H and missing peak issues. Separate formula rejection yields an empty table. |
| Opposite configurations of butan-2-ol, IR 3400 cm⁻¹ | Tie; suggest comparison with standards in a chiral separation. |

`_review(result)` reads the existing solver output. Keep `result["note"]`
visible alongside the table (also in `table.attrs["note"]`), especially the
complete/partial NMR assumption. Rank uses the returned penalties, with equal
penalties sharing the first occupied rank. Only displayed candidates have
assignment rows. Follow-ups compare the first leader with up to three other
tied leaders, or the displayed runner-up. Hidden leaders can be compared by
structure but lack assigned peak numbers. New modalities take priority over
rechecks. These comparisons are illustrative, not an optimal experiment plan.

Cross-peak suggestions use one assignment and the solver's graph-distance
rules. Overlap, exchange, incomplete peak lists, alternative assignments and
weak coupling can change the interpretation. Neither missing cross-peaks nor
unreported IR bands establish absence. A low penalty is relative to the
searched structures; generated sets have formula-specific limits and omit
stereoisomer enumeration.
