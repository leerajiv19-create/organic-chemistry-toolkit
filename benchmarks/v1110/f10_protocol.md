# Fall 2010 independent evaluation

Run `python benchmarks/v1110/blind_f10.py` before opening any keys. Use
all pages of the four HY papers, no preview selection, corrections or
manual crops. Simulate confirming every parseable Worked exam answers
draft. Freeze row drafts, outputs, review counts and source hashes.
Compare to the original archive hashes. Keep the first file immutable.

Use the [Fall 2014](f14_protocol.md) independent forward-product rules:
include misses and unsupported chemistry, require exact input identity
and conditions for credit, separate inclusion, full and displayed sets
and preference. Inventory other tasks separately. Report false detections
and unresolved cases. No page counts or review labels are exam grades.

## First run, 17 December 2026

Frozen SHA-256 `142a8677616f475377a8db206dab9f06b1760cd7ca66e742826e433a60cbca3f`.
`python benchmarks/v1110/f10_score.py` checks the frozen file, eight
archive hashes and the manually reviewed row mapping. It stops for new
fills or layouts that need another review. See [exams 1–2](f10_review12.md)
and [exam 3](f10_review3.md).

| Paper | Independent blanks | On-target rows | Correct substrates | Complete inputs | Exact product sets |
|---|---:|---:|---:|---:|---:|
| 1 | 3 | 0 | 0 | 0 | 0 |
| 2 | 4 | 3 | 2 | 0 | 0 |
| 3 | 7 | 1 | 0 | 0 | 0 |
| 4 | 5 | 4 | 2 | 1 | 1 |
| Total | 19 | 8 | 4 | 1 | 1 |

On 57 pages the scanner returned 90 review entries and one calculation.
Eleven independent product blanks were missed; four detected substrates
were withheld, zero filled incorrectly. Two extra rows were off-target.
Inclusion, full sets and displayed sets each scored 1/19. No favored
sets were returned. Multiple choice, auxiliary mechanism instructions,
and relative amounts are separate from product identity.

Exam 4: p4 Q3a asks for a proton-transfer equation including both products
and was missed. On p5 rows 1–4 correspond to 4a,c,e,g. The first substrate
is correct but HCl with heating was not transferred. The second captured
both alcohol enantiomers and replayed hydroboration; the requested equal
amounts explanation was missing. Substrates and conditions were withheld
for epoxidation/opening and cuprate opening. Other tasks include reverse
inputs 4b,d,f, multiple choice, physical properties, acid/base analysis,
mechanisms, stability, energy diagrams, synthesis, functional groups,
chirality, isomer relationships, oxidation, chemical tests, chairs and spectra.

## After review (development only)

`--current` reruns all papers. The reader now checks the repeat count of a
condensed terminal alkene at two scales and can confirm a repeated ozone
solvent label against an independently read row on the same page. Each
workup is read separately. Exam 2 Q6A–C now give the three exact cleavage
sets. The replay therefore reached 4/19 exact sets, with five correct
substrates and the same eight detections. Exam 4 Q4c gains a conditional
mirror-symmetry explanation. These
papers have now been seen; subsequent scores are not independent.

The subsequent boxed-row replay recognized all six exam 3 Q5 substrates
and conditions, including both temperatures. Total: 14/19 on target,
two off-target, 11 correct substrates, zero wrong fills and 10/19 exact
full and displayed sets. C, E and F retain competing mechanisms without
a major assignment. Separately, exam 3 Q11 now produces four proton
environments and a schematic plot. Exam 3 Q10 and exam 4 Q14 still need
manual transcription of spectral evidence.
