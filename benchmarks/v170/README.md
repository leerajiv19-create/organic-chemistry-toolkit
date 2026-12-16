# 1.7.0 validation

## Experimental NMR assignments

Run `python -X utf8 benchmarks/v170/nmr_reference.py` with each version
installed. Compare the frozen [1.6.1](nmr-1.6.1.csv) and [1.7.0](nmr-1.7.0.csv)
rows by nucleus, SMILES and atom. Input SMILES and zero-based
atom indices are supplied. One site represents each selected symmetry class.
Reference: [Gottlieb, Kotlyar and Nudelman, J. Org. Chem. 1997, 62, 7512–7515](https://doi.org/10.1021/jo971176v),
Tables 1 and 2, CDCl₃ column. These are **assignments**, not raw spectra.

| Measure, 20 compounds | 1.6.1 | 1.7.0 |
|---|---:|---:|
| Nonexchangeable ¹H inside estimated range | 24/28 | 28/28 |
| ¹H multiplicity | 27/28 | 28/28 |
| Mean absolute ¹H midpoint error (ppm) | 0.321 | 0.153 |
| ¹³C inside estimated range | 37/38 | 38/38 |
| Mean absolute ¹³C midpoint error (ppm) | 7.244 | 6.804 |

The development set informed the rules. Broad ranges can contain a peak
while giving a poor midpoint. The comparison excludes exchangeable protons,
unresolved aromatic envelopes and coupling magnitudes. It does not measure
blind accuracy, second-order effects, solvent dependence or image recognition.

## Synthesis

`tests/test_solvent_capture.py` checks site choice, alternative products,
charge and electron bookkeeping, and E/Z controls. In 1.6.1 the Br₂/methanol
example returned dibromides. The updated model includes both anti haloether
faces and competing halide capture. The bromoether example in the README
changed from no route to exact replay from E stock. This is a one-step
development example; carbon tracing correctly rejects alkene-only provenance.

The original autonomous panel retained 15/19 exact targets (57 displayed
routes replayed) and the challenge retained 15/15 (39 replayed). The
[permanent Chemistry Steps panel](../chemistry_steps/README.md) retained
13/13 forward, 37/41 strict reverse, 65/65 profile connectivity, 100/103
template, 53/55 sequence, 17/19 stereo, 3/3 negative and 21/21 supplemental
matches. All 138 displayed stock plans replayed (573 steps); 20 coverage
probes lack templates. Targets 1, 5 and 6 require additional final stereo.
Target 3 remains unresolved at both junctions. A supported precursor and
replay of the supplied tail are not a complete autonomous route.

Offline course panels: CHMB41 47/47, CHMB42 65/68, CHMC42 48/48. The two
positive-only IR ambiguities and Tutorial 1 aromaticity discrepancy remain.
The two separately inspected IR absence checks pass. All twelve active
textbook panels retained their matches; coverage is not an exam score.
