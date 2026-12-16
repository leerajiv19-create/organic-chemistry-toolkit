# V1.9.0 local experimental IR and MS panel

Run `python benchmarks/v190/experimental.py` from the checkout with RDKit,
NumPy, SciPy and pandas. The script imports `src`, works offline and prints
per-record comparisons and totals. Inputs are private local files in
`test problems + data/Spectra/`; new downloads are in `v190-experimental/`
below that directory. No source spectra belong in the package.

## IR: positions, not assignments

| Source | Traces returning bands | ≥1 match | Matched / predicted | Matched / picked | Matches at ±10 cm⁻¹ |
|---|---:|---:|---:|---:|---:|
| Alberts et al. | 12/12 | 12 | 75/140 | 75/212 | 54 |
| Melle et al. | 9/9 | 8 | 39/74 | 39/91 | 21 |
| NIST ethanol gas | 1/1 | 1 | 4/14 | 4/6 | 0 |
| Total | 22/22 | 21 | 118/228 | 118/309 | 75 |

Primary window **±25 cm⁻¹**. Use toolkit overlay centres inside each measured
range and one-to-one matching (maximum count then minimum total distance).
Pick maxima in absorbance or inverted %T with prominence ≥5% of each trace's
full signal range, as in the JCAMP reader. Matched-only mean absolute
distance 8.86 cm⁻¹ is truncated by the window. The tighter column recomputes
matches. No assignment, intensity or line-shape credit. Coincidences are
possible, particularly in crowded fingerprint regions. Broad bands, gas
versus condensed phase, solvent and peak picking affect the comparison.
Hexafluorobenzene had no matches despite three candidate centres.

- [Alberts, Ficarra, Grigglestone, Hartrampf & Laino, Zenodo v2](https://doi.org/10.5281/zenodo.18785306),
  CDLA-Permissive-1.0, `experimental_data.tar`: use all 12 `pure_ir_spectra`
  CSVs with supplied `reference.csv` component SMILES, including IBM_24 and
  IBM_33 labelled MeCN. Exclude 29 mixture IR traces. No solvent subtraction.
- [Melle, Nguyen, Lopez & Schwalbe-Koda, Zenodo v1](https://doi.org/10.5281/zenodo.19637299),
  CC BY 4.0, `experimental-ir.zip`: eight full-name ATR files plus C6F6.
  `ATR` in the script records manual structures inferred from filenames,
  assuming 1,4-bis(trifluoromethyl)benzene and bis(2,2,2-trifluoroethyl)
  ether. Exclude nine mixtures and eleven abbreviated filenames with no
  independently established mapping. Both archives checked against Zenodo MD5.
- Existing `ethanol-IR.jdx`: NIST WebBook, CAS 64-17-5, Sadtler under EPA
  contract, MSDC-IR. Existing `ethanol-Mass.jdx`: NIST MSDC 118507.
  Both use `CCO`; retain local copyright notices.

## Positive EI: nominal m/z

`PubChem numeric peaks.csv` (local PUG-View extraction) supplied **50 distinct
JP accessions** from MoNA GC-MS EI-B summaries. These five-peak summaries
were used for selection and InChIKey checks only. No duplicate HMDB summaries,
CI, generic GC-MS or derivative assumptions enter the scores. Retrieve
each full [MassBank record at the pinned revision](https://github.com/MassBank/MassBank-data/tree/a35b0885ace0b48a497650695c31893d10a3b032/Fac_Eng_Univ_Tokyo)
as `MSBNK-Fac_Eng_Univ_Tokyo-JPxxxxxx.txt`, stored locally as `JPxxxxxx.txt`.
All carry CC BY-NC-SA and individual `AUTHORS` fields. All 50 passed accession,
instrument, polarity, formula, structure key and peak count checks. Exclude
three DMSO spectra (sulfur: JP002100, JP008177, JP009138) and nitromethane
(formal charges: JP004288) outside single-cut scope. Energies vary or are missing.

| Panel | Any match | Cut candidates returned | M⁺· seen | Cuts seen | Water losses seen | Base peak included |
|---|---:|---:|---:|---:|---:|---:|
| All eligible records | 45/46 | 33/46 | 42/46 | 43/63 | 4/5 | 29/46 |
| First accession per InChIKey | 25/26 | 19/26 | 22/26 | 21/35 | 2/3 | 16/26 |
| Local NIST ethanol separately | 1/1 | 1/1 | 1/1 | 2/2 | 1/1 | 1/1 |

Using `mass_spec(..., fragments=True)`, union rounded molecular radical ion,
distinct nominal single-cut masses and water losses within each spectrum.
**89/114 candidate positions** occurred, covering **89/1,082 listed peaks**
and **73/441 peaks ≥5% of base intensity**. First-accession subset: 45/64,
45/703 and 38/258 respectively. NIST ethanol: 4/4, 4/23 and 3/9. Exact
numeric equality; JP006808's 45.5 remains unmatched. JP003319 matched
none of five candidates. A mass coincidence cannot verify fragment structure,
mechanism or intensity. Base-peak inclusion uses an unranked set. Isotopes,
rearrangements, secondary fragmentation and reporting thresholds limit coverage.

## LC-MS: precursor check only

The Alberts archive's Q-ToF `ms.mgf` has 58 labelled component features in
29 mixtures, repeatedly sampling 12 structures. Join each feature once to
its mixture and component ID. Assuming singly protonated `[M+H]+` throughout,
the toolkit returned 58/58 candidates; **28/58** agreed with `PEPMASS` within
10 ppm (median absolute error across all features 46.29 ppm). Independently,
**26/58** contained a listed peak within 10 ppm of that candidate. These
counts need not coincide. Adducts are not explicitly established in the
headers; discrepancies including four IBM_38 offsets around 180 ppm remain
unresolved. Neither check scores LC fragmentation or establishes calibration.
