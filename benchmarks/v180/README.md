# 1.8.0 spectroscopy benchmarks

## Local model and assigned-shift comparisons

Use the [nmrshiftdb2 NMReDATA export](https://sourceforge.net/projects/nmrshiftdb2/files/data/)
`nmrshiftdb2.nmredata.sd`, not the structure-only `.sd`. Keep it outside
the package. From the checkout, with the toolkit installed, run:

```sh
python benchmarks/v180/assigned.py nmrshiftdb2.nmredata.sd shift-model.json
python benchmarks/v180/assigned.py nmrshiftdb2.nmredata.sd shift-model.json --evaluate
python benchmarks/v180/bmrb.py BMRB shift-model.json
python benchmarks/v180/handbook.py --model shift-model.json
```

Use actual paths (in this workspace, prefix the data filenames with
`test problems + data/Spectra/` and quote them). The first command creates
a **new** model. For evaluation use the same dataset, model and RDKit version.
In **Spectra → Overlay**, enter the model path under **Shift model JSON**.
In **PubChem spectra**, enable **Compare 1D NMR with prediction** and enter
the model path. A shortcut appears for a local `shift-model.json` in the
above folder. No model is required to use the standard rules.

2026-12-16 snapshot: SHA-256 of NMReDATA
`831a31e78b004a308c7c40989e27d30698a34c506e722a91c78b6ed448fc4720`.
Read 64,723 records. Keep one eligible structure per non-isomeric canonical
SMILES. Use the first 1D block per nucleus, matching assignment labels,
values and explicit atom elements. Exclude mixtures, >160 atoms including
H, non-carbon-bound H, failed parses and unsupported assignments. We did
not independently verify every deposition or condition. Split on the first
32 bits of SHA-256 of the connectivity string modulo five: zero for testing
(8,279), others for training (33,374). Close analogues can span sets.

Each structure contributes one median per Morgan environment, radius
1–3. Use the largest supported radius with ≥8 training structures or fall
back to the rules. The 10,822 retained keys include unordered CH₂ pairs.
Solvent, field and stereochemistry are not model features. No model files
or downloaded measurements are distributed.

| Held-out assignments | Structures | Rule MAE (ppm) | Local MAE (ppm) | Scored rule / local | Omitted rule / local |
|---|---:|---:|---:|---:|---:|
| ¹H | 2,991 | 0.6231 | 0.3469 | 20,610 / 20,637 | 48 / 21 |
| ¹³C | 6,468 | 9.8343 | 4.1219 | 68,827 / 68,937 | 283 / 173 |

MAE uses each method's finite estimates. Multiple assigned protons on
one carbon are evaluated in shift order, not assigned pro-R/pro-S. Of
708 pairs with distinct reported positions, only 13 received distinct
estimates. The handbook panel improved to 0.177 ppm with 3/3 separate
pairs, but **all three** got the same 3.66/3.85 estimates and 0/6 dd labels.

For a secondary comparison download `Atom_chem_shift`, `Chem_comp_atom`,
`Chem_comp_bond` and `Chem_comp_SMILES` CSVs from
[BMRB metabolomics](https://bmrb.io/ftp/pub/bmrb/relational_tables/metabolomics/).
Reconstruct the deposited bonds and verify connectivity against SMILES
before joining atom labels. 1,202/1,568 components passed graph checks.
Use ambiguity code 1 and nonempty finite ¹H or ¹³C assignments only.
The local vs rule MAEs were 0.2491 vs 0.4484 ppm (10,526 vs 10,524 H)
and 7.4709 vs 13.6048 ppm (21,616 vs 21,606 C). This is not a disjoint
test: structures and citations can overlap between databases.

## Spin and file checks

For [GISSMO](https://gissmo.bmrb.io/library), save individual
`spin_simulation.xml` files as `entryID_simulation_N.xml`. Run
`python benchmarks/v180/gissmo.py GISSMO audit.csv`. Of the first 510
downloaded models, 298 from 296 entries passed area and first-moment
checks at 100, 400 and 600 MHz. 175 split or externally coupled models
and 37 outside the supported shift/index/size requirements were excluded.
Fitted models test the simulator; they are not independent measurements.
Try [ethanol](https://gissmo.bmrb.io/entry/bmse000297/simulation_1/spin_simulation.xml)
in **Coupled CH₂**. Its five included spins exclude OH.

[NIST ethanol](https://webbook.nist.gov/cgi/cbook.cgi?ID=C64175&Units=SI)
index 0 files exercised the plain JCAMP readers: 880 gas IR samples,
six selected bands at 5% prominence and 23 mass peaks. In Overlay, use
`CCO`, choose IR or EI and paste the matching file path instead of a
position list. These are import checks, not general IR or MS accuracy.

## Experimental proton panel

Run `python benchmarks/v180/handbook.py` from the checkout. Source: H. Qin
and D. Yu, *¹H NMR Handbook of Natural Products*, vol. 1, Alkaloids,
[chapter 2](https://doi.org/10.1515/9783110627299-002), printed pages 11–12,
tables 2-1-1 and 2-1-2. Structures and assignments were supplied manually.
Use the neutral structures as drawn; solvent D₂O, exchangeable OH/NH excluded.
No pH correction or stereospecific assignment of H6a versus H6b is assumed.
Each methyl counts once, each separately reported CH₂ proton once.

1.7.0 and 1.7.1 baseline: 21/21 shifts within broad ranges; mean absolute
error 0.224 ppm. Each H6 pair has one shared prediction counted against
both observations. Six carbon-bound groups predicted where seven are listed.
H6 pairs separated: 0/3. Correct H6 doublet-of-doublets labels: 0/6.
This small related series tests a specific limitation, not general accuracy.

**Development screen:** isotopically replacing one H on an acyclic CH₂ next
to a specified stereocenter flags all three H6 pairs. This warning does not
give the individual shifts. In **Spectra → Coupled CH₂**, try the first
compound's H6a, H6b and H5 at 3.68, 3.76 and 3.01 ppm. Use the reported
coupling magnitudes with assumed signs (−11.5, +6.4, +4.9 Hz). The three-spin
simulation omits H5 coupling to H4; field and linewidth are illustrative.
Change the field to compare the pattern at 100 and 600 MHz. The dotted
lines are input shifts, not necessarily maxima. This is supplied-data
simulation, not automatic prediction or a measured trace.

## Local spectrum index

Run `python benchmarks/v180/catalog.py "test problems + data/Spectra"` on
the local exports. Five files contain 5,000 annotation records, including
thumbnail links, with 2,576 distinct linked PubChem CIDs. A CID appearing
in multiple techniques is a lead for future comparisons. The records contain
no numeric peak lists; none are scored as measured spectra. The catalog
does not contact external services or package the source documents.
Append `--index "test problems + data/Spectra/Local spectrum index.csv"`
to create a searchable local spreadsheet. Existing files are never overwritten.
Instead use `--paired "test problems + data/Spectra/Paired NMR.csv"` for
the 75 CIDs with both proton and carbon records, 63 also linked to FTIR.
Multiple records can refer to different solvents or conditions. Check
each source before comparing.

## PubChem numeric lists

The **PubChem spectra** dashboard tab requests the `Spectral Information`
heading of [PUG-View](https://pubchem.ncbi.nlm.nih.gov/rest/pug_view/data/compound/702/JSON?heading=Spectral%20Information)
on demand, grouped by reference number. Try ethanol (702), then choose
the CDCl₃ carbon spectrum. Check the solvent, source and frequency in each
record. Peak heights are not integrals. Cross-peak coordinates preserve
F2 then F1. MS reports contain top peaks only. No image digitization.

The local selection combines 75 paired CIDs and 30 other comparison CIDs.
Of 105 retrieved records, 47 had supported numbers: 57 proton lists, 43
carbon lists, 24 2D NMR lists and 1,042 MS lists. The 100 1D lists span 28
compounds, including only CID 13583 among the 75 paired CIDs. Source for the
NMR lists: [HMDB](https://www.hmdb.ca/citing) via PubChem. These data are
not automatically assigned to atoms or scored as independent predictions.

To extract a new local CSV from the saved `CID.json` files, run
`python benchmarks/v180/pubchem_peaks.py "test problems + data/Spectra/PubChem" peaks.csv`.
Retain the source links and consult the contributing databases' terms.
