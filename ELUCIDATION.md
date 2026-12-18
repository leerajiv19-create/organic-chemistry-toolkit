# Structure elucidation: compare candidate structures

Start with possible structures or leave **Candidate SMILES** blank and give
a **Molecular formula**. Choose **Generate from symmetry**, load evidence
and compare. C3H6O allows a double bond or a ring. Only two distinct carbon
environments, a carbonyl signal and one six-hydrogen singlet together
support acetone. Inspect the alternatives and their conflicts.

Generation covers small C/H/O and single-N compounds, some saturated
haloalkanes and limited benzene derivatives. Read the scope reported for
your formula. The search includes formal graphs that may be unstable,
does not expand stereoisomers and can miss whole families. A leading fit
cannot establish identity.

## Try both examples

1. In **Elucidation example**, choose **Same formula and mass**, click **Load
   evidence**, then **Compare candidates**. Ethyl acetate and methyl propanoate
   both have formula C4H8O2, one degree of unsaturation and neutral mass
   88.05243 Da (rounded). Expect **tie**. One degree allows a ring or a double
   bond; the formula alone does not locate it.
2. Load **Distinguish two esters** and compare again. The illustrative IR
   band at 1740 cm⁻¹ fits an ester carbonyl in both. The proton triplet at
   1.25 ppm and quartet at 4.12 ppm are linked by COSY. The quartet integrates
   to two H, and HSQC links it to the 60 ppm carbon. That carbon is negative
   in DEPT-135, consistent with CH2. Oxygen pulls electron density away from
   this CH2, shifting its protons downfield. Together these observations
   support the O–CH2–CH3 group of **ethyl acetate** (`CCOC(C)=O`).
3. Choose `CCC(=O)OC` in **Inspect candidate**. Methyl propanoate has an
   O–CH3 group instead. Look for the shift conflicts with its proposed
   methoxy assignment. Change **Known DBE** to `2` and compare to see the
   inconsistent formula warning. Clear the field before continuing.

## Enter your own evidence

Leave unknown observations blank. Separate numbers with spaces or commas,
using a decimal point. Editing evidence clears the previous result.

| Field | What to enter |
| --- | --- |
| Elucidation example | Select a practice dataset. Load evidence replaces all inputs. |
| Candidate SMILES | One structure per line, up to 100. Use neutral, closed-shell, single molecules containing carbon and optionally H, N, O, divalent S or halogens. No isotope labels. Equivalent SMILES are combined; specified stereochemistry is preserved. |
| Molecular formula | Plain formula such as `C4H8O2`. Nonmatching structures are listed as excluded. |
| Distinct carbon environments | Optional exact graph symmetry filter. Leave blank for missing or overlapping peaks, dynamic averaging or unresolved stereotopic sites. |
| M+2/M ratio | Intensity two nominal mass units above the lightest molecular ion divided by its intensity, e.g. `0.97` for C2H5Br. Absolute tolerance 0.05. This tests composition, not connectivity. |
| Known DBE | Nonnegative integer number of rings plus π bonds. Derived from formula if given: `(2C + 2 + N − H − halogens) / 2`. A triple bond counts twice. |
| IR bands (cm⁻¹) | Observed wavenumbers such as `1740`. An unlisted band is not evidence of absence. |
| Neutral mass (Da) | Neutral monoisotopic mass, compared within 5 ppm. Convert ion or adduct measurements first. |
| EI fragments (m/z) | Positive integer fragment masses from electron ionization, such as `43`. Modeled single cleavages break ties only. An unexplained fragment is inconclusive. |
| Proton peaks | `ppm splitting absolute-H-count` per signal, separated by semicolons: `1.25 t 3; 2.05 s 3; 4.12 q 2`. Use `s`, `d`, `t`, `q`, `m` or `?` for unknown splitting. Scale integration ratios to H counts first. |
| Carbon peaks (ppm) | One shift per distinct carbon signal, e.g. `14 21 60 171`. Keep your original order. |
| DEPT-135 phases | One entry per carbon in that order: `+1` for positive (CH or CH3), `-1` for negative (CH2), `0` for absent, `?` for unknown. |
| Allow unlisted NMR peaks | Checked by default. Uncheck only when each supplied NMR list is complete. |
| COSY H:H | Observed proton–proton pairs, e.g. `1:3`. The model checks H on adjacent carbons. |
| HSQC H:C | Proton–carbon pairs, e.g. `1:1 2:2 3:3`. Checks direct attachment. |
| HMBC H:C | Longer-range proton–carbon pairs, e.g. `2:4 3:4`. Checks two or three bonds from H. |
| Inspect candidate | Select a compared structure to see its numbered drawing and one possible assignment. |

Count each peak list from **1** in entry order. For example, HMBC `2:4`
connects the second proton signal to the fourth carbon signal. Drawing atom
indices start at **0** in the returned SMILES. They are not peak numbers.

## Read the result

Lower penalties indicate fewer or smaller disagreements under the model,
not probabilities. The solver considers shifts, integration, approximate
splitting, DEPT and cross-peaks together; a link may change the proposed
assignment. Check **issue** even for a leader. A tie can include conflicting
fits. **Limited** means the search reached a bound or linked overlapping
aromatic signals have ambiguous partitions. Treat that ordering as provisional.
Missing experiments are listed separately. With only composition constraints
there is no spectral ranking. These data cannot establish absolute stereochemistry.

## Installed browser check

In each clean wheel and source installation, open the dashboard in JupyterLab
and visit the integrated elucidation view. With the default example, click
**Compare candidates**. Verify **Comparison: best fit**, `CCOC(C)=O` selected
in **Inspect candidate**, two dropdown options, a visible numbered molecule
image with nonzero natural width, and HSQC and HMBC assignment rows. Select
`CCC(=O)OC` and check for `ester methoxy`. Enter `2` in **Known DBE**;
verify the old drawing disappears and comparing shows `implies DBE 1`.
Load **Same formula and mass**, compare, and verify **Comparison: tie**
with both leaders. Repeat on the published installation at release.
