# Eight additional image checks

Run `python benchmarks/v190/additional_images.py` on the local files. The
script writes CSVs and marked PNGs under `test problems + data/Spectra/v190-image-results/additional/`.
Private originals and derived files are not packaged. Only the first automatic
axis pass was untuned: one of eight accepted (diflunisal). After tuning,
[six of eight scales](axis_extra.md) were accepted. The following
are development results using manually selected crops, printed ticks, and
contrast or prominence adjustments, not autonomous identification.

| Image | Trace result | Interpretation |
|---|---|---|
| JO | 10 tips, 5.336 to 0.871 ppm | Includes the 1.29/1.25 region; crowded lines are not necessarily distinct groups. |
| SSIPA | 8.675, 8.583, 4.813, 3.986 ppm | 4/4 printed labels within ±0.03 ppm, no extras. Includes the labelled D₂O region. The two left peaks are beyond the first numbered tick. |
| Dibromo monomer | 11 tips from the main panel | Includes reference-region tips; inset omitted. The tiny numerical areas below the main trace were not read. |
| Diflunisal | 10 tips in 7.83–6.89 ppm | Extending beyond 7.8 captures the leftmost peak; limited resolution and strong overlap. |
| Ferrocene | 10 tips after µm conversion | Includes 814, 1000, 1107 and 2922 cm⁻¹. The image shows transmittance against wavelength, not wavenumber. |
| Dichloromethane | 13 tips in the near-IR | About 885–1644 nm, all outside the mid-IR comparison range. No structure score. |
| CO₂ | 675, 2363, 3626, 3732 cm⁻¹ (rounded) | Increasing scale; exclude bottom ticks. The strong central feature reaches the bottom border. |
| Purified ANB | 11/19 printed labels within ±25 cm⁻¹, no extra detections | 3/6 above 2000, 8/13 below. Separate calibrations essential. Weak shoulders and annotated bands remain difficult. |

Corrections use no fitted offsets from peak labels. The two numerically
labelled panels use one-to-one matching. Other counts only describe picked
tips, not precision, recall or compound identity. Recognition of an axis
does not imply automatic recognition of its unit, signal limits, or peaks.

The `-auto-scale.csv` results use the same manual crops and user-selected
units, but read ticks from the images and extend the linear calibration to
the crop boundaries. This retains 8.672 and 8.579 ppm for SSIPA (plus
4.810 and 3.983: 4/4 within ±0.03 ppm) and 7.831 ppm for diflunisal.
No automatic-scale output is generated for CO₂ or ANB.
