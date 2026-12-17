# Local NMR shifts: rare first shells

Run from a checkout with the toolkit installed, using the [V2 inputs](../v190/shifts.md):

```powershell
$data = "test problems + data/Spectra"
python benchmarks/v1110/shifts.py "$data/nmrshiftdb2.nmredata.sd" "$data/shift-model-v2.json"
```

By default fitting and comparison happen in memory. To use the extension
in the V2 model field, append `--save "$data/shift-model-v2-shell.json"`
and select that new file. Existing files cannot be overwritten. Keep all
data and fitted JSON local. The existing V2 file works as before; the
offline rule predictor needs neither file.

## Method

When the first Morgan shell has insufficient support, V1.10 uses a
rule midpoint or leaves the position unavailable. Try two broader groups
before that fallback. Both keep the central carbon's hybridization, charge,
H count and ring membership, and the multiset of direct bonds with neighbor
element and charge. The first also keeps neighbor hybridization; the second
drops it. This allows transfer across changes in neighbor substitution but
can blur differences in shielding. Stop at the first supported group.

Use the V2 minimum of eight training connectivities, with a median over
structures after taking the median within each site and then within each
structure for that group. Fit H and C separately. The `local v2 pooled shell`
estimate has no solvent term. Established V2 estimates, including supported
solvent corrections, take precedence. For a newly supported CH₂ center,
the existing stereo screen and gap model still govern separation.

## Evaluation

The script checks SHA-256 of the [NMReDATA export](../v190/shifts.md)
and the frozen local V2 JSON
(`dfbc2732f86a7454f8ef3727e217a5cc05a1593c80fde1d0bb75715c71962a73`).
It reuses the V1.8 reader and connectivity hash split and the V1.9 scorer.
Only training records contribute terms. This is a reused test panel;
analogs and shared publications can span the split. MAEs below use
individual assignments in ppm, sorting within sites and repeating the
predicted median if counts differ. Compare on shared finite positions to
separate changes in accuracy from changes in coverage.

RDKit 2026.09.2; 64,723 records read, 33,374 training structures,
8,279 held out. The extension adds 325 H and 897 C terms.

| Shared assignments | Count | V1.10 MAE | Extended MAE |
|---|---:|---:|---:|
| ¹H, all | 20,637 | 0.2945 | 0.2678 |
| ¹³C, all | 68,937 | 3.3370 | 3.0446 |
| ¹H, rule replaced | 669 | 1.4936 | 0.6692 |
| ¹³C, rule replaced | 2,158 | 18.6916 | 9.3518 |

Omissions declined from 21 to 8 H and 173 to 34 C. The 13 newly scored H
and 139 newly scored C assignments remain difficult (MAE 0.5342 and
13.1257 respectively). Including these, extended MAE was 0.2679 on
20,650 H and 3.0649 on 69,076 C assignments.

For 708 distinct two-shift H sites, assignment MAE went from 0.2589 to
0.2548. Eleven sites got new centers, but none gained separation: both
methods separated 204/708 and split eight sites with coincident reported
values. No stereochemical assignment improvement follows. All 2,062 H and
9,230 C assignments with V2 solvent corrections retained their estimates;
the [previous solvent limitations](../v190/shifts.md) still apply.

### Handbook diagnostic

The three [handbook examples](../v180/handbook.py) share a connectivity
found in training. **Do not count this as independent validation.** On 21
positions, pooled MAE went from 0.1852 to 0.1533 and D₂O MAE from 0.1946
to 0.1627. Only the previously unsupported C–N methine at atom 1 changed.
The three H6 pairs still have identical predicted positions across these
stereoisomers, and `m` does not recover their six `dd` labels.
