# Five scanned proton NMR panels — offline check

Run from the checkout with the private PDFs in `test problems + data/Spectra/Photo/`:

```powershell
& $HOME/.venv-synthesis/Scripts/python.exe -B benchmarks/v1110/photo_nmr.py
```

The script uses the checkout's `_page` (PDFium, 144 dpi), `_digitize` and
`_axis`. It prints every pick, miss, unmatched pick and axis refusal. No files
are written. Lab and page numbers refer to the PDF filename and one-based page.

## Visual references and results

I read approximate landmarks against nearby printed ticks **before extraction**.
These are selected visible features, not a complete line list or chemical
assignments. For the two upper panels I took the two dominant aromatic maxima
and the isolated upfield peak, ignoring faint shoulders. The lower panel has
four clearly separated aromatic sticks plus one isolated peak. On Lab 5 I
used multiplet centers, separating the two visible lobes near 2.5/2.4 and
2.1/2.0 on page 5. One pick can match one landmark within ±0.05 ppm, maximizing
matches then minimizing absolute error. Additional lines can be real.

| Lab/page, panel | Visual ppm | Linear | Manual ticks | Scan | Auto axis |
|---|---|---:|---:|---:|---:|
| 2/4 upper left | 7.25, 6.95, 5.35 | 0/3 | 3/3 | 0/3 | declined |
| 2/4 upper right | 7.05, 6.78, 5.45 | 0/3 | 3/3 | 0/3 | declined |
| 2/4 lower | 7.40, 7.28, 6.78, 6.68, 5.12 | 4/5 | 5/5 | 4/5 | 5/5 |
| 5/4 | 4.20, 3.40, 3.20, 2.96, 1.21 | 5/5 | 5/5 | 3/5 | declined |
| 5/5 | 4.20, 2.89, 2.50, 2.38, 2.27, 2.06, 1.97, 1.21 | 8/8 | 8/8 | 2/8 | declined |
| **Matched** | | **17/24** | **24/24** | **9/24** | **5/24** |
| **Unmatched picks** | | **8** | **1** | **14** | **0** |

All runs use upward peaks, 0.10 relative prominence and default contrast.
Linear uses a hand-selected trace box and endpoints (11→0 ppm or just inside
the 5→0 frame at 4.98→0.02). Scan uses those same endpoints and `scan=True`.
Auto still needs a hand-isolated panel with labels and manual vertical bounds.
It accepted only the lower panel, reading 12 ticks and returning 7.373, 7.255,
6.760, 6.680 and 5.140 ppm. Refusals count as no recovery, without fallback.

**Calibration mattered more than detection on Lab 2.** Linear found the
upper-left peaks at 7.154, 6.811, 5.285 and upper-right at 7.139, 6.902,
5.522 ppm. The lower 5.173 pick narrowly missed 5.12. After seeing those
offsets I tested a separate assisted calibration: supplying intermediate
integer tick pixels by eye to the reader's `ticks` argument in Python.
The dashboard now exposes this input as **Interior ticks**. The separate
[printed tick assistant](tick_assist.md) estimates it from the scan. This changes only
the position mapping. It recovered all landmarks, with two picks (3.211,
3.194) for the single 3.20 target on Lab 5 p4. This is a post hoc diagnostic,
not automatic calibration or independent instrument validation.

Scan mode missed the same seven Lab 2 references, 3.20 and 2.96 on Lab 5 p4,
and all six interior landmarks on p5. Labels, arrows and drawings remain in
the trace boxes and can compete with weak lines. The reader also warned of
possible clipping on both upper panels and Lab 5 p4 in linear mode, and on
all five in scan mode. No integration, multiplicity, identity or atom mapping
is scored.
