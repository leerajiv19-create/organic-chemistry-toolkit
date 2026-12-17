# V1.11 local drawing probes

Source: [Chemistry Steps, Organic Chemistry Synthesis Problems](https://www.chemistrysteps.com/organic-chemistry-multistep-synthesis-practice-problems/).
The seven PNGs are from the local main-page cache. In
[`drawing_cases.py`](drawing_cases.py), `_CROPS` records the case ID, image
index `n` (`0_n.png`), native pixel box `(left, top, right, bottom)` and
expected SMILES. Origin is top left; right and bottom are exclusive.
`_SIZES` records the original dimensions to catch rescaled sources.

From the repository root, use `from benchmarks.v1110.drawing_cases import cases`.
Iterate `cases()` for the `opencode/cs140` cache under the system temp directory,
or `cases(cache_directory)` for another local copy. Each result is
`(id, PIL RGB crop, expected_smiles)`. Only the image goes to the reader.
Missing files raise an error. No download, resampling, watermark removal or
image export is part of the iterator.

| ID | Diagram and location | Visual assignment |
|---|---|---|
| cs01 | 0_8 left | Benzene, alternating double bonds |
| cs02 | 0_6 a, left | Butan-2-one |
| cs03 | 0_2 upper left | Cyclopentane with a 1-bromoethyl side chain |
| cs04 | 0_3 upper left | 4-Methylhexan-3-ol |
| cs05 | 0_2 upper right | 1-Ethylcyclopentan-1-ol |
| cs06 | 0_4 upper right | Exocyclic methylene adjacent to ethyl on cyclohexane |
| cs07 | 0_5 centre | 3-Methylpent-1-yne |
| cs08 | 0_4 lower left | Nonane-2,7-dione; four methylenes between carbonyls |
| cs09 | 0_6 c, left | Ethyl cyclopentanecarboxylate |
| cs10 | 0_8 a | 3-Bromoaniline |
| cs11 | 0_3 lower centre | (2R)-2-Ethylpentan-1-ol |
| cs12 | 0_1 left | (1S,2S)-2-Ethylcyclohexan-1-ol |

I assigned structures visually from the diagrams and checked the individual
crops together. RDKit and the chemistry skill's `smiles_verifier.py` agreed
on all 12 formulas and heavy-atom counts. RDKit confirmed the assigned CIP
labels. In cs11 the hashed bond leads to **CH₂OH**, behind the plane; priority
then runs propyl, ethyl, H. The crop isolates the drawn enantiomer even though
the scheme also indicates its partner. In cs12 OH projects forward and ethyl
back. At the alcohol carbon the ring path toward ethyl outranks the other
path; at the adjacent carbon the path toward OH ranks first, then the other
ring path, then ethyl. Plain bonds elsewhere leave configuration unspecified.

These are selected, pre-isolated examples from one publisher. Faint watermarks,
thin strokes and variable resolution remain. They test neither page segmentation
nor reaction interpretation. No OCR or reader scores were used for selection.

## Pixel recognition and review

With the optional drawing reader set up, run from the repository root:

```sh
python benchmarks/v1110/drawings.py --cache PATH_TO_CACHE --output NEW.csv
```

Use a new output path. The reader passes a freshly encoded grayscale image
without chemical metadata to NCATS MolVec 1.0.1. Each original has a paired
simulation: rotate 4°, darken one edge to 60%, blur with a 0.45 px radius
and encode at JPEG quality 75. These are **not** independent phone photos.

The [first pass](drawings-first.csv) matched 12/12 originals exactly and
10/12 simulated connectivities, 9/12 including stereo. In the simulated set
cs08 failed valence checks, cs09 lost the ester and cs11 lost the wedge.
[High contrast](drawings-photo.csv) recovered all three, but misread the
amino label in cs10 as a carbon ring system (11/12 exact). The simulated
set was used to tune preprocessing, so it measures regression performance.

The dashboard's **Uneven lighting** mode compares both passes after paper
correction. Only identical nonempty readings fill the field. `exact` compares
canonical isomeric SMILES; `connectivity` removes stereo first. `included`
means at least one reading was exact, even if the user must resolve a
disagreement. Agreement is not independent confirmation: both passes use
the same engine.

In the [review run](drawings-review.csv), all 12 originals were exact.
For the paired simulations, 8/12 fields filled automatically, all eight
exact. The remaining four (cs08–cs11) were left blank; each included
the expected structure among the previews. The invalid cs08 grayscale
reading triggered one RDKit valence warning and was rejected. The installed
dashboard transferred the reviewed cs10 grayscale proposal to Draw with
the correct active SMILES. No manual choices count as automatic hits.

The [updated reader](drawings-improved.csv) preserved these scores. The
additional thin-stroke preview for simulated cs10 is incorrect and does
not override the disagreement. The original crops here use single pass;
the simulations use photo mode. See also [real lab scans](photo_drawings.md).
