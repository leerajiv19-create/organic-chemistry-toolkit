# Bruice 8e, chapter 17, printed 849 (private PDF 884)

Six new synthesis subparts of two exercises. Question diagrams only before
freeze; no worked route for these targets was visible. Other exercises on
the page concern different transformations. Excluded previously used 16.93
and excluded 17.66c after three prior structure hits. No matching Bruice
17.66/69 identifiers found by text search; phase71b/67b screen found no
retained target connectivity in 624 benchmark/test files. This ignores
stereo and cannot detect all encodings, images or undocumented prior work.

`replay.py` freezes each required start plus the same ten analyst-selected
carbon donors (chosen with targets visible; the book allows additional
reagents), including a C5 enone for the fused ring. Reuse allowed, no
intermediate hints, four steps, 50 nodes, strict stereo, stock only.
No stereochemistry specified in drawings. Structures represent the drawn
keto forms. Lock SHA-256 is pinned in `check.py`. Run from repository root:

```text
python -B benchmarks/v1120/phase73b/replay.py
python -B benchmarks/v1120/phase73b/check.py
```

The first command requires the local phase72-final-dist wheel; the second
audits saved outputs against a second traversal of each diagram, exact
inputs, forward endpoints and required start carbon provenance. The selected
answers (PDF 1296–1305) yielded no key for either question. **2/6 autonomous
endpoints, not keyed route credit.** No favored-product or stereo score.

| Part | Routes | Limited | Post-freeze review |
|---|---:|---|---|
| 66b | 0 | no | Six-membered ring; terminal ketone enolate closure onto ester then two central methylations is a candidate. |
| 66d | 0 | no | Five-membered ring; consider adipate cyclization, propylation and decarboxylation. |
| 69a | 1 | no | Cyclohexanone enolate attacks primary butyl bromide; monoalkylation assumed. |
| 69b | 3 | yes | All prepare butanal then use crossed aldol and oxidation. Preform the ketone enolate to limit competing aldols. One core strategy, not credit for two distinct solutions. |
| 69d | 0 | yes | No direct alpha formylation among displayed cuts despite ethyl formate stock. |
| 69e | 0 | yes | Fused saturated diketone; no annulation cut displayed. Ring junction unspecified. |

Routes are graph checks, not experimental validation. Auxiliary carbons
introduced and removed by templates (e.g. Weinreb amide in 69b route 2)
are not final target carbons. A miss is specific to the inventory and search.
