# Bruice 8e, problem 14.78 (printed p. 683)

Eight counts, four structures, one problem. Drawings numbered in order.
Part a: proton environments; b: carbon environments. Grade each exact
count once per nucleus. Count chemical environments in achiral solution
with rapid ring puckering, no accidental overlaps, not individual lines.
Report any independently derived values separately from published answers.

Question-only screening covered 630 benchmark/test files including 24
first-run files, comparing structures without stereo. Excluded drawings
3–4 because of a previous NMR task on 1,3-dimethylcyclobutane. Drawing 2
appears in an unrelated ring-neighbor test. Chapter 14 has been assessed
before. The counts are not eight independent questions.

From `benchmarks/v1120`, run `python nmr_counts.py bruice1478/requests.json
--save <new-file.json>`. Prediction never reads a key. Use a new output
path for every rerun.

The first snapshot was written before adjudication (LF SHA-256
`a44e8f770c19853a3ab06d55d57ed9497c405350d54ac4460567c0540ab4f7e5`).
The selected answers stop at 14.46. **No published key available.**
`python nmr_counts.py bruice1478/first.json --grade bruice1478/derived.json`
checks independently derived counts, not keyed textbook coverage.

- Ethyl: adjacent ring sites exchange, the opposite site is distinct.
  Each ring methylene class has hydrogens cis and trans to ethyl.
  The side-chain methylene hydrogens are mirror-related.
- Geminal methyls: either face sees the same substituent. The carbon
  bearing both methyls has no proton.
- Adjacent cis methyls: reflection exchanges substituted sites and
  exchanges methylene sites. Each methylene has one hydrogen cis to
  both methyls and one trans to both.
- Adjacent trans methyls: a half-turn exchanges sites and flips faces.
  A hydrogen cis to the nearer methyl remains distinct from the one
  trans to it. A and B do not identify absolute faces.
