# Which additional products are credible?

At audit time the 78 development prompts included 70 with every keyed product and 48
with exactly the keyed set. The difference is **22 questions**. The
[ledger](alternative_products.csv) covers 27 keyed and 37 additional
case/product entries. An entry is one distinct isomeric SMILES within
one question, retaining unspecified stereochemistry. Duplicate routes
are counted once per product; explicit mirror partners count separately.
The [joined-row update](f14_protocol.md#joined-and-chiral-rows-development-only)
added two exact answers, leaving this cohort and ledger unchanged.

| Additional entries | In picker | Outside picker | Total |
|---|---:|---:|---:|
| Minor candidate | 2 | 8 | 10 |
| Plausible, uncertain | 9 | 8 | 17 |
| Mechanistically unfavorable | 5 | 5 | 10 |
| Demonstrably incorrect structure | 0 | 0 | 0 |
| **Total** | **16** | **21** | **37** |

**Evidence matters.** Only three minor candidates are explicitly drawn as
minor products for the same substrate and reagent in Bruice 8e: F16 1a,
S18 13a and S18 13d (printed pp. 242 and 248). That supports connectivity,
not a ratio or specific stereochemical distribution. The other seven are
qualitative predictions: secondary rather than tertiary capture in F15
1-5a, direct trapping before migration in F15 2-5a, three alternative
halonium openings and two competing E2 products. The independent
[polar review](alternative_review_polar.md) calls the first two plausible
by analogy. The model calls them minor candidates because it also favors
the competing route. Neither is a confirmed minor product.

Eight unfavorable routes develop unstabilized primary cation character;
one leaves a primary radical and one goes against both aromatic directors.
Their atom counts work, but they should not be taught as established
byproducts. The [other pathway review](alternative_review_special.md)
also explains why two routes converge in each diene question, why the
alternative decalin elimination has an accessible anti H, and why the
imine geometry remains unresolved. F14 3-7I retains the question-marked
direct alcohol in the reference without asserting that it is co-major.

## Checks and limits

Run `python benchmarks/v1110/alternative_audit.py --output fresh.csv` with
the local source package. The runner reconstructs supplied inputs, checks
the keyed subset, favored and displayed sets against saved scores, and
independently compares net element counts and charge for every entry.
The textbook page annotations are applied after prediction. C[i] refers
to zero-based indices in the recorded input, before canonicalization.
Picker visibility for F13/F14 uses the full recorded product set and the
picker score; the separate dashboard replay checks actual page records.

- **41 of 41 extra paths** passed step verification, continuity and final
  structure checks in the [updated replay](alternative_replay.csv), up
  from 38 in the original ledger. F16 3c now transfers methylene from a
  zinc carbenoid, 3371 10a uses an arenium ion with iron coordination
  omitted and S18 14b includes both imine geometries. Only `replayed`
  and `verification` changed across the 64 entries. Replay verifies
  formal changes, not intermediate lifetimes or experimental formation.
- **11 extra entries** admit multiple stereo completions. The RDKit count
  includes unspecified substrate centers; it does not predict that all
  completions form. Mirroring the substrates in F15 2-4b and 3-2c, F16 3c
  and F14 3-7E mirrored the products with matching ranks and assessments.
- No route was removed or promoted. A major-only key cannot establish
  exclusivity. Unranked answers can still contain unfavorable paths, now
  labeled in the picker, comparison, selected path and mechanism notes.
