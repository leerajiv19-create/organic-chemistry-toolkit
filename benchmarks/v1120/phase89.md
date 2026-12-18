# Phases 8–9: Chemistry Steps operation and stock audit

The five frozen operation misses and four strict reverse misses remain.
The changes improve **which operation to use, carbon tracing and route
choice**. No answer, inventory or score rule was changed. The diagrams
below are public prompts; proposed solutions are chemical inferences.

## Phase 8 — check the actual operation

| Frozen row | Original evidence and discrepancy | Executable alternative |
| --- | --- | --- |
| `0:2-J` | [Problem 2](https://www.chemistrysteps.com/wp-content/uploads/2018/05/multistep-organic-synthesis-practice-problem-1.png) has three methylenes between the ring oxygens. `cyclic acetal protection` supplies ethylene glycol, only two. | New two-input acetal rules distinguish `OCCO` and `OCCCO`. From the supplied aldehyde, only the latter reproduces the six-membered ring with all 18 carbons traced. |
| `0:derivatives-k` | [Derivative panel, k](https://www.chemistrysteps.com/wp-content/uploads/2020/02/Predict-the-major-organic-products-in-each-of-the-following-reactions-of-carboxylic-acid-derivatives.png): cyanide substitution, PhMgBr, acid. The carbonyl addition template cannot consume a nitrile. | `halide to nitrile` then `Grignard nitrile addition` gives `CCCC(=O)c1ccccc1` after imine salt hydrolysis. The cyanide carbon enters from reagent. An unprotected carbonyl now blocks selective nitrile addition. |
| `1:acyl-f` | [Acid panel, f](https://www.chemistrysteps.com/wp-content/uploads/2018/12/Carboxylic-acids-and-derivatives-practice-problem.png) shows butanoic acid and phosphorus pentoxide. The frozen acetylation supplies a different acyl group. | `anhydride condensation` takes two butanoic acid molecules, giving the symmetric anhydride. Stock is a set of identities, not equivalents. |
| `3:1-5` | This [SN2 exercise](https://www.chemistrysteps.com/choose-molecules-for-doing-sn2-and-sn1-synthesis/) row is marked **S**, a proxy. The secondary bromide risks E2 with an acetylide. The [current h drawing](https://www.chemistrysteps.com/wp-content/uploads/2025/08/SN2-Practice-promlems-Identify-alkyl-halide-and-nucleophilie-scaled.png) is the separate unbranched `3:2-h` target (C6H10), not this C7H12 proxy. | For the proxy, disconnect the other side: `CCC(C)C#C` and `CI`. For h, propyne and a primary propyl halide. These are different stock choices. Secondary, tertiary, neopentyl and incompatible electrophiles are withheld. |
| `7:sequence-c` | [Sequence c](https://www.chemistrysteps.com/wp-content/uploads/2018/02/Predict-the-major-products-for-each-of-the-following-reactions-c.png) specifies hydroboration/oxidation, TsCl/pyridine and KOtBu. No halide is present at step 3. | Autonomous search now includes the drawn three-step route. Oxygen activation preserves the C–O bond until E2. The bulky-base model favors `C=CC(C)C1CCCC1`; it does not establish yield or stereopurity. |

`reaction_outcomes` returns a `template_scope` explanation for these
near misses. No template silently calls a replacement. Four corrected
operations were already present in the [supplement](../chemistry_steps/extensions.txt).
The new stock checks are separate from those guided examples.

The three outside-preference rows do not justify promoting their products.
The [nitrobenzene diagram](https://www.chemistrysteps.com/wp-content/uploads/2019/06/nitrobenzene-nitration-meta-regioselectivity.png)
shows meta predominance and minor para and ortho products. The
[competing-directors diagram](https://www.chemistrysteps.com/wp-content/uploads/2019/06/ortho-meta-para-activator-wins-deactivator-different-positions.png)
crosses out the position between acetamido and cyano. All three drawings
are enumerated; the crowded site is a structural possibility only.

## Phase 9 — exact reverse search

The [main page](https://www.chemistrysteps.com/organic-chemistry-multistep-synthesis-practice-problems/)
shows skeletal endpoints. Direct inverse/forward checks on
[1](https://www.chemistrysteps.com/wp-content/uploads/2018/05/multistep-organic-synthesis-practice-problem-2.png),
[5](https://www.chemistrysteps.com/wp-content/uploads/2020/12/Organic-synthesis-practice-problem-5.png)
and [6](https://www.chemistrysteps.com/wp-content/uploads/2018/05/multistep-organic-synthesis-practice-problem-6.png)
give Diels–Alder products with extra bridge configurations. The final
cuts pass only as `target variant` with explicit opt-in. These are
one-step probes with the immediate partners supplied, not autonomous
successes from the original stock. See the [historical variant searches](../chemistry_steps/variants-1.6.0-preview.csv).

In [3](https://www.chemistrysteps.com/wp-content/uploads/2018/05/multistep-organic-synthesis-practice-problem-3.png)
the substituted junction borders the benzene fusion, unlike the frozen
transcription. The two acid cuts restore 1- and 2-naphthoic acid respectively.
Neither aromatic bond is an ordinary alkene dienophile. Both forward
checks fail; the [revised guided tail](../chemistry_steps/junction-review.csv)
does not validate that cycloaddition.

For an explicit stock example:

```python
import organic_chemistry_toolkit as octk

r = octk.plan_retrosynthesis("CCC1OCCCO1", ["CCC=O", "OCCCO"],
                            max_steps=1, forward_depth=0, carbon_stock=True, show=False)
print(r["steps"][["inputs", "reaction", "route_origins"]])
```

Inverse rules may suggest representative bromides. Methyl/primary alkyl
chlorides or iodides and alternative Grignard halides must replay as
the actual supplied identities. The planner checks sulfonate E2 with
the base profiles, including competing products, before accepting a step.
Explicit diols supersede duplicate implicit preparations when allowed.
The local catalog contains 450 forward templates and 221 inverse rules.

## Validation

Run `python -m pytest -q tests/test_phase89.py` against `src`. The
[permanent runner](../chemistry_steps/run.py) was called in memory in
subsets using the frozen inputs and budgets, with `audit_plans` enabled
for reverse searches. No historical outputs were overwritten. Results:
65/65 profile candidates, 100/103 named templates, 53/55 sequences,
3/3 negatives withheld, 13/13 forward, 37/41 strict reverse (2 and 4
of the numbered targets), and 21/21 supplemental. The 20 historical
coverage rows are not executable product checks.

The initial reverse pass replayed 138 plans (571 steps). Two implicit
glycol duplicates displaced longer alternatives on `2-endpoint`. After
deduplication, the only affected stock case was rerun: 5 plans, lengths
7/7/8/8/8 rather than 7/7/7/7/8, giving 573 replayed steps across subsets.
The top route now traces 14/18 carbons instead of 11/18. It still uses
reagent carbon in acetylation and olefination. Search reached the
500-node limit; this is neither an all-carbon-stock solution nor a
claim of optimality. The final focused pytest run passed 49 checks
including protection, acylation, planner and phase 8–9 tests.
