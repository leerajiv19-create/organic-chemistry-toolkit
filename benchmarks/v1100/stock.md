# Exact-stock coupling panel

Run from the repository root with the toolkit installed:

```sh
python benchmarks/v1100/stock_panel.py --output stock-rerun.csv
```

Use a fresh output name or omit `--output` for CSV on stdout. The script refuses
to replace files. Compare rows by `(case, forward_depth)` against
[stock_baseline.csv](stock_baseline.csv). The baseline used a temporary extraction
of the validated `1.9.0.dev0` wheel (SHA-256
`58028fc84bbe610ea1950f9a7c113e2363305cc6b34473e36175f00a3a4fa74e`),
with the package import path checked and RDKit 2026.09.3.

## V1.10.0.dev0 comparison

The [current run](stock-current.csv) matched 14/14 positive targets at
each depth, with 0/4 negative hits, 15/15 exact route replays, one competing
step and no search limits per depth. Both `make-pin` stocks omit diboron:
the successful routes used Kumada, with **zero** generated Bpin routes.
The separate `test_boronate_route_needs_explicit_diboron` supplies diboron
and checks for its preparation step. Overlapping generic and specific Suzuki
proposals with identical inputs and products count once. RDKit emitted
stereo mapping warnings; the opposite stereo controls remained negative.

## Frozen results

| Forward depth | Exact positive cases | Negative hits | Replayed / displayed | Competing steps | Limited searches | Generated Bpin routes |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| 0 (reverse search only) | 4/14 | 0/4 | 5/5 | 0 | 0/18 | 0 |
| 1 (stock frontier enabled) | 13/14 | 0/4 | 14/14 | 1 | 0/18 | 0 |

Depth 0 solved `acid-Br`, `acid-meta-para`, `alkyl-alkyne` and `make-pin-Br-Br`.
Depth 1 missed only `make-pin-Br-I` among positives. Both modes solved
`make-pin-Br-Br` via two Grignard formation → Kumada routes. **Neither mode
generated an aryl Bpin intermediate.** Count this separately from reaching the
target. The one competing step was `two-sites` at depth 1. RDKit emitted stereo
mapping warnings during search; every displayed endpoint replayed exactly.

## What counts

- These are 18 original structural challenges run twice, not 36 independent
  examples. The [script](stock_panel.py) freezes stock, targets and budgets.
  Each search gets structures only, up to 100 nodes and 30 displayed routes.
  The two `make-pin` cases allow two steps; all others allow one. Depth 0 still
  checks products forward. No AI proposals or relaxed stereo matches.
- `expected=1` asks for candidate inclusion. Suzuki joins the two aromatic
  attachment sites; swapped stocks exchange which ring bears boron. Bpin
  denotes a pinacol boronate ester. The two-step challenges allow borylation
  of an aryl bromide followed by coupling; pinacol carbons leave before the
  target. Sonogashira joins the terminal alkyne carbon to the aryl site. Heck
  tests the linear E branch with methyl acrylate. The remote alcohol stereocentre
  should retain its spatial arrangement.
- `expected=0` tests a positional isomer, opposite alcohol configuration, Z
  instead of the modeled E branch, and absent coupling partner. A miss is
  expected within these rules and budgets, not proof of chemical impossibility.
- `found` and `displayed` are planner counts. `exact_hit` requires at least
  one `exact_replays` route. Every displayed sequence is checked for ordered
  dependencies, exact stock leaves and target, and reported final carbon origins
  pointing to stock carbons (`carbon_stock=True`). Every step is rerun via
  `reaction_outcomes`; blocked, invalid, capped or mismatching replay fails.
  This audits route assembly using the same forward model, not an independent
  prediction of experimental feasibility. `generated_pin_routes` counts verified
  routes with an aryl Bpin intermediate, excluding purchased Bpin.
- `competing_steps` counts displayed step occurrences with planner-reported
  alternative product sets, including repeated steps across routes. It does
  not rank products or establish selectivity. `limited` records the planner's
  own limit flag; fixed step and display budgets still apply.
