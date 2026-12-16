# Changes

## 1.5.8

- Launch the installed drawing editor automatically from the local notebook kernel, using a shared loopback port. No separate terminal command is needed.
- Optionally feed exact AI step replays into regular inventory-aware search. Explain route rankings and competing outcomes, and trace explicit phenol acyl donors.

- Add **Draw & name** with a session collection, Molfile download and transfers to synthesis, retrosynthesis, prediction and puzzles. `structure_name` matches offline structures and optionally checks PubChem records against the full isomeric structure.

- Solve linear synthesis puzzles with missing reagents, intermediates, products or candidate starting structures. Compare alternatives and follow each answer in the dashboard.

- Compare carbon skeletons and first-step cuts against stock. Trace carbon sources across convergent routes and optionally require all final carbons to come from stock.
- Expand the teaching library to 383 forward templates, 196 reverse rules and 85 reagent profiles. Add cycloalkylation and support elimination on isolated cyclopentanes with two beta methylene sites.
- Model one-position migration of terminal alkenes with unranked E/Z candidates. Show possible geometries for simple acyclic eliminations separately from regioselectivity and exact product predictions.
- Screen organometallic partners for acidic sites and internal electrophiles. Withhold selected single-site lithium aluminium hydride predictions when another group could also be reduced.
- Add [original practice checks](benchmarks/transfer/README.md) and replay every displayed strict Chemistry Steps route from its starting inventory.
- Recover E/Z proposals for both diene and dienophile from specified cycloadducts and check them together by forward replay. Explain rejected cuts that restore aromaticity. Optionally review extra final stereochemistry separately from strict matches. Flag competing reactions during nitration and annulation.
- Add guided, A* and breadth search orders, bounded forward expansion from stock, a shared 20-step ceiling and explicit budget reporting. Include a protected ester reduction pathway and flag selected compatibility concerns.
- Add the [retrosynthesis notebook](examples/Retrosynthesis.ipynb), [PDF guide](Organic_Chemistry_Toolkit_V1.5.8_Guide.pdf) and optional local Ketcher and AiZynthFinder integrations. AI suggestions use a separate inventory and show exact toolkit replays where available.
- Extend spectral searches, estimate isotope fragments, compare acidities and replay selected hydride reductions, rearrangements and cyclizations.
- Add CHMB41, CHMB42 and [textbook validation](benchmarks/textbooks/README.md). The paired textbook checks improved from 163 to 181 matches out of 185; the separate extension matched 37/41.

## 1.5.0

- Expand the catalog from 243 to 280 forward templates and from 31 to 34 reagent profiles. Add Gilman acylation, radical halogenation profiles, nitrile additions, explicit Grignard double addition, sulfonate displacement, acyl derivatives and protecting-group transformations.
- Correct epoxide opening stereochemistry and reject defined cis halohydrin closures on five- and six-membered rings. Extend Diels–Alder matching to furans and alkyne dienophiles.
- Replay and verify arrows for imine and enamine hydrolysis, selected sulfonate reactions and tertiary alcohol substitution with HBr.
- Weigh equivalent hydrogens for simple alkane radical substitutions and refine competing aromatic directing effects.
- Add the offline Chemistry Steps challenge, transfer tests, dashboard-ready examples and updated starter and PDF guide.

## 1.4.0

- Compare ranked retrosynthesis routes from a target or stock list. Forward-check every step, including both branches of couplings, stereochemical requirements and selected protection sequences.
- Use **Retro → Compare routes** for five editable examples, expandable drawings and HTML export. Open the four main tools from shortcuts above the tabs.
- Includes the mechanism and spectroscopy features developed for 1.3.0. The combined release follows 1.2.0 on PyPI.
- Updated the starter notebook, PDF guide and dashboard tests for all 186 functions.

## 1.3.0 (development milestone, included in 1.4.0)

- Generate curved-arrow paths for supported substitution, elimination and polar addition reactions. Replay electron transfers and verify each product against the predictor.
- Search small acyclic structures or compare supplied candidates using 1H NMR, 13C NMR and IR. Report peak assignments, ties and conflicts.
- Add editable dashboard forms, starter examples, a PDF walkthrough and regression cases for both tools.

## 1.2.0

- Added a condition-aware predictor, 31 reagent profiles and nine new forward templates.
- Added bulky-base ranking to dehydrohalogenation, anti bromohydrin geometry, and
  a limited Wittig E/Z model in `predict_reaction`.
- Added product atom provenance and stepwise tetrahedral tracking independent of CIP labels.
- Added formula, combustion, unsaturation, SMILES and equation checks, with exact balancing.
- Added editable dashboard examples, an updated starter, a PDF reference and release automation.

## 1.1.0

- Migrated the V1.0.0 notebook into importable Python modules.
- Added core, dashboard, quantum and combined installations.
- Added a small Jupyter starter notebook and installation regression tests.

## 1.0.0

- Standalone CHMC42 notebook with 174 tools and 234 forward templates.
