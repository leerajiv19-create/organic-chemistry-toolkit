# Changes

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
