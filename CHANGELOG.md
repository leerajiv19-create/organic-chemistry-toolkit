# Changes

## 1.11.0

- Clear old synthesis products and route exports after edits or a new
  drawing transfer. Verify drawing-to-synthesis transfer in JupyterLab.

- Add illustrated proton NMR predictions, comparisons of supplied spectral
  evidence and exact-stock synthesis proposals to worked exam answers.

- Recognize selected boxed substitution and elimination questions with
  mechanism menus, retain temperatures and KCN labels, and explain
  competing paths. Include tert-butoxide substitution for selected
  methyl and primary halides in tert-butanol.
- Scan lettered compound names and point-prefixed questions. Draw selected
  names offline, compare isomers and chair flips, and explain numbered
  resonance contributors in Problems and exported answer keys.
- Track hydroboration and deuteroboration through alkaline peroxide workup,
  show formal alkyne hydration and cyclic anhydride formation, and replay
  aryl Grignard quenching. Separate net surface hydrogenation checks and
  rigid-cage alignment estimates from electron-pair arrows.
- Add stereospecific halogen and osmate addition, selected Grignard and
  acid-catalyzed carbonyl reactions, aromatic substitutions, ester formation
  and acetal-to-imine replay. Identify reactive atoms on input drawings in
  Reactions and worked answers.
- Bundle the offline Ketcher canvas with the Python package. Fresh dashboard
  installations can draw without a separate Node.js build.
- Scan exam PDFs, review question drafts, compare reaction paths and export
  illustrated worked answers with numbered electron moves where available.
- Filter 152 offline practice questions, check answers and track first attempts
  per dashboard. Compare 48 live reaction predictions and 68 conceptual
  calculations with checked references. Revisit 36 course questions.
- Explore basicity, alkyl carbocation stability, aromaticity and numbered
  resonance contributors in Problems.
- Cross-check an upright brominated cage against four projected stereoisomers
  and validate separated furan/cyanoalkene drawings against their bond geometry.

- Replay syn methylene transfer, aromatic bromination, straight-chain
  aldimine formation, furan cycloaddition and mesylation. Compare aqueous
  halide and water capture on simple five- to seven-membered cycloalkenes.
  Check the joined carbon skeleton in the alcohol-to-Grignard sequence.

- Read selected condensed vinyl stereocenters and bracketed alkoxide/tosylate
  pairs from text PDFs. Replay Williamson substitution with an editable
  `second` partner. Explain the course-model rearrangement path separately
  from evidence for product predominance.

- Explain individual reaction paths in the dashboard and candidate table.
  Distinguish potential minor products, uncertain competitors and unfavorable
  routes, including those outside the major-product picker.

- Extract numbered PDF prompts and selected curved-arrow exercises, track
  charged coproducts, count carbon neighbors and compare an aqueous alcohol
  series. Read paired diaryl stereocenters and replay supported hydration
  hydride shifts and stereochemical branches.

- Index exam PDF topics, split aligned two-column grids, and work through editable synthesis, mechanism and concept questions in Problems. Replay supported Grignard deuterolysis and terminal alkyne deprotonation.

- Read selected boxed and vertical PDF reactions. Track deuterium in BD3 oxidation and Grignard D2O workup, compare aqueous oxymercuration products, and inspect the alcohol intermediate before PCC oxidation.

- Replay a selected mechanism with `path_number` or **Explain selected path**. Compare 1,2 and 1,4 chloride capture, distinguish methyl and hydride migration, and inspect imine geometry. Recognize singular major-product prompts and distinguish visible answers from ranked groups.

- Compare radical faces, transfer anti elimination geometry, evaluate trans-decalin junction elimination and model selected hydride shifts and dibromide substitutions. Inspect an ammonium intermediate or an ordered aryl Grignard workup.
- Read numbered blanks and boxed intermediates, split solvent lines, drawn peroxide, dimethylamine and potassium tert-butoxide. Check the intermediate structures in the dashboard's ordered steps.

- Improve fine dashed bromide readings, review bridge perspective and paired furan drawings, and recognize explicit major-product requests. Preserve oxygen and alkene geometry in furan cycloaddition and compare steric approaches to a trans-fused alkene.
- Review printed product formulas, filter predictions and arrow replays, and inspect excluded candidates and structure checks. Compare irreversible allylic capture, preview a printed bridged bromide and evaluate conditional elimination on fully specified 2-halonorbornanes.
- Open structured problems, molecular files, embedded PNG SMILES and spectrum images in editable dashboard workspaces.
- Locate blank product rows on upright exam pages and review starting structures, reagent profiles, partners and solvents before prediction.
- Replay two ordered sequences with intermediates, count all fragments of supported aqueous ester hydrolyses, and expand recognition of drawn partners, catalysts and workups.
- Compare printed structures in grayscale and recognize additional drawn bases, salts and catalysts. Preserve syn stereochemistry in alkene hydrogenation and methylene transfer predictions. Replay terminal bromoether stereoisomers, thiolate ring closure and selected ethyl shifts.
- Add five- and six-membered cyclic hemiacetal formation, expose ketal protection and amine condensations in reagent prediction, and compare new stereochemistry for terminal hydroboration, hemiacetals, imines and enamines.
- Preview handwritten rings, alkenes and attached labels. Read isolated chemical labels locally with optional PP-OCRv6 or type a supported abbreviation such as MeOH in Problems.
- Read single molecular drawings and simple right-arrow schemes from pixels using optional local MolVec. Review and edit redraws before sending them to the workspace or planner.
- Improve scanned drawings with joined EtO recognition, frame cleanup and a thin-stroke preview. Calibrate distorted NMR panels with editable intermediate ticks estimated from the printed scale.
- Convert labelled singly charged HRMS ions to neutral mass. Recognize supported split IR scales and estimate apparent proton couplings at a supplied frequency.
- Support optional pooled estimates for rare NMR environments in extended local V2 models.
- Add seven constrained forward and reverse transformations and a terminal alkyne cut. Extend exact-stock planning for ethyne, protected ester additions, epoxide opening and alcohol acylation.

## 1.10.0

### Synthesis and stereochemistry

- Check actual aryl iodides and supported organozinc and Grignard halides in reverse coupling searches.
- Add Miyaura borylation with explicit diboron, aryl Bpin Suzuki coupling and aryl Bpin hydrolysis.
- Optionally rank routes by modeled competition and replay displayed steps to distinguish co-products, alternative sets and preference evidence.
- Enumerate both geometries of flexible diaryl eliminations, replay the E2 arrows and list compatible final stereoisomers on target-variant routes.
- Reject overfilled carbon sites before proposing reverse alkyne reductions or Michael cuts.
- Keep explicit terminal deuterium out of alkyne rules that assume an implicit hydrogen.

### Spectroscopy and installation (includes the unreleased 1.9 preview)

- Read manually calibrated spectra from PNG, JPEG or PDF, edit peak positions and transfer them to unknown comparison or Overlay.
- Assist linear axis calibration and ¹H review with optional solvent and water filtering, tentative multiplet groups and printed relative integrals.
- Read faint ink with adjustable contrast and convert IR wavelength axes in µm or nm to cm⁻¹. Keep near-IR data outside the mid-IR solver.
- Select CHNO formulas by neutral mass, search additional small single-N structures, and compare supporting evidence, conflicts and follow-up experiments.
- Link predicted NMR lines and atoms. Add an optional local V2 shift model with solvent corrections and unordered CH₂ estimates.
- Add read-only installation diagnostics and experimental IR/EI comparison benchmarks.

## 1.8.1

- Load RDKit's native `rdFMCS` extension only for `common_structure` and `structure_difference`. A Windows Application Control block on this extension no longer prevents toolkit startup.

## 1.8.0

- Retrieve numerical NMR and MS lists from PubChem by compound name or CID. Compare 1D NMR with predictions and export the source, conditions and plot.
- Add offline mirror plots, one-to-one provisional peak matching, atom highlighting, IR and EI JCAMP-DX import, and a synthesis product/intermediate shortcut.
- Add signed three-spin simulations and local GISSMO matrix support. Screen selected acyclic CH₂ sites and optionally estimate separate shifts using a locally trained nmrshiftdb2 model.
- Add [assigned-shift and spin benchmarks](benchmarks/v180/README.md). Training files, source spectra and fitted models stay local.

## 1.7.1

- Fix hidden ¹H and ¹³C labels, combine coincident proton intensities and keep integral traces clear of labels. Identify nuclei without shift estimates.
- Show approximate substituent shifts and a second-order simulation for supported benzene rings. Dibenzo-p-dioxin now displays both 4H groups and an 8H aromatic trace.
- Correct ethene splitting and missing positions for formaldehyde, pyrrole and supported imines.
- Add a reproducible [synthesis-product plotting audit](https://github.com/leerajiv19-create/organic-chemistry-toolkit/blob/v1.7.1/benchmarks/synthesis_nmr.py) covering 592 structures. One ylide carbon has no shift estimate. These checks validate display and counting, not experimental accuracy.

## 1.7.0

- Compare ¹H and ¹³C shift ranges against 66 published assignments. Improve nitrile, sulfoxide and chlorinated environments and symmetric aromatic splitting. Plot supplied site-specific J values in the tool index and include a decoupled ¹³C diagram in Spectroscopy.
- Model Br₂ and Cl₂ in methanol, including competing halide capture. Show numbered curved arrows and a transfer key for verified mechanisms, including water and methanol opening of halonium ions.
- Recover alkene geometry from vicinal haloethers and verify the forward stereochemistry. Explain rejected final stereo variants without counting them as exact routes.
- Extend offline structure naming. Open Molfiles and save portable JSON projects with the active molecule, library and notes. Print or save a PDF from exported HTML.
- [Benchmark report](https://github.com/leerajiv19-create/organic-chemistry-toolkit/blob/v1.7.0/benchmarks/v170/README.md): Chemistry Steps remains at 37/41 strict reverse targets. The NMR comparison is a development panel, not a blind test.

## 1.6.1

- Separate nearby proton labels and show exchangeable OH/NH as illustrative unsplit envelopes under fast exchange. The default ethanol quartet and triplet are unchanged.
- Include the predicted proton spectrum, full tables, calculation status, selected route diagrams and current quiz state in HTML reports. Isolate interactive 3D views; those require internet access and WebGL. Regenerate older exports after restarting the kernel.

## 1.6.0

- Open the Jupyter dashboard on Home with responsive navigation, global search, favorites, light/dark themes and optional local progress. Add reusable drawing fields, product transfers, reaction and mechanism comparisons, visual route trees, linked NMR and 2D plots, course study hubs and timed exam navigation.

- Expand autonomous stock search with two-level coupling partners, mapped benzylic oxidation, tetralin aromatization, explicit alcohol acylation, malonate ring cuts and temporary protection. Show branch dependencies and competing products. Add template exclusions, a disfavored-step filter, per-gap puzzle answers and exact inventory audits of optional AI suggestions.

- Show expanded first-order ¹H splitting patterns and preserve pasted multiplicities during peak transfer.

- Draw continuous mid-IR transmittance curves, add eight editable examples and support measured %T traces. Keep independent peak lists when switching spectra and reject NMR shifts in the IR viewer.

- Add interactive spectroscopy with editable investigations, drawn candidates, atom and peak highlighting, CSV/TSV peak plots, assignment downloads and reproducible Python calls. Compare partial NMR data, DEPT-135 phases, COSY/HSQC/HMBC cross-peaks, explicitly absent IR patterns and neutral exact mass. Support measured vicinal couplings, multiple aromatic envelopes and corrected cyclic acetal equivalence.

- Compare syn/anti aldol products, enolate faces and dehydration geometry. Model selected Diels–Alder orientations, Claisen geometry, Cope and thermal ring closures, oxime geometries, ketene oxygen transfer and aryl aldehyde migrations.
- Replay radical HBr propagation with fishhooks, direct and rearranged halide capture and a bridged epoxide expansion. Add aryl organocuprate coupling and crowded para acetylation. The registry now has 419 forward templates.

- Compare ketone Re/Si hydride attack and replay through protonation. Add `enumerate_faces=True` for optional mirror-image candidates and narrow NaBH4 preferences for selected alpha-chloroketones and hydroxymethylcyclopentanones.

- Replay E and Z Wittig candidates with atom origins and phosphine oxide. Preserve existing alkene geometry and targets with unspecified geometry. Leave methyl/formyl ylides unranked.

- Replay cyanide and azide epoxide opening through workup. Favor trans-diaxial opening on simple, stereochemically specified trans-decalins while retaining the alternative site.

- Complete the Phase 2 manual review through chapter 42: 443/444 problems sampled, including 295 checks for chapters 31–42. Add snapshot verification and evidence labels. Add thermal cyclobutene geometry, Beckmann, Curtius and pinacol rearrangements, internal epoxide opening, radical closures, tethered cyclopropanation and acyl Stille coupling.
- Add optional `tautomers(..., retain_stereo=True)`, arylhydrazone shifts, first-order vinyl dd/dq patterns and selected pyridine pKa trends. Avoid carrying an alpha-carbon configuration through a planar enolate.
- Add 131 initial Clayden chapter 25–30 checks and audit chapters 19–24. Add stereospecific Peterson eliminations, pyrrole bromination, ketal cleavage with conjugation and broader enamine, alkylation and Claisen coverage.

- Add 95 Clayden chapter 19–24 checks, endo bromoether formation, activated aromatic substitutions, alkoxybenzene Birch candidates, enol shifts and conjugate hydride reduction with arrow replay.

- Audit the original 83 Clayden chapter 13–18 checks and preserve a separate corrected 87-check panel. Add an editable optical rotation calculator, mirror-pair and CIP details, equal-coupling proton NMR estimates, single-chair inspection and cyclic alpha-haloether capture.

- Add 81 Clayden chapter 7–12 checks and expand conjugation, tautomer reporting, fused aromaticity, acidity comparisons, enolate symmetry and lactone Grignard additions.

- Add 79 Clayden probes, optional atom details in `hybridization`, acetal and hemiacetal recognition, reactive sites, 1,4-dioxane naming and first-order vinyl doublets.

- Add Exams with 36 original questions across three courses, optional drawing, timed grading, hints, worked explanations and in-dashboard chapter scores and retries.

- Add CHMB41 and CHMB42 dashboard tabs with 50 editable offline exercises, Python examples and expandable explanations. Book shortcuts switch between the three courses without losing edits.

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
