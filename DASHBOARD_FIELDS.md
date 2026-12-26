# Dashboard field guide

Open Field guide at the top of the dashboard for screen labels. In Tool index or a course form, choose a function and expand “What do these parameters mean?” or hover over an input. Required means the function needs a value. Default is what Python uses when you omit that argument. The dashboard may start with a different worked example. None means no value supplied; True and False mean checked and unchecked. Some inputs depend on each other, so read the field notes. In Tool index, enter single SMILES such as CCO directly. For lists, keep the brackets and quotes, for example ['CCO', 'CCBr']. Dedicated screens may use lines or semicolons instead.

## Screens

- [Synthesis Studio](#screen-0)
- [Draw, molecules and navigation](#screen-1)
- [Reactions and mechanism editor](#screen-2)
- [Reaction sequences](#screen-3)
- [Blind Test Studio](#screen-4)
- [Synthesis and reaction networks](#screen-5)
- [Retro and route comparison](#screen-6)
- [Spectra: compare unknowns](#screen-7)
- [Spectra: plots, overlay and simulation](#screen-8)
- [Spectra: reading a plot image](#screen-9)
- [Reaction reasoning](#screen-10)
- [3D approach](#screen-11)
- [Structure elucidation](#screen-12)
- [Stereo studio](#screen-13)
- [Lab calculators](#screen-14)
- [Problems, courses, exams and practice](#screen-15)
- [Function parameters A–Z](#functions)

<a id="screen-0"></a>

## Synthesis Studio

**Example collection** — Choose General, CHMB41 by chapter or CHMB42 by lecture. Browsing changes the prompt only. From a course tab, Open topic in Synthesis Studio loads the first related project. Undo restores the previous scheme.

**Studio example** — Select a practice project. Load example opens it for editing. Run example loads and solves it. Run synthesis uses your current edits.

**Node / M1, M2, …** — One molecule in the scheme. Select its M number to edit it, receive a drawing or use it as a route target. Repeated M numbers refer to the same material.

**Structure** — Paste a molecule as SMILES, draw it, or enter ? for a gap. A clue such as formula:C2H6O specifies atom counts without specifying bonds.

**X / Y** — Horizontal distance from the left and vertical distance from the top of the board, in pixels. Moving a molecule does not change the chemistry.

**Arrow / A1, A2, …** — One transformation. Select its A number to insert a step before it or delete it and bypass its product. Numbers identify arrows, not necessarily execution order.

**Edit arrow** — New creates a connection. Choose an existing A number to change it. Click Set arrow to commit or Discard edit to cancel.

**From** — M number of the main starting molecule for this arrow, also called the substrate.

**Operation** — Enter a reagent profile such as NaOH to consider competing reactions, an exact template such as esterification for one transformation, or ? to solve for it.

**Partner** — Second molecule consumed in the step. Use Add node to draw or type the partner, then select its M number on the arrow. For a one-input step choose None. Do not put the solvent here.

**To** — M number of the molecule you want to follow after this reaction. Select a new unknown node to predict it.

**Solvent / °C** — Liquid medium and reaction temperature in degrees Celsius. Leave blank if unspecified. These apply to reagent profiles, not fixed templates.

**Choices** — Which operations to try at ? arrows. Separate names with semicolons, e.g. NaBH4; PCC. Blank searches compatible reagent profiles.

**Starts** — Possible structures for one unknown starting node, e.g. CCO; CCCO. Clear this field when every starting molecule is known.

**Steps** — Maximum total number of operations for Suggest routes to node. That search uses known starting nodes independently of the drawn arrows.

**Scheme** — Select one complete solution to review. Apply scheme copies its answers into gaps. First in the list does not mean favored.

**Inspect** — Choose the solved arrow for Replay arrow, or click an arrow in the solved diagram. Only supported matching mechanisms replay.

**Open project** — Select a saved synthesis.json file to restore the molecules, positions, arrows and clues. Save project creates a download link.

**Worked example** — Make ethyl acetate: M1 = CC(=O)O (acetic acid), M2 = CCO (ethanol), M3 = ?. Set From M1, Operation esterification, Partner M2 and To M3. Set arrow, then Run synthesis. Compare with CCBr plus NaOH: NaOH is the Operation and Partner is None.

<a id="screen-1"></a>

## Draw, molecules and navigation

**Active SMILES / SMILES / Molecule** — Text describing the atoms and bonds. CCO means ethanol. Use drawing transfers the sketch; check the preview and stereo marks.

**Saved structures / Library** — Select a previously saved molecule to recall. Project notes are your own text stored with the drawing project.

**Try PubChem if unknown** — Allow a network lookup if local naming fails. This can send the structure’s InChIKey to PubChem.

**Send to** — Destination and field to fill. Studio node replaces the currently selected M number; Target sets the desired product.

**Puzzle position** — Structure to replace in the puzzle list. Start = 1, first product = 2.

**Analysis / Method** — Calculation to perform on the current structure, for example functional groups or a projection. The 3D viewer rotates the same structure.

**Find / Matches** — Search for a tool or topic, then choose the destination from the matches.

**Mode / Theme** — In display settings these change the workspace presentation, not the prediction.

**Remember on this computer** — Save dashboard preferences and progress locally between sessions.

**Also test rdFMCS** — Include the optional common-substructure extension in the installation check.

**Search / Category / Function / Show examples** — Filter the Tool index by words or subject, then pick a function. Show examples includes runnable calls. The parameter guide uses those exact function names.

<a id="screen-2"></a>

## Reactions and mechanism editor

**Typed reagent** — Override the list with a supported name, formula or explicit ion, e.g. [Na+].CCCC[O-]. Leave Partner empty when already specified. Clear this field to use the list.

**Practice question** — Select a worked prompt to populate the inputs. Editing switches to a custom reaction.

**Substrate** — Starting molecule that undergoes the reaction. Enter SMILES, e.g. CCBr.

**Reagent / Reagent profile** — Reagent profile such as NaOH. Prediction also accepts supported common names, formulas or explicit ion SMILES. Leave Partner blank when already supplied by the reagent.

**Partner / Partner SMILES** — Other reactant as SMILES in the template’s second position. Leave blank for a single-input reaction.

**Solvent** — Reaction medium, e.g. water or MeOH. Blank means unspecified. Supported profiles can change predictions with solvent.

**Temp (°C)** — Reaction temperature in °C. Leave blank if unknown. Only condition-sensitive models use this value.

**Product formula** — Known molecular formula of the product, e.g. C8H16O. Leave blank for no formula constraint.

**Compare ketone faces / Compare stereochemistry / Enumerate faces** — Compare attack from either side of a flat site. For LDA alkylation this is the carbon next to the ketone. For heated acid dehydration of simple open-chain alcohols, compare E and Z. Extra stereoisomers are possibilities, not a preference.

**Major product requested** — Ask for a supported preference. If the model cannot rank the alternatives, inspect all candidates.

**Product** — In Reactions select a predicted product to reuse. In the editor enter your proposed final product as SMILES, including required stereo.

**Path** — Select the modeled mechanism to practice. The same substrate can have more than one pathway.

**Practice / Chapter / Lecture / Lesson** — Choose Custom for your own inputs or CHMB41 or CHMB42 for course practice. Select the unit and PDF page range. View-only lessons have no graded arrow path.

**Edit step** — Move between supplied intermediates without losing the arrows you entered. Changing the lesson, inputs or path clears your attempts.

**Check step / Check mechanism** — Grade the current arrows or every step of the selected path. Arrow order within one step is flexible; direction, count and endpoints matter. Use Compare product separately for product stereo.

**Hint / Show solution** — Ask for the action, then the electron sources. Show solution opens the worked path at the current step without filling in your answer.

**Arrows** — Click an electron source then its destination, or type 3>1; 1-2>2. Here 3 is an atom, 1-2 a bond. Use the displayed zero-based indices, including explicit H. Separate arrows in one step with semicolons.

<a id="screen-3"></a>

## Reaction sequences

**Starting SMILES** — Enter or draw one molecule. The run starts from this structure, with no reagent left over.

**Sequence example / Load sequence** — Choose a teaching sequence and load it to replace the editable rows. Run sequence follows the current rows in order.

**Reagent / Partner SMILES** — Choose one operation. For explicit Grignard supply R[Mg]X and add H3O+ as its own step. The net option includes workup.

**Isolate and dry / Isolate SMILES** — Copy the exact neutral organic product from the preceding step. This assumes separation and drying. It cannot acidify a carboxylate, change stereochemistry or supply a missing product.

**Solvent / Temperature (°C)** — Give the reaction medium and temperature only when known. Some profiles use conditions to rule out a path; others do not model their effects.

**Equivalents** — Moles per mole of reacting molecule. For explicit addition use at least one. Workup also consumes any extra Grignard reagent. Blank assumes enough.

**Branch limit / Inspect branch** — Keep up to 32 histories. If the limit is reached, some alternatives are omitted. Choose a branch to inspect drawings, charges and stops.

**Use as start / Open in Workspace** — Reuse the selected structure without carrying over its history, or send it to the molecular drawing workspace.

<a id="screen-4"></a>

## Blind Test Studio

**Saved assessments / Recheck saved predictions** — Paste the contents of a downloaded assessments.json (up to 50 graded questions). The original prediction is checked against its digest and regraded. The new run is a separate development comparison. Review gains and losses before downloading.

**Question ID** — Record the source, number and part. Keep the answer out of this label.

**Substrate / Partner** — Type or transfer the starting structure and, only if needed, a second reactant. Check the drawing and stereo before locking.

**Reagent / Solvent / Temp (°C) / Product formula** — Use the question's conditions. Clear example values when unknown. Only enter a formula supplied in the question.

**Grade exact stereo** — Require configuration as well as connectivity. Turn off before locking if the question leaves geometry open. Isotope labels still count.

**Grade favored set** — Compare the overall preferred outcomes with a major-product key. An unranked candidate cannot pass this check.

**Lock prediction** — Save the prediction JSON before viewing the key. The SHA-256 fingerprint detects changes against the saved digest; it cannot prove when you opened the key.

**Expected groups** — One possible outcome per line. Join molecules made together with dots, repeating identical fragments. Enter both members of a racemate on separate lines.

**Compare with key** — Included means every expected group appears. Equal set also requires no extra groups. Read missing and extra entries before diagnosing a chemistry error.

**Build assessment PDF / New question** — Save the individual report or download session assessments before closing. New question clears the key and ID but retains conditions for editing.

<a id="screen-5"></a>

## Synthesis and reaction networks

**Use** — In Reactions, Predict uses a reagent. Named template applies a specific rule. Mechanism editor lets you draw electron movements.

**Workflow** — In Named template, choose Single reaction for one input or Coupling for two. In Synthesis, choose Studio, route search, a network or a comparison. Find Validation under Advanced.

**Studio** — Scheme edits a freeform reaction board. Sequences follows the products of successive reagent steps. Switching keeps each editor’s work separate.

**Starting material / Network start** — Starting structure as SMILES, including any required stereochemistry.

**Second reactant** — Other reactant as SMILES in the template’s second position. Leave blank for a single-input reaction.

**Target** — Structure you want to make, as SMILES. Specify required stereochemistry explicitly.

**Category / Filter reactions** — Narrow template names by reaction family or search text. Select Reaction to choose the actual rule.

**Reaction / Add template** — Pick a named transformation. Add copies the selected name to the relevant list.

**Major only** — Keep predicted major outcomes where the model distinguishes them. This cannot resolve an unranked choice.

**Show structures / Explain products** — Draw the outputs or include the model’s reasons and bond changes.

**Rank by** — Ranking rule: shortest, balanced, selective, stereospecific, no_protection or teaching. Ranking does not predict yield.

**Maximum steps / Max route steps** — Maximum number of reaction arrows allowed in a route.

**Chemistry Online** — Choose a practice exercise to load its starting material, target and suggested search restrictions.

**Node limit / Max compounds** — Search budget in structures, not steps per route. A low budget may stop the search early.

**Routes to compare / Max routes** — Limit the number of alternative paths shown.

**Available partners** — Second reactants available to coupling steps. Enter SMILES separated by semicolons.

**Expand small co-products** — Allow small co-products to become starting points for further steps.

**Depth** — Maximum number of reaction steps away from the starting molecule.

**Draw forward arrows only** — Draw arrows only in the forward direction.

**Network view / Destination** — Choose a diagram, compound list or path report. Destination is the end molecule selected from the generated network.

**Templates / Restrict to listed templates** — One allowed rule per line. Enable the restriction to search only those rules.

**Steps** — One operation per line, in order. For a coupling write the template name, a vertical bar and partner SMILES.

**Compare** — One template per line to try independently on the same starting material.

**Product sets per reaction** — Maximum illustrated sets for each template. Raise this number and rerun to see more. The comparison table includes all returned sets, including those marked replay only.

**Choose intermediates** — Tell the chain which product to follow, for example 1=CCCCO. Separate choices with semicolons.

**Follow a unique major product** — Follow a unique predicted major product automatically. Ambiguous choices still need your selection.

**Leaving group** — Group departing during elimination. Choose the type present on your substrate.

**Bulky base** — Model a sterically hindered base that tends to remove a more accessible hydrogen in supported eliminations.

**Show / Mechanism / Check** — Select the library or analysis to display, the mechanism to illustrate, or the validation panel to run.

**Product or intermediate** — Select a returned structure to send to Predict spectra.

<a id="screen-6"></a>

## Retro and route comparison

**Reverse search / Example** — Choose a precursor tree, one-step cuts or full route comparison. Load route example opens Compare routes with editable inputs and search limits.

**Example level** — Filter by difficulty without changing the current inputs. Show hint reveals a strategy prompt. Select All examples to browse the full list.

**Target** — Structure you want to make, as SMILES. Specify required stereochemistry explicitly.

**In stock / Stock molecule** — Enter available structures separated by semicolons or add a single stock molecule. Exact identity matters.

**Depth / Total steps** — Depth counts levels along a branch. Total steps counts every reaction across branches.

**Node limit** — Search budget in structures, not steps per route. A low budget may stop the search early.

**Check forward reactions** — Run the proposed forward reaction to see whether it regenerates the target.

**Require exact stereo** — Require exact stereochemistry at each step. Turn off only to review unresolved proposals.

**Allow extra final stereo** — Permit extra stereo detail at the final target only, never a contradiction of specified configuration.

**Try protection** — Allow temporary masking and later restoration of functional groups in supported routes.

**Skip disfavored steps** — Skip routes that rely on an outcome classified as disfavored.

**Prefer fewer competing steps** — Prefer routes with fewer disfavored or competing outcomes when comparing plans.

**Review competing products** — Include a review of competing products at each proposed step.

**Route priority** — Order the routes found. Balanced uses the usual penalty; shortest counts steps; minimal protection counts masking and removal; stock carbon prefers more target carbons traced to inventory; convergent minimizes the longest chain of dependent steps. Stereo, missing stock and requested selectivity still come first.

**Exclude templates** — Exact transformation names to avoid, separated by semicolons.

**Required start** — Select a molecule that the route must consume. The form includes it in stock.

**Allowed reagents** — List of allowed reagent profile names, e.g. ['NaBH4']. Each step must match one. Empty means unrestricted.

**Make intermediate** — Exact intermediate that must be made and consumed. Remove it from inventory and do not use the target itself.

**Last template** — Exact template name required for the last forward step, e.g. esterification.

**Diversify final cuts** — Show different last steps or precursor combinations before repeats within each stereo and stock tier.

**Only from stock** — Require every structural starting material to be in inventory, rather than proposing missing purchases.

**Trace all target carbon to stock** — Require all target carbon atoms to be traced to supplied stock, including carbon from coupling partners.

**Use local AI suggestions** — Use an optional locally configured model to suggest cuts. Suggestions still need a toolkit replay.

**Search order** — Search order: guided, astar, breadth, learned (stock distance) or hybrid (product bond changes). Both models run locally.

**Forward levels** — Levels explored from stock. Zero disables forward expansion. One can prepare both partners independently before a reverse cut joins them. Total steps counts both preparations.

**Routes to show** — How many ranked route alternatives to request.

**Draw routes** — Display the route diagram and interactive step inspector.

**Route / Compare two routes / Step / Structure** — Pick a plan, then a reaction and a molecule within it. Compare opens a second independent selection. Open in Studio copies an exact route for editing.

<a id="screen-7"></a>

## Spectra: compare unknowns

**Investigation** — Select an example or a blank investigation. Review the supplied measurements before comparing.

**Formula / Candidate SMILES** — Enter a formula for bounded structure generation or one candidate SMILES per line. With both, the formula filters the list.

**¹H peaks** — One proton signal per line: shift in ppm, splitting, H count. Example: 1.25 t 3. Use ? for unknown splitting.

**¹³C ppm** — List of observed carbon shifts in ppm, in the order used by DEPT and cross-peaks.

**DEPT-135** — One phase per carbon signal: +1 for CH or CH₃, −1 for CH₂, 0 for absent, None for unknown.

**Cross-peaks** — One per line. HSQC 1 2 links proton signal 1 to carbon signal 2. HMBC is longer range; COSY links two proton signals. Count from 1.

**IR cm⁻¹** — Observed infrared peak positions in cm⁻¹, e.g. [1740, 1240].

**Checked absent** — List only named IR patterns you checked and did not see. Unmeasured regions are not evidence of absence.

**Neutral exact mass (Da)** — Neutral monoisotopic mass in Da. Remove any adduct contribution before entering a measured ion mass.

**EI fragments (m/z)** — List of nominal integer EI fragment masses. Exclude molecular and isotope peaks. Matches break ties only.

**Mass tolerance (ppm)** — Mass tolerance in parts per million, not an NMR shift. Smaller values require closer agreement.

**Mass matches** — Select a candidate formula within tolerance. Use formula keeps your current structure list.

**Allow partial NMR lists** — Allow incomplete NMR lists without treating every unreported predicted signal as missing.

**Show candidates** — Maximum number of results to display, not a confidence threshold.

**Inspect structure / Assignment / Assigned atom** — Choose a ranked candidate, then an observed signal and the atom proposed to explain it.

**2D peak / Inspect** — Choose a measured correlation or linked site to highlight both proposed assignments.

**Comparison zoom / Enable plot and atom clicks** — Magnify the comparison or enable direct selection on the plot and structure.

<a id="screen-8"></a>

## Spectra: plots, overlay and simulation

**Spectrum / IR data / IR example** — Select the measurement type. For IR choose a peak list or a measured percent-transmittance trace. Loading a preset replaces the list.

**Peak data** — Paste CSV or tab-separated values following the current header. For proton NMR use ppm, integral, splitting. For mass spectra use m/z and intensity.

**Highlight row / Highlight NMR row** — Select a data row counting from 1. Where offered, 0 switches highlighting off.

**Zoom around row / Show integral** — Focus on the selected signal or add the cumulative area curve.

**Field (MHz) / ¹H frequency (MHz)** — Proton spectrometer frequency in MHz, e.g. 400. This converts ppm separations to Hz.

**δ A, B, X (ppm)** — Chemical shift of each modeled proton. A and B are on the same carbon in the coupled CH₂ exercise.

**J AB, AX, BX / J₁, J₂ (Hz)** — Coupling strengths in Hz between the indicated spins or for successive splitting groups. Keep measured signs for the spin model.

**FWHM / Linewidth (Hz)** — Full line width at half maximum. Larger widths make nearby peaks harder to resolve.

**GISSMO XML** — Optional local spin_simulation.xml file replacing the manual spin shifts and coupling constants.

**Compound name or CID / Numeric spectrum** — Identify a PubChem compound and choose a reported measurement with numeric peaks.

**Compare 1D NMR with prediction** — Overlay the reported proton or carbon data with a prediction for the same compound.

**Compare molecule / Method** — Structure to test and spectral method to use for the comparison.

**Observed positions / Match tolerance** — Measured peak locations and maximum separation for pairing, in ppm for NMR, cm⁻¹ for IR or m/z for EI.

**Local shift model / Shift model JSON / Shift estimates** — Choose a fitted shift model file and its estimation method. Leave blank for built-in rules.

**Prediction solvent / Proton model JSON** — Select the NMR medium. Optionally supply a local V2 model path for proton centers. Blank uses rules.

**IR or EI JCAMP file** — Local numeric JCAMP-DX spectrum to read instead of manually entered positions.

<a id="screen-9"></a>

## Spectra: reading a plot image

**PDF page / Image type** — Choose the page starting at 1 and the kind of spectrum in the image.

**Left / right pixels and Top / bottom pixels** — Crop to one plot. Keep text and unrelated traces outside the box.

**Left axis value / Right axis value** — Printed values at the chosen horizontal endpoints. Keep the original direction, even if it decreases.

**Downward peaks (%T) / Thin scanned IR trace** — Use troughs for transmittance. Thin-trace mode helps follow faint lines across small gaps.

**Printed IR axis / Read split IR scale** — Set the printed unit. Split mode handles a change in horizontal scale between two regions.

**Ink contrast / Prominence** — Contrast separates marks from background (0 = automatic). Higher prominence rejects weaker peaks.

**Keep my horizontal crop / Interior ticks** — Keep the outer limits for extrapolation. Enter pixel and printed value pairs to calibrate intermediate ticks.

**¹H solvent / Flag water in this solvent** — Choose the NMR medium to flag likely solvent or water peaks for review.

**Max line gap (ppm) / ¹H MHz** — Largest spacing for grouping nearby lines. Supply field frequency to estimate J values; 0 means unknown.

**Read printed integrals / Area per 1 H** — Read relative areas. Enter the area representing one proton to scale them; 0 leaves that conversion unknown.

**Reviewed peaks / Keep other evidence** — Correct detected positions before transfer. Keep other evidence preserves the other measurements in Compare unknowns.

<a id="screen-10"></a>

## Reaction reasoning

**Reasoning example / Load mixture** — Select a problem and load it. This replaces the mixture and clears optional training and answer fields. Energy inputs are independent.

**Mixture SMILES** — Separate partners with dots and show charges explicitly. Use Map electrons for atom numbers, estimated charges, resonance and donor or acceptor sites. Use Run local xTB only for one fully specified molecule.

**Move depth / State cap** — Discover paths explores up to 1–6 successive electron moves and 1–500 distinct mixtures including the starting one. A state may be an intermediate.

**Expected component** — Optional single SMILES checked after search against each mixture. Exact requires matching specified stereo and isotope labels. A spectator may also match.

**Training rows** — Optional analogue votes. Enter mixture | first move | + or - on each line. Use a different connectivity. Positive means observed support; negative means a known failure. Votes order checked paths only.

**Inspect path** — Choose a mixture to see its arrows. One number means an atom; a pair means a bond. Atom indices start at zero. Map labels start at one.

**Temperature °C / Medium label** — Temperature sets the energy scale. Type the solvent as a reminder; use data for that same medium and temperature.

**pKa acid / conjugate acid** — Enter the acid pKa and then the pKa of the protonated base with a space. Their second minus first gives log10 K.

**Product ΔG A B / Barrier ΔG A B** — Use kJ/mol from one reactant zero, A then B. Leave unknown pairs blank. Compare energies separates equilibrium activity and initial rate ratios.

<a id="screen-11"></a>

## 3D approach

**Example / Load example** — Load a worked structure, its analysis and default settings. Analyze approach samples 3D shapes.

**Substrate / Analysis** — Use one neutral molecule with stereochemistry. Choose chair or acyclic E2 to check alignment, carbonyl faces to compare clearance, or polar Felkin-Anh versus chelation for a supported alpha-alkoxy aldehyde.

**Conformers** — Number of attempts to generate shapes (1–128). Repeated shapes do not measure population.

**Probe radius (Å)** — Radius of the incoming sphere (0.5–2.5 angstroms). A larger sphere leaves less clearance. This is a geometric comparison, not a rate.

<a id="screen-12"></a>

## Structure elucidation

**Elucidation example / Load evidence** — Choose an exercise. Load evidence replaces all fields. Compare candidates tests the current inputs.

**Candidate SMILES** — One neutral, closed-shell organic molecule per line, up to 100. Leave blank to generate possible connectivities from a supported formula.

**Distinct carbon environments** — Optional exact symmetry count. Use only for a complete, resolved carbon spectrum. Accidental overlap can hide a signal.

**M+2/M ratio** — Optional intensity two nominal mass units above the lightest molecular ion divided by its intensity. Enter a fraction, e.g. 0.32. Allowed absolute difference: 0.05.

**Molecular formula / Known DBE** — Use plain counts, e.g. C4H8O2. DBE counts rings and π bonds. Leave blank to derive it from formula.

**IR bands (cm⁻¹)** — Observed wavenumbers separated by spaces. Missing bands are not treated as absent.

**Neutral mass (Da) / EI fragments (m/z)** — Use neutral monoisotopic mass (5 ppm tolerance), not an adduct. Enter integer fragment masses separately as tie breakers.

**Proton peaks** — Enter ppm, splitting and actual hydrogen count for each signal. Separate signals with semicolons, e.g. 1.25 t 3; 4.12 q 2. Use ? for unknown splitting.

**Carbon peaks (ppm) / DEPT-135 phases** — One shift per signal. In the same order enter +1 for CH or CH3, -1 for CH2, 0 for absent or ? for unknown.

**Allow unlisted NMR peaks** — Leave checked for partial spectra. Clear only if each supplied peak list is complete.

**COSY H:H / HSQC H:C / HMBC H:C** — Number signals from 1 in each list. Enter pairs like 1:3. COSY links neighboring protons, HSQC links H to its own carbon, HMBC links H to a carbon two or three bonds away.

**Inspect candidate** — Choose a compared molecule to view one proposed assignment. Atom numbers on the drawing start at zero.

<a id="screen-13"></a>

## Stereo studio

**Attempts / Within (°)** — For Newman accessibility choose how many conformers to sample and the allowed angle difference. A miss does not rule out a reactive geometry.

**C=O carbon** — For Carbonyl faces enter the zero-based carbonyl carbon index, not its oxygen.

**NaBH₄ in methanol, ordinary conditions** — Enable a conditional preference only for the supported anchored-chair reduction. Leave unchecked when conditions are unknown.

**Exercise / SMILES** — Choose a projection or conformation exercise and enter one molecule. Specify the configurations you want to preserve.

**a b c d** — Four bonded atom numbers in order, starting at zero. Look down b toward c; a and d define the torsion.

**Angle (°)** — Requested a–b–c–d torsion in degrees. For butane try 180 for anti or 60 for gauche.

**Backbone** — Top-to-bottom list of zero-based atom indices for the Fischer vertical chain. Leave blank for automatic selection.

**Rotate Fischer 180°** — Turn the entire projection upside down while swapping both sides. The configuration stays the same.

**Aldose / Anomer** — Choose a D or L sugar and the alpha or beta configuration at C1.

**Chair** — 4C1 and 1C4 are opposite chairs. A flip exchanges axial and equatorial without changing up and down.

**Attempts** — Number of 3D conformations to try. Sampling more can find other shapes; fewer may survive filtering.

**Kelvin** — Absolute temperature in kelvin. Room temperature is about 298 K.

**RMSD (Å)** — Heavy-atom alignment distance in Å below which similar conformations are treated as duplicates.

<a id="screen-14"></a>

## Lab calculators

**Calculation** — Select the quantity to calculate. The required measurements change with the task.

**Reactants** — One row per substance: SMILES, mass in g, balanced coefficient. Example: CCO, 4.6, 1.

**Product** — Desired product structure as SMILES. Use its balanced coefficient separately.

**Product coefficient** — Coefficient of the desired product in the same balanced equation as the reactant rows.

**Actual mass** — Mass of product actually isolated, in g. Omit if only theoretical yield is known.

**Step yields** — Comma-separated percentages in reaction order, e.g. 85, 92, 76.

**Solute** — Structure of the dissolved compound, e.g. CCO. Supply two of the following three quantities.

**Mass · g** — Mass of solute in g. Supply two of mass, final volume and molarity.

**Volume · mL** — Final volume of solution in mL. Omit to calculate it from mass and molarity.

**Concentration · mol/L** — Concentration in mol/L. Omit to calculate it from mass and volume.

**Stock · M** — Initial stock concentration in mol/L.

**Final · M** — Desired concentration after dilution in mol/L.

**Final volume · mL** — Total volume after dilution in mL, not the volume of added solvent.

**Initial · g** — Mass before the recovery or purification step in g.

**Recovered · g** — Mass recovered after that step in g.

**Pure mass · g** — Mass of pure compound required, in g.

**Purity · %** — Reagent purity as a percentage, e.g. 95 for 95%.

<a id="screen-15"></a>

## Problems, courses, exams and practice

**Problem example / Problem text** — Load a sample or type a question using the labeled input lines shown in the example.

**Drawing page / Exam page / Exam question** — Choose the source page or numbered exercise containing the individual drawing you want to inspect.

**Drawing left / right and Drawing top / bottom** — Crop around a single molecule. Exclude text, arrows and neighboring structures.

**Uneven lighting** — Compare readings under different contrast settings. Review disagreements against the original image.

**Reaction row / Use as / Chemical label** — Choose a reaction and the role of the recognized structure. Verify the text or structure before using it.

**Row temperature (°C) / Reaction solvent** — Conditions for that reaction only. Leave unknown values blank.

**Exam part / Part label / Part inputs** — Choose the item in a worked answer, give it a label such as 2b and enter the corresponding inputs for that item.

**Course / Course topic / Chapter / Topic / Difficulty** — Filter examples or questions by syllabus, subject and level.

**Lecture mechanism** — In CHMB41 or CHMB42, choose a pathway. Reaction shows the reagents and product. Select Full mechanism for the numbered stages. Arrow playback adds a scrollable sequence, Replay path and CDXML export.

**View lecture page / PDF page** — Use Choose PDF to select your own chapter or lecture file. Change PDF page if the numbering differs. Hide lecture closes the page. Both tabs work without a PDF.

**Mode** — Practice gives feedback; Timed exam withholds it until grading; Adaptive tutor prioritizes misses and scores first attempts.

**Questions / Minutes / Focus mode** — Set the session size and timed duration. Focus hides navigation but does not pause the timer.

**Question / Question navigator** — Select a prompt or revisit an exam item. Submit changes before finishing.

**Answer / Your answer / Answer SMILES** — Choose an option or provide the requested structure. Include specified stereochemistry.

**Try other structures** — Explore alternative structures for the practice problem.

<a id="functions"></a>

## Function parameters A–Z

Find the function name in **Tool index** to run its editable example.

### `acid_base`

- `pKa` (`required`) — One pKa, successive pKas such as [2.15, 7.20, 12.35], or H2SO4 for sulfuric acid.
- `pH` (`default: None`) — Solution pH at which to evaluate protonation.

### `acidic_sites`

- `name` (`required`) — Molecule to study. Paste a SMILES structure such as CCO for ethanol. Include stereo marks when configuration matters.

### `acyclic_addition`

- `name` (`required`) — Molecule to study. Paste a SMILES structure such as CCO for ethanol. Include stereo marks when configuration matters.
- `partner` (`default: 'C[Mg]Br'`) — Grignard reagent as a structure, e.g. C[Mg]Br. Its carbon adds to the aldehyde.
- `model` (`default: 'Felkin-Anh'`) — Facial approach model: Felkin-Anh, Cram or chelation. Compare assumptions before assigning a preferred product.

### `aldol_geometry`

- `enolate` (`default: 'Z'`) — E or Z geometry of the starting enolate, not the product.
- `transition` (`default: 'chair'`) — Assume a chair-like or open transition state. The open model has no unique geometry rule.

### `all_synthesis_paths`

- `G` (`required`) — Forward reaction graph. Use @demo_graph for the sample, @graph for the last network or @G for a notebook variable.
- `starting` (`required`) — Starting structure as SMILES, including any required stereochemistry.
- `target` (`required`) — Structure you want to make, as SMILES. Specify required stereochemistry explicitly.
- `max_steps` (`default: 5`) — Maximum number of reaction arrows allowed in a route.
- `max_paths` (`default: 10`) — Stop after this many paths. Increasing it may take longer.

### `alpha_beta_carbons`

- `name` (`required`) — Molecule to study. Paste a SMILES structure such as CCO for ethanol. Include stereo marks when configuration matters.

### `aromatic_directing`

- `name` (`required`) — Molecule to study. Paste a SMILES structure such as CCO for ethanol. Include stereo marks when configuration matters.
- `return_details` (`default: False`) — Request the detailed data rather than the usual short result or display. Useful for inspecting individual entries.

### `aromaticity`

- `name` (`required`) — Molecule to study. Paste a SMILES structure such as CCO for ethanol. Include stereo marks when configuration matters.
- `return_details` (`default: False`) — Request the detailed data rather than the usual short result or display. Useful for inspecting individual entries.

### `arrhenius`

- `Ea` (`required`) — Activation energy in kJ/mol.
- `A` (`default: 10000000000000.0`) — Arrhenius pre-exponential factor, in the same units as the rate constant.
- `Tmin` (`default: 250`) — Lower end of the plotted temperature range in kelvin.
- `Tmax` (`default: 500`) — Upper end of the plotted temperature range in kelvin.

### `assign_ez`

- `name` (`required`) — Molecule to study. Paste a SMILES structure such as CCO for ethanol. Include stereo marks when configuration matters.

### `assign_rs`

- `name` (`required`) — Molecule to study. Paste a SMILES structure such as CCO for ethanol. Include stereo marks when configuration matters.

### `atom_economy`

- `reactants` (`required`) — List of (reactant SMILES, balanced coefficient) pairs. Do not include measured masses.
- `product` (`required`) — Desired product structure as SMILES. Use its balanced coefficient separately.
- `coefficient` (`default: 1`) — Number of product molecules in the balanced equation, not grams or percentage yield.

### `atom_indices`

- `name` (`required`) — Molecule to study. Paste a SMILES structure such as CCO for ethanol. Include stereo marks when configuration matters.

### `axial_equatorial`

- `name` (`required`) — Molecule to study. Paste a SMILES structure such as CCO for ethanol. Include stereo marks when configuration matters.
- `n` (`default: 50`) — Number of 3D conformations to try. Sampling more can find other shapes; fewer may survive filtering.

### `balance_reaction`

- `reactants` (`required`) — List of all reactant SMILES, without coefficients. Include all species needed for balance.
- `products` (`required`) — List of all product SMILES, including any small by-products.

### `basic_sites`

- `name` (`required`) — Molecule to study. Paste a SMILES structure such as CCO for ethanol. Include stereo marks when configuration matters.

### `boltzmann`

- `energies` (`required`) — List of conformer energies in kcal/mol on one scale. The lowest can be set to zero.
- `T` (`default: 298.15`) — Absolute temperature in kelvin. Room temperature is about 298 K.

### `build_registry`

No inputs required.


### `calibration_curve`

- `x` (`required`) — List of known standard values, usually concentrations in one consistent unit.
- `y` (`required`) — Measured responses in the same order as the standards, one per x value.
- `show` (`default: True`) — Display the tool’s plot, structures or report when it runs. Turn off to skip that display.

### `carbohydrate`

- `name` (`required`) — Try D-ribose, D-xylulose, D-glucose, D-fructose, sucrose, lactose, maltose, cellobiose or trehalose.
- `ring` (`default: 'auto'`) — auto: pyranose for aldohexoses, furanose for other cyclizable monosaccharides, fixed forms for disaccharides. Choose furanose or pyranose to specify a ring.

### `carbon_nmr`

- `name` (`required`) — Molecule to study. Paste a SMILES structure such as CCO for ethanol. Include stereo marks when configuration matters.

### `carbon_types`

- `name` (`required`) — Molecule to study. Paste a SMILES structure such as CCO for ethanol. Include stereo marks when configuration matters.

### `carbonyl_faces`

- `name` (`required`) — Molecule to study. Paste a SMILES structure such as CCO for ethanol. Include stereo marks when configuration matters.
- `center` (`default: None`) — Zero-based index of the carbonyl carbon. Specify it when several carbonyls are present.
- `show` (`default: True`) — Display the tool’s plot, structures or report when it runs. Turn off to skip that display.

### `chair_analysis`

- `name` (`required`) — Molecule to study. Paste a SMILES structure such as CCO for ethanol. Include stereo marks when configuration matters.
- `n` (`default: 100`) — Number of 3D conformations to try. Sampling more can find other shapes; fewer may survive filtering.
- `require_pair` (`default: True`) — Require both opposite chairs to be sampled. Turn off to inspect a single chair without a flip energy.

### `chair_flip`

- `name` (`required`) — Molecule to study. Paste a SMILES structure such as CCO for ethanol. Include stereo marks when configuration matters.
- `n` (`default: 100`) — Number of 3D conformations to try. Sampling more can find other shapes; fewer may survive filtering.

### `chair_reduction`

- `name` (`required`) — Molecule to study. Paste a SMILES structure such as CCO for ethanol. Include stereo marks when configuration matters.
- `hydride` (`default: 'small'`) — Choose small or bulky to compare the modeled direction of hydride approach.

### `check_balance`

- `reactants` (`required`) — Reactant SMILES or (SMILES, positive coefficient) pairs for the complete equation.
- `products` (`required`) — Product SMILES or (SMILES, positive coefficient) pairs, including by-products.
- `isotope_aware` (`default: False`) — Count isotope labels such as [2H] and [13C] separately from unlabeled atoms. Checks totals, not label positions.

### `chemical_reactivity`

- `name` (`required`) — Molecule to study. Paste a SMILES structure such as CCO for ethanol. Include stereo marks when configuration matters.
- `basis` (`default: '6-31g'`) — Quantum calculation basis set, e.g. 6-31g. Larger orbital descriptions generally need more computation.

### `chirality`

- `name` (`required`) — Molecule to study. Paste a SMILES structure such as CCO for ethanol. Include stereo marks when configuration matters.
- `return_details` (`default: False`) — Request the detailed data rather than the usual short result or display. Useful for inspecting individual entries.

### `chromatography_resolution`

- `t1` (`required`) — Retention time of the first peak, e.g. in minutes.
- `t2` (`required`) — Retention time of the second peak, in the same units as t1.
- `width1` (`required`) — Full baseline width of peak 1 in the retention-time units.
- `width2` (`required`) — Full baseline width of peak 2 in the retention-time units.

### `cip_priority`

- `name` (`required`) — Molecule to study. Paste a SMILES structure such as CCO for ethanol. Include stereo marks when configuration matters.
- `center` (`required`) — Zero-based index of the atom whose substituent priorities you want to compare. See atom_indices.

### `clear_cache`

No inputs required.


### `combustion_analysis`

- `sample_g` (`required`) — Mass of the original sample burned, in g.
- `co2_g` (`required`) — Mass of carbon dioxide collected, in g.
- `h2o_g` (`required`) — Mass of water collected, in g.
- `molar_mass` (`default: None`) — Known molar mass in g/mol to convert the empirical formula to a molecular formula.

### `common_structure`

- `name1` (`required`) — First molecule as SMILES. Use the first input position in the example.
- `name2` (`required`) — Second molecule as SMILES, in the other input position.

### `compare_acidity`

- `names` (`required`) — List of molecules to compare, for example ['CCO', 'CC(=O)O'].

### `compare_anomers`

- `name` (`required`) — Try D-ribose, D-xylulose, D-glucose, D-fructose, sucrose, lactose, maltose, cellobiose or trehalose.
- `ring` (`default: 'auto'`) — auto: pyranose for aldohexoses, furanose for other cyclizable monosaccharides, fixed forms for disaccharides. Choose furanose or pyranose to specify a ring.

### `compare_isomers`

- `name1` (`required`) — First molecule as SMILES. Use the first input position in the example.
- `name2` (`required`) — Second molecule as SMILES, in the other input position.

### `compare_reactions`

- `name` (`required`) — Molecule to study. Paste a SMILES structure such as CCO for ethanol. Include stereo marks when configuration matters.
- `reactions` (`required`) — List of template names to try separately on the same starting molecule.
- `second` (`default: None`) — Other reactant as SMILES in the template’s second position. Leave blank for a single-input reaction.
- `show` (`default: True`) — Display the tool’s plot, structures or report when it runs. Turn off to skip that display.
- `max_display` (`default: 3`) — Maximum number of structures or examples to show. This is a display limit.

### `compare_sugars`

- `name1` (`required`) — Sugar name including D or L, e.g. D-Glucose or D-Mannose.
- `name2` (`required`) — Sugar name including D or L, e.g. D-Glucose or D-Mannose.

### `compatibility_report`

- `name` (`required`) — Molecule to study. Paste a SMILES structure such as CCO for ethanol. Include stereo marks when configuration matters.
- `reaction` (`required`) — Name of the transformation rule (template), e.g. esterification. Use the exact library name, not product SMILES.
- `second` (`default: None`) — Other reactant as SMILES in the template’s second position. Leave blank for a single-input reaction.

### `competing_reactions`

- `Ea1` (`required`) — Activation barrier for pathway 1, in kJ/mol.
- `Ea2` (`required`) — Activation barrier for pathway 2, in kJ/mol.
- `G1` (`required`) — Free energy of product 1 relative to the shared starting state, in kJ/mol.
- `G2` (`required`) — Free energy of product 2 on the same scale as G1, in kJ/mol.
- `T` (`default: 298.15`) — Absolute temperature in kelvin. Room temperature is about 298 K.

### `compound_data`

- `name` (`required`) — Compound identifier for the online PubChem lookup, e.g. Ethanol.

### `conformations`

- `name` (`required`) — Molecule to study. Paste a SMILES structure such as CCO for ethanol. Include stereo marks when configuration matters.
- `n` (`default: 50`) — Number of 3D conformations to try. Sampling more can find other shapes; fewer may survive filtering.

### `conformer_population`

- `name` (`required`) — Molecule to study. Paste a SMILES structure such as CCO for ethanol. Include stereo marks when configuration matters.
- `n` (`default: 50`) — Number of 3D conformations to try. Sampling more can find other shapes; fewer may survive filtering.
- `T` (`default: 298.15`) — Absolute temperature in kelvin. Room temperature is about 298 K.
- `rms` (`default: 0.4`) — Heavy-atom alignment distance in Å below which similar conformations are treated as duplicates.

### `conjugation`

- `name` (`required`) — Molecule to study. Paste a SMILES structure such as CCO for ethanol. Include stereo marks when configuration matters.
- `return_details` (`default: False`) — Request the detailed data rather than the usual short result or display. Useful for inspecting individual entries.

### `cosy`

- `name` (`required`) — Molecule to study. Paste a SMILES structure such as CCO for ethanol. Include stereo marks when configuration matters.
- `show` (`default: True`) — Display the tool’s plot, structures or report when it runs. Turn off to skip that display.

### `coupling`

- `name1` (`required`) — First reactant in the template, e.g. CC(=O)O for esterification.
- `name2` (`required`) — Second reactant in the template, e.g. CCO for esterification. Input order matters.
- `reaction` (`required`) — Name of the transformation rule (template), e.g. esterification. Use the exact library name, not product SMILES.
- `return_details` (`default: False`) — Request the detailed data rather than the usual short result or display. Useful for inspecting individual entries.
- `max_outcomes` (`default: 1000`) — Limit on candidate outcomes considered for a reaction. A truncated search may miss products.
- `max_display` (`default: 12`) — Maximum number of structures or examples to show. This is a display limit.
- `major_only` (`default: False`) — Keep predicted major outcomes where the model distinguishes them. This cannot resolve an unranked choice.

### `course_checks`

- `cases` (`default: None`) — Custom checks: (label, reaction, input, partner or None, expected SMILES or None). Omit for the built-in set.

### `course_map`

No inputs required.


### `course_quiz`

- `n` (`default: 5`) — Number of practice questions to draw from this quiz.
- `interactive` (`default: True`) — Use an answer form instead of the noninteractive quiz output.
- `seed` (`default: None`) — Integer controlling random question selection. Reuse it to repeat a quiz.

### `course_reaction`

- `reaction` (`default: 'Sonogashira coupling'`) — Name of the transformation rule (template), e.g. esterification. Use the exact library name, not product SMILES.
- `name` (`default: None`) — First substrate as SMILES. Omit to use the course example.
- `second` (`default: None`) — Other reactant as SMILES for a two-input course example. Use the displayed reactant order.
- `show` (`default: True`) — Display the tool’s plot, structures or report when it runs. Turn off to skip that display.

### `dashboard`

- `tab` (`default: 'Home'`) — Dashboard section to open first, e.g. Synthesis or Exams.

### `degrees_of_unsaturation`

- `formula` (`required`) — Molecular formula, e.g. C8H8O2. This gives counts of atoms, not how they are connected.

### `dept_spectrum`

- `name` (`required`) — Molecule to study. Paste a SMILES structure such as CCO for ethanol. Include stereo marks when configuration matters.
- `angle` (`default: 135`) — DEPT pulse angle in degrees: 45, 90 or 135. It controls which carbon types appear and their signs.
- `show` (`default: True`) — Display the tool’s plot, structures or report when it runs. Turn off to skip that display.

### `diels_alder`

- `diene` (`required`) — Four-atom conjugated reaction partner as SMILES, e.g. C=CC=C.
- `dienophile` (`required`) — Reacting alkene as SMILES, including E/Z geometry when specified.
- `show` (`default: True`) — Display the tool’s plot, structures or report when it runs. Turn off to skip that display.

### `dilution`

- `stock_M` (`required`) — Initial stock concentration in mol/L.
- `final_M` (`required`) — Desired concentration after dilution in mol/L.
- `final_mL` (`required`) — Total volume after dilution in mL, not the volume of added solvent.

### `dipole_moment`

- `name` (`required`) — Molecule to study. Paste a SMILES structure such as CCO for ethanol. Include stereo marks when configuration matters.

### `draw_mechanism`

- `smiles` (`required`) — Molecular structure in SMILES notation. Separate disconnected species with a dot, e.g. [OH-].CCBr.
- `arrows` (`default: None`) — List of (source, destination, curvature) entries. Use zero-based atom numbers or pairs for bonds; the sign bends the arrow.
- `numbering` (`default: False`) — Show atom or carbon numbers on the drawing to help identify positions.
- `title` (`default: None`) — Caption for this mechanism panel.
- `figsize` (`default: (9, 5)`) — Drawing size (width, height) in inches, e.g. (9, 5).
- `single_electron` (`default: False`) — Use a fishhook head for one electron instead of a full head for a pair.

### `draw_reaction_network`

- `G` (`required`) — Forward reaction graph. Use @demo_graph for the sample, @graph for the last network or @G for a notebook variable.
- `forward_only` (`default: True`) — Draw arrows only in the forward direction.

### `electrostatic_surface`

- `name` (`required`) — Molecule to study. Paste a SMILES structure such as CCO for ethanol. Include stereo marks when configuration matters.

### `elimination_products`

- `name` (`required`) — Molecule to study. Paste a SMILES structure such as CCO for ethanol. Include stereo marks when configuration matters.
- `leaving_group` (`default: 'halide'`) — Group departing during elimination. Choose the type present on your substrate.
- `bulky_base` (`default: False`) — Model a sterically hindered base that tends to remove a more accessible hydrogen in supported eliminations.
- `return_details` (`default: False`) — Request the detailed data rather than the usual short result or display. Useful for inspecting individual entries.

### `enolate_sites`

- `name` (`required`) — Molecule to study. Paste a SMILES structure such as CCO for ethanol. Include stereo marks when configuration matters.

### `explain_product`

- `name` (`required`) — Molecule to study. Paste a SMILES structure such as CCO for ethanol. Include stereo marks when configuration matters.
- `reaction` (`required`) — Name of the transformation rule (template), e.g. esterification. Use the exact library name, not product SMILES.
- `second` (`default: None`) — Other reactant as SMILES in the template’s second position. Leave blank for a single-input reaction.
- `product` (`default: None`) — SMILES of the predicted product to explain. Leave blank to examine the available outcomes.
- `major_only` (`default: False`) — Keep predicted major outcomes where the model distinguishes them. This cannot resolve an unranked choice.
- `show` (`default: True`) — Display the tool’s plot, structures or report when it runs. Turn off to skip that display.
- `max_display` (`default: 3`) — Maximum number of structures or examples to show. This is a display limit.
- `max_outcomes` (`default: 1000`) — Limit on candidate outcomes considered for a reaction. A truncated search may miss products.
- `return_details` (`default: False`) — Request the detailed data rather than the usual short result or display. Useful for inspecting individual entries.
- `bulky_base` (`default: False`) — Model a sterically hindered base that tends to remove a more accessible hydrogen in supported eliminations.
- `enumerate_faces` (`default: False`) — Compare attack from either side of a flat site. For LDA alkylation this is the carbon next to the ketone. For heated acid dehydration of simple open-chain alcohols, compare E and Z. Extra stereoisomers are possibilities, not a preference.

### `export_selected_cells`

- `filename` (`required`) — Path to the saved .ipynb notebook containing the outputs to export.
- `cells` (`default: None`) — Execution numbers, e.g. [5, 6] for In [5] and In [6], not page positions. Choose cells or tags.
- `output` (`default: 'selected.html'`) — Destination HTML file path. Choose a different path from the notebook.
- `tags` (`default: None`) — Cell tag or list of tags, e.g. 'export-synthesis'. Leave cells blank when selecting by tag.

### `extraction_efficiency`

- `K` (`required`) — Partition coefficient: organic concentration divided by aqueous concentration.
- `aqueous_mL` (`required`) — Volume of the aqueous phase in mL.
- `organic_mL` (`required`) — Total organic solvent volume in mL across all extractions, not per extraction.
- `n` (`default: 1`) — Number of fresh equal portions into which the total organic solvent is divided.

### `find_synthesis`

- `G` (`required`) — Forward reaction graph. Use @demo_graph for the sample, @graph for the last network or @G for a notebook variable.
- `starting` (`required`) — Starting structure as SMILES, including any required stereochemistry.
- `target` (`required`) — Structure you want to make, as SMILES. Specify required stereochemistry explicitly.
- `show` (`default: True`) — Display the tool’s plot, structures or report when it runs. Turn off to skip that display.

### `fischer_projection`

- `name` (`required`) — Named sugar such as D-Glucose or a molecule with explicit stereochemistry as SMILES.
- `numbering` (`default: True`) — Show atom or carbon numbers on the drawing to help identify positions.
- `backbone` (`default: None`) — Top-to-bottom list of zero-based atom indices for the Fischer vertical chain. Leave blank for automatic selection.
- `hydrolyze` (`default: False`) — For a named disaccharide, show both separate sugars after cleavage. Leave unchecked to open only a free reducing end.

### `formula_analysis`

- `formula` (`required`) — Molecular formula, e.g. C8H8O2. This gives counts of atoms, not how they are connected.

### `formula_from_mass`

- `mass` (`required`) — Neutral monoisotopic mass in Da. Remove any adduct contribution before entering a measured ion mass.
- `ppm` (`default: 5`) — Mass tolerance in parts per million, not an NMR shift. Smaller values require closer agreement.
- `limits` (`default: None`) — Maximum element counts as a dictionary, e.g. {'C': 10, 'H': 22, 'O': 3}.

### `frontier_phases`

- `centers` (`default: 4`) — Number of conjugated sites in the linear orbital model, e.g. 4 for butadiene.
- `excited` (`default: False`) — Promote one electron to model the excited state.

### `fukui`

- `name` (`required`) — Molecule to study. Paste a SMILES structure such as CCO for ethanol. Include stereo marks when configuration matters.
- `basis` (`default: '6-31+g*'`) — Quantum calculation basis set, e.g. 6-31g. Larger orbital descriptions generally need more computation.

### `functional_group_quiz`

- `n` (`default: 3`) — Number of practice questions to draw from this quiz.
- `interactive` (`default: True`) — Use an answer form instead of the noninteractive quiz output.
- `seed` (`default: None`) — Integer controlling random question selection. Reuse it to repeat a quiz.

### `functional_groups`

- `name` (`required`) — Molecule to study. Paste a SMILES structure such as CCO for ethanol. Include stereo marks when configuration matters.

### `gc_analysis`

- `peaks` (`required`) — Rows of (label, retention time in min, area, baseline width in min, response per unit). Area is divided by response.
- `show` (`default: True`) — Display the tool’s plot, structures or report when it runs. Turn off to skip that display.

### `generate_mechanism`

- `substrate` (`required`) — Starting molecule that undergoes the reaction. Enter SMILES, e.g. CCBr.
- `reagent` (`required`) — Reagent profile such as NaOH. Prediction also accepts supported common names, formulas or explicit ion SMILES. Leave Partner blank when already supplied by the reagent.
- `solvent` (`default: ''`) — Reaction medium, e.g. water or MeOH. Blank means unspecified. Supported profiles can change predictions with solvent.
- `temperature` (`default: None`) — Reaction temperature in °C. Leave blank if unknown. Only condition-sensitive models use this value.
- `show` (`default: True`) — Display the tool’s plot, structures or report when it runs. Turn off to skip that display.
- `enumerate_faces` (`default: False`) — Compare attack from either side of a flat site. For LDA alkylation this is the carbon next to the ketone. For heated acid dehydration of simple open-chain alcohols, compare E and Z. Extra stereoisomers are possibilities, not a preference.
- `product_formula` (`default: ''`) — Known molecular formula of the product, e.g. C8H16O. Leave blank for no formula constraint.
- `path_number` (`default: None`) — Which predicted pathway to replay, counting from 1. Leave blank to consider all supported paths.
- `second` (`default: None`) — Other reactant as SMILES in the template’s second position. Leave blank for a single-input reaction.

### `green_chemistry`

- `reactants` (`required`) — List of (molecule, mass in g, balanced coefficient) rows, e.g. [('CCO', 4.6, 1)].
- `product` (`required`) — Desired product structure as SMILES. Use its balanced coefficient separately.
- `actual_g` (`required`) — Mass of the desired product isolated, in g.
- `auxiliary_g` (`default: 0`) — Combined mass in g of solvents and other inputs not counted in the reactant rows.
- `coefficient` (`default: 1`) — Number of product molecules in the balanced equation, not grams or percentage yield.

### `halogen_pattern`

- `name` (`required`) — Molecule to study. Paste a SMILES structure such as CCO for ethanol. Include stereo marks when configuration matters.

### `haworth_projection`

- `name` (`required`) — Try D-ribose, D-xylulose, D-glucose, D-fructose, sucrose, lactose, maltose, cellobiose or trehalose.
- `anomer` (`default: 'alpha'`) — Alpha or beta at the free anomeric carbon. Sucrose and trehalose have no free end.
- `numbering` (`default: True`) — Show atom or carbon numbers on the drawing to help identify positions.
- `ring` (`default: 'auto'`) — auto: pyranose for aldohexoses, furanose for other cyclizable monosaccharides, fixed forms for disaccharides. Choose furanose or pyranose to specify a ring.

### `hmbc`

- `name` (`required`) — Molecule to study. Paste a SMILES structure such as CCO for ethanol. Include stereo marks when configuration matters.
- `show` (`default: True`) — Display the tool’s plot, structures or report when it runs. Turn off to skip that display.

### `hsqc`

- `name` (`required`) — Molecule to study. Paste a SMILES structure such as CCO for ethanol. Include stereo marks when configuration matters.
- `show` (`default: True`) — Display the tool’s plot, structures or report when it runs. Turn off to skip that display.

### `huckel`

- `name` (`required`) — Molecule to study. Paste a SMILES structure such as CCO for ethanol. Include stereo marks when configuration matters.
- `alpha` (`default: 0`) — Hückel on-site orbital energy. Zero sets the reference level.
- `beta` (`default: -1`) — Hückel interaction energy between adjacent sites. The usual negative value lowers bonding levels.

### `hybridization`

- `name` (`required`) — Molecule to study. Paste a SMILES structure such as CCO for ethanol. Include stereo marks when configuration matters.
- `return_details` (`default: False`) — Request the detailed data rather than the usual short result or display. Useful for inspecting individual entries.

### `hydrogen_nmr`

- `name` (`required`) — Molecule to study. Paste a SMILES structure such as CCO for ethanol. Include stereo marks when configuration matters.

### `hydrogen_replacement`

- `name` (`required`) — Molecule to study. Paste a SMILES structure such as CCO for ethanol. Include stereo marks when configuration matters.
- `carbon_index` (`required`) — Zero-based carbon atom number whose attached hydrogens you want to compare.

### `ir_compare`

- `bands` (`required`) — List of measured infrared absorption positions in cm⁻¹.
- `proposed` (`required`) — SMILES of the structure to test against the IR observations.
- `absent` (`default: None`) — List only named IR patterns you checked and did not see. Unmeasured regions are not evidence of absence.

### `ir_spectrum`

- `name` (`required`) — Molecule to study. Paste a SMILES structure such as CCO for ethanol. Include stereo marks when configuration matters.

### `isoelectric_point`

- `pKas` (`required`) — Successive macroscopic pKa values in increasing order, e.g. [2.34, 9.6].
- `initial_charge` (`default: 1`) — Net charge before any protons are removed, in the fully protonated form.

### `isotope_pattern`

- `name` (`required`) — Molecule to study. Paste a SMILES structure such as CCO for ethanol. Include stereo marks when configuration matters.
- `max_shift` (`default: 8`) — Highest nominal isotope offset to include above M, e.g. 2 includes M+2.
- `show` (`default: True`) — Display the tool’s plot, structures or report when it runs. Turn off to skip that display.

### `lab_review`

- `topic` (`default: 'extraction'`) — Lab technique to review, e.g. extraction.

### `lab_schedule`

- `tasks` (`required`) — Ordered (task, minutes) pairs. Each task must fit within one lab period after cleanup.
- `period_minutes` (`default: 240`) — Total length of one lab session in minutes.
- `reserve` (`default: 20`) — Minutes to keep free for cleanup in each period.

### `list_libraries`

- `name` (`default: None`) — Part of a library name, e.g. coupling. Blank lists all libraries.
- `details` (`default: False`) — Print the stored information for each library entry as well as its name.

### `list_reactions`

- `search` (`default: None`) — Text to look for in the catalogue. Leave blank to see all entries.

### `mass_spec`

- `name` (`required`) — Molecule to study. Paste a SMILES structure such as CCO for ethanol. Include stereo marks when configuration matters.
- `fragments` (`default: False`) — Include possible single-cleavage ions. These do not predict relative intensities.

### `mechanism`

- `reaction` (`default: None`) — Name of a prepared mechanism, e.g. SN2. Leave blank to list available mechanisms.
- `numbering` (`default: False`) — Show atom or carbon numbers on the drawing to help identify positions.
- `step` (`default: None`) — Mechanism panel number starting at 1. Omit to display the full sequence.
- `figsize` (`default: (9, 5)`) — Drawing size (width, height) in inches, e.g. (9, 5).

### `mechanism_arrows`

- `smiles` (`required`) — Molecular structure in SMILES notation. Separate disconnected species with a dot, e.g. [OH-].CCBr.
- `process` (`default: 'SN2'`) — Electron-transfer pattern to generate, e.g. SN2. Choose a matching input structure.
- `site` (`default: 1`) — Matching reaction site to illustrate, counting matches from 1. This is not an atom number.
- `show` (`default: True`) — Display the tool’s plot, structures or report when it runs. Turn off to skip that display.

### `mechanism_quiz`

- `n` (`default: 3`) — Number of practice questions to draw from this quiz.
- `interactive` (`default: True`) — Use an answer form instead of the noninteractive quiz output.
- `seed` (`default: None`) — Integer controlling random question selection. Reuse it to repeat a quiz.

### `mechanism_step`

- `smiles` (`required`) — Molecular structure in SMILES notation. Separate disconnected species with a dot, e.g. [OH-].CCBr.
- `arrows` (`required`) — List of (source, destination, curvature) entries. Use zero-based atom numbers or pairs for bonds; the sign bends the arrow.
- `title` (`required`) — Caption for this mechanism panel.

### `melting_range`

- `observed` (`required`) — Measured (onset, clear point) melting temperatures in °C.
- `reference` (`required`) — Literature or standard (onset, clear point) melting temperatures in °C.

### `meso_check`

- `name` (`required`) — Molecule to study. Paste a SMILES structure such as CCO for ethanol. Include stereo marks when configuration matters.

### `metal_cycle`

- `cycle` (`default: 'Suzuki'`) — Named palladium cycle, e.g. Suzuki or Heck. Supplying steps replaces this preset.
- `oxidation` (`default: 0`) — Starting formal oxidation state of the metal, e.g. 0 for Pd(0).
- `coordination` (`default: 2`) — Starting coordination number: number of donor contacts at the metal.
- `electrons` (`default: 14`) — Starting electron count at the metal, including electrons donated by ligands.
- `steps` (`default: None`) — List of named elementary steps, e.g. ['oxidative addition', 'reductive elimination'], instead of a preset.

### `mirror_image`

- `name` (`required`) — Molecule to study. Paste a SMILES structure such as CCO for ethanol. Include stereo marks when configuration matters.

### `molecular_orbitals`

- `name` (`required`) — Molecule to study. Paste a SMILES structure such as CCO for ethanol. Include stereo marks when configuration matters.
- `basis` (`default: 'sto-3g'`) — Quantum calculation basis set, e.g. 6-31g. Larger orbital descriptions generally need more computation.

### `molecule`

- `name` (`required`) — Molecule to study. Paste a SMILES structure such as CCO for ethanol. Include stereo marks when configuration matters.

### `multistep_synthesis`

- `name` (`required`) — Molecule to study. Paste a SMILES structure such as CCO for ethanol. Include stereo marks when configuration matters.
- `reactions` (`required`) — Ordered template names. For a coupling use (template name, partner SMILES) in that step.
- `select` (`default: None`) — Choose the product to follow at ambiguous steps, e.g. {1: 'CCCCO'}. Step numbers start at 1.
- `return_details` (`default: False`) — Request the detailed data rather than the usual short result or display. Useful for inspecting individual entries.
- `major_only` (`default: False`) — Keep predicted major outcomes where the model distinguishes them. This cannot resolve an unranked choice.
- `auto_major` (`default: False`) — Follow a unique predicted major product automatically. Ambiguous choices still need your selection.
- `max_outcomes` (`default: 1000`) — Limit on candidate outcomes considered for a reaction. A truncated search may miss products.

### `network_compounds`

- `G` (`required`) — Forward reaction graph. Use @demo_graph for the sample, @graph for the last network or @G for a notebook variable.

### `newman_projection`

- `name` (`required`) — Molecule to study. Paste a SMILES structure such as CCO for ethanol. Include stereo marks when configuration matters.
- `a` (`required`) — First atom of the torsion, attached to b. Use its zero-based atom index.
- `b` (`required`) — Near atom of the central bond when looking from b toward c. Count from zero.
- `c` (`required`) — Far atom of the central bond. Use its zero-based index.
- `d` (`required`) — Last atom of the torsion, attached to c. Use its zero-based index.
- `angle` (`default: 180`) — Requested a–b–c–d torsion in degrees. For butane try 180 for anti or 60 for gauche.

### `nmr_report`

- `peaks` (`required`) — List of dictionaries with ppm, multiplicity and integration. Optional j is in Hz; include assignment or note if known.
- `frequency` (`default: 400`) — Proton spectrometer frequency in MHz, e.g. 400. This converts ppm separations to Hz.
- `solvent` (`default: 'CDCl3'`) — Name of the NMR solvent to print in the report, e.g. CDCl3.

### `nmr_spectrum`

- `peaks` (`required`) — List of (shift in ppm, integration, neighboring H count, J in Hz) rows. Use matched lists for multiple couplings.
- `frequency` (`default: 400`) — Proton spectrometer frequency in MHz, e.g. 400. This converts ppm separations to Hz.
- `linewidth` (`default: 1`) — Simulated line width in Hz. Larger values broaden peaks and can hide splitting.

### `optical_rotation`

- `specific_rotation` (`required`) — Signed reference specific rotation at the stated wavelength, temperature and solvent.
- `path_dm` (`required`) — Length of the sample cell in decimetres. A 10 cm tube is 1 dm.
- `concentration_g_ml` (`required`) — Mass concentration in g/mL, not g per 100 mL.

### `orbital_diagram`

- `name` (`required`) — Molecule to study. Paste a SMILES structure such as CCO for ethanol. Include stereo marks when configuration matters.
- `n` (`default: 5`) — How many occupied and how many empty levels to show on each side of the energy gap.
- `basis` (`default: '6-31g'`) — Quantum calculation basis set, e.g. 6-31g. Larger orbital descriptions generally need more computation.

### `organic`

- `name` (`required`) — Molecule to study. Paste a SMILES structure such as CCO for ethanol. Include stereo marks when configuration matters.

### `organic_quiz`

- `n` (`default: 10`) — Number of practice questions to draw from this quiz.
- `interactive` (`default: True`) — Use an answer form instead of the noninteractive quiz output.
- `seed` (`default: None`) — Integer controlling random question selection. Reuse it to repeat a quiz.

### `overall_yield`

- `yields` (`required`) — Step yields in order as percentages, e.g. [80, 90], not fractions.
- `show` (`default: True`) — Display the tool’s plot, structures or report when it runs. Turn off to skip that display.

### `partial_charges`

- `name` (`required`) — Molecule to study. Paste a SMILES structure such as CCO for ethanol. Include stereo marks when configuration matters.

### `pericyclic_rules`

- `family` (`default: 'electrocyclic'`) — Type of concerted reaction: electrocyclic, cycloaddition or sigmatropic.
- `electrons` (`default: 6`) — Total electrons moving in the concerted reaction, including any shifting sigma pair.
- `mode` (`default: 'thermal'`) — Choose thermal for heat or photochemical for excitation by light.
- `antarafacial` (`default: 0`) — Count components that react on opposite faces at their two ends.

### `physical_properties`

- `name` (`required`) — Compound identifier for the online PubChem lookup, e.g. Ethanol.
- `max_entries` (`default: 3`) — Maximum number of reported database entries to display.

### `physical_properties_table`

- `names` (`required`) — List of compound identifiers to look up, e.g. ['Ethanol', 'Acetone'].

### `pka_estimate`

- `name` (`required`) — Molecule to study. Paste a SMILES structure such as CCO for ethanol. Include stereo marks when configuration matters.

### `plan_retrosynthesis`

- `target` (`required`) — Structure you want to make, as SMILES. Specify required stereochemistry explicitly.
- `inventory` (`default: ()`) — List of available starting structures as SMILES. The search can stop at these exact identities.
- `max_steps` (`default: 3`) — Maximum total number of forward operations across all branches together.
- `max_nodes` (`default: 50`) — Search budget in structures, not steps per route. A low budget may stop the search early.
- `top` (`default: 5`) — Maximum number of results to display, not a confidence threshold.
- `strict_stereo` (`default: True`) — Require exact stereochemistry at each step. Turn off only to review unresolved proposals.
- `protection` (`default: True`) — Allow temporary masking and later restoration of functional groups in supported routes.
- `stock_only` (`default: False`) — Require every structural starting material to be in inventory, rather than proposing missing purchases.
- `search` (`default: 'guided'`) — Search order: guided, astar, breadth, learned (stock distance) or hybrid (product bond changes). Both models run locally.
- `forward_depth` (`default: 1`) — Levels explored from stock. Zero disables forward expansion. One can prepare both partners independently before a reverse cut joins them. Total steps counts both preparations.
- `carbon_stock` (`default: False`) — Require all target carbon atoms to be traced to supplied stock, including carbon from coupling partners.
- `ai_assist` (`default: False`) — Use an optional locally configured model to suggest cuts. Suggestions still need a toolkit replay.
- `allow_target_variants` (`default: False`) — Permit extra stereo detail at the final target only, never a contradiction of specified configuration.
- `exclude` (`default: ()`) — List of exact template names the search must not use.
- `reagents` (`default: ()`) — List of allowed reagent profile names, e.g. ['NaBH4']. Each step must match one. Empty means unrestricted.
- `required_start` (`default: None`) — Inventory structure that must actually be consumed by the route.
- `final_reaction` (`default: None`) — Exact template name required for the last forward step, e.g. esterification.
- `via` (`default: None`) — Exact intermediate that must be made and consumed. Remove it from inventory and do not use the target itself.
- `diverse_cuts` (`default: False`) — Show different last steps or precursor combinations before repeats within each stereo and stock tier.
- `avoid_minor` (`default: False`) — Skip routes that rely on an outcome classified as disfavored.
- `prioritize_selectivity` (`default: False`) — Prefer routes with fewer disfavored or competing outcomes when comparing plans.
- `route_priority` (`default: 'balanced'`) — Order the routes found. Balanced uses the usual penalty; shortest counts steps; minimal protection counts masking and removal; stock carbon prefers more target carbons traced to inventory; convergent minimizes the longest chain of dependent steps. Stereo, missing stock and requested selectivity still come first.
- `review_competition` (`default: False`) — Include a review of competing products at each proposed step.
- `first_match` (`default: False`) — Stop after the first exact route from stock. Requires strict stereo without target variants. Skips comparing alternatives.
- `show` (`default: True`) — Display the tool’s plot, structures or report when it runs. Turn off to skip that display.

### `plan_synthesis`

- `starting` (`required`) — Starting structure as SMILES, including any required stereochemistry.
- `target` (`required`) — Structure you want to make, as SMILES. Specify required stereochemistry explicitly.
- `max_steps` (`default: 6`) — Maximum number of reaction arrows allowed in a route.
- `max_nodes` (`default: 2000`) — Search budget in structures, not steps per route. A low budget may stop the search early.
- `reactions` (`default: None`) — List of allowed reaction template names. Leave unset to use the available default library.
- `strategy` (`default: 'shortest'`) — Ranking rule: shortest, balanced, selective, stereospecific, no_protection or teaching. Ranking does not predict yield.
- `top_n` (`default: 1`) — How many ranked route alternatives to request.
- `show` (`default: True`) — Display the tool’s plot, structures or report when it runs. Turn off to skip that display.
- `max_matches` (`default: 100`) — Cap on reaction matches per expansion. A smaller cap saves work but can omit pathways.
- `major_only` (`default: False`) — Keep predicted major outcomes where the model distinguishes them. This cannot resolve an unranked choice.
- `expand_byproducts` (`default: False`) — Allow small co-products to become starting points for further steps.
- `reagents` (`default: None`) — Available coupling partners as a list of SMILES. These supply the second molecule for two-input reactions.
- `exclude` (`default: None`) — List of exact template names the search must not use.

### `possible_reactions`

- `name` (`required`) — Molecule to study. Paste a SMILES structure such as CCO for ethanol. Include stereo marks when configuration matters.
- `category` (`default: None`) — Restrict the list to one reaction family, e.g. oxidation. Omit to include all families.
- `second` (`default: None`) — Other reactant as SMILES in the template’s second position. Leave blank for a single-input reaction.
- `show_products` (`default: False`) — Include the structures that each matching reaction could produce.
- `include_blocked` (`default: False`) — Include transformations flagged as incompatible so you can review the reason.

### `predict_c_nmr`

- `name` (`required`) — Molecule to study. Paste a SMILES structure such as CCO for ethanol. Include stereo marks when configuration matters.

### `predict_h_nmr`

- `name` (`required`) — Molecule to study. Paste a SMILES structure such as CCO for ethanol. Include stereo marks when configuration matters.
- `equal_j` (`default: False`) — Combine similar neighboring couplings using the equal-J approximation. Leave off for distinct splittings.
- `couplings` (`default: None`) — Measured (atom index, atom index, J in Hz) triples, e.g. [(0, 1, 7)]. Atom numbers start at zero.
- `solvent` (`default: ''`) — NMR medium, e.g. CDCl3 or DMSO-d6. D2O and CD3OD flag exchange loss. Blank means unspecified.
- `shift_model` (`default: ''`) — Optional path to a local V2 shift JSON file. Blank uses offline rules.

### `predict_reaction`

- `substrate` (`required`) — Starting molecule that undergoes the reaction. Enter SMILES, e.g. CCBr.
- `reagent` (`required`) — Reagent profile such as NaOH. Prediction also accepts supported common names, formulas or explicit ion SMILES. Leave Partner blank when already supplied by the reagent.
- `solvent` (`default: ''`) — Reaction medium, e.g. water or MeOH. Blank means unspecified. Supported profiles can change predictions with solvent.
- `temperature` (`default: None`) — Reaction temperature in °C. Leave blank if unknown. Only condition-sensitive models use this value.
- `second` (`default: None`) — Other reactant as SMILES in the template’s second position. Leave blank for a single-input reaction.
- `show` (`default: False`) — Display the tool’s plot, structures or report when it runs. Turn off to skip that display.
- `enumerate_faces` (`default: False`) — Compare attack from either side of a flat site. For LDA alkylation this is the carbon next to the ketone. For heated acid dehydration of simple open-chain alcohols, compare E and Z. Extra stereoisomers are possibilities, not a preference.
- `product_formula` (`default: ''`) — Known molecular formula of the product, e.g. C8H16O. Leave blank for no formula constraint.

### `properties`

- `name` (`required`) — Molecule to study. Paste a SMILES structure such as CCO for ethanol. Include stereo marks when configuration matters.

### `protection_review`

- `name` (`required`) — Molecule to study. Paste a SMILES structure such as CCO for ethanol. Include stereo marks when configuration matters.
- `trigger` (`default: 'acid'`) — Deprotection conditions to check: acid, base, fluoride or hydrogenolysis.

### `protonation_states`

- `name` (`required`) — Molecule to study. Paste a SMILES structure such as CCO for ethanol. Include stereo marks when configuration matters.
- `pH` (`default: 7`) — Solution pH at which to evaluate protonation.
- `pKas` (`default: None`) — Optional overrides mapping zero-based atom indices to pKa values, e.g. {2: 4.8}.

### `pubchem_section`

- `data` (`required`) — PubChem record from compound_data(name)[1]. In the dashboard you can enter the compound name instead.
- `heading` (`required`) — Section heading to retrieve, e.g. Boiling Point.

### `purity_correction`

- `pure_g` (`required`) — Mass of pure compound required, in g.
- `purity_pct` (`required`) — Reagent purity as a percentage, e.g. 95 for 95%.

### `quantum_molecule`

- `name` (`required`) — Molecule to study. Paste a SMILES structure such as CCO for ethanol. Include stereo marks when configuration matters.
- `basis` (`default: 'sto-3g'`) — Quantum calculation basis set, e.g. 6-31g. Larger orbital descriptions generally need more computation.

### `radical_sites`

- `name` (`required`) — Molecule to study. Paste a SMILES structure such as CCO for ethanol. Include stereo marks when configuration matters.
- `halogen` (`default: 'Br'`) — Halogen used in radical substitution, e.g. Br for bromination.
- `rates` (`default: None`) — Three relative rates per H in primary, secondary, tertiary order. Leave blank for the model values.

### `reaction_allowed`

- `mol` (`required`) — Structure to check against the selected reaction, e.g. CCO.
- `reaction` (`required`) — Name of the transformation rule (template), e.g. esterification. Use the exact library name, not product SMILES.
- `verbose` (`default: False`) — Print the reason for a compatibility decision.

### `reaction_class`

- `name` (`required`) — Molecule to study. Paste a SMILES structure such as CCO for ethanol. Include stereo marks when configuration matters.
- `reaction` (`required`) — Name of the transformation rule (template), e.g. esterification. Use the exact library name, not product SMILES.
- `second` (`default: None`) — Other reactant as SMILES in the template’s second position. Leave blank for a single-input reaction.

### `reaction_enthalpy`

- `broken` (`required`) — Bond energies in kJ/mol for bonds broken. Repeat a value for every such bond.
- `formed` (`required`) — Bond energies in kJ/mol for bonds formed. These are subtracted from the energies of broken bonds.

### `reaction_flashcards`

- `category` (`default: None`) — Restrict the list to one reaction family, e.g. oxidation. Omit to include all families.

### `reaction_info`

- `reaction` (`required`) — Name of the transformation rule (template), e.g. esterification. Use the exact library name, not product SMILES.

### `reaction_network`

- `name` (`required`) — Molecule to study. Paste a SMILES structure such as CCO for ethanol. Include stereo marks when configuration matters.
- `depth` (`default: 2`) — Maximum number of reaction steps away from the starting molecule.
- `max_nodes` (`default: 30`) — Search budget in structures, not steps per route. A low budget may stop the search early.
- `reactions` (`default: None`) — List of allowed reaction template names. Leave unset to use the available default library.
- `show` (`default: True`) — Display the tool’s plot, structures or report when it runs. Turn off to skip that display.
- `max_matches` (`default: 100`) — Cap on reaction matches per expansion. A smaller cap saves work but can omit pathways.
- `major_only` (`default: False`) — Keep predicted major outcomes where the model distinguishes them. This cannot resolve an unranked choice.
- `expand_byproducts` (`default: False`) — Allow small co-products to become starting points for further steps.
- `reagents` (`default: None`) — Available coupling partners as a list of SMILES. These supply the second molecule for two-input reactions.
- `exclude` (`default: None`) — List of exact template names the search must not use.

### `reaction_outcomes`

- `name` (`required`) — Molecule to study. Paste a SMILES structure such as CCO for ethanol. Include stereo marks when configuration matters.
- `reaction` (`required`) — Name of the transformation rule (template), e.g. esterification. Use the exact library name, not product SMILES.
- `second` (`default: None`) — Other reactant as SMILES in the template’s second position. Leave blank for a single-input reaction.
- `max_outcomes` (`default: 1000`) — Limit on candidate outcomes considered for a reaction. A truncated search may miss products.
- `major_only` (`default: False`) — Keep predicted major outcomes where the model distinguishes them. This cannot resolve an unranked choice.
- `explain` (`default: False`) — Include the reasoning, bond changes and atom origins for each outcome.
- `bulky_base` (`default: False`) — Model a sterically hindered base that tends to remove a more accessible hydrogen in supported eliminations.
- `enumerate_faces` (`default: False`) — Compare attack from either side of a flat site. For LDA alkylation this is the carbon next to the ketone. For heated acid dehydration of simple open-chain alcohols, compare E and Z. Extra stereoisomers are possibilities, not a preference.

### `reaction_products`

- `name` (`required`) — Molecule to study. Paste a SMILES structure such as CCO for ethanol. Include stereo marks when configuration matters.
- `reaction` (`required`) — Name of the transformation rule (template), e.g. esterification. Use the exact library name, not product SMILES.
- `return_details` (`default: False`) — Request the detailed data rather than the usual short result or display. Useful for inspecting individual entries.
- `major_only` (`default: False`) — Keep predicted major outcomes where the model distinguishes them. This cannot resolve an unranked choice.
- `max_outcomes` (`default: 1000`) — Limit on candidate outcomes considered for a reaction. A truncated search may miss products.
- `max_display` (`default: 12`) — Maximum number of structures or examples to show. This is a display limit.

### `reaction_profile`

- `energies` (`required`) — Relative energies of successive states in kJ/mol, including transition states in order.
- `labels` (`default: None`) — One caption per energy, e.g. ['Reactants', 'TS', 'Products'].

### `reaction_table`

- `reactants` (`required`) — List of (molecule, mass in g, balanced coefficient) rows, e.g. [('CCO', 4.6, 1)].
- `product` (`required`) — Desired product structure as SMILES. Use its balanced coefficient separately.
- `product_coefficient` (`default: 1`) — Coefficient of the desired product in the same balanced equation as the reactant rows.
- `actual_mass` (`default: None`) — Mass of product actually isolated, in g. Omit if only theoretical yield is known.

### `reaction_yield`

- `reactants` (`required`) — List of (molecule, mass in g, balanced coefficient) rows, e.g. [('CCO', 4.6, 1)].
- `product` (`required`) — Desired product structure as SMILES. Use its balanced coefficient separately.
- `product_coefficient` (`default: 1`) — Coefficient of the desired product in the same balanced equation as the reactant rows.
- `actual_mass` (`default: None`) — Mass of product actually isolated, in g. Omit if only theoretical yield is known.
- `return_details` (`default: False`) — Request the detailed data rather than the usual short result or display. Useful for inspecting individual entries.

### `reactive_sites`

- `name` (`required`) — Molecule to study. Paste a SMILES structure such as CCO for ethanol. Include stereo marks when configuration matters.

### `reagent_reference`

- `search` (`default: ''`) — Text to look for in the catalogue. Leave blank to see all entries.

### `recovery`

- `initial_g` (`required`) — Mass before the recovery or purification step in g.
- `recovered_g` (`required`) — Mass recovered after that step in g.

### `rescale_procedure`

- `original_mmol` (`required`) — Starting scale of the original procedure, in mmol.
- `target_mmol` (`required`) — Desired new reaction scale, in mmol.
- `amounts` (`required`) — List of (material, amount, unit) rows, e.g. [('solvent', 10, 'mL')].

### `resonance`

- `name` (`required`) — Molecule to study. Paste a SMILES structure such as CCO for ethanol. Include stereo marks when configuration matters.
- `max_display` (`default: 12`) — Maximum number of structures or examples to show. This is a display limit.

### `retrosynthesis`

- `name` (`required`) — Molecule to study. Paste a SMILES structure such as CCO for ethanol. Include stereo marks when configuration matters.
- `check_forward` (`default: True`) — Run the proposed forward reaction to see whether it regenerates the target.
- `compatible_only` (`default: False`) — Hide failed forward checks. Requires check_forward; unresolved stereochemistry can still be included.
- `return_details` (`default: False`) — Request the detailed data rather than the usual short result or display. Useful for inspecting individual entries.

### `retrosynthesis_tree`

- `target` (`required`) — Structure you want to make, as SMILES. Specify required stereochemistry explicitly.
- `depth` (`default: 3`) — Maximum number of backward disconnections from the target along a branch.
- `max_nodes` (`default: 50`) — Search budget in structures, not steps per route. A low budget may stop the search early.
- `check_forward` (`default: True`) — Run the proposed forward reaction to see whether it regenerates the target.
- `inventory` (`default: ()`) — List of available starting structures as SMILES. The search can stop at these exact identities.
- `show` (`default: True`) — Display the tool’s plot, structures or report when it runs. Turn off to skip that display.

### `ring_strain`

- `name` (`required`) — Molecule to study. Paste a SMILES structure such as CCO for ethanol. Include stereo marks when configuration matters.
- `reference` (`default: 'Cyclohexane'`) — Cycloalkane used as the strain comparison, e.g. cyclohexane.

### `rotatable_bonds`

- `name` (`required`) — Molecule to study. Paste a SMILES structure such as CCO for ethanol. Include stereo marks when configuration matters.

### `safety_table`

- `name` (`required`) — Compound identifier for the online PubChem lookup, e.g. Ethanol.
- `max_entries` (`default: 3`) — Maximum number of reported database entries to display.

### `sds`

- `name` (`required`) — Compound identifier for the online PubChem lookup, e.g. Ethanol.
- `max_entries` (`default: 3`) — Maximum number of reported database entries to display.

### `sequence_review`

- `structures` (`required`) — Ordered list of SMILES, start through final product. Supply one more structure than reaction steps.
- `steps` (`required`) — Ordered template names. For a coupling use (template name, partner SMILES) in that step.

### `similarity_matrix`

- `names` (`required`) — List of molecules to compare, for example ['CCO', 'CC(=O)O'].

### `solution_calculator`

- `name` (`required`) — Molecule to study. Paste a SMILES structure such as CCO for ethanol. Include stereo marks when configuration matters.
- `mass_g` (`default: None`) — Mass of solute in g. Supply two of mass, final volume and molarity.
- `volume_mL` (`default: None`) — Final volume of solution in mL. Omit to calculate it from mass and molarity.
- `molarity` (`default: None`) — Concentration in mol/L. Omit to calculate it from mass and volume.

### `solve_spectra`

- `formula` (`default: None`) — Molecular formula to generate or filter candidates. Use None for a supplied list of mixed formulas.
- `h_nmr` (`default: None`) — Proton signals as (ppm, splitting, H count) triples, e.g. [(1.25, 't', 3)]. Use '?' for unknown splitting.
- `c_nmr` (`default: None`) — List of observed carbon shifts in ppm, in the order used by DEPT and cross-peaks.
- `ir` (`default: None`) — Observed infrared peak positions in cm⁻¹, e.g. [1740, 1240].
- `candidates` (`default: None`) — List of plausible SMILES to compare instead of generating structures from a formula.
- `top` (`default: 5`) — Maximum number of results to display, not a confidence threshold.
- `show` (`default: False`) — Display the tool’s plot, structures or report when it runs. Turn off to skip that display.
- `absent` (`default: None`) — List only named IR patterns you checked and did not see. Unmeasured regions are not evidence of absence.
- `partial` (`default: False`) — Allow incomplete NMR lists without treating every unreported predicted signal as missing.
- `dept135` (`default: None`) — One phase per carbon signal: +1 for CH or CH₃, −1 for CH₂, 0 for absent, None for unknown.
- `correlations` (`default: None`) — Cross-peaks as (type, H peak, other peak) triples. Count input peaks from 1: H–H for COSY, H–C for HSQC or HMBC.
- `mass` (`default: None`) — Neutral monoisotopic mass in Da. Remove any adduct contribution before entering a measured ion mass.
- `ppm` (`default: 5`) — Mass tolerance in parts per million, not an NMR shift. Smaller values require closer agreement.
- `ei_mz` (`default: None`) — List of nominal integer EI fragment masses. Exclude molecular and isotope peaks. Matches break ties only.

### `solve_synthesis_puzzle`

- `structures` (`required`) — Ordered SMILES list with one more entry than arrows. Use '?' or 'formula:C2H6O' for an unknown.
- `reagents` (`required`) — Operation for each arrow in order. Use a reagent profile, exact template name or '?' for a missing step.
- `choices` (`default: ()`) — List of allowed reagent profiles or templates for unknown arrows. An empty list searches compatible profiles.
- `partners` (`default: ()`) — Second reactant SMILES for each arrow in order. Use None for a one-input step; omit for a whole single-input chain.
- `starts` (`default: ()`) — Candidate SMILES list for an unknown first structure. Omit when the start is known.
- `max_checks` (`default: 500`) — Maximum number of distinct forward predictions to try before stopping.
- `top` (`default: 10`) — Maximum number of results to display, not a confidence threshold.

### `solvent_energy`

- `name` (`required`) — Molecule to study. Paste a SMILES structure such as CCO for ethanol. Include stereo marks when configuration matters.
- `basis` (`default: '6-31g'`) — Quantum calculation basis set, e.g. 6-31g. Larger orbital descriptions generally need more computation.

### `spectral_consistency`

- `name` (`required`) — Molecule to study. Paste a SMILES structure such as CCO for ethanol. Include stereo marks when configuration matters.
- `mass` (`default: None`) — Neutral monoisotopic mass in Da. Remove any adduct contribution before entering a measured ion mass.
- `h_ppm` (`default: None`) — List of observed proton chemical shifts in ppm, without integrals or splitting.
- `c_ppm` (`default: None`) — List of observed carbon chemical shifts in ppm.
- `ir` (`default: None`) — Observed infrared peak positions in cm⁻¹, e.g. [1740, 1240].

### `spectroscopy_quiz`

- `n` (`default: 3`) — Number of practice questions to draw from this quiz.
- `interactive` (`default: True`) — Use an answer form instead of the noninteractive quiz output.
- `seed` (`default: None`) — Integer controlling random question selection. Reuse it to repeat a quiz.

### `stereochemical_pathway`

- `starting` (`required`) — Starting structure as SMILES, including any required stereochemistry.
- `steps` (`required`) — Ordered template names. For a coupling use (template name, partner SMILES) in that step.
- `select` (`default: None`) — Choose the product to follow at ambiguous steps, e.g. {1: 'CCCCO'}. Step numbers start at 1.

### `stereochemistry_quiz`

- `n` (`default: 3`) — Number of practice questions to draw from this quiz.
- `interactive` (`default: True`) — Use an answer form instead of the noninteractive quiz output.
- `seed` (`default: None`) — Integer controlling random question selection. Reuse it to repeat a quiz.

### `stereoisomers`

- `name` (`required`) — Molecule to study. Paste a SMILES structure such as CCO for ethanol. Include stereo marks when configuration matters.
- `include_assigned` (`default: True`) — Also vary stereocentres already specified in the input. Leave off to keep those assignments.
- `max_display` (`default: 12`) — Maximum number of structures or examples to show. This is a display limit.
- `return_details` (`default: False`) — Request the detailed data rather than the usual short result or display. Useful for inspecting individual entries.

### `steric_interactions`

- `name` (`required`) — Molecule to study. Paste a SMILES structure such as CCO for ethanol. Include stereo marks when configuration matters.
- `scale` (`default: 0.85`) — Multiply the sum of van der Waals radii by this factor. Larger values flag more close contacts.

### `structure_difference`

- `first` (`required`) — Original molecule as SMILES. Changes are described relative to it.
- `second` (`required`) — Second structure as SMILES, compared with first. It is not a reaction partner.
- `show` (`default: True`) — Display the tool’s plot, structures or report when it runs. Turn off to skip that display.

### `structure_name`

- `structure` (`required`) — Structure to name. Paste SMILES such as CC(=O)O, not a molecular formula.
- `online` (`default: False`) — Allow a network lookup if local naming fails. This can send the structure’s InChIKey to PubChem.

### `sugar_configuration`

- `name` (`required`) — Monosaccharide including D or L, e.g. D-Glucose or D-Fructose.

### `synthesis`

- `name` (`required`) — Molecule to study. Paste a SMILES structure such as CCO for ethanol. Include stereo marks when configuration matters.
- `reaction` (`required`) — Name of the transformation rule (template), e.g. esterification. Use the exact library name, not product SMILES.
- `return_details` (`default: False`) — Request the detailed data rather than the usual short result or display. Useful for inspecting individual entries.
- `max_outcomes` (`default: 1000`) — Limit on candidate outcomes considered for a reaction. A truncated search may miss products.
- `max_display` (`default: 12`) — Maximum number of structures or examples to show. This is a display limit.
- `major_only` (`default: False`) — Keep predicted major outcomes where the model distinguishes them. This cannot resolve an unranked choice.

### `synthesis_explanation_tests`

No inputs required.


### `synthesis_improvement_tests`

No inputs required.


### `synthesis_quiz`

- `n` (`default: 3`) — Number of practice questions to draw from this quiz.
- `interactive` (`default: True`) — Use an answer form instead of the noninteractive quiz output.
- `seed` (`default: None`) — Integer controlling random question selection. Reuse it to repeat a quiz.

### `synthesis_regression_tests`

No inputs required.


### `synthesis_route_table`

- `graph` (`required`) — Network used to find the route. Use @demo_graph or @graph with its corresponding path.
- `path` (`required`) — Ordered list of SMILES from start to target. Use @demo_path for the example or @path for the saved route.

### `tautomers`

- `name` (`required`) — Molecule to study. Paste a SMILES structure such as CCO for ethanol. Include stereo marks when configuration matters.
- `max_display` (`default: 12`) — Maximum number of structures or examples to show. This is a display limit.
- `return_details` (`default: False`) — Request the detailed data rather than the usual short result or display. Useful for inspecting individual entries.
- `retain_stereo` (`default: False`) — Try to preserve existing stereo labels at sites that stay stereogenic during tautomer changes.

### `titration_curve`

- `pKa` (`required`) — Acid dissociation strength on the pKa scale. Lower values indicate stronger acids.
- `acid_M` (`default: 0.1`) — Starting acid concentration in mol/L.
- `acid_mL` (`default: 25`) — Starting volume of acid solution in mL.
- `base_M` (`default: 0.1`) — Concentration of the base added from the burette, in mol/L.
- `show` (`default: True`) — Display the tool’s plot, structures or report when it runs. Turn off to skip that display.

### `tlc_plate`

- `lanes` (`required`) — Dictionary mapping lane names to spot distances from the baseline. Use [] for no spots or None for an unclear spot.
- `solvent_front` (`required`) — Distance from baseline to solvent front, measured in the same units as the spots.
- `units` (`default: 'cm'`) — Distance unit for both lanes and solvent front, e.g. cm.
- `show` (`default: True`) — Display the tool’s plot, structures or report when it runs. Turn off to skip that display.

### `tool_index`

- `search` (`default: ''`) — Text to look for in the catalogue. Leave blank to see all entries.
- `category` (`default: None`) — Tool subject such as Spectroscopy. Omit to search all subjects.
- `examples` (`default: False`) — Include a copyable Python example for each matching function.

### `toolkit_tests`

No inputs required.


### `torsional_energy`

- `name` (`required`) — Molecule to study. Paste a SMILES structure such as CCO for ethanol. Include stereo marks when configuration matters.
- `a` (`required`) — First atom of the torsion, attached to b. Use its zero-based atom index.
- `b` (`required`) — Near atom of the central bond when looking from b toward c. Count from zero.
- `c` (`required`) — Far atom of the central bond. Use its zero-based index.
- `d` (`required`) — Last atom of the torsion, attached to c. Use its zero-based index.

### `trans_diaxial`

- `name` (`required`) — Molecule to study. Paste a SMILES structure such as CCO for ethanol. Include stereo marks when configuration matters.
- `n` (`default: 120`) — Number of 3D conformations to try. Sampling more can find other shapes; fewer may survive filtering.

### `uncertainty`

- `function` (`required`) — Calculation to propagate through. In the dashboard use ratio, product, sum, difference or @your_function.
- `values` (`required`) — Measured input values in the order expected by the calculation.
- `errors` (`required`) — Independent standard uncertainties, one per input in the same units as that input.

### `unsaturation`

- `name` (`required`) — Molecule to study. Paste a SMILES structure such as CCO for ethanol. Include stereo marks when configuration matters.

### `validate_chemistry`

No inputs required.


### `validate_mechanisms`

No inputs required.


### `validate_reactions`

No inputs required.


### `verify_smiles`

- `smiles` (`required`) — Molecular structure in SMILES notation. Separate disconnected species with a dot, e.g. [OH-].CCBr.
- `formula` (`default: None`) — Molecular formula, e.g. C8H8O2. This gives counts of atoms, not how they are connected.
- `mw` (`default: None`) — Expected average molar mass in g/mol, not monoisotopic mass.
- `heavy_atoms` (`default: None`) — Expected number of atoms other than hydrogen.
- `formal_charge` (`default: None`) — Expected net charge of the entire structure, including its sign.
- `total_atoms` (`default: None`) — Expected number of atoms including implicit hydrogens.
- `valence_electrons` (`default: None`) — Expected total number of valence electrons, accounting for charge.
- `tolerance` (`default: 0.05`) — Allowed absolute difference from the expected average molar mass in g/mol.

### `vibrational_frequencies`

- `name` (`required`) — Molecule to study. Paste a SMILES structure such as CCO for ethanol. Include stereo marks when configuration matters.
- `basis` (`default: 'sto-3g'`) — Quantum calculation basis set, e.g. 6-31g. Larger orbital descriptions generally need more computation.
- `optimize` (`default: False`) — Relax the molecular geometry before calculating vibrations.

### `view3D`

- `name` (`required`) — Molecule to study. Paste a SMILES structure such as CCO for ethanol. Include stereo marks when configuration matters.
