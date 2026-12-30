# Changes

## 1.11.9

- Compare C-alkylation sites before ketone reduction, replay each formal
  path through isolation and workup, and review competing aromatic rings
  and additional mild borohydride substrates.
- Follow fumarase hydration and Sandmeyer chlorination as worked models.
  175 of 180 lessons now offer arrow playback. Resonance playback includes
  additional polarized multiple bonds and sulfur donors.
- Bidirectional search can join independently prepared partners before a
  final redox operation. Repeated preparations require separate stock
  portions and become distinct arrows in Freeform.
- Sending a drawn molecule to stock preserves duplicate portions. Generic
  ester aminolysis now excludes carbonate and carbamate sites while
  retaining carboxylic esters and formates.

- Experimental `search="bidirectional"` matches mapped target cuts to
  stock and forward-generated partners, checks exact forward reactions
  and tracks structural portions. Inspect changed product atoms and
  original carbon positions in Compare routes.
- Explicit Na/K alkoxide and acetylide displacement retains the counterion
  and leaving group. Bidirectional search can also join fragments before
  complete alkyne reduction and track two separately stocked portions
  through Grignard formation and both ester attacks.
- Independent redox review now checks the reported oxidation or reduction
  site, isotope positions and retained geometry across additional alcohol,
  aldehyde, ketone and enone profiles.
- Luche reduction now replays formal hydride addition and workup with
  separate electron checks and retained alkene geometry.
- Replay ordered C and O captures in the offline browser player in Compare
  routes and Freeform. Inconsistent intermediate or stock histories are
  withheld from competition credit and Studio transfer.

- Plan C alkylation followed by enolate O capture with separate halide
  and alkoxide portions. Trace both carbon sources and the original
  ketone oxygen, and replay both operations in Freeform. Adding a stock
  molecule now preserves duplicate entries. Reverse Luche reduction
  retains carbon-13 and oxygen-18 labels on the carbonyl.

- MnO2 oxidation now handles isotope-labeled and stereospecified allylic
  alcohols in both forward prediction and reverse planning. Independent
  review checks the oxidation site, isotope placement and retained stereo
  for supported allylic and benzylic alcohols.

- The route planner verifies terminal ketone enolate O-alkylation with
  an explicit primary sodium or potassium alkoxide salt and methyl or
  primary alkyl bromide or iodide. Inspect oxygen origins, ordered arrows
  and competing C/O products in Compare routes. Reverse C alkylation and
  aldol cuts now retain exact ketone stock when the reacting center loses
  its configuration.

- Independent E2 review checks fixed anti geometry and remote configuration
  for supported acyclic halides and sulfonates. Playback withholds a
  conflicting drawing even if its electron counts balance.

- **Compare stereochemistry** now separates E/Z paths for flexible
  methylene E2 eliminations with supported bases. Site preferences apply
  to both geometries. Fixed anti eliminations retain their constraints.

- Compare direct alkoxide attack with proton exchange in methanol or
  ethanol for simple open-chain alkyl halides. Reactions shows which
  oxygen acts, and arrow playback follows the transferred proton.
  The explicit partner model keeps distinct atom origins even when
  both paths give the same ether.

- `predict_reaction` now recognizes labeled saturated acyclic alkoxide
  and thiolate anions, including sodium and potassium salts. Explicit
  donor paths check isotope positions and include the departing halide
  and, for elimination, the conjugate alcohol in the net balance.

- Fixed a crash when sodium tert-butoxide was entered as two ions in
  either order. The predictor now keeps the anion structure separate
  from the sodium or potassium reagent name.

- Follow the oxygen atoms through crossed aldol condensation, compare
  nitrogen and oxygen attachment on pyridones, and trace both bromine
  atoms during furan bromination. Added explicit furan activation,
  malonylurea formation, aminoazine capture and pyridone workups.
- The planner checks for competing lactams during hydride reductions,
  can remove an imine before Boc protection and benzyl ether cleavage,
  and checks for a real diol before proposing carbon replacement.
  Excluding alkene hydrogenation also excludes diimide reduction.

- The planner can now follow temporary allyl and benzyl esters, connect
  prepared aldehydes to reductive amination before Boc protection, and
  assemble aminothiazoles before ester hydrolysis. It checks the stock
  used to make intermediates and traces carbons through the sequence.
- Added reactions for substituted heterocycles, vinyl coupling, competing
  nitrogen, oxygen and sulfur sites, and alcohol opening of epoxides.
  Compare direct hydroxy-acid acetylation with temporary acid protection.
  A new chloroformate reaction shows benzyl chloride alongside the carbamate.

- Added dialkylamine opening of terminal epoxides, Sonogashira coupling
  with aryl triflates and both orientations of isoxazole formation from
  1,3-diketones. A temporary ester can now survive two activated aryl
  fluoride substitutions before hydrolysis. The planner checks each step.

- When formate aminolysis gives the same atom mapping, the planner
  prefers the specific N-formylation rule that reports the released
  alcohol. Explicit requests for generic ester aminolysis still work.

- Added copper-promoted aryl iodide coupling with thiophenols. With an
  aminothiophenol, the toolkit shows both sulfur and nitrogen capture.
  Mono-Boc protection now compares a primary amine with a secondary
  dialkylamine on the same molecule.
- The planner can keep a temporary ester through phenol alkylation
  and remove it afterwards. It checks for competing five- or six-membered
  lactone formation when a free haloacid is used instead.

- Added methanol and ethanol cleavage of N-acyl oxazolidinones, activated
  nitrile capture by ammonia and azole N-trityl removal. The planner can
  now follow hydrolysis and reacylation of a prepared anilide and restore
  a ketone after amide reduction, counting each operation separately.
- Corrected ordinary aldol addition to exclude free acid and carboxylate
  donors and require an aldehyde or ketone acceptor. Ester enolate donors
  remain available.

- Added oxazole and fused triazole formation, thiophene formylation,
  carbamate capture and two unranked amidrazone drawings. The planner
  now checks additional protected benzylation partners and can recover
  the discarded acyl arm of a prepared N-alkyl anilide.

- Added explicit N-halosuccinimide transfers, competing substitutions at
  the ends of dihalides, secondary dialkylamine arylation, lactam closures
  and N-trifluoroacetyl removal. The planner keeps distinct preparation
  and closure steps and checks the supplied ester arm.
- Fixed duplicate nitrile reduction routes when the same stock and
  carbon mapping already give the exact product with LiAlH4. A requested
  alternative reduction remains available.

- Added 33 templates for competing nitrogen substitutions, Boc protection
  and release, nitrile chemistry, formylation and ring chemistry. The planner
  can now trace a primary amine back through a nitrile to an available
  primary amide, checking dehydration and reduction separately.

- Added conditional aryl bromide and iodide coupling with primary
  alkylamines. Lactam N-arylation now compares two aryl bromide sites
  and allows a tertiary alcohol. The planner can consume a benzylic
  bromide before introducing the nitrogen donor.

- Fixed labelled alcohols losing valid carbonyl proposals because the
  oxygen retained a hydrogen. Oxidation templates use formal oxygen
  mapping; they do not predict exchange with water.

- Added chloride and bromide precursor choices for Hantzsch thiazole
  formation. The planner can carry a supplied ester through cyclization
  and then hydrolyze it. Acetyl deprotection now requires an acetate.
  Friedel–Crafts acylation leaves competing five- and six-membered
  aromatic sites unranked when only six-membered sites were scored.

- Added explicit water in diazonium hydrolysis, with isotope tracking into
  phenol and nitrogen gas. The planner checks amine compatibility before
  oxidation or diazotization and competing sites during halide substitution
  and bromination. Expanded conditional methylation and sulfonate substitution.

- Added stock-guided aliphatic ketone reconstruction and reverse proposals
  for ester aminolysis, borane acid reduction and conditional LiBH4 reduction.
  The planner checks competing sites before ketone deoxygenation. A separate
  conditional alcohol route tracks the departing oxygen into formal water.

- Added DMF-DMA condensation at activated ketone methylenes, pyrimidine
  and 2-pyridone closures, and explicit alkylbenzene bromination. Expanded
  DMF formylation and labelled stock replay. The planner now checks for
  competing N-bromination of free aliphatic amines.

- Added primary alcohol fluorination with explicit DAST, cyclic protection
  with 2,2-dimethoxypropane, conditional LiBH4 ester reduction and hydrolytic
  loss of one methoxycarbonyl group from dimethyl malonates. Reverse search
  checks labelled stock when discarded groups hide isotope identity.

- Added competing mono-Boc products for primary alkylamines that also
  contain an aniline or phenol, and N-Boc transfer to lactams. Expanded
  haloacetyl bromide and activated fluoroarene coverage. Malonic acid
  decarboxylation now reports carbon dioxide and supports reverse search.

- Added five net nitrile transformations: activated chloroazine substitution
  with neutral or ionic donor accounting, thioamide and thiazoline formation,
  and alpha-cyano acid decarboxylation. Reverse search can replay labelled
  nitrogen loss and distinguish retained from lost stereocenters.

- Added reverse proposals for ester hydrolysis and reduction, alcohol
  acylation, chloroformate capture and Boc, Cbz and Fmoc removal. Reverse-only
  search can recover labelled ester arms from stock. Cbz removal now flags
  aldehydes as incompatible with unqualified hydrogenolysis.

- Added explicit phenol triflation, pyrrole N-sulfonylation and ring
  acetylation, plus secondary amine displacement of primary mesylates
  and tosylates. Track the departing oxygen and compare competing sites.

- Added reverse planning for thiophene annulation from arylthio ketones,
  explicit dialkyl ketone bromination and activated iodoazine amination.
  Expanded N-alkylation to selected formyl heterocycles and primary
  alpha-haloketones, with competing carbonyl groups excluded.

- Added explicit peracid oxygen transfers to sulfur, phenol sulfonylation,
  conditional chlorosulfonation of activated arenes and two routes to
  isoxazolines. The planner compares both terminal alkene orientations.

- Added staged urea synthesis, five- and six-membered cyclic carbamate
  formation, oxazolidinone N-acylation, oxidative arylthiourea closure,
  complete diester hydrolysis and competing pyridone alkylation sites.
  Aldoxime formation now allows selected methyl and ethyl ester spectators.

- Added azole N-THP, N-Boc and conditional N-PMB cleavage, cyclic amine
  demethylation and carbamate release, competing aryl amine sulfonylations,
  and oxadiazolone formation and N/O alkylation. Route search can carry
  nitrogen protection through hydrogenation and phenol ether formation.

- Added concerted arrow playback for iodide and bromide displacement of
  simple alkyl halides and sulfonates, and for competing substitution
  and elimination by acetylide. Added independent sulfonate endpoint checks.

- Added thiolate substitution, pyridine oxidation and Boekelheide
  rearrangement, diketene and orthoester transfers, imidate and triazole
  closures, and vicinal diketone bromination. The planner can now connect
  a prepared pyridine N-oxide to acetate formation and solvent-matched
  alcoholysis, with each operation counted separately.

- Added limiting urea and thiourea formation, Hantzsch closures with
  competing nitrogen assignments, amino alcohol release and aminooxazoline
  formation. Added primary sulfonate displacement and explicit activation,
  methyl sulfate transfer, benzyl halide ammonolysis, arene chlorosulfonation,
  phthalimide protection, conditional THP removal and ketoxime ethers.

- Added stock-aware routes for N-substituted pyrazoles, activated aromatic
  substitution, fused ether closures, benzylic chlorination and piperazine
  capture. Added explicit DMF, carbon tetrabromide, haloacetate and
  N-halosuccinimide partners and pyrrolic N-desulfonylation. The new
  rules describe net reactions; competing sites remain visible.

- Added seven net synthesis rules covering benzothiazole routes, oxazoline
  closure, oxadiazole thiol/thione forms and ethylenediamine substitution
  on activated chloroazines. Route search now recognizes intact Boc and
  sulfonyl donors paired with a prepared amine.
- Added qualitative bromination preferences for selected five-membered
  heterocycles and three-step playback for acidic methanol or ethanol
  opening of simple terminal alkyl epoxides.

- Added a reversible synthesis rule for N-aryl 5-aminopyrazoles from
  beta-ketonitriles and arylhydrazines. The nitrile nitrogen becomes
  the amino group, and the ketone oxygen leaves in water.

- Added six-step enamine replay for simple unsymmetrical and five- to
  seven-membered cyclic ketones, plus acid-catalyzed opening of supported
  internal and cis-fused epoxides with water, methanol or ethanol.
- Compare initial amide and ester formation from simple amino alcohols.
  PCC and Jones predictions now show conditional single-site alternatives
  for simple mixed diols. Selective synthesis still requires protection.

- Added a local video renderer and searchable offline player for CHMB41
  and CHMB42. Compare alternative paths, change speed and jump to individual
  transfers. Seven lessons with incomplete electron ledgers use labeled
  structure overviews.
- Added in-dashboard electron animation, predict-before-reveal practice,
  fixed-nuclei resonance playback and optional local lecture videos.
  CHMB41 dissolving-metal reduction now alternates fishhooks and paired
  arrows through four verified steps.

- Named HBr epoxide opening keeps both attack sites unranked, consistent
  with reagent prediction. Substitution alone does not decide the major product.
- Imine arrow playback retains a nitrogen isotope label on the primary
  alkylamine through both supported E/Z paths.

- Ordinary reductive amination now requires a free primary amine at the
  reacting site. The planner rejects acetamide and urea as substitutes
  for that donor, even if a proposed product matches the target.
- Atom tracking numbers no longer change the ligand order shown for R/S
  or the higher-priority atoms shown for E/Z. Isotopes still count.
- Added JupyterLab setup for first-time users and clarified how to view
  or download the PDF guide.

## 1.11.8

- Added touch controls for drawing and editing structures in the dashboard.

- Reactions → Mechanism editor now offers CHMB41 and CHMB42 lessons,
  touch-selectable fishhooks and forming bonds, saved step attempts,
  hints, solution playback, whole-path grading and final product comparison.

- Added 19 reversible transformations, including azo coupling, cyclic
  ketimine reduction and pyrrole protection. Free indoles and pyrroles
  need protection before planned side-chain bromination. IBX, Collins
  reagent and Bu4NBH4 have predictions with no general arrow replay.
- Lecture playback now covers 172/180 lessons. Compare separate worked
  branches, inspect resonance before or after a step, and follow fishhooks
  in radical bromination and molecular-ion fragmentation. Added an optional
  [schematic SN2 video](examples/animations/BacksideAttack.mp4).
- Evaluated a larger CPU precursor model on 512 disjoint patents. It remains
  experimental pending independent evidence on complete routes.

- Search recognizes prepared electrophiles alongside intact stock partners.
  Added competing nitrogen sites in activated aromatic substitutions, azole
  couplings and sulfonylations, plus mapped indole reductions, cyanamides,
  oxazoline closure and urea capture. Route tables retain unranked alternatives.
  Amino alcohols now show competing N/O transfers. Stock-supported internal
  alkyne routes can join independently prepared partners before reduction.

- Search now checks for surviving atom patterns from stocked partners in
  pending ring and coupling targets. It can carry a protected amine through
  multiple changes before unmasking. Added mapped heterocycle closures,
  condensations, arylidene reductions, explicit hydration and substitutions,
  including competing cyclic and aryl nitrogen sulfonylation sites.

- Route search now recognizes intact halide fragments paired with prepared
  partners, and can recover ester intermediates before hydrolysis and
  reacylation. Added secondary-amine Strecker sequences, conditional nitrile
  hydrogenation, broader explicit Boc transfer, aryl MOM removal, indole,
  cyclopropane and hydantoin formation. Conjugated ester aminolysis flags
  competing aza-Michael addition.

- Added explicit donor and ring transformations for azine substitution,
  cyanohydrin transfer, nitrile alkylation, ureas, Boc protection, malonate
  workup, cyclic imides and their reduction. Compare competing N/O capture
  and azine leaving groups. Plans avoid carrying an acyl chloride into
  reductive amination and drop unsupported stereo at deprotonated nitriles.
- Reaction prediction reads more complete reagent descriptions, including
  named acyl chloride partners and bases, ordered hydration, Appel reagents,
  thioacetates and additional oxidation and reduction conditions. Net
  products can be returned without a preferred outcome or an arrow replay.
- Corrected the false PCC competition warning on primary alcohols, capped
  sequence image width and added enolate and acid-sensitive workup cautions.
- Plan a route now shows the selected steps for each ranked route. Compare
  routes groups tables under headings. Compare reactions exposes its drawing
  limit and labels replay-only structures. Stopped sequences and unmatched
  templates have explicit status messages.
- Explained reactions keep alternative atom origins when matches give
  the same products. Plans show local alternatives alongside the original
  carbon trace.
- Added S-alkylation with thioacetate or thioacetic acid, amine
  N-formylation with methyl or ethyl formate, and N-sulfamoylation
  with sulfamoyl chloride. Each requires its own explicit donor.
- Double Grignard A2 and A3 now replay mapped arrows through the
  transient ketone and subsequent workup. Supported TBS-protected
  carbonyls retain their alcohol protecting group in this model.

- Editing molecule, analysis or Lab inputs clears the previous result
  and disables HTML export until you run again. Switching Lab calculations
  also clears old errors. Fixed an intermittent Jupyter `set_parent`
  error while drawing reaction networks.
- Incomplete SMILES such as `C1CC` now identify the unmatched ring number.
  Studio and route reviews describe the selected Grignard product when
  its alcohol site is unambiguous, including the tertiary alcohol in
  Double Grignard A3.
- The ethyl pentanoate challenge now compares direct use of bromoethane
  with preparing ethanol on a separate branch.

- Added aromatic cyclic anhydride opening with water or hydroxide,
  pyridinedicarboxylic anhydride alcoholysis and benzylic chloride ether
  formation. Williamson templates now flag competing anhydride acylation.

- Added secondary amine hydroxymethylation with explicit formaldehyde
  and intermolecular Mannich capture on phenols and N-substituted
  3-hydroxy-2-pyridones. Compare carbon and oxygen capture with water
  shown separately in each outcome.

- Added two-step aryl phosphoramidate formation from a dichloridate,
  primary alkylamine and alcohol. Diols can give multiple site choices;
  phosphorus stereochemistry is left unspecified.

- Added aldimine capture with trimethylsilyl enol ethers, N-sulfinyl
  aldimine formation and Grignard addition. Restricted ordinary imine
  formation to free primary alkylamines and arylamines.

- Added two-step carbamate formation through CDI activation and acyl
  isothiocyanate preparation from an acyl chloride and thiocyanate ion.
  Route search can trace the three stock inputs through each intermediate.

- Added explicit thiolate and nitric acid inputs, bromoazine ether formation,
  and amination of methylsulfinyl azines and nitrogen-rich chloroazoles.
  Chloroazine substitution with excess ammonia now permits a carboxylic
  acid with acid workup while retaining other carbonyl exclusions.

- Added thiol substitution on activated halobenzenes, primary arylamine
  coupling and hydrazine substitution on activated azines with explicit HX.
- Preserved the original nitrogen and its isotope label through aromatic
  nitro reduction and the inverse aniline disconnection.

- Added two-site primary alcohol oxidation and dialdehyde reduction,
  phenol O-arylation with aryl chlorides, acyl bromide aminolysis and
  anhydride formation with acid chlorides or alkyl chloroformates.

- Added cyclic anhydride mono-opening with primary and secondary amines
  or alcohols and explicit iodide exchange with methyl and primary halides.

- Added explicit NHS activation of carboxylic acids and carboxylate
  substitution with primary alkyl bromides and chlorides. The new
  templates trace the oxygen source and support exact-stock planning.

- Added explicit oxygen donors for methyl and ethyl ester hydrolysis,
  aryl chloride Suzuki coupling, diarylamine and carbazole N-arylation,
  and Mitsunobu ether formation with phenols. Corrected benzyl ether
  detection, Friedel–Crafts partner checks and equivalent stereo comparisons.

- Added terminal alkyl epoxide opening and arrow replay for NaOEt, HCl,
  HBr and aqueous acid. Expanded secondary amine condensation replay to
  acetaldehyde, acetone and branched alkanals. Prediction-only reagents
  retain candidates when arrow replay is unavailable.
- Added `check_balance(..., isotope_aware=True)` and a dashboard checkbox
  to detect missing isotope labels while checking equation totals.

- Fixed atom-map labels changing NMR equivalence and isomer comparisons.
  Distinguish isotope composition and position from stereochemistry.
  Proton diagrams exclude deuterium and tritium.
- Reject disconnected inputs to `unsaturation` and nonpositive or nonfinite
  coefficients in `atom_economy`. Aligned methoxide epoxide-opening notes
  with the displayed aqueous workup and corrected PyPI guide links.

- Added phenolic oxygen substitution on activated aryl fluorides and
  methylsulfonyl azines, with explicit leaving groups, competing sites
  and exact-stock reverse planning.

- Added C4-substituted pyrazole formation and terminal alkyne unmasking
  with explicit water and acetone coproducts. Stock-only planning can
  connect acetylide addition to subsequent complete hydrogenation.

- Added explicit amine capture of isocyanates and isothiocyanates,
  4-nitrophenyl ester aminolysis and methyl ester acylation with
  dimethyl methylphosphonate. Track donor atoms and leaving groups.

- Trace supplied dithiol, amino alcohol, formaldehyde and DMF through
  dithiane and oxazoline formation, branched nitrile hydroxymethylation
  and furan formylation. Temporary ester routes now consider ester
  groups actually made from the supplied acid and alcohol.

- Added one-pot benzoxazole formation from free carboxylic acids and
  ortho-aminophenols, with explicit atom tracing and Boc compatibility notes.

- Added trisubstituted urea formation from secondary aliphatic amines
  and alkyl isocyanates. The planner can now remove a supplied amine
  protecting group between steps when it finds the exact protected precursor.

- Added zinc-mediated methyl propiolate addition to aldehydes with
  optional face enumeration. Route review flags methyl transfer and
  activated alkyne stability during subsequent ester hydrolysis.

- Added Gould–Jacobs routes from N1-substituted 5-aminopyrazoles and
  diethyl ethoxymethylenemalonate. Track condensation, ring closure,
  ester hydrolysis and free-acid decarboxylation separately.

- Added aromatic Claisen rearrangement and ortho-allylphenol ring closure
  with optional face enumeration. Reverse search can reconstruct phenolic
  esters using the acyl group present in stock and verify their hydrolysis.
  Route search no longer assumes generic Clemmensen or Wolff–Kishner
  reduction preserves the double bond of a conjugated enone.

- Added thiophene chlorosulfonation with explicit chlorosulfonic acid.
  The planner checks for a free amine and shows distinct ring positions
  without assigning a major product.

- Added N1-alkyl-6-aminouracil formation from alkylureas and methyl or
  ethyl cyanoacetate. Route review compares four possible methylation
  sites with explicit dimethyl sulfate and tracks both methyl groups.

- Added explicit molecular bromine transfer to alkoxybenzenes and
  2-aminoquinazoline formation from ortho-fluorobenzaldehydes and
  guanidine. Route review shows competing substitution positions.

- Added aerobic benzylic oxidation proposals for saturated five- to
  seven-membered rings fused to benzene. Both distinct monoketones are
  shown without a preference. Reverse amide planning now checks both
  arms of available anhydrides, including for amines prepared en route.

- Added hydroxylamine reactions of meta- and para-cyanobenzoic acids
  and their methyl and ethyl esters. Compare competing hydroxamate
  formation and close either amidoxime tautomer with acetic or propionic
  anhydride. Route search checks the order of esterification and closure.

- Guided, learned and hybrid synthesis searches now prioritize an acyl
  group from stock when its partner can be prepared in one step and the
  remaining budget allows both steps. Full carbon tracing remains optional.

- Added dimethyl and diethyl oxalate acylation, pyrazole carboxylate
  formation and competing hydrazide formation. Route review distinguishes
  N–H tautomers from ester attack. Partial DIBAL-H reduction plans now
  check aromatic N–H sites that can consume hydride.

- Added two-step aminopyrimidine routes through E/Z enaminones and
  urea formation from aryl amines and alkyl isocyanates. The planner
  can replay ester ammonolysis after urea formation and prefers a
  matching stocked methyl halide over implicit phenol methylation.

- Added copper-mediated aryl bromide and iodide methylthiolation with
  explicit dimethyl disulfide, aldehyde protection during coupling and
  FAMSO condensation with separate unranked E/Z drawings.

- Prioritize routes that retain a stock partner through nitrogen, oxygen
  or sulfur when the remaining carbon skeleton matches a one-step product.
  Check equivalent ring orientations before discarding a match.

- Trace one-carbon additions from explicit formamides, trifluoroacetic
  anhydride and sulfur methylides. Added aldoxime ether formation and
  reduction, terminal epoxide opening and carbon-fragment matching for
  stock molecules whose carbon groups are linked by heteroatoms.

- Compare ring nitrogen, amino and phenol alkylation sites in synthesis
  plans. Keep esters through phenol alkylation where possible and check
  competing hydrogenolysis. Added cyclic urea N/O arylation and five-
  and six-membered annulations with ditertiary dichlorides.

- Added Fischer indole synthesis, indole C3 cyanation, pyrrole C-acylation
  and explicit nitrous acid transfer. Compare alternative ring sites and
  track isotope labels in products and coproducts.
- Added cyclic sulfonate displacement, fused lactam and aminotriazole
  formation, with explicit stock matching for mixed anhydrides.

## 1.11.7

- Of 180 lecture examples, 98 offered curved-arrow playback and 82 used
  illustrated walkthroughs.

- Highlighted reaction sites, electron transfers and migrating groups in
  gold in both lecture tabs. Added secondary alcohol rearrangement with
  HBr and phenyl Grignard addition to methyl acetate. Corrected ether
  cleavage, allylic resonance, halogenation and selected coproduct drawings.

- Added forward and reverse N-benzylation of pyrroles and indoles with
  primary benzyl chlorides, bromides and iodides, with exact stock tracing
  and checks for competing sites.

- Added solvent selection and optional local V2 models to `predict_h_nmr`
  and the dashboard, with exchange warnings for D₂O and CD₃OD.
- Improved offline ¹H NMR estimates for amines, amides, alcohols, phenols,
  ethers, esters and methyl groups in different chemical environments.

- Added exhaustive diester reduction, six-membered morpholinone
  closure with inversion, and explicit isothiocyanate donors followed
  by hydrazine capture.

- Added joint ester/nitrile and alkyl carbamate reduction, phenol
  substitution on activated haloazines and two-step 1,2,4-oxadiazole
  formation through amidoximes. Extended fused lactam N-alkylation and
  explicit Boc₂O transfer to amino alcohols. Route checks now guard
  against forming free aminoaldehydes under generic oxidation conditions.

- Keep existing amine and carbonyl protecting groups through compatible
  couplings, then replay their removal. Added explicit Boc₂O transfer
  and Boc carbamate N-alkylation, extended Cbz protection to secondary
  amines and tightened partial hydride reduction and monoaddition checks.

- Extended aza-Michael prediction, reverse search and three-step electron
  replay to simple alkyl acrylates with secondary alkylamines. Fixed
  bracketed alpha hydrogens in aldol dehydration. The planner checks
  acid chloride survival before hydrolysis and can release phenols from
  prepared aryl esters.

- Added reverse amine alkylation with exact halide matching, including
  prepared haloamides. Check competing acylation, sulfur capture and
  activated chloroazine substitution. Recover the acid from a prepared
  N-acyl aniline and connect prepared esters to hydrolysis and amidation.

- Route planning checks competing carbonyls during acetylide addition
  and reductive amination, short haloamine cyclizations and N/O competition
  in phenol alkylation. It can protect aminophenols and recover a ketone
  or aldehyde from a prepared cyclic mask with the actual diol coproduct.

- Preserve alkene geometry when Baeyer–Villiger oxidation inserts
  oxygen next to a double bond and when tracing that step backward.
  Vinyl ketone migration alternatives remain unranked.

- Added matched-solvent acetate removal and reverse search for ester
  reduction to primary alcohols. Ether planning now checks the attacked
  carbon for crowding, uses supplied halides and can protect a competing
  amine before O-alkylation.

- Added ester hydrolysis and aminolysis to electron-path discovery, with
  explicit ammonia replay in synthesis. Added nine N-arylation rules for
  pyrroles and azoles. Carry stock ester groups through reverse search and
  check competing hydride and magnesium insertion sites. Open the Full
  mechanism tab directly in CHMB41 and CHMB42.

- Added **Reaction** and **Full mechanism** tabs to CHMB41 and CHMB42.
  Reaction drawings include reagents and ordered workups above the arrow.
  Switching replay paths updates the product. Illustrated walkthroughs
  label each transition and keep alternative outcomes separate.

- Added six net new reaction entries. Check tethered substitution and
  fused aryl ketone formation against electron paths. Track ammonium
  before workup, compare paired diamine condensations, and recover thiols
  from supplied or prepared thioesters. Reject unsupported selective
  reductions of diacyl halides and Lewis-acid alkylation or acylation
  on pyridine-like rings.

- Added 23 rules for fused nitrogen rings, explicit diol protection and
  recovery, acid activation, thioesters and chloroazine amination. Share
  site-specific activation checks across nucleophiles. Support checked
  thiol addition, elimination and proton transfer in the acyl chloride
  predictor. Correct hydrogen counts when tracing amines back to oximes.

- Added eleven donor-aware couplings for pyrazoles, thiol substitution
  on azines, activated aryl fluoride cyanation, terminal epoxidation,
  acetates and carbonates. Prioritize exact one-step stock connections
  when every remaining precursor has one. Screen enamine compatibility
  before Lewis acid demethylation.

- Added 15 reaction templates for joint diacid reduction, nitrile acylation, aminoisoxazoles,
  substituted thiazoles, morpholinones, pyridine hydrogenation, secondary
  alcohol inversion and explicit THP protection. Track THP hydrolysis
  coproducts and replay the actual stock ester or haloamide.

- Added mapped CO formylation, two activated aromatic substitution
  templates, oxime formation from hydroxylamine and oxime reduction.
  Reuse exact primary halides in phenol ether synthesis. Check acyl
  chloride competition before ester exchange and reject unsupported
  selective reductions and Friedel–Crafts reactions on polyhaloarenes.

- Added experimental offline `search="hybrid"` in Retro. A graph model
  prioritizes mapped product bonds in forward-checked steps. Inspect
  `product_bond_edits` to see new and order-changed bonds.

- Added **Stop at first exact stock match** (`first_match=True`) to Retro.
  Stops once a route meets the requested constraints. `top=1` still
  compares alternatives before selecting one.

- Added experimental offline `search="learned"` in Retro and Python.
  A bundled gradient-boosted model ranks pending precursors. Guided search
  remains the default. No paid service or additional runtime dependency.

- Added seven net templates for pyrazoles, isoindolines and their
  precursors. Search now prioritizes prepared ring precursors when the
  required coupling partner is available.

- Made formal charges easier to read in CHMB41 and CHMB42 lecture
  illustrations and arrow playback with high-contrast circled signs.

- Added eight net templates covering hydroxypyrimidines, thiazoles,
  thiophene annulation and ring bromination, primary alcohol chlorination,
  thiol substitution and amine acylation. Search can retain a supplied
  Cbz mask until another amine has reacted.

- Added 13 net reaction templates for sulfamates, dimethylpyrrole masks,
  uracils, aminopyrazoles, benzothiazoles, benzothiophenes and explicit
  NBS side-chain bromination. Bounded search now prioritizes activated
  cyanide or thiocyanate with matching partners and coupling products
  ready for ring closure.

- The planner can replace chlorine with hydrogen on Ar–CH₂Cl and Ar–CF₂Cl
  while screening for competing hydrogenolysis, including aryl bromides.

- Added aniline ortho methylthiomethylation with explicit dimethyl sulfide
  and benzyl methyl sulfide desulfurization. The carbon trace distinguishes
  the methyl group retained on the ring from the one removed with sulfur.

- Added reductive cleavage of N-acyl oxazolidinones and hydrogenolysis
  of N-benzhydryl amines. The planner tracks the recovered fragments
  and can use repeated formaldehyde portions for N-methylation.
  Enumerated enolate faces now share a replay-only unspecified drawing.

- Added site-specific activated aryl fluoride substitution with an
  explicit alcohol and chloroazine substitution with hydrazine.
  Ordinary electrophilic substitutions now screen electron-poor azine
  sites separately from other rings in the same molecule.
- The planner can trace phenols through aryl methyl ether cleavage and
  reduce supplied or prepared esters while retaining the alcohol coproduct.
  It no longer assumes PCC stops after oxidizing one of several exposed
  primary alcohols.

- Added stock-aware sulfonyl chloride activation of alcohols, cyanide
  displacement of alkyl sulfonates and terminal vinyl ether hydrolysis.
  Route review flags competing hydroxyls and acid-sensitive groups.
  A free aldehyde now blocks simple alkyl cyanation.
- For haloacids, the net halide-to-nitrile template explains prior
  neutralization and later acid workup. The planner does not count
  that sequence as a single NaCN step.
- Corrected inherited hydrogen counts and obsolete reacting-center
  stereochemistry during Wittig ylide formation.
- Recalculate the hydrogen added by alkene hydroboration or radical HBr
  addition, including isotope-labelled carbons. Reverse proposals now
  remove this hydrogen without assigning an unsupported configuration.

- Added sulfonic acid activation with explicit thionyl chloride and
  sulfonamide formation from ammonia or secondary amines. The primary
  amine template now rejects amides. Added checks for free alcohols
  during acid chloride formation and acyl halides during dehydration.
- Omit stereo-erasing detours when an accepted shorter route already
  includes the explicit isomer. Required intermediates still apply.

- Added explicit HCN tracing for cyanohydrins and Strecker additions,
  including NH imine formation with ammonia and coformed water. Alkyl
  substitution and elimination models now flag competing acyl halides
  under hydroxide, alkoxide and thiolate conditions.

- Added Doebner condensation with explicit malonic acid, primary and
  secondary amine substitution at activated chloroazines, and aryl
  benzyl ether hydrogenolysis. Generic electrophilic halogenation now
  excludes the carbon between two pyridine-like nitrogens in a six-membered ring.

- Aromaticity keeps the editor coordinates and explicit double bonds
  through Run tool. Separate structures get individual classifications.
  Independent endpoint review now flags misplaced isotope labels even
  when the isotope inventory matches.

- Added two primary-alcohol Mitsunobu substitutions and explicit
  phthalimide hydrazinolysis to synthesis planning. Predict distinguishes
  amine and alkoxyamine products after hydrazine workup.

- `aromaticity` now identifies interrupted conjugation in unsaturated
  carbon ring systems when no cyclic path survives removal of sp³ carbons.
- `acid_base` accepts successive pKas or `H2SO4`, plots every protonation
  state and returns percentages when a pH is supplied.

- Predict compares sulfur oxidation with alcohol oxidation or epoxidation
  for Jones, PCC and mCPBA. Retro can review those competing sites.
  Added sulfur oxidation templates, reductive amination with ammonia,
  and thiophene-2-carboxylic acid protodecarboxylation with CO₂ tracking.
  Optional stereo comparison includes sulfoxides and reductive amination.

- Added 1,3,4-oxadiazole cyclodehydration and removal of one or both
  N-benzyl groups. Retro flags competing free amines during acylation
  and ring closure.

- Trace explicit cyanide donors through alkyl and aryl cyanation. Neutral
  HCN requires a separate activation step. Preserve carbon-13 and nitrogen-15
  through amide and aldoxime dehydration and carbon-13 from aldehydes.

- Added net Hantzsch 2-aminothiazole formation and lactam N-alkylation
  to Named template and Retro. Search can also remove an aryl amino
  group through two consecutive, forward-checked diazonium steps.

- Retro can remove a stocked Cbz amine mask while retaining Boc on a
  second nitrogen. Secondary amine reductive amination now traces
  formaldehyde, including carbon-13, in both search directions.

- Open-chain alcohol dehydration now supports exact E/Z route matching.
  Compare both geometries under heated phosphoric or sulfuric acid, replay
  the arrows, and transfer the selected target from Retro to Studio.

- Sequences can now isolate and dry an exact neutral product from a
  coproduct group. Added an editable ester-to-amide example and solvent
  checks for thionyl chloride.
- Added diethyl ketal formation and diethyl acetal hydrolysis, seven-step
  tethered acetal opening, and mild borohydride recognition of protected
  carbonyls. Initial aldehyde accessibility is distinguished from isolation.
- CHMB41 and CHMB42 now offer 180 lecture mechanism examples with
  numbered explanations, structural drawings and local lecture page lookup.
  98 include arrow playback and a complete scrollable view of the selected path.
  Ten new pairs compare reagents, substrates and reaction extent across
  CHMB41 Chapters 6, 7 and 9 and CHMB42 Lectures 6–9.
  Nine new CHMB42 Lecture 2 examples compare ortho, meta and para attack,
  with position labels and a resonance guide that follows the selected path.
- Added PBr₃ activation and backside displacement replay with an independent
  inversion check. Improved site selection for mild excess borohydride and
  double addition to branched esters with excess Grignard reagent.
- Browse 38 editable exercises directly in Retro. Filter by four levels,
  reveal hints and try 12 new problems including a six-step convergent ester.
- Trace a stocked CO₂ carbon through Grignard carboxylation and acidic
  workup, including carbon-13. Reverse search can recover the actual
  magnesium halide from an available chloride or iodide.
- Require protection before planning Grignard or organolithium addition
  to a ketone while retaining a competing aldehyde. Protect halo alcohols
  before magnesium insertion and try matched alternative masks when a
  standard protection or release template is excluded.
- Prioritize required starts and target fragments in bounded synthesis
  searches. Join independently prepared esters and nucleophiles, and
  replay couplings with the actual prepared halide. Try **Prepare both
  amide partners** in Retro.
- Use one Freeform board in Synthesis Studio. Older Linear projects open
  on the same board. Select an arrow once to edit, insert or delete a step.
- Search through ring hydroboration and oxidation using each exact alcohol
  intermediate. Trace stock carbons for explicitly allowed final stereo
  variants using their own atom order.
- Choose any supported sugar in the `carbohydrate` form. Ring choices
  follow the selection, and custom structure input remains available.
- Complete the C3–C6 monosaccharide Fischer series with dihydroxyacetone,
  erythrulose, ribulose and xylulose. Support pentose Haworth projections,
  aldotetrose furanoses and aldohexofuranoses with C5 stereochemistry.
  Stereo studio offers both ring sizes where the chain permits them.
- Add linked Haworth drawings for sucrose, lactose, maltose, cellobiose
  and trehalose in Stereo studio and the carbohydrate tools. Show free
  reducing-end anomers and open chains where possible. Label hydrolysis
  products separately for the two nonreducing sugars.
- Draw D/L fructose, allulose (psicose), sorbose and tagatose as Fischer
  projections and alpha/beta furanose or pyranose Haworth projections.
  Stereo studio compares both ring sizes alongside the open chain.
  Accept fully specified open-chain 2-ketohexose structures and compare
  epimers using C3–C5 numbering.
- Record first-stage warming to room temperature independently of a fixed
  temperature and later workup. Show the program in Conditions and evidence.
  For isolated dialkyl terminal alkenes with BH₃ in THF, favor primary
  alcohol connectivity without selecting between mirror-related products.
- Replay terminal epoxide reduction by aluminate followed by water.
  Include released ethylene glycol in explicit aqueous acetal cleavage.
  Keep cold isolation separate from heated ester cleavage. Recognize
  selected remote C–F and aryl-halide spectators and heated iodide
  exchange in dry acetone. Aqueous ammonia now displays an unranked
  amide branch for supported acid chlorides instead of an empty set.
- Read reagent-first and substrate-first additions, check the named
  drawing against the structure, and keep output instructions separate
  from reaction stages. Recognize an explicit organic peroxide initiator
  in heated HBr addition.
- Distinguish primary alcohol and aldehyde endpoints after 9-BBN and
  alkaline peroxide on supported terminal alkenes and alkynes. Preserve
  workup order in passive questions and validate sulfonate descriptions.
- Read first-stage time and molarity alongside temperature and dose.
  Preserve a later aqueous quench as a separate operation. Check for
  competing groups before interpreting a single carbonyl addition.
- Separate trailing product requests from ordered reagent stages in
  `context["instructions"]` and `context["conditions"]`. Validate named
  substrate classes against the drawing. Recognize aqueous ammonium
  chloride notation and strongly acidic isolation after hot aqueous base.
- Share a conservative check for remote aryl halides across ester
  hydrolysis and acid chloride substitution.
- Reuse the seven-step acetal cleavage for cyclic and dimethyl acetals.
  Track both methanols in the ledger. Correct the attacked carbon in
  methoxide epoxide replay and verify the retained oxygen independently.

- Interpret common product requests and reaction instructions in the
  reagent field. Check the stated substrate class, room-temperature
  conflicts and workup descriptions. Reuse parsed registry stages while
  checking which profiles are enabled on each call.

- Reuse mapped acyl substitution for exhaustive N/O acetylation. Replay
  mixed hydrolysis, fused epoxide alcoholysis and selected alkyne
  cycloadditions. Compare diene capture sites and distinguish cold ester
  reduction from unspecified conditions. Recognize named amino esters in
  protected amino acid coupling.

- Replay ester cleavage followed by acidification, including one workup
  proton per carboxylate. Check acid chloride substitution against the
  donor, leaving group and acid scavenger. Interpret excess ammonia,
  supported catalysts, zinc/water after ozone and hot alcoholic hydroxide.
- Share stage parsing across compact and written reagent labels. Recognize
  lettered stages, additional solvent and catalyst names, ammonium workup
  and selected pressure and quantity annotations. Extend separated-arene
  hydration, terminal hydroboration and primary thiolate displacement.
- Recognize abbreviated Lindlar catalyst labels and thermal alkane
  bromination. Include hydride migration from a ring CH to an adjacent
  external carbocation. Reject mislabeled migrations and inconsistent
  alcohol-capture faces. Restore puzzle search across unrelated substrates.
- Use bounded polar search for drawn carbocation migrations and alkene
  capture by acidic methanol or ethanol. Show direct and rearranged paths.
  Share enol protonation and carbonyl formation across hydration and
  tautomerization. Compare the first charged intermediate with the endpoint.
- Support explicit terminal alkyne borane oxidation and excess Pt hydrogenation.
  Preserve ring-face alternatives across atom orderings and keep chemically
  equivalent hydrogens from creating spurious stereo assignments.
- Stop LiAlH4 reduction at the first ester or lactone addition on an
  explicit first-step request. Check the O–Al bond, retained lithium and
  both possible faces. Support backside opening at either secondary
  site of specified cyclopentene and cyclohexene oxides.
- Reuse the Wittig exchange for ordered phosphonium salt formation,
  deprotonation and aldehyde addition. Retain E/Z alternatives and
  withhold a general preference for semi-stabilized benzylidene ylides.
- Use the drawing grammar for branched aldehydes, ketones and vinyl
  halides in reaction requests. Check locants and specified configurations.
  Support heated lactone aminolysis, ester-stabilized Wittig partners,
  aralkyllithium transmetalation and acyclic vinyl coupling without E/Z ambiguity.
- Track explicit complete acetal hydrolysis after Grignard transfer,
  including ethylene glycol. Replay direct additions in the presence
  of simple tertiary amines and ethers. Extend net enamine acylation
  to selected benzofused rings; keep competing outcomes unranked.
- Use one static arrow validator for drawing and library checks. Reject
  nonexistent source bonds, repeated atoms and nonfinite curvature.
- Share carbonyl partner names, carbon–metal bond queries and ordered
  workup parsing across drawn and named inputs. Compare new Mg/Li alcohol
  configurations while retaining specified remote stereochemistry.
- Check net atoms and charge from declared inputs and coproducts rather
  than maintaining separate lists of reaction names. Add immediate
  malonate C-addition with replay, net malonic acid decarboxylation
  and cyclic enamine acylation followed by hydrolysis.

- Share solvent, proton sensitivity and local displacement constraints
  across predictions, route checks and polar search. Withhold unsupported
  mixtures, acid-neutralized base rankings and ring-constrained displacement.
  Screen implicit Grignard additions for proton donors. Show competing
  reagent outcomes alongside template alternatives on supported routes.
- Check complete arrow sequences for continuity, electron transfers and
  final product multiplicity. Preserve isotope labels when comparing
  externally mapped inputs. Reject mislabeled epoxide openings in search replay.
- Separate Arrhenius activation energies from standard reaction Gibbs energies
  in `competing_reactions`; the function now returns both idealized limits
  instead of `None`. Time and concentration in Predict are metadata only.

- Compare magnesium addition faces through deprotection. Follow drawn
  ylide olefination, imidic acid tautomerization, ketimine formation,
  primary alcohol esterification, acetylide and cyanohydrin addition.
  Added net diester closure, cuprate formation and cyclic vinyl coupling.
  Corrected arrow destinations when a new bond lists its donor last.

- In Problems, ask for the first step of ester hydrolysis. Replay
  aluminate collapse, ester enolate formation, acidic amide hydrolysis,
  ketal cleavage and terminal epoxide opening with carbon donors.
  Follow isolated intermediates through protected magnesium additions.

- Read complete space-separated reagent mixtures. Follow hydroxide addition
  to an ester separately from full hydrolysis, or replay acidic mercury(II)
  hydration of a monoalkyne. Check anti addition against the original E/Z
  geometry and preserve equivalent groups in mapped radical intermediates.

- Interpret solvent-first salts, charged cyanide, metal oxidation-state
  zero and more light, heat and oxidative workup labels. Restore heated
  diazonium hydrolysis. Replay alkane bromination, allylic resonance
  and catalytic dehydration. Compare anti elimination in trans-fused rings.

- Restart solvent capture from a supplied halonium or oxonium ion.
  Compare substitution sites, track inversion after alcohol activation,
  and follow reversible cyclopentadiene proton exchange through workup.

- Predict immediate products for selected charged starting structures,
  including proton transfer, iminium capture and methyl transfer. Follow
  single-electron arrows in allylic and benzylic bromination and compare
  competing ring closures in intramolecular Friedel–Crafts acylation.
- Trace epoxidation followed by basic opening, compare ring expansion
  with direct dehydration, and inspect capture versus elimination at
  supported tertiary halides.
- Use named or drawn carboxylate salts in staged substitutions. Follow
  the retained nitrogen and N₂ loss in a formal azide reduction replay.
- Find stock-based routes through activated alcohols and esters or
  azides. Correct the old alcohol-to-bromide template that could retain
  configuration and falsely count two substitutions as one inversion.
- Step through generated mechanisms, compare mapped structures before and
  after each transfer and export a selected path as editable CDXML.
  Follow the solvent proton shuttle in Fischer esterification and acid
  hydrolysis, or trace hydroxide consumption during saponification.
- Compare self-aldol addition with heated condensation for simple linear
  aldehydes and symmetric linear ketones. Follow two copies of the
  starting structure and the enolate before hydroxide leaves.
- Interpret named ozone workups and two-equivalent Grignard additions to
  simple esters. Predict acidic epoxide alcoholysis with inversion, staged
  alcohol-to-nitrile or amine conversion, and pyridinium ester activation.
  Allow saturated carbocyclic substituents in self-Claisen condensation.

- Use printed conditions in Problems, including Roman-numbered stages,
  first-stage temperatures and named reaction partners. Preview both
  structures in the same order as the worked answer.
- Model cyclic acetal protection, DCC coupling, exhaustive hydride
  reduction, nitration followed by methoxide, and protected terminal
  alkenol extension. Replay two organolithium additions to a lactone
  and account for the separate aqueous workup.
- Compare both epoxide faces in an editable protected-alcohol sequence.
  Recognize numbered and arrow-separated Grignard workups in sequence
  replay while keeping the alkoxide when workup is absent.

- Resolve syn hydrogenation of deuterium-labeled alkenes with `H2/Pt`
  and face-enumerated templates. Compare allylic and nonallylic sites
  within direct radical substitution under `Br2, light`.

- Compare E/Z vinyl bromides from one equivalent of HBr on simple
  internal alkynes. Retain both orientations and show formal arrow paths.
- Recognize sodium carbonate for vicinal halohydrin closure. Check
  backside inversion, ring geometry, bicarbonate and leaving halide.

- Compare ether and ester formation after staged carbonate deprotonation
  of hydroxybenzoic acids, bromoethane substitution and acid workup.

- Separate replay-only drawings from distinct Wittig and ketone reduction
  products. Show the preferred alkene separately when substitution competes.

- Recognize convergent allylic capture in symmetric cyclic dienes. Rank
  unhindered acetylide substitution under assumed dry conditions and
  account for crowding and phenol direction in selected aromatic substitutions.

- Correct forward and reverse alcohol-to-chloride stereochemistry for
  SOCl2/pyridine. Exclude tertiary centers from this backside pathway.

- Separate haloform cleavage in base from acid workup. Replay ester,
  lactone, acid chloride and selected N–H amide reductions, two Grignard
  transfers, organolithium addition and thermal Diels–Alder steps.
- Compare single and double ring-closing metathesis and selected zinc and
  chromium couplings as net transformations. Retain competing enolate sites
  and both capture faces in unheated methanol.
- Search hydration of prepared alkenes with exact forward checks and
  carbon tracing. Flag routes that depend on a minor dehydration product.

## 1.11.5

- Distinguish terminal alkene hydrogens, CH₂ next to a specified
  stereocenter and selected ring methylene
  environments in NMR. Compare direct and rearranged halide capture
  after ionic addition to internal alkenes.

- Compare diene addition and complete oxidation, tertiary halide solvolysis
  and exocyclic elimination. Replay alcohol hydride shifts, methanol acetal
  formation and methyl ester formation with atom and charge checks.
- Trace ring alcohols back to alkenes and hydrogenate prepared alkenes in
  Retro. Flag carbon supplied by named ketone addition reagents.

- Group prediction, named templates and arrow editing under Reactions.
  Synthesis Studio now opens Scheme or Sequences. Move Validation to Advanced.
- Add acid cleavage of simple ethers, amide and carbonate Grignard workups,
  single alkyne halogen addition and internal alkyne hydroboration. Expand
  stereochemistry for ring epoxides, vinyl bromides and ethylidenation.

- Add Android setup through Termux and Ubuntu, with a reusable JupyterLab
  command and optional Termux:Widget home-screen shortcut.
- Show predicted minor products separately. Add enone conjugate addition
  with amine and cuprate donors, enolate replay and a reversible
  beta-amino ketone disconnection.

- Distinguish syn and anti vinyl halide elimination, one equivalent of
  sodium amide, and a second equivalent followed by acid workup.

- Replay aqueous acid hydrolysis, acetate attack on acid chlorides and
  ester aminolysis. Track proton transfers, acid scavengers and the
  detached fragments separately from the main acyl product.

- Extend Lindlar reduction to terminal alkynes, Wolff–Kishner reduction
  to aldehydes and Williamson ether synthesis to phenols and alkyl
  sulfonates. Accept explicit acetylide donors in either input order.

- Trace surviving carbon during route search and prioritize familiar
  local bonds. Add editable Retro examples for cyclic keto ester
  alkylation and fused Michael closure. Compare enolate sites and
  support cyclic ketone acylation, formylation and Saegusa-Ito oxidation.

- Distinguish nitroalkane donors from nitroalkene acceptors in Michael
  additions. Track separate ester removal when tracing a diketone.

- Plan carbonyl routes through Dieckmann closures, Reformatsky addition,
  lactonization and copper-assisted conjugate addition. Show coproducts
  separately from competing outcomes and flag ketal-sensitive workups.

- Compare allylic amination, elimination, hydride and methyl migration
  with electron replay. Separate silver-assisted loss from thermal
  reactions and check the middle alkene before triene closure.
- Extend retrosynthesis to spiro aldol closures, matching diesters and
  seven-membered acetonides with explicit acetone stock.

- Compare Fétizon oxidation sites and follow hydroxy aldehyde, cyclic
  hemiacetal and lactone structures in Reactions and worked answers.

- Compare selective Wilkinson hydrogenation, palladium Cbz removal,
  zinc debromination and CBS catalyst faces with checked net balances.
- Plan Robinson annulations through checked Michael adducts, including
  selected fused rings and competing ester-retaining closures.
- Compare cyclic aldol addition and condensation, including reverse cuts,
  alpha-hydrogen checks and balanced electron replay. Trace DCl across
  conjugated dienes, compare solvent capture with elimination in acetic
  acid and derive anti elimination geometry in simple beta-halo ketones.
- Follow alkoxides through ether formation, compare equivalent halide
  arms separately from overall preference, and replay benzylic alcohol
  substitution, activated methylene deprotonation and allylic fluoride attack.
- Compare aldehyde, ketone and ester sites under mild borohydride conditions.
  Inspect multi-site hydride transfers and protonation with independent
  electron counts and exact product checks.
- Compare the charged and worked-up products of self-Claisen condensation,
  follow repeated amine alkylation, and inspect open-chain ester and amide
  hydrolysis fragments. Recognize nitrous acid in cold diazotization.
- Follow hot permanganate cleavage by carbon, including ring opening and
  repeated fragments. Compare simple Jones endpoints and inspect both
  alpha brominations of a ketone with one enolizable methylene.
- Map charge and resonance evidence, explore bounded polar mechanisms, check
  electron transfers, compare 3D approaches and calculate energy ratios.
- Compare convergent plans, generate small structures from spectra and use
  optional local analogue votes to sort independently checked paths.

- Lock and grade grouped reaction predictions in Blind Test Studio, with
  separate connectivity, stereo and favored-set comparisons and PDF export.
- Inspect reactive sites, isotope and charge changes, mapped inversion and
  stereoisomer relationships. Add explicit excess profiles and ring closures.
- Expand stock-side search through epoxides and retain route conditions in Studio.

- Combine linear schemes and draggable branches in Synthesis Studio. Switch
  layouts on one project, run 21 editable examples, set reaction conditions,
  solve for a missing start and transfer drawings to individual nodes.
- Save and reopen projects, undo/redo edits and suggest alternative routes.
- Add exact intermediate and final-template constraints, diverse disconnections
  and transfer from Retro to Studio.
- Add interactive projection and conformer exercises, guided curved-arrow
  checks, nominal EI fragment tie-breaking and adaptive exam practice.
- Freeze and score 34 additional textbook and examination subparts.

- Edit linear synthesis schemes with molecular drawings, partners, missing
  reagents, alternative paths, arrow replay and illustrated PDF or HTML export.
- Trace explicit diol stock, plan sulfonate elimination, and check for
  competing carbonyls before nitrile additions.
- Replay Beckmann, Curtius and Baeyer–Villiger migrations and compare
  hydride approaches in supported cyclohexanone chairs.
- Add optional experimental NMR path corrections and scoped predictions
  for terminal epoxides, acetals, nitriles and dichlorocarbene addition.

- Add general Fischer projections with selectable backbones, explicit
  unspecified sites and a structure-only view for unsupported geometries.
- Require a starting material and allowed reagent profiles in route search.
  Inspect matched arrow replays, edit an intermediate and search again.
- Expand halide capture, cyanocuprate epoxide opening, cyclic acetal
  protection/hydrolysis and ortho-dialkylbenzene Birch predictions.
- Distinguish the two proton faces of monosubstituted cyclopropanes and
  nonequivalent geminal methyl environments on selected alkenes in NMR.

- Show Hückel diagrams and other dashboard plots inline, including in HTML
  exports, without opening desktop windows or reusing unrelated figures.

- Remove whole-exam PDF scanning from Worked exam answers. Enter questions
  individually, review structures and export the worked answers as a PDF.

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
