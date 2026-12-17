"""Qualitative predictions built from reagent profiles and the shared reaction registry."""

from dataclasses import dataclass
import json
import re
from math import isfinite

import pandas as pd
from rdkit import Chem
from rdkit.Chem import Draw
from IPython.display import display

from .core import molecule
from .chmc42 import _ring_face, trans_diaxial
from .planning import _alkene_substitution_score, _bond_geometries, _stereospecific_alkene_addition, reaction_outcomes
from .templates import reaction_conditions
from .composition import verify_smiles
from . import _exam_transformations as _exam_rx
from ._bromoether_stereo import _variants as _bromoether_variants
from ._product_review import _formula, _review
from ._path_assessment import _assess
from ._exam_stereo import _exam_variants


@dataclass(frozen=True)
class _Profile:
    aliases: str
    family: str
    reasoning: str
    limits: str
    templates: tuple
    example: str


_E2 = "dehydrohalogenation"
_SULFONATE_E2 = "sulfonate elimination"
_ACYL_STEPS = tuple(
    group + " Grignard acyl substitution" for group in ("ester", "acid chloride", "anhydride", "lactone")
)
_profiles = {}


def _add(label, family, reasoning, limits, substrate, *templates):
    key, _, aliases = label.partition("|")
    _profiles[key] = _Profile(aliases, family, reasoning, limits, templates, substrate)


_add(
    "KOtBu|potassium tert-butoxide|tBuOK|potassium t-butoxide",
    "bulky base",
    "Steric crowding penalizes backside attack. An accessible anti beta H favors E2 and often the less substituted alkene.",
    "In tBuOH, also check SN2 for methyl and straight-chain primary bromides and iodides.",
    "CC(Br)CC",
    _E2,
    _SULFONATE_E2,
    "halide to tert-butyl ether",
)
_add("NaOtBu|sodium tert-butoxide|tBuONa", "bulky base",
     "A bulky base can abstract an accessible anti beta hydrogen while the leaving group departs.",
     "E2 only. Ion pairing and substitution are not modeled.",
     "CC(Br)CC", _E2, _SULFONATE_E2)
for label, rx in (
    ("NaOEt|sodium ethoxide|EtONa", "halide to ethyl ether"),
    ("NaOMe|sodium methoxide|MeONa", "halide to methyl ether"),
    ("NaOH|KOH|sodium hydroxide|potassium hydroxide", "halide to alcohol"),
):
    _add(
        label,
        "small base",
        "Backside attack competes with anti beta-H abstraction. A small base often favors the more substituted accessible alkene within E2.",
        "Substrate branching, solvation, concentration and temperature can change the pathway.",
        "CC(Br)CC",
        rx,
        _E2,
        rx.replace("halide", "sulfonate"),
        _SULFONATE_E2,
    )
for label, rx in (
    ("NaN3|sodium azide", "azide"),
    ("NaCN|KCN|sodium cyanide|potassium cyanide", "nitrile"),
    ("NaSH|sodium hydrosulfide", "thiol"),
    ("NaOAc|sodium acetate", "acetate"),
):
    _add(
        label,
        "nucleophile",
        "A nucleophile attacks opposite the C–X bond. The leaving group departs as the new bond forms.",
        "Steric crowding suppresses SN2. Tertiary centers are excluded.",
        "C[C@H](Br)CC",
        "halide to " + rx,
        "sulfonate to " + rx,
        *(("SNAr cyanation", "terminal epoxide cyanation", "internal epoxide cyanation")
          if rx == "nitrile" else ("azide epoxide opening",) if rx == "azide" else ()),
    )
for key, group in (("NaSMe|NaSCH3|sodium methanethiolate", "methyl"),
                   ("NaSPh|PhSNa|sodium thiophenolate", "phenyl")):
    _add(key, "SN2", "Thiolate displaces a leaving group by backside attack.",
         "Prefers accessible sites; no rate estimates. Elimination may compete.",
         "C[C@H](Br)CC", f"halide to {group} sulfide", f"sulfonate to {group} sulfide")
for key, solvent in (("EtOH|ethanol", "ethanol"), ("MeOH|methanol", "methanol")):
    _add(key, "solvent capture", "Alcohol traps an ionized halide; a 1,2 hydride shift can precede capture.",
         "Heat can favor elimination. E1 covers the initial acyclic cation only. No product ratios.",
         "CC(Br)C(C)C", f"{solvent} solvolysis", f"{solvent} hydride shift capture",
         f"{solvent} allylic substitution", f"{solvent} allylic transposition",
         f"{solvent} cyclic alpha-haloether capture", _E2)
_add("NaOCl/AcOH|NaOCl/CH3COOH|HOCl", "oxidation",
     "Controlled hypochlorite oxidation converts an alcohol to a carbonyl.",
     "Assumes cold buffered conditions. Aldehydes can oxidize further.", "CC(O)C",
     "hypochlorite primary alcohol oxidation", "hypochlorite secondary alcohol oxidation")
_add("Hg(OAc)2/MeOH/NaBH4|Hg(OAc)2/CH3OH/NaBH4", "alkoxymercuration",
     "Methanol opens a mercurinium ion before demercuration.",
     "Regioisomers are candidates; no facial or site preference assigned.", "CC=C",
     "alkene methoxymercuration")
_add("HCl|hydrogen chloride", "polar addition", "Protonation precedes chloride capture.",
     "Conjugated dienes can give 1,2 and 1,4 products. No kinetic or equilibrium ratio.",
     "CC=C", "HCl addition", "conjugated diene 1,4 HCl addition",
     "HCl addition with hydride shift", "HCl addition with methyl shift",
     "cyclohexyl HCl addition with hydride shift")
for acid, direct in (("HCl", "HCl addition"), ("HBr", "alkene hydrohalogenation")):
    _add(f"{acid} (thermodynamic)", "polar addition",
         "Assume reversible addition to a simple conjugated diene. Compare residual alkene substitution.",
         "One equivalent; no quantitative equilibrium, ring strain or E/Z energy model. Equal substitution is unresolved.",
         "C=CC=C", direct, f"conjugated diene 1,4 {acid} addition")
_add(
    "H2O|water",
    "solvolysis",
    "Ionization can give a planar carbocation; water trapping competes with beta deprotonation.",
    "Includes one secondary-to-tertiary hydride migration. Ion pairs and ratios are unresolved.",
    "CC(C)(C)Br",
    "tertiary halide solvolysis",
    _E2,
    "water hydride shift capture",
    "secondary halide water capture",
)
_add(
    "HBr|hydrogen bromide",
    "polar addition",
    "Protonation favoring a more substituted carbocation directs bromide capture.",
    "Dienes may undergo 1,4 addition. No ratio or solvent trapping. Use HBr/ROOR for the radical pathway.",
    "CC=C",
    "alkene hydrohalogenation",
    "terminal alkyne hydrobromination",
    "internal alkyne hydrobromination",
    "secondary alcohol bromination",
    "tertiary alcohol bromination",
    "conjugated diene 1,4 HBr addition",
    "HBr addition with hydride shift",
    "HBr addition with methyl shift",
    "cyclohexyl HBr addition with hydride shift",
    "bridged epoxide bromide rearrangement",
)
_add(
    "HBr/ROOR|HBr + peroxide|HBr peroxide",
    "radical addition",
    "Br radical adds to leave the more substituted carbon radical, which abstracts H from HBr.",
    "Assumes initiation and successful chain propagation; not a general rule for other HX.",
    "CC=C",
    "anti-Markovnikov HBr addition",
    "alternative radical HBr addition",
)
_add(
    "H2O/H+|acid hydration|H3O+",
    "polar addition",
    "Water can trap a protonated alkene or hydrolyze an acid-sensitive functional group.",
    "Includes selected 1,2 hydride and alkyl shifts and tethered epoxide opening; no equilibrium estimates.",
    "CC=C",
    "alkene hydration",
    "imine hydrolysis",
    "enamine hydrolysis",
    "epoxide hydrolysis",
    "cyclic acetal deprotection",
    "cyclic ketal deprotection",
    "ketal hydrolysis with conjugation",
    "six-membered acetal deprotection",
    "alkene hydration with hydride shift",
    "alkene hydration with methyl shift",
    "alkene hydration with ethyl shift",
    "5-membered epoxyalkene cyclization",
    "6-membered epoxyalkene cyclization",
)
_add(
    "BH3|hydroboration oxidation|BH3/THF",
    "hydroboration",
    "The alkene donates to electron-poor boron as the B–H bond delivers H to the other carbon "
    "on the same face. Boron favors the less hindered end. Peroxide attacks boron; alkyl migration "
    "to oxygen with retention and hydrolysis give the alcohol. No free carbocation is required.",
    "Includes oxidative workup. Fully substituted alkenes are outside this model.",
    "CC=C",
    "terminal alkene hydroboration",
    "internal alkene hydroboration",
)
_add(
    "Br2|bromine",
    "halogenation",
    "Bromide, water, methanol or a tethered alcohol can open the bromonium ion from the opposite face.",
    "Assumes a non-nucleophilic medium unless water or methanol is selected. Radical substitution is excluded.",
    "C/C=C/C",
    "bromination",
    "alkene bromohydrin formation",
    "alkene bromomethoxylation",
    "5-membered bromoetherification",
    "6-membered bromoetherification",
    "5-membered endo bromoetherification",
    "6-membered endo bromoetherification",
    "pyrrole bromination",
)
_add(
    "Cl2|chlorine",
    "halogenation",
    "A bridged halonium intermediate favors anti opening by halide, water or methanol.",
    "Alkene model only; excludes radical pathways.",
    "C/C=C/C",
    "alkene chlorination",
    "alkene chlorohydrin formation",
    "alkene chloromethoxylation",
)
_add(
    "mCPBA|meta-chloroperbenzoic acid",
    "epoxidation",
    "Concerted oxygen transfer preserves the relative geometry of the alkene.",
    "Competing oxidation of other functional groups is not ranked.",
    "C/C=C/C",
    "epoxidation",
)
_add(
    "OsO4|osmium tetroxide",
    "dihydroxylation",
    "The alkene and two Os=O groups form a cyclic osmate ester from one face. Hydrolysis "
    "cleaves Os–O bonds, retaining both C–O bonds and giving a syn diol.",
    "Assumes hydrolysis; no enantiofacial preference.",
    "C/C=C/C",
    "dihydroxylation",
)
_add(
    "H2/Pd-C|H2 Pd/C|Pd/C",
    "hydrogenation",
    "Hydrogen dissociates on palladium. An adsorbed alkene receives two surface H atoms "
    "successively from the face touching the metal (syn addition). An alkyne can be reduced "
    "again after the alkene stage. A free carbocation is not required.",
    "Syn alkene addition; hydrogenolysis may compete. No facial preference.",
    "CC=C",
    "alkene hydrogenation",
    "alkyne complete hydrogenation",
)
_add("H2/Pt-C|H2 Pt/C|H2/Pt/C", "hydrogenation",
     "Platinum dissociates H2. The adsorbed alkene receives both H atoms from the metal-facing "
     "side (syn addition). The starting geometry constrains the relative configuration, "
     "but does not alone identify which face binds.",
     "Simple monoalkenes only. No preference between faces is assigned.",
     "CC/C(C)=C(/CC)C", "alkene hydrogenation")
_add("ICH2ZnI/ether|Simmons-Smith", "cyclopropanation",
     "A zinc carbenoid transfers a methylene across the alkene from one face.",
     "One isolated hydrocarbon alkene. Facial preference only for a trans-fused 6/6 system "
     "with a single adjacent junction methyl in ether.",
     "C/C=C/C", "alkene cyclopropanation")
_add(
    "Lindlar|Lindlar catalyst",
    "partial reduction",
    "Delivery from one catalyst surface favors the cis alkene.",
    "Internal alkynes; assumes hydrogen and a poisoned catalyst.",
    "CC#CC",
    "Lindlar reduction",
)
_add(
    "Na/NH3|sodium in ammonia",
    "partial reduction",
    "Electron and proton transfers give trans alkenes from internal alkynes or nonconjugated dienes from selected arenes.",
    "Arene model assumes a proton donor and an alkoxy substituent. No competition ranking.",
    "CC#CC",
    "dissolving metal reduction",
    "alkoxybenzene Birch reduction",
)
_add(
    "NaBH4|sodium borohydride",
    "hydride addition",
    "Direct carbonyl reduction gives an alcohol after workup. In selected enones, beta attack can instead form an enolate.",
    "Aldehydes are generally more accessible than ketones. Ordinary esters usually survive mild conditions.",
    "CC(=O)C",
    "NaBH4 aldehyde reduction",
    "NaBH4 ketone reduction",
    "enone conjugate hydride reduction",
)
_add(
    "LiAlH4|lithium aluminium hydride|lithium aluminum hydride|LAH",
    "hydride reduction",
    "Strong hydride delivery can reduce less reactive acyl derivatives as well as aldehydes and ketones.",
    "Products assume workup. Multiple sites may react; alternatives show one event at a time.",
    "CC(=O)OC",
    "LiAlH4 aldehyde reduction",
    "LiAlH4 ketone reduction",
    "LiAlH4 ester reduction",
    "LiAlH4 nitrile reduction",
    "LiAlH4 amide reduction",
    "LiAlH4 acid chloride reduction",
    "carboxylic acid reduction",
)
_add(
    "DIBAL-H|DIBAL",
    "partial reduction",
    "A trapped aluminum intermediate can release an aldehyde during workup.",
    "Assumes controlled partial reduction and workup. Excess hydride or warming may cause over-reduction.",
    "CC(=O)OC",
    "DIBAL-H ester reduction",
    "DIBAL-H nitrile reduction",
    "DIBAL-H ketone reduction",
)
_add(
    "PCC|pyridinium chlorochromate",
    "oxidation",
    "Chromate ester elimination oxidizes the alcohol. Dry conditions limit aldehyde hydration.",
    "Assumes dry conditions; a second oxidizable alcohol can compete.",
    "CCO",
    "PCC primary alcohol oxidation",
    "PCC secondary alcohol oxidation",
)
_add(
    "Jones|Jones reagent",
    "oxidation",
    "An aqueous aldehyde hydrate can oxidize further to a carboxylic acid.",
    "Secondary alcohols give ketones. Check acid-sensitive groups.",
    "CCO",
    "Jones primary alcohol oxidation",
    "Jones secondary alcohol oxidation",
    "Jones aldehyde oxidation",
)
_add(
    "TBAF|tetrabutylammonium fluoride",
    "deprotection",
    "Fluoride attacks silicon; Si–O cleavage and protonation restore OH.",
    "Models TBS and TMS ethers separately, without assigning a cleavage order.",
    "CCO[Si](C)(C)C(C)(C)C",
    "TBS deprotection",
    "TMS deprotection",
)
_add(
    "TsCl|tosyl chloride",
    "activation",
    "Alcohol oxygen attacks sulfur. Retaining the C–O bond preserves the local configuration at carbon.",
    "Assumes a suitable base. Subsequent displacement is a separate step.",
    "C[C@H](O)CC",
    "alcohol tosylation",
)
_add(
    "NH2OH|hydroxylamine",
    "condensation",
    "Nitrogen adds to a carbonyl; dehydration produces an oxime.",
    "No oxime E/Z preference assigned.",
    "CC=O",
    "oxime formation",
)
_add(
    "Wittig|phosphorus ylide",
    "olefination",
    "The ylide carbon and carbonyl carbon form the new alkene; a strong phosphine oxide bond forms.",
    "Supply a charge-separated ylide as second. Geometry preferences cover selected aldehydes "
    "and monosubstituted ylides; methyl/formyl ylides are unranked.",
    "CC=O",
    "Wittig reaction",
)
_add(
    "Grignard|RMgX",
    "carbonyl addition",
    "Carbon bonded to magnesium attacks an electrophilic carbon. Nitriles give ketones after hydrolysis; acyl derivatives can undergo two additions.",
    "Supply RMgX as second. Assumes excess for esters, acid chlorides and anhydrides. Protic groups can quench the reagent.",
    "CC=O",
    "Grignard addition",
    "Grignard nitrile addition",
    *_ACYL_STEPS,
)
_add(
    "RLi|organolithium",
    "carbonyl addition",
    "Nucleophilic carbon adds to a carbonyl or nitrile. A nitrile gives a ketone on hydrolysis.",
    "Supply a covalent organolithium as second. Acid-base reactions can compete.",
    "CC=O",
    "organolithium addition",
    "organolithium nitrile addition",
)
_add(
    "Gilman|R2CuLi",
    "acyl substitution",
    "A diorganocuprate transfers one carbon group to an activated acyl center or replaces a supported halide.",
    "Use a symmetric cuprate anion as second. Aryl bromide/iodide coupling is a formal cross-coupling, not aromatic SN2.",
    "CCC(=O)Cl",
    "acid chloride Gilman acylation",
    "anhydride Gilman acylation",
    "Gilman substitution",
)
_add(
    "Br2/hv|Br2/light|radical bromination",
    "radical substitution",
    "Compare the number of equivalent hydrogens and the relative rates of abstraction.",
    "Only simple saturated hydrocarbons are ranked. Scores are illustrative weights, not yields.",
    "CCC(C)CC",
    "radical bromination",
)
_add(
    "Cl2/hv|Cl2/light|radical chlorination",
    "radical substitution",
    "Less selective abstraction makes the number of equivalent hydrogens important.",
    "Only simple saturated hydrocarbons are ranked. Scores are illustrative weights, not yields.",
    "CCC(C)CC",
    "radical chlorination",
)
for label, substrate, template, reason in (
    ("HNO3/H2SO4|mixed acid", "Cc1ccccc1", "aromatic nitration", "Nitronium attacks the aromatic ring."),
    ("Br2/FeBr3", "Cc1ccccc1", "aromatic bromination", "Lewis acid activates bromine for ring substitution."),
    ("Cl2/FeCl3", "Cc1ccccc1", "aromatic chlorination", "Lewis acid activates chlorine for ring substitution."),
    ("I2/oxidant", "c1ccccc1", "aromatic iodination", "An oxidant assists electrophilic iodination."),
    ("SO3/H2SO4", "c1ccccc1", "aromatic sulfonation", "Sulfur trioxide installs a reversible sulfonic acid group."),
    ("CH3Cl/AlCl3", "c1ccccc1", "Friedel-Crafts methylation", "An activated methyl donor introduces one methyl group."),
    ("EtCl/AlCl3", "c1ccccc1", "Friedel-Crafts ethylation", "An activated ethyl donor substitutes a ring hydrogen."),
    ("CH3COCl/AlCl3|AcCl/AlCl3", "c1ccccc1", "Friedel-Crafts acetylation", "Acetyl transfer installs a methyl ketone."),
    ("Ac2O/AlCl3|acetic anhydride/AlCl3", "CC(C)c1ccccc1", "Friedel-Crafts acetylation",
     "Lewis acid activation of acetic anhydride enables aromatic acetylation. Hydrolytic workup is assumed."),
    ("EtCOCl/AlCl3|propionyl chloride/AlCl3", "c1ccccc1", "Friedel-Crafts propionylation", "Acylium transfer builds a straight three-carbon side chain without alkyl shifts."),
    ("PhCOCl/AlCl3", "c1ccccc1", "Friedel-Crafts benzoylation", "Benzoyl transfer forms a diaryl ketone."),
    ("CO/HCl/AlCl3", "c1ccccc1", "Gattermann-Koch formylation", "Formylation introduces an aldehyde on a simple arene."),
):
    _add(label, "electrophilic aromatic substitution", reason,
         "Single ring substitution. Check activation, directing groups, steric effects and further substitution.",
         substrate, template)

for label, substrate, template, reason, limit in (
    ("Fe/HCl", "O=[N+]([O-])c1ccccc1", "aromatic nitro reduction", "Reduce a nitro group to an aniline.", "Neutral workup; check acid-sensitive groups."),
    ("NaNO2/HCl", "Nc1ccccc1", "aniline diazotization", "Convert the primary aromatic amine into a diazonium ion.", "Transient ion; subsequent capture is a separate event."),
    ("CuCl", "N#[N+]c1ccccc1", "Sandmeyer chlorination", "Replace diazonium with chloride.", "Aryl diazonium substrates only."),
    ("CuBr", "N#[N+]c1ccccc1", "Sandmeyer bromination", "Replace diazonium with bromide.", "Aryl diazonium substrates only."),
    ("KI", "N#[N+]c1ccccc1", "diazonium iodination", "Loss of nitrogen permits iodide substitution.", "Aryl diazonium substrates only."),
    ("HBF4/heat", "N#[N+]c1ccccc1", "Balz-Schiemann reaction", "Replace the diazonium group with fluorine.", "Formal net transformation only."),
    ("H3PO2", "N#[N+]c1ccccc1", "diazonium reduction", "Replace the diazonium group with hydrogen.", "Aryl diazonium substrates only."),
    ("KMnO4/heat", "CCc1ccccc1", "benzylic oxidation", "Oxidize a side chain with a benzylic hydrogen to an acid.", "Only benzylic sites shown; other groups may oxidize."),
    ("Zn(Hg)/HCl", "CC(=O)c1ccccc1", "Clemmensen reduction", "Replace ketone oxygen with two hydrogens.", "Ketones only; strongly acidic model."),
    ("NH2NH2/KOH/heat", "CCC(C)=O", "Wolff-Kishner reduction", "Hydrazone formation and nitrogen loss give a methylene.", "Ketones only; check base and heat sensitivity."),
    ("H2/Pd-BaSO4", "CCC(=O)Cl", "Rosenmund reduction", "A moderated catalyst allows acid chloride reduction to an aldehyde.", "Other reducible groups are not assessed."),
    ("NaBH4/CeCl3|Luche", "C=CC(C)=O", "Luche reduction", "Carbonyl coordination promotes 1,2 reduction of an enone.", "Competing 1,4 products are not enumerated."),
    ("O3/Me2S", "CC=CC", "reductive ozonolysis", "Split the alkene into two carbonyl sites.", "Reductive workup; one double bond per event."),
    ("O3/H2O2", "CC=CC", "oxidative alkene cleavage", "Cleavage with oxidative workup further oxidizes aldehyde sites.", "One double bond per event."),
    ("HgSO4/H2SO4/H2O", "CCC#C", "terminal alkyne hydration", "Markovnikov hydration and tautomerization produce a methyl ketone.", "Substituted terminal alkynes only."),
    ("9-BBN/H2O2", "CCC#C", "terminal alkyne hydroboration", "Anti-Markovnikov hydration gives an aldehyde after tautomerization.", "Terminal alkyne model; competing alkenes are not assessed."),
    ("NaNH2", "CCC#C", "terminal acetylide formation", "Remove the acidic terminal alkyne proton.", "No alkylation or halide elimination in this profile."),
    ("NaI/acetone", "CCBr", "alkyl bromide iodide exchange", "Iodide displaces bromide by backside attack.", "Primary and methyl bromides only."),
    ("MsCl/base", "CCCO", "alcohol mesylation", "Activate the alcohol at oxygen while retaining its C-O bond.", "Substitution and elimination are separate steps."),
    ("PBr3", "CCCO", "PBr3 alcohol substitution", "Bromide displaces the activated alcohol with inversion.", "Methyl, primary and secondary alcohols only; competing elimination is not ranked."),
    ("SOCl2/acid", "CCC(=O)O", "acid chloride formation", "Exchange carboxyl OH for chloride.", "Carboxylic acid profile only; excludes alcohol chlorination."),
    ("TBSCl/imidazole", "CCCO", "TBS alcohol protection", "Mask an alcohol as a silyl ether.", "No preference between different alcohols is assumed."),
    ("PPh3/H2O", "CCN=[N+]=[N-]", "azide reduction", "Staudinger reduction converts an organic azide to an amine.", "Alkyl azide sites only."),
    ("Mg/ether", "CCCBr", "Grignard formation", "Magnesium insertion creates a carbon nucleophile.", "Requires compatible groups and a nonprotic medium."),
    ("CO2/H3O+", "CC[Mg]Br", "Grignard carboxylation", "Carbon dioxide extends the chain by one carbon.", "Grignard input; acid is added only at workup."),
    ("MeOH/H+", "CCC(=O)O", "methyl ester formation", "Alcohol addition and water loss form the methyl ester.", "Acid substrate only; equilibrium unresolved."),
    ("EtOH/H+", "CCC(=O)O", "ethyl ester formation", "Alcohol addition and water loss form the ethyl ester.", "Acid substrate only; equilibrium unresolved."),
):
    _add(label, template, reason, limit, substrate, template)

_add("CuCN", "aryl cyanation", "Introduce a nitrile at a diazonium or aryl halide site.",
     "The two substrate classes require different conditions; competing sites are not ranked.",
     "N#[N+]c1ccccc1", "Sandmeyer cyanation", "aryl halide cyanation")
_add("NBS/hv", "resonance-stabilized radical substitution",
     "Allylic or benzylic H abstraction gives a resonance-stabilized radical.",
     "No selectivity between sites or allylic transposition model.",
     "C=CC", "allylic bromination", "benzylic bromination")
_add("MnO2", "activated alcohol oxidation",
     "Oxidize an alcohol adjacent to a ring or alkene to a carbonyl.",
     "Only benzylic primary and allylic primary or secondary alcohols are included.",
     "C=CCO", "benzyl alcohol oxidation", "allylic alcohol oxidation")

_add("ethylene glycol/H+", "cyclic acetal protection",
     "Ethylene glycol traps an aldehyde or ketone as a five-membered cyclic acetal.",
     "Assumes acid catalysis and removal of water. No site preference or equilibrium prediction.",
     "CCC=O", "cyclic acetal protection", "cyclic ketal protection")
_add("TsOH (cat)|p-TsOH (cat)", "cyclic hemiacetal formation",
     "A tethered alcohol adds to the activated aldehyde. The carbonyl oxygen becomes OH.",
     "Reversible five- or six-membered closure only. No anomer or ring-size preference.",
     "O=CCCCO", "5-membered cyclic hemiacetal formation", "6-membered cyclic hemiacetal formation")
_add("primary amine/H+", "imine formation",
     "A primary amine adds to the carbonyl; dehydration and deprotonation give an imine.",
     "Mild acid and water removal assumed. No E/Z preference.", "CCCC=O", "imine formation")
_add("secondary amine/H+", "enamine formation",
     "After iminium formation, loss of an alpha proton gives the enamine.",
     "Requires an alpha H. Mild acid and water removal assumed; no E/Z preference.",
     "CCCC=O", "enamine formation")

_partners = {
    "primary amine/H+": "CN",
    "secondary amine/H+": "CNC",
    "Grignard": "C[Mg]Br",
    "RLi": "C[Li]",
    "Wittig": "C[CH-][P+](c1ccccc1)(c1ccccc1)c1ccccc1",
    "Gilman": "C[Cu-]C",
}


_exam_rx._profiles(_add, _partners)
_add("BH3 then PCC", "hydroboration and oxidation",
     "Boron adds at the terminal carbon. Alkaline peroxide replaces C–B with C–OH. "
     "After isolation, PCC oxidizes the primary alcohol to an aldehyde.",
     "One terminal R–CH=CH2 in a hydrocarbon. THF refers to the first step only; dry PCC stage assumed.",
     "C=CC1CCCC1", "terminal alkene hydroboration", "PCC primary alcohol oxidation")


def _normalize(s):
    return re.sub(r"[\s-]", "", str(s).casefold())


def reagent_reference(search=""):
    """Search reagent names, aliases, roles, limitations and exact template names. Blank lists all profiles."""
    rows = []
    for name, p in _profiles.items():
        row = dict(
            reagent=name,
            aliases=p.aliases.replace("|", ", "),
            role=p.family,
            reasoning=p.reasoning,
            limits=p.limits,
            templates="; ".join(p.templates),
            substrate=p.example,
            second=_partners.get(name),
        )
        if _normalize(search) in _normalize(" ".join(str(v) for v in row.values())):
            rows.append(row)
    return pd.DataFrame(
        rows,
        columns=[
            "reagent",
            "aliases",
            "role",
            "reasoning",
            "limits",
            "templates",
            "substrate",
            "second",
        ],
        dtype=object,
    )


def _borohydride_bias(m, trace, product, face):
    """Two narrow substrate-control models; don't extrapolate to competing donors."""
    if len(Chem.GetMolFrags(m)) != 1 or not trace.get("available"):
        return None
    carbon = trace["template_sites"][2][1]
    oxygen = trace["template_sites"][3][1]
    rings = m.GetRingInfo().AtomRings()
    others = [a for a in m.GetAtoms() if a.GetIdx() not in (carbon, oxygen)]
    if any(a.GetIsotope() or a.GetFormalCharge() for a in m.GetAtoms()):
        return None
    hetero = [a for a in others if a.GetAtomicNum() != 6]
    if len(hetero) != 1 or hetero[0].GetDegree() != 1:
        return None
    if any(a.GetHybridization() != Chem.HybridizationType.SP3
           for a in others if a.GetAtomicNum() == 6):
        return None
    director = hetero[0]
    if not rings and director.GetAtomicNum() == 17:
        # R-CO-CH(Cl)-R' with two unbranched alkyl chains. Priorities at
        # alpha: Cl > carbonyl > alkyl > H; at the alcohol: O > alpha > alkyl > H.
        alpha = director.GetNeighbors()[0]
        if (alpha.GetTotalNumHs() != 1 or not m.GetBondBetweenAtoms(alpha.GetIdx(), carbon)
                or any(a.GetDegree() > 2 for a in others if a.GetIdx() != alpha.GetIdx())):
            return None
        config = dict(Chem.FindMolChiralCenters(m, useLegacyImplementation=False)).get(alpha.GetIdx())
        if config not in ("R", "S"):
            return None
        preferred = "Re" if config == "S" else "Si"
        return face == preferred, (
            f"Polar Felkin-Anh model: the alpha C-Cl bond directs attack from the {preferred} "
            "face with the alkyl chains opposed. Assumes nonchelating conditions."
        )
    if (len(rings) != 1 or len(rings[0]) != 5 or carbon not in rings[0]
            or director.GetAtomicNum() != 8 or director.GetTotalNumHs() != 1):
        return None
    ring = rings[0]
    side = director.GetNeighbors()[0]
    if side.GetTotalNumHs() != 2 or side.IsInRing():
        return None
    anchor = next((a for a in side.GetNeighbors() if a.GetIdx() in ring), None)
    if anchor is None or anchor.GetTotalNumHs() != 1:
        return None
    # A free beta-hydroxymethyl group can deliver hydride through a
    # six-membered arrangement. Require a clear methylene between the sites.
    path = Chem.GetShortestPath(m, carbon, anchor.GetIdx())
    if len(path) != 3 or m.GetAtomWithIdx(path[1]).GetTotalNumHs() != 2:
        return None
    if any(a.GetDegree() > 2 for a in others if not a.IsInRing()):
        return None
    direction = _ring_face(m, ring, anchor.GetIdx(), side.GetIdx())
    if not direction:
        return None
    origins = trace["product_origins"][0]
    mapped = {i: j for j, (slot, i) in enumerate(origins) if slot == 0}
    alcohol = _ring_face(Chem.MolFromSmiles(product), [mapped[i] for i in ring],
                         mapped[carbon], mapped[oxygen])
    if not alcohol:
        return None
    return alcohol != direction, (
        "Assuming the free hydroxymethyl group binds boron, intramolecular hydride delivery "
        "from its side favors the new OH trans to that group."
    )


def _wittig_stereo(label, tendency):
    if not tendency:
        return f"{label}; methyl/formyl ylide: no E/Z preference assigned."
    why = ("conjugating carbonyl or nitrile stabilizes the ylide" if tendency == "E"
           else "unstabilized alkyl ylide under conventional salt-free conditions")
    return f"{label}; {tendency} tendency: {why}."


def _diaxial_epoxide_site(m, rows):
    """Resolve a secondary epoxide on a simple, locked trans-decalin chair."""
    if len(rows) != 2 or any(r["mechanism"] != "epoxide opening" for r in rows):
        return None
    sites = {r["sites"][2][1] for r in rows}
    oxygens = {r["sites"][1][1] for r in rows}
    rings = m.GetRingInfo().AtomRings()
    if len(sites) != 2 or len(oxygens) != 1 or sorted(map(len, rings)) != [3, 6, 6]:
        return None
    chairs = [ring for ring in rings if len(ring) == 6]
    junction = set(chairs[0]) & set(chairs[1])
    if len(junction) != 2 or sites & junction:
        return None
    ring = next((r for r in chairs if sites <= set(r)), None)
    if ring is None or not m.GetBondBetweenAtoms(*junction):
        return None
    skeleton = set(chairs[0]) | set(chairs[1])
    for i in skeleton:
        atom = m.GetAtomWithIdx(i)
        if atom.GetAtomicNum() != 6 or atom.GetHybridization() != Chem.HybridizationType.SP3:
            return None
        # No additional directors or bulky substituents in this chair model.
        for n in atom.GetNeighbors():
            if n.GetIdx() not in skeleton | oxygens and not (
                i in junction and n.GetAtomicNum() == 6 and n.GetTotalNumHs() == 3
            ):
                return None
    # Both bonds continuing into the other chair must be equatorial. A
    # consistent alternating face pattern distinguishes trans from cis fusion.
    equatorial = set()
    for i in junction:
        other = next(n.GetIdx() for n in m.GetAtomWithIdx(i).GetNeighbors()
                     if n.GetIdx() in skeleton and n.GetIdx() not in ring)
        side = _ring_face(m, ring, i, other)
        if not side:
            return None
        equatorial.add(side * (-1) ** ring.index(i))
    oxygen = next(iter(oxygens))
    faces = {_ring_face(m, ring, i, oxygen) for i in sites}
    if len(equatorial) != 1 or len(faces) != 1 or None in faces:
        return None
    # Invert the equatorial-side C–O bond; the surviving oxygen is axial.
    return next(i for i in sites if next(iter(faces)) * (-1) ** ring.index(i) in equatorial)


def _decalin_beta(m, alpha, leaving):
    """Axial pairs in a locked trans-decalin with one junction halide."""
    rings = m.GetRingInfo().AtomRings()
    if (list(map(len, rings)) != [6, 6] or len(Chem.GetMolFrags(m)) != 1
            or any(a.GetAtomicNum() != 6 or a.GetHybridization() != Chem.HybridizationType.SP3
                   or a.GetIsotope() or a.GetFormalCharge() or a.GetNumRadicalElectrons()
                   for a in m.GetAtoms() if a.GetIdx() != leaving)):
        return set()
    shared = set(rings[0]) & set(rings[1])
    if len(shared) != 2 or alpha not in shared:
        return set()
    head, = shared - {alpha}
    if m.GetAtomWithIdx(head).GetTotalNumHs() != 1:
        return set()
    allowed = {head}
    for ring in rings:
        def outside(i):
            return next(n.GetIdx() for n in m.GetAtomWithIdx(i).GetNeighbors()
                        if n.GetIdx() not in ring and n.GetIdx() != leaving)
        face = _ring_face(m, ring, alpha, leaving)
        if not face or face != _ring_face(m, ring, head, outside(head)):
            return set()  # junction H must oppose the leaving group
        beta = next(n for n in m.GetAtomWithIdx(alpha).GetNeighbors()
                    if n.GetIdx() in ring and n.GetIdx() != head)
        if beta.GetTotalNumHs() == 1:
            side = _ring_face(m, ring, beta.GetIdx(), outside(beta.GetIdx()))
            if not side:
                return set()
            if side != face:
                continue
        if beta.GetTotalNumHs():
            allowed.add(beta.GetIdx())
    return allowed


def _halide_model(m, key, profile, solvent, temperature, notes):
    sites = m.GetSubstructMatches(Chem.MolFromSmarts("[CX4][Cl,Br,I]"))
    sulfonates = m.GetSubstructMatches(Chem.MolFromSmarts("[CX4]OS(=O)(=O)[#6]"))
    if (key == "NaCN" and len(sites) == 2 and solvent in {"dmf", "dmso"}
            and len(Chem.GetMolFrags(m)) == 1 and not m.GetRingInfo().NumRings()
            and all(a.GetAtomicNum() in (6, 35) and not a.GetFormalCharge()
                    and not a.GetNumRadicalElectrons() for a in m.GetAtoms())
            and all(b.GetBondType() == Chem.BondType.SINGLE for b in m.GetBonds())):
        open_sites = m.GetSubstructMatches(Chem.MolFromSmarts("[CH2](Br)[CH2]"))
        if len(open_sites) == 1 and m.HasSubstructMatch(Chem.MolFromSmarts("[CH2](Br)[C]([#6])([#6])[#6]")):
            notes.append("First substitution only: the unbranched primary site is accessible; "
                         "neopentyl crowding hinders attack at the other bromide.")
            return [(profile.templates[0], "SN2", 0)], {open_sites[0][0]}
    if len(sites) > 1 and not sulfonates and key == "NaOH":
        ranks = Chem.CanonicalRankAtoms(m, breakTies=False)
        benzylic = m.GetSubstructMatches(Chem.MolFromSmarts("[CH2]([Cl,Br,I])c"))
        if len(benzylic) == len(sites) and len({ranks[i] for i, _ in sites}) == 1:
            notes.append("Equivalent benzylic halides: model one substitution only. Further reaction may occur.")
            sites = sites[:1]
    if len(sites) + len(sulfonates) != 1 or (sulfonates and key == "H2O"):
        notes.append("Requires one alkyl halide or sulfonate site; water solvolysis requires a halide.")
        return [], None
    alpha = m.GetAtomWithIdx((sites or sulfonates)[0][0])
    degree = sum(a.GetAtomicNum() == 6 for a in alpha.GetNeighbors())
    if degree + alpha.GetTotalNumHs() != 3:
        notes.append("The halide carbon must otherwise bear only carbon or H.")
        return [], None
    beta = [
        n.GetIdx()
        for n in alpha.GetNeighbors()
        if n.GetAtomicNum() == 6
        and n.GetHybridization() == Chem.HybridizationType.SP3
        and n.GetTotalNumHs()
    ]
    notes.append(f"C[{alpha.GetIdx()}] bears the leaving group; sp3 beta sites bearing H: {beta}.")
    if degree == 3:
        notes.append("A tertiary carbon blocks backside displacement.")
    if key == "H2O":
        if degree == 2 and not alpha.IsInRing() and any(
            m.GetAtomWithIdx(i).GetTotalNumHs() == 1 and not m.GetAtomWithIdx(i).IsInRing()
            and all(a.GetAtomicNum() == 6 for a in m.GetAtomWithIdx(i).GetNeighbors()) for i in beta
        ):
            notes.append("Possible 1,2 hydride shift before water capture. Direct capture and elimination may compete.")
            return [(profile.templates[2], "SN1 with hydride shift", 0),
                    (profile.templates[3], "SN1", 0), (_E2, "E1", 0)], None
        if degree != 3:
            notes.append("Requires a tertiary halide or a supported hydride migration.")
            return [], None
        return [(profile.templates[0], "SN1", 0), (_E2, "E1", 0)], None
    bulky = profile.family == "bulky base"
    weak = profile.family == "nucleophile"
    if (key == "KOtBu" and solvent in {"tbuoh", "tertbutanol"} and sites and degree <= 1
            and m.GetAtomWithIdx(sites[0][1]).GetAtomicNum() in {35, 53}
            and not m.GetRingInfo().NumRings()
            and all(a.GetIdx() == sites[0][1] or (a.GetAtomicNum() == 6 and a.GetDegree() <= 2
                    and a.GetHybridization() == Chem.HybridizationType.SP3) for a in m.GetAtoms())):
        attack = ("halide to tert-butyl ether", "SN2", 0)
        if not degree:
            notes.append("No beta carbon exists for E2. The methyl carbon is open to backside attack "
                         "even by bulky tert-butoxide.")
            return [attack], None
        notes.append("The primary carbon permits backside attack. Bulky tert-butoxide can also "
                     "abstract a beta H. No relative amounts or dominant pathway assigned.")
        return [attack, (_E2, "E2", 0)], None
    can_sub = degree < 3 and not bulky
    can_elim = bool(beta) and not weak
    if degree == 1 and any(n.GetAtomicNum() == 6 and n.GetDegree() == 4 for n in alpha.GetNeighbors()):
        notes.append("Neopentyl-like crowding suppresses ordinary backside displacement.")
        can_sub = False
    # An isolated cyclopentane with two beta methylenes can pucker to put
    # a hydrogen opposite the leaving group. Do not apply a chair test or
    # extend this shortcut to fused rings, fixed beta sites or exocyclic E2.
    simple_five = (
        not sulfonates and alpha.IsInRingSize(5) and len(beta) == 2
        and any(
            len(ring) == 5 and alpha.GetIdx() in ring and set(beta) <= set(ring)
            and all(m.GetRingInfo().NumAtomRings(i) == 1 and m.GetAtomWithIdx(i).GetHybridization()
                    == Chem.HybridizationType.SP3 and m.GetAtomWithIdx(i).GetAtomicNum() == 6
                    for i in ring)
            and all(m.GetAtomWithIdx(i).GetTotalNumHs() == 2 for i in beta)
            for ring in m.GetRingInfo().AtomRings()
        )
    )
    if simple_five and can_elim:
        notes.append("Flexible five-membered ring with two beta CH2 sites; E2 is a candidate, not a chair assignment.")
        allowed = None
    elif alpha.IsInRing() and can_elim:
        if not sulfonates and key in {"NaOMe", "NaOEt", "KOtBu", "NaOtBu"}:
            anti = _decalin_beta(m, *sites[0])
            if anti:
                notes.append("Locked trans-decalin: only beta hydrogens opposite the axial "
                             "junction halide can participate in anti elimination.")
                return [(_E2, "E2", 0)], anti
        if key == "NaOtBu":
            from ._bridged_elimination import _bridged_products, _cage_alignment
            cage = _bridged_products(m)
            if cage:
                if alignment := _cage_alignment(m):
                    notes.append(alignment)
                notes.append("Conditional HX loss only. No ordinary anti alignment or rate prediction.")
                return [(_E2, "bridged elimination", 0)], set(cage)
        if sulfonates or not alpha.IsInRingSize(6) or alpha.GetTotalNumHs() != 1:
            notes.append("Ring geometry or exocyclic elimination requires a separate analysis.")
            return [], None
        try:
            chairs = trans_diaxial(m)
        except ValueError as exc:
            notes.append(str(exc))
            return [], None
        allowed = set(chairs.loc[chairs.beta.notna(), "product_or_reason"])
        notes.append("Only trans-diaxial E2 pairs found in sampled chairs are retained.")
    else:
        allowed = None
    sub = elim = 0
    if can_sub and can_elim:
        if degree == 1:
            sub = 1
            notes.append("Backside approach is relatively open at a primary carbon.")
        elif temperature is not None and temperature >= 60:
            elim = 1
            notes.append(
                "Heating favors elimination in this teaching model (60 °C is a heuristic, not a physical threshold)."
            )
        elif solvent in {"dmso", "dmf", "acetone", "acetonitrile", "mecn"}:
            sub = 1
            notes.append(
                "A polar aprotic solvent can favor nucleophilic attack; strong-base elimination remains possible."
            )
        elif (
            solvent in {"water", "h2o", "aqueous"}
            and key == "NaOH"
            and temperature is not None
            and temperature <= 30
        ):
            sub = 1
            notes.append("Cool aqueous hydroxide: substitution tendency, not an exclusive pathway.")
        else:
            notes.append("Secondary halide: insufficient evidence to rank SN2 versus E2.")
    branches = []
    if can_sub:
        rx = profile.templates[0]
        branches.append((rx.replace("halide", "sulfonate") if sulfonates else rx, "SN2", sub))
    if can_elim:
        branches.append((_SULFONATE_E2 if sulfonates else _E2, "E2", elim))
    return branches, allowed


def _rearrangement_risk(m, trace):
    """Flag an adjacent branch that could generate a more substituted cation."""
    site = trace.get("template_sites", {}).get(1)
    if not site:
        return False
    center = m.GetAtomWithIdx(site[1])
    degree = sum(n.GetAtomicNum() == 6 for n in center.GetNeighbors())
    return degree < 3 and any(
        n.GetHybridization() == Chem.HybridizationType.SP3
        and n.GetAtomicNum() == 6
        and sum(a.GetAtomicNum() == 6 for a in n.GetNeighbors()) >= 3
        for n in center.GetNeighbors()
    )


def _simple_monoalkene(m):
    return (len(Chem.GetMolFrags(m)) == 1
            and all(a.GetAtomicNum() == 6 and not a.GetFormalCharge()
                    and not a.GetNumRadicalElectrons() and not a.GetIsotope() for a in m.GetAtoms())
            and sum(b.GetBondType() != Chem.BondType.SINGLE for b in m.GetBonds()) == 1
            and any(b.GetBondType() == Chem.BondType.DOUBLE for b in m.GetBonds()))


def _aqueous_ring_capture(m, key, medium):
    return (key in {"HCl", "HBr"} and medium in {"water", "h2o", "aqueous"}
            and m.GetNumAtoms() in (5, 6, 7) and _simple_monoalkene(m)
            and all(a.IsInRing() and a.GetDegree() == 2 for a in m.GetAtoms()))


def _single_branch_alkene(m):
    return (not m.GetRingInfo().NumRings() and _simple_monoalkene(m)
            and sum(a.GetDegree() >= 3 for a in m.GetAtoms()) == 1)


def _equivalent_alkyl_shift(m, rows, acid=None):
    """Require three symmetry-equivalent arms; a single enumerated shift is not evidence."""
    templates = ({f"{acid} addition with methyl shift"} if acid else
                 {"alkene hydration with methyl shift", "alkene hydration with ethyl shift"})
    shifts = [r for r in rows if r["template"] in templates]
    if len(shifts) != 1:
        return None
    sites = shifts[0]["sites"]
    terminal, center, donor = (sites[i][1] for i in ((2, 1, 3) if acid else (1, 2, 3)))
    if m.GetAtomWithIdx(terminal).GetTotalNumHs() != 2:
        return None
    ranks = Chem.CanonicalRankAtoms(m, breakTies=False)
    arms = [ranks[a.GetIdx()] for a in m.GetAtomWithIdx(donor).GetNeighbors() if a.GetIdx() != center]
    return shifts[0] if len(arms) == 3 and len(set(arms)) == 1 else None


def _second_addition(report, partner):
    """Follow only the ketone created at the original acyl carbon, even in a keto ester."""
    final = []
    for first in report["ranked_outcomes"]:
        trace = first["why"]["changes"]
        ketone = first["products"][0]
        follow = reaction_outcomes(ketone, "Grignard addition", partner, explain=True)
        report["hit_match_cap"] |= follow["hit_match_cap"]
        report["invalid_outcomes"] += follow["invalid_outcomes"]
        for row in follow["ranked_outcomes"]:
            second = row["why"]["changes"]
            slot, index = second["template_sites"][1]
            if slot == 0 and trace["product_origins"][0][index] == trace["template_sites"][2]:
                if report["reaction"] == "lactone Grignard acyl substitution":
                    # Only the former ring oxygen needs a workup proton. The
                    # ordinary second addition already protonates the carbonyl O.
                    oxygen = trace["product_origins"][0].index(trace["template_sites"][5])
                    product = Chem.MolFromSmiles(row["products"][0])
                    site = second["product_origins"][0].index((0, oxygen))
                    atom = product.GetAtomWithIdx(site)
                    atom.SetFormalCharge(0)
                    atom.SetNumExplicitHs(1)
                    Chem.SanitizeMol(product)
                    smiles = Chem.MolToSmiles(product)
                    order = json.loads(product.GetProp("_smilesAtomOutputOrder"))
                    origins = second["product_origins"][0]
                    second["product_origins"] = [[origins[i] for i in order]]
                    second["atom_changes"].extend([
                        dict(atom=f"O[{oxygen}] in input 1", property="formal charge", before=-1, after=0),
                        dict(atom=f"O[{oxygen}] in input 1", property="attached H count", before=0, after=1),
                    ])
                    second["input_atom_highlights"][0].append(oxygen)
                    row = dict(row, products=(smiles,))
                final.append(dict(row, first=trace, intermediate=ketone))
    return final


def _angular_methyl_face(smiles):
    """Compare the new CH2 with the adjacent angular methyl in a locked decalin."""
    product = Chem.MolFromSmiles(smiles)
    rings = sorted(product.GetRingInfo().AtomRings(), key=len)
    if (list(map(len, rings)) != [3, 6, 6] or product.GetNumAtoms() != 12
            or any(a.GetIsotope() or a.GetAtomicNum() != 6 for a in product.GetAtoms())):
        return None
    triangle, first, second = rings
    junction = set(first) & set(second)
    if len(junction) != 2 or junction.intersection(triangle):
        return None
    ring, other = (first, second) if set(first).intersection(triangle) else (second, first)
    edge = set(triangle).intersection(ring)
    if len(edge) != 2 or set(triangle).intersection(other):
        return None
    bridge, = set(triangle) - edge
    sides = []
    methyl = None
    for i in junction:
        for n in product.GetAtomWithIdx(i).GetNeighbors():
            j = n.GetIdx()
            if j in ring:
                continue
            side = _ring_face(product, ring, i, j)
            if not side:
                return None
            if j in other:
                sides.append(side)
            elif n.GetTotalNumHs() == 3 and any(product.GetBondBetweenAtoms(i, k) for k in edge):
                methyl = side
    if not methyl or len(sides) != 2 or sum(sides) != 0:
        return None
    faces = {_ring_face(product, ring, i, bridge) for i in edge}
    if len(faces) == 1 and None not in faces:
        return methyl not in faces
    return None


def _syn_products(substrate, product, trace, element):
    """Restore source indices after canonicalization for the shared face model."""
    mol = Chem.MolFromSmiles(product)
    sites = {trace["template_sites"][i]: i for i in (1, 2)}
    for atom, source in zip(mol.GetAtoms(), trace["product_origins"][0]):
        if source is not None:
            atom.SetIntProp("react_atom_idx", source[1])
            if source in sites:
                atom.SetIntProp("old_mapno", sites[source])
    variants = _stereospecific_alkene_addition(substrate, mol, atomic_num=element, anti=False)
    return sorted({Chem.MolToSmiles(v) for v in variants} - {product})


def _aldimine_geometry(smiles):
    """Describe crowding only in neutral straight-chain N-methyl aldimines."""
    mol = Chem.MolFromSmiles(smiles)
    match = mol.GetSubstructMatch(Chem.MolFromSmarts("[CH3]-[N;+0]=[CH]-[CH2,CH3]"))
    if (not match or len(Chem.GetMolFrags(mol)) != 1 or mol.GetRingInfo().NumRings()
            or any(a.GetIdx() != match[1] and (a.GetAtomicNum() != 6 or a.GetDegree() > 2)
                   or a.GetFormalCharge() or a.GetIsotope() or a.GetNumRadicalElectrons()
                   for a in mol.GetAtoms())
            or sum(b.GetBondType() != Chem.BondType.SINGLE for b in mol.GetBonds()) != 1):
        return ""
    geometry = mol.GetBondBetweenAtoms(*match[1:3]).GetStereo()
    if geometry == Chem.BondStereo.STEREOE:
        return "E: the alkyl chain and N-methyl lie on opposite sides of C=N, reducing crowding."
    if geometry == Chem.BondStereo.STEREOZ:
        return "Z: the alkyl chain and N-methyl lie on the same side of C=N, increasing crowding."
    return ""


def _new_stereo(rx, products, trace, key, m):
    """Vary only the mapped site formed in this event, not remote unknown sites."""
    if rx.endswith("bromoetherification"):
        return _bromoether_variants(rx, products, trace)
    if key in _exam_rx._CYCLIC_HCL:
        maps = (1 if rx == "HCl addition" else 4,)
    elif key == "PBr3 then Mg then carbonyl":
        maps = (1,)
    elif rx == "terminal alkene hydroboration":
        maps = (2,)
    elif rx == "alkene hydration":
        # Exocyclic methylene on a fused pair of six-membered rings.
        # Only water capture on the ring creates the tertiary alcohol.
        rings = m.GetRingInfo().BondRings()
        ring, terminal = (m.GetAtomWithIdx(trace["template_sites"][i][1]) for i in (1, 2))
        if not (ring.IsInRing() and terminal.GetTotalNumHs() == 2
                and len(rings) == 2 and len(rings[0]) == len(rings[1]) == 6
                and len(set(rings[0]).intersection(rings[1])) == 1 and _simple_monoalkene(m)):
            return []
        maps = (1,)
    elif rx.endswith("cyclic hemiacetal formation"):
        maps = (1,)
    elif rx in {"imine formation", "enamine formation"}:
        maps = (1, 3 if rx == "imine formation" else 2)
    else:
        return []
    origins = trace["product_origins"][0]
    indices = [origins.index(trace["template_sites"][i]) for i in maps]
    mol = Chem.MolFromSmiles(products[0])
    unknown = {(s.type, s.centeredOn) for s in Chem.FindPotentialStereo(mol)
               if s.specified == Chem.StereoSpecified.Unspecified}
    variants = []
    if len(indices) == 1:
        if (Chem.StereoType.Atom_Tetrahedral, indices[0]) not in unknown:
            return []
        for tag in (Chem.ChiralType.CHI_TETRAHEDRAL_CW, Chem.ChiralType.CHI_TETRAHEDRAL_CCW):
            copy = Chem.Mol(mol)
            copy.GetAtomWithIdx(indices[0]).SetChiralTag(tag)
            variants.append(copy)
    else:
        bond = mol.GetBondBetweenAtoms(*indices)
        if not bond or bond.IsInRing() or (Chem.StereoType.Bond_Double, bond.GetIdx()) not in unknown:
            return []
        refs = [next(n.GetIdx() for n in atom.GetNeighbors() if n.GetIdx() not in indices)
                for atom in (bond.GetBeginAtom(), bond.GetEndAtom())]
        variants = _bond_geometries(mol, bond, refs)
    return sorted({Chem.MolToSmiles(v) for v in variants})


def predict_reaction(substrate, reagent, solvent="", temperature=None, second=None, show=False,
                     *, enumerate_faces=False, product_formula=""):
    """Compare candidates for a reagent profile. Excess Grignard additions include both steps.

    Use reagent_reference() for names and limits. Temperature is °C. Rankings are qualitative,
    not yields. geometry_options illustrates possible elimination geometries without ranking them.
    For ketone hydrides, enumerate_faces=True also shows enantiomeric alternatives
    for substrates without a specified stereocentre.
    Optional product_formula must match a neutral product in each retained group.
    Exclusions are reported separately; formula matches never assign a preference.
    Candidate assessment and assessment_reason distinguish qualitative pathway
    evidence from relative rank. A minor candidate is not an observed product.
    """
    key = next(
        (
            n
            for n, p in _profiles.items()
            if _normalize(reagent) and _normalize(reagent) in map(_normalize, [n, *p.aliases.split("|")])
        ),
        None,
    )
    if not key:
        raise ValueError("Unsupported reagent. See reagent_reference() for names and aliases.")
    if temperature is not None:
        if (
            isinstance(temperature, bool)
            or not isinstance(temperature, (int, float))
            or not isfinite(temperature)
            or temperature <= -273.15
        ):
            raise ValueError("Enter temperature in °C above absolute zero.")
    if (second is not None) != (key in _partners):
        raise ValueError(
            "Supply second only for profiles with a partner; see reagent_reference()."
        )
    hint = _formula(product_formula)
    m = molecule(substrate)
    partner = molecule(second) if second is not None else None
    profile = _profiles[key]
    notes = [profile.limits]
    medium = _normalize(solvent)
    water = medium in {"water", "h2o", "aqueous"}
    if water and key in {"HCl", "HBr"} and m.HasSubstructMatch(Chem.MolFromSmarts("C=C")):
        notes.append("Aqueous acid: water capture can compete. HX does not supply electrophilic "
                     "halogen for halohydrin formation. Check the reagent and solvent.")
    allowed = None
    equilibrating = key.endswith(" (thermodynamic)")
    halide = profile.family in {"bulky base", "small base", "nucleophile", "solvolysis"}
    epoxide_attack = (key in ("NaCN", "NaN3") and m.HasSubstructMatch(Chem.MolFromSmarts("O1CC1"))
                      and not m.HasSubstructMatch(Chem.MolFromSmarts("[CX4][Cl,Br,I,$(OS(=O)(=O)[#6])]")))
    sequence = None
    hydrolysis = None
    if not _exam_rx._in_scope(key, m, partner):
        notes.append("The substrate or partner falls outside the stated reaction scope.")
        branches = []
    elif _aqueous_ring_capture(m, key, medium):
        # Symmetric, unsubstituted small cycloalkenes only: no site or shift competition.
        halogenation = "HCl addition" if key == "HCl" else "alkene hydrohalogenation"
        branches = [(rx, "polar addition", 0) for rx in (halogenation, "alkene hydration")]
        notes.append("Water and halide can trap the same cation. Concentration and reversibility "
                     "are unresolved. Neither route adds OH and halogen together.")
    elif key == "NaOH/H2O (excess)" or (key == "NaOH" and water and m.HasSubstructMatch(_exam_rx._ESTER)):
        branches = []
        halide = False
        profile = _profiles["NaOH/H2O (excess)"]
        notes = [profile.limits]
        if not medium or water:
            hydrolysis = _exam_rx._hydrolysis_row(m)
        else:
            notes.append("This profile requires aqueous base.")
    elif key in {"PBr3 then Mg then carbonyl", "H3O+ then TsOH", "Mg then water", "BH3 then PCC"}:
        branches = []
        if key == "BH3 then PCC" and not (
                medium in {"", "ether", "thf", "diethylether"} and len(Chem.GetMolFrags(m)) == 1
                and all(a.GetAtomicNum() == 6 and not a.GetFormalCharge() and not a.GetNumRadicalElectrons()
                        for a in m.GetAtoms())
                and sum(b.GetBondType() != Chem.BondType.SINGLE for b in m.GetBonds()) == 1
                and m.HasSubstructMatch(Chem.MolFromSmarts("[CH2]=[CH]-[C]"))):
            notes.append("Requires an isolated terminal R–CH=CH2 and an ether medium.")
        elif key != "H3O+ then TsOH" and medium not in {"", "ether", "thf", "diethylether"}:
            notes.append("The magnesium stage requires dry ether or THF; water belongs to the workup.")
        else:
            sequence, steps, stop = _exam_rx._sequence(profile.templates, m, partner)
            notes.extend(f"{step['template']}: {step['product']}" for step in (steps if stop else steps[:-1]))
            if stop:
                notes.append(stop)
            else:
                branches = [(profile.templates[-1], profile.family, 0)]
    elif key in {"primary amine/H+", "secondary amine/H+"} and partner.HasSubstructMatch(
            Chem.MolFromSmarts("[N]-[C,S,P](=[O,S,N])")):
        notes.append("Acylated or related deactivated nitrogen partners are outside the amine model.")
        branches = []
    elif epoxide_attack:
        halide = False
        notes = ["Terminal attack or secondary sites of internal epoxides; neutral workup assumed."]
        branches = [(rx, "epoxide opening", 0) for rx in profile.templates if "epoxide" in rx]
    elif (key == "NaCN" and m.HasSubstructMatch(Chem.MolFromSmarts("c[F,Cl,Br]"))
            and not m.HasSubstructMatch(Chem.MolFromSmarts("[CX4][Cl,Br,I]"))
            and not m.HasSubstructMatch(Chem.MolFromSmarts("[CX4]OS(=O)(=O)[#6]"))):
        halide = False
        notes = ["Aryl cyanation requires an ortho or para nitro group in this model."]
        branches = [("SNAr cyanation", "SNAr", 0)]
    elif key == "NaOEt" and m.HasSubstructMatch(Chem.MolFromSmarts("[SH]")):
        halide = False
        branches = []
        notes = ["Assume one equivalent of ethoxide. Thiol deprotonation precedes displacement. "
                 "Only simple five-membered closures are modeled; elimination and strain are not ranked."]
        if (medium in {"", "etoh", "ethanol"} and len(Chem.GetMolFrags(m)) == 1
                and sorted(a.GetSymbol() for a in m.GetAtoms() if a.GetAtomicNum() != 6)
                in (["Br", "S"], ["I", "S"])
                and all(b.GetBondType() == Chem.BondType.SINGLE for b in m.GetBonds())
                and (not m.GetRingInfo().NumRings() or
                     (m.GetRingInfo().NumRings() == 1 and m.HasSubstructMatch(
                         Chem.MolFromSmarts("[SH]CC[CH]1[CH]([Br,I])CCCC1"))))):
            branches = [("five-membered thiolate closure", "intramolecular SN2", 0)]
    elif halide:
        branches, allowed = _halide_model(m, key, profile, medium, temperature, notes)
    elif key in {"Br2", "Cl2"}:
        branches = [(profile.templates[int(water)], "halohydrin" if water else profile.family, 0)]
        if medium in {"methanol", "meoh", "ch3oh"}:
            branches = [(profile.templates[2], "haloether", 0), (profile.templates[0], profile.family, -1)]
            notes.append("Methanol as bulk solvent favors anti solvent capture at the more substituted "
                         "carbon. Halide capture can compete. No enantiomer preference is implied.")
        branches.extend((rx, "intramolecular bromonium opening", 0) for rx in profile.templates[3:])
        if water:
            notes.append("Water opens the halonium ion from the opposite face.")
    elif key == "HBr/ROOR":
        # Compare both orientations only for an isolated terminal alkene
        # in a hydrocarbon. Do not infer a preference from a single match.
        simple = (len(Chem.GetMolFrags(m)) == 1
                  and sum(b.GetBondType() != Chem.BondType.SINGLE for b in m.GetBonds()) == 1
                  and all(a.GetAtomicNum() == 6 and not a.GetFormalCharge()
                          and not a.GetNumRadicalElectrons() for a in m.GetAtoms()))
        branches = [(profile.templates[0], profile.family, int(simple))]
        if simple:
            branches.append((profile.templates[1], profile.family, 0))
    elif key in {"MeOH", "EtOH"}:
        branches = [(rx, "SN1", 0) for rx in profile.templates if rx != _E2]
        sites = m.GetSubstructMatches(Chem.MolFromSmarts("[CX4][Cl,Br,I]"))
        if len(sites) == 1:
            center = m.GetAtomWithIdx(sites[0][0])
            carbons = sum(n.GetAtomicNum() == 6 for n in center.GetNeighbors())
            if not center.IsInRing() and carbons >= 2 and carbons + center.GetTotalNumHs() == 3:
                branches.append((_E2, "E1", 0))
    else:
        branches = [
            (rx, profile.family, int(key == "NaBH4" and "aldehyde" in rx)) for rx in profile.templates
        ]
    if equilibrating and not (
        len(m.GetSubstructMatches(Chem.MolFromSmarts("[CX3]=[CX3]-[CX3]=[CX3]"))) == 1
        and len(m.GetSubstructMatches(Chem.MolFromSmarts("C=C"))) == 2
        and all(a.GetAtomicNum() == 6 and not a.GetIsAromatic() and not a.GetFormalCharge()
                and not a.GetNumRadicalElectrons() for a in m.GetAtoms())
        and all(len(ring) >= 5 for ring in m.GetRingInfo().AtomRings())
    ):
        notes.append("The equilibrium comparison requires one simple hydrocarbon diene.")
        branches = []
    if key in {"Grignard", "Gilman", "RLi", "LiAlH4", "DIBAL-H", "KOtBu", "NaOtBu", "PCC", "ICH2ZnI/ether",
               "Mg/ether", "CO2/H3O+", "NaNH2", "alkoxide/OTs", "BH3"} and (
        water or medium in {"methanol", "ethanol", "meoh", "etoh"}
    ):
        notes.append("Incompatible reaction medium for this model. Do not enter the workup solvent.")
        branches = []
    if key == "DIBAL-H" and temperature is not None and temperature > -50:
        notes.append("Partial reduction is uncertain outside the cold model; no preference assigned.")
    rows = []
    if key in _exam_rx._WORKUPS:
        from rdkit.Chem.rdMolDescriptors import CalcMolFormula
        rows = _exam_rx._workup_rows(key, m, medium, notes)
        for row in rows:
            row["formula"] = tuple(CalcMolFormula(Chem.MolFromSmiles(s), separateIsotopes=True)
                                   for s in row["products"])
    if hydrolysis:
        hydrolysis["formula"] = tuple(verify_smiles(s)["formula"] for s in hydrolysis["products"])
        rows.append(hydrolysis)
    incomplete = False
    shift_risk = False
    for rx, mechanism, priority in branches:
        if rx == "alkene hydration with hydride shift" and not (
            (water or not medium) and _single_branch_alkene(m)
        ):
            continue
        if rx in ("alkoxybenzene Birch reduction", "enone conjugate hydride reduction",
                  "ketal hydrolysis with conjugation", "pyrrole bromination"):
            mechanism = rx
        if rx.endswith(("epoxyalkene cyclization", "hydride shift capture", "bromoetherification")):
            mechanism = rx
        if (
            rx.endswith("hydrolysis")
            or rx.endswith("acetal deprotection")
            or rx == "cyclic ketal deprotection"
        ):
            mechanism = rx
        elif rx.endswith("nitrile addition"):
            mechanism = "nitrile addition then hydrolysis"
        elif rx == "Gilman substitution":
            mechanism = "organocuprate coupling"
        elif rx in _ACYL_STEPS:
            mechanism = "acyl substitution then Grignard addition"
        elif rx == "tertiary alcohol bromination":
            mechanism = "SN1"
        elif rx == "secondary alcohol bromination":
            mechanism = "alcohol substitution"
        elif rx.endswith("alkyne hydrobromination"):
            mechanism = "alkyne addition"
        report = sequence or reaction_outcomes(m, rx, partner, explain=True,
                                               bulky_base=profile.family == "bulky base" and rx in {_E2, _SULFONATE_E2},
                                               enumerate_faces=enumerate_faces)
        if report["blocked"]:
            notes.extend(report["blocked_reasons"])
        ranked_rows = (
            _second_addition(report, partner) if rx in _ACYL_STEPS else report["ranked_outcomes"]
        )
        incomplete |= bool(report["hit_match_cap"] or report["invalid_outcomes"])
        for row in ranked_rows:
            trace = row["why"]["changes"]
            if allowed is not None and rx in {_E2, "halide to nitrile"}:
                if trace["template_sites"][1][1] not in allowed and row["products"][0] not in allowed:
                    continue
            if (equilibrating or key in _exam_rx._CYCLIC_HCL) and rx == profile.templates[0]:
                # A direct 1,2 product must arise by terminal protonation,
                # leaving the halide capture site adjacent to the other C=C.
                center = trace["template_sites"][1][1]
                protonated = trace["template_sites"][2][1]
                if not any(n.GetIdx() != protonated and n.GetHybridization() == Chem.HybridizationType.SP2
                           for n in m.GetAtomWithIdx(center).GetNeighbors()):
                    continue
            if rx == "alkene hydration" and any(
                n.GetAtomicNum() == 7
                for site in (1, 2)
                for n in m.GetAtomWithIdx(trace["template_sites"][site][1]).GetNeighbors()
            ):
                continue
            products = row["products"]
            local = _exam_variants(m, key, rx, products, trace)
            stereo = report["stereochemistry"]
            within = row["score"] or 0
            geometry = row.get("wittig_geometry")
            face = row.get("hydride_face")
            if geometry == "unspecified" or face == "unspecified":
                continue  # Connectivity-only replay is not a third isomer.
            if face:
                stereo = f"Hydride attacks the {face} face; incoming H has lowest priority."
                notes.append("Both ketone faces are candidates. No asymmetric reagent or catalyst is assumed.")
            if geometry:
                tendency = row["wittig_tendency"]
                stereo = _wittig_stereo(geometry, tendency)
                within = int(geometry == tendency)
            reason = report["selectivity"]
            if key == "alkoxide/OTs":
                reason = reaction_conditions[rx]
            if rx == "alkene hydration with hydride shift":
                sites = trace["template_sites"]
                acceptor, donor = sites[1][1], sites[3][1]
                reason = (f"A 1,2 hydride shift from C[{donor}] to C[{acceptor}] converts the "
                          f"secondary cation to a tertiary cation at C[{donor}]. Water traps that "
                          "cation; direct capture before migration can compete.")
                stereo = "The donor becomes planar before capture. Product configuration is unresolved if stereogenic."
            if mechanism == "allylic capture":
                remote = rx.startswith("conjugated diene 1,4")
                attack = trace["template_sites"][4 if remote else 1][1]
                reason = (f"1,4 addition: chloride bonds to C[{attack}] at the far end of the allylic ion. "
                          "The double bond moves to the middle of the original diene." if remote else
                          f"1,2 addition: chloride bonds to C[{attack}] next to the protonated carbon. "
                          "The other double bond stays in place.")
            if rx.endswith(("addition with methyl shift", "addition with hydride shift")):
                sites = trace["template_sites"]
                acceptor, donor = sites[1][1], sites[3][1]
                group = "H" if rx.endswith("hydride shift") else f"methyl C[{sites[4][1]}]"
                reason = (f"The bond from C[{donor}] to {group} moves with its electron pair to C[{acceptor}]. "
                          f"This moves the positive charge to C[{donor}], where the halide attacks.")
            if key == "Furan [4+2]":
                reason = "The alkene substituents retain their relative positions. Compare both faces of the diene."
                stereo = "Suprafacial addition on both partners; no endo/exo ranking."
                within = 0
            if face and key == "NaBH4" and not incomplete:
                bias = _borohydride_bias(m, trace, products[0], face)
                if bias is not None:
                    preferred, reason = bias
                    within = int(preferred)
                    notes.append(reason)
            if row["why"]["site_explanation"]:
                reason += " " + row["why"]["site_explanation"]
            if (
                mechanism == "polar addition" and rx in {"alkene hydration", "alkene hydrohalogenation", "HCl addition"}
                and row["label"] != "minor"
                and _rearrangement_risk(m, trace)
            ):
                shift_risk = True
            if mechanism == "bridged elimination":
                reason = ("A beta H on the neighboring methylene is nearly syn to the leaving group. "
                          "The other site would force a strained bridgehead double bond (Bredt's rule).")
                stereo = "Both bridgehead configurations are retained."
            elif mechanism == "E2":
                sites = trace["template_sites"]
                reason += f" Requires an anti-periplanar H on C[{sites[1][1]}] opposite the leaving group on C[{sites[2][1]}]."
                if local:
                    stereo = "Anti elimination fixes the relative positions of the retained groups."
                elif "elimination_geometry" in row:
                    reason += " Rotation can align either beta hydrogen for elimination."
                else:
                    reason += " Alkene E/Z not assigned."
            if "elimination_geometry" in row:
                stereo = f"{row['elimination_geometry']} candidate. No E/Z preference assigned."
                notes.append("Both diaryl alkene geometries are candidates. A pathway preference does not select E or Z.")
            if key == "NaBH4" and "aldehyde" in rx:
                reason += " Aldehyde generally less hindered than ketone."
            if key == "HBr/ROOR":
                reason = ("Attack at the less substituted end leaves the more substituted radical."
                          if rx == profile.templates[0] else
                          "Br attack at the substituted end leaves a less stable primary radical.")
            checks = [verify_smiles(s) for s in products]
            changes = {
                k: trace.get(k, []) for k in ("formed_bonds", "broken_bonds", "changed_bonds")
            }
            if not any(changes.values()) and trace.get("atom_changes"):
                changes["atom_changes"] = trace["atom_changes"]
            sites = trace.get("template_sites", {})
            if sequence:
                changes = {"steps": steps}
                sites = steps[0]["changes"]["template_sites"]
                reason = "Intermediates are shown in order. Atom indices restart at each step."
            elif "first" in row:
                sites = row["first"]["template_sites"]
                changes = {
                    "acyl substitution": row["first"],
                    "ketone": row["intermediate"],
                    "second addition": trace,
                }
                reason = "Two equivalents; atom indices restart at the ketone intermediate."
                if rx == "lactone Grignard acyl substitution":
                    reason += " Ring opening leaves an alkoxide; workup gives a diol."
                notes.append(
                    "The ketone is an intermediate. The same Grignard reagent adds again before workup."
                )
            elif mechanism != profile.family and not halide and mechanism != "E1":
                notes.append(reaction_conditions[rx])
            candidate = dict(
                products=products,
                mechanism=mechanism,
                template=rx,
                selectivity=reason.strip(),
                stereo=stereo,
                hydride_face=face,
                geometry_options=() if local else row.get("geometry_options", ()),
                diaryl="elimination_geometry" in row,
                formula=tuple(c["formula"] for c in checks),
                _origins=trace.get("product_origins", []),
                changes=changes,
                sites=sites,
                priority=priority,
                within=within,
            )
            if local:
                variants = local
                description = ("Br addition and hydrogen abstraction are separate steps. Compare both faces."
                               if key == "HBr/ROOR" else "The two starting configurations fix the alkene geometry.")
            elif rx in {"alkene hydrogenation", "alkene cyclopropanation"}:
                variants = _syn_products(m, products[0], trace, 1 if rx == "alkene hydrogenation" else 6)
                description = ("Syn addition from either face gives the same stereoisomer."
                               if len(variants) == 1 else "Both faces are candidates for syn addition.")
            else:
                variants = _new_stereo(rx, products, trace, key, m)
                description = ("Both double-bond geometries are candidates."
                               if rx in {"imine formation", "enamine formation"}
                               else "Both configurations at the new stereocenter are candidates.")
            if variants:
                if local and mechanism == "E2":
                    notes.append(description)
                elif key != "ICH2ZnI/ether":
                    notes.append(description + " No isomer preference is assigned.")
                for s in variants:
                    variant = dict(candidate, products=(s,), stereo=(stereo + " " + description).strip())
                    if rx == "imine formation" and (detail := _aldimine_geometry(s)):
                        variant["stereo"] = detail + " Steric comparison only; the solution ratio is unknown."
                    if sequence:
                        variant["changes"] = {"steps": [*steps[:-1], dict(steps[-1], product=s)]}
                    rows.append(variant)
            else:
                rows.append(candidate)
    if (key == "ICH2ZnI/ether" and medium in {"", "ether", "diethylether"}
            and temperature is None and len(rows) == 2 and not incomplete):
        faces = [_angular_methyl_face(row["products"][0]) for row in rows]
        if set(faces) == {True, False}:
            notes.append("Steric estimate for a trans-fused ring junction. Both approaches remain possible.")
            for row, opposite in zip(rows, faces):
                row["within"] = int(opposite)
                row["crowded_face"] = not opposite
                row["selectivity"] = ("Approach opposite the adjacent angular methyl avoids crowding."
                                      if opposite else "Approach on the angular methyl side is more crowded.")
    if shift_risk:
        preferred = None
        if (key in {"HCl", "HBr"} and medium in {"chcl3", "ch2cl2"} and temperature is None
                and not incomplete and len(Chem.GetMolFrags(m)) == 1
                and not any(a.GetIsotope() for a in m.GetAtoms())):
            shifted = [r for r in rows if r["template"] == f"cyclohexyl {key} addition with hydride shift"]
            if len(shifted) == 1:
                preferred = shifted[0]
        if temperature is None and not incomplete and _single_branch_alkene(m):
            if key in {"HBr", "HCl"} and medium in {"chcl3", "ch2cl2"}:
                shifted = [r for r in rows if r["template"] == key + " addition with hydride shift"]
                if len(shifted) == 1:
                    preferred = shifted[0]
                elif not shifted:
                    preferred = _equivalent_alkyl_shift(m, rows, key)
            elif key == "H2O/H+" and (water or not medium):
                preferred = _equivalent_alkyl_shift(m, rows)
        if preferred is not None:
            shift_risk = False
            preferred["priority"] = 1
            migration = preferred["template"].split(" with ")[1]
            comparison = (f"A 1,2 {migration} converts the secondary cation to a "
                          "tertiary cation before capture. Direct capture can compete.")
            preferred["selectivity"] = (preferred["selectivity"] + " " + comparison).strip()
            notes.append(comparison)
            if migration in {"methyl shift", "ethyl shift"}:
                notes.append("All three migrating groups are equivalent. This preference concerns connectivity only.")
        else:
            notes.append("Check a possible 1,2 shift to a more substituted carbocation. "
                         "Rearrangement coverage is limited; ranking withheld.")
            if key in {"HCl", "HBr"} and not medium and any(r["template"].endswith(
                    ("addition with methyl shift", "addition with hydride shift")) for r in rows):
                notes.append("No solvent was specified. Compare direct capture with migration; "
                             "the model does not assume a non-nucleophilic medium.")
    if key in {"MeOH", "EtOH"} and (temperature is None or temperature <= 30) and not medium:
        # One adjacent benzylic CH; avoid competing donors and allylic starting ions.
        sites = m.GetSubstructMatches(Chem.MolFromSmarts(
            "[CH;!R]([Cl,Br,I])([CH2,CH3;!R])[CH;!R]([CH2,CH3;!R])c1ccccc1"
        ))
        shifts = [r for r in rows if r["template"].endswith("hydride shift capture")]
        if (len(sites) == len(shifts) == 1 and len(Chem.GetMolFrags(m)) == 1
                and m.GetRingInfo().NumRings() == 1
                and sum(a.GetAtomicNum() != 6 for a in m.GetAtoms()) == 1
                and all(b.GetIsAromatic() or b.GetBondType() == Chem.BondType.SINGLE for b in m.GetBonds())):
            shifts[0]["priority"] = 1
            shifts[0]["selectivity"] = "A hydride shift gives a tertiary benzylic cation before solvent capture."
            notes.append(shifts[0]["selectivity"] + " Assumes unheated alcohol solvolysis.")
    if epoxide_attack and not incomplete:
        favored_site = _diaxial_epoxide_site(m, rows)
        if favored_site is not None:
            notes.append("Locked trans-decalin: backside opening favors a trans-diaxial arrangement. "
                         "This is a stereoelectronic preference, not a product-energy comparison.")
            for r in rows:
                attacked = r["sites"][2][1]
                r["within"] = int(attacked == favored_site)
                r["selectivity"] = (f"Backside attack at C[{attacked}] gives a "
                                    + ("diaxial" if attacked == favored_site else "diequatorial")
                                    + " pair in the locked chair.")
    if any(r["geometry_options"] for r in rows):
        notes.append("geometry_options lists possible E/Z drawings. The product ranking does not rank those geometries.")
    if incomplete:
        notes.append("Incomplete or invalid enumeration; rankings withheld.")
    kinetic_pair = (key == "HCl (kinetic)" and not medium and (temperature is None or temperature <= 0)
                    and not incomplete and _exam_rx._kinetic_capture(m, rows))
    if kinetic_pair:
        notes.append("Kinetic control favors adjacent capture here. Neither enantiomer is preferred.")
    elif equilibrating:
        # Compare products on a common scale, not the protonation-site score.
        for r in rows:
            score = _alkene_substitution_score(Chem.MolFromSmiles(r["products"][0]))
            r["priority"], r["within"] = score, 0
            r["selectivity"] = f"Remaining double bond: {score:g} carbon substituents. Equilibrium heuristic only."
    elif any(r["template"].startswith("conjugated diene 1,4") for r in rows):
        notes.append("Allylic delocalization permits remote capture. Compare remaining alkene substitution "
                     "under equilibrating conditions; the product list is not a rate or ratio prediction.")
    if len({r["template"] for r in rows}) > 1 and not halide:
        notes.append(
            "Several sites can react. Candidates represent individual events, not exhaustive conversion."
        )
    if not rows:
        notes.append(
            "No supported pathway for this input. This does not establish that no reaction occurs."
        )
    # Compare scores only inside a template. Different mechanisms use different scales.
    best = {
        rx: max(r["within"] for r in rows if r["template"] == rx) for rx in {r["template"] for r in rows}
    }
    priority = max((r["priority"] for r in rows), default=0)
    for r in rows:
        r["top"] = r["priority"] == priority and r["within"] == best[r["template"]]
    unique = sum(r["top"] for r in rows) == 1
    # A pathway may be preferred to substitution even when its two
    # geometries tie. Do not select one geometry as the favored product.
    diaryl_pair = (len(rows) > 2 and sum(r["top"] for r in rows) == 2
                   and all(r["mechanism"] == "E2" and r.get("diaryl")
                           for r in rows if r["top"]))
    solvent_capture = (
        any(r["mechanism"] == "haloether" for r in rows)
        and all(r["mechanism"] in ("haloether", "halogenation") for r in rows)
    )
    competing_sites = solvent_capture and len(m.GetSubstructMatches(Chem.MolFromSmarts("C=C"))) > 1
    if competing_sites:
        notes.append("Multiple alkene sites: the solvent model does not decide which reacts first.")
    ranked = (
        (unique or diaryl_pair or kinetic_pair
         or ((len(best) == 1 or solvent_capture) and any(not r["top"] for r in rows)))
        and not incomplete
        and not competing_sites
        and not shift_risk
        and key != "Furan [4+2]"
        and (key not in _exam_rx._CYCLIC_HCL or kinetic_pair)
        and not (water and key in {"HCl", "HBr"})
        and not (key == "DIBAL-H" and temperature is not None and temperature > -50)
    )
    if any(r["mechanism"] == "bridged elimination" for r in rows):
        ranked = False
    if len(rows) == 1 and allowed is None and not (halide and key != "H2O"):
        ranked = False
    inventory = Chem.CombineMols(m, partner) if key in {
        "Furan [4+2]", "PBr3 then Mg then carbonyl", "primary amine/H+"
    } else m
    rows, excluded = _review(inventory, rows, hint, key, medium)
    if any(item["kind"] == "review" for item in excluded):
        incomplete = True
        ranked = False
        notes.append("A structural check failed. Inspect excluded products; rankings withheld.")
    if hint:
        removed = sum(item["kind"] == "formula" for item in excluded)
        notes.append(f"Product formula {hint}: {removed} path(s) excluded. "
                     "A formula cannot distinguish stereoisomers or prove a preference.")
        if not rows:
            notes.append("No supported candidate matches. Check the formula, drawing and reaction conditions.")
        if ranked and not any(r["top"] for r in rows):
            ranked = False
            notes.append("The formula conflicts with the preferred pathway. Remaining candidates are unranked.")
    rows.sort(key=lambda r: (not r["top"], -r["priority"]))
    favored_groups = [r["products"] for r in rows if ranked and r["top"]]
    for r in rows:
        top = r.pop("top")
        del r["priority"], r["within"]
        r["rank"] = ("favored" if top else "alternative") if ranked else "unranked"
    simple = (key in {"HCl", "HBr", "H2O/H+", "HBr/ROOR"} and _simple_monoalkene(m)
              and all(len(ring) >= 5 for ring in m.GetRingInfo().AtomRings()))
    _assess(m, key, rows, simple, incomplete)
    if (shift_risk and not incomplete and not medium and temperature is None
            and key in {"HBr", "HCl"} and _single_branch_alkene(m)):
        methyl = _equivalent_alkyl_shift(m, rows, key)
        for path, row in enumerate(rows, 1):
            if row is methyl:
                detail = ("The adjacent carbon has no H to shift. Its three equivalent methyl groups "
                          "give one rearranged connectivity.")
            elif row["template"] == key + " addition with hydride shift":
                detail = ("The neighboring C–H bond can migrate with its electrons. "
                          "Direct halide capture can still compete substantially.")
            else:
                continue
            notes.append(f"Course model: if asked to draw the product via the more stable carbocation, "
                         f"use path {path} ({row['products'][0]}). {detail} A tertiary cation is more "
                         "stable, but that does not establish whether migration outruns direct capture.")
    if show and rows:
        drawings = [
            (Chem.MolFromSmiles(s), f"{i}. {r['rank']}")
            for i, r in enumerate(rows, 1)
            for s in r["products"]
        ]
        display(
            Draw.MolsToGridImage(
                [x for x, _ in drawings[:12]], legends=[s for _, s in drawings[:12]], molsPerRow=3
            )
        )
    if (key in {"BH3", "BD3"} and len(rows) == 2
            and all(len(row["products"]) == 1 for row in rows)
            and not any(site.type == Chem.StereoType.Atom_Tetrahedral for site in Chem.FindPotentialStereo(m))):
        first, second = (row["products"][0] for row in rows)
        mirror = Chem.MolFromSmiles(first)
        if first != second and all(site.specified == Chem.StereoSpecified.Specified
                                   for site in Chem.FindPotentialStereo(mirror)):
            for atom in mirror.GetAtoms():
                atom.InvertChirality()
            if Chem.MolToSmiles(mirror) == second:
                notes.append("These products are enantiomers. For an achiral starting material in an "
                             "achiral environment the two approaches are mirror-related, so equal "
                             "amounts are expected by symmetry. This is not a measured ratio.")
    if _normalize(reagent) in {"kcn", "potassiumcyanide"}:
        notes.append("KCN supplies cyanide. The shared cyanide model omits the spectator counterion.")
    surface_paths = {}
    if key in {"H2/Pd-C", "H2/Pt-C"}:
        from types import SimpleNamespace
        from ._surface_flow import _surface_path

        for number, row in enumerate(rows, 1):
            if row["template"] == "alkene hydrogenation":
                try:
                    surface_paths[number] = _surface_path(m, SimpleNamespace(**row))
                except ValueError as exc:
                    notes.append(f"Path {number} surface check withheld: {exc}")
    return dict(
        reagent=key,
        surface_paths=surface_paths,
        product_formula=hint,
        excluded=excluded,
        reasoning=(
            "The rigid cage prevents free rotation into the usual anti-periplanar E2 geometry. "
            "A near-syn beta C–H alignment is only a conditional route; the base alone does not prove it."
            if rows and rows[0]["mechanism"] == "bridged elimination" else
            "Ethoxide forms a thiolate. Backside attack closes a sulfide ring with inversion at the attacked carbon."
            if rows and rows[0]["mechanism"] == "intramolecular SN2" else
            "Backside attack opens the epoxide with inversion at the attacked carbon; workup gives an alcohol."
            if epoxide_attack else
            "Cyanide adds to the nitro-activated aromatic carbon before halide leaves."
            if key == "NaCN" and not halide else
            "Acid activates the C=N or enamine group. Water addition and amine departure restore a carbonyl."
            if rows and all(r["mechanism"] in {"imine hydrolysis", "enamine hydrolysis"} for r in rows)
            else profile.reasoning
        ),
        notes=list(dict.fromkeys(notes)),
        status=(
            "incomplete"
            if incomplete
            else "no prediction" if not rows else "ranked" if ranked else "unranked"
        ),
        favored=rows[0]["products"] if ranked and unique else None,
        favored_groups=favored_groups,
        candidates=pd.DataFrame(
            rows,
            columns=[
                "rank",
                "products",
                "mechanism",
                "template",
                "selectivity",
                "stereo",
                "geometry_options",
                "formula",
                "changes",
                "sites",
                "hydride_face",
                "verification",
                "assessment",
                "assessment_reason",
            ],
        ),
    )
