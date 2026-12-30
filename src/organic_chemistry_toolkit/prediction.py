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
from ._advanced_families import _S_OXYGENS, _SULFOXIDE
from .chmc42 import _ring_face, trans_diaxial
from .planning import _alkene_substitution_score, _bond_geometries, _stereospecific_alkene_addition, reaction_outcomes
from .planning import _reaction_outcomes
from .templates import _PRIMARY_AMINE_SITE, reaction_conditions
from .composition import verify_smiles
from . import _exam_transformations as _exam_rx
from ._bromoether_stereo import _variants as _bromoether_variants
from ._product_review import _formula, _review
from ._path_assessment import _DIRECT, _DIRECT_HX, _assess, _minor_groups
from ._exam_stereo import _exam_variants, _methylene_variants
from ._reaction_audit import _audited
from ._alkene_workups import _aryl_alkene, _aryl_hydration, _cleave_all, _deuterate, _hydrocarbon, _permanganate
from ._base_paths import _displace, _halo_ketone, _haloalcohol, _hot_deoxygenation, _hydroxide, _ring_capture, _vinyl_halide
from ._base_paths import _VINYL_EXCESS, _VINYL_WORKUP
from . import _allylic, _carbon_acid, _cyclic_aldol, _excess, _ion_pairs, _repeated, _self_aldol, _tether
from . import _selective_reduction as _selective
from . import _fetizon
from . import _acyl_exchange
from . import _haloform
from . import _carbonate_alkylation, _halohydrin
from . import _acid_endpoints, _carbon_substitution, _cyanide_stages, _endpoint_preference
from . import _aryl_sequence, _aryne, _base_equilibria, _dipolar_capture, _heck, _iminium_closure, _internal_capture
from . import _condensation_partners, _exhaustive_hydride, _ionic_carbon, _nitrogen_stages, _proton_sites
from . import _anion_closure, _carbonyl_roles, _imine_ring, _ketal_workup, _nitrone, _organometal_stages, _thermal_roles
from . import _chromic_oxidation, _condition_products, _diol_migration, _onium_elimination, _williamson
from . import _cope_elimination, _ring_conditions
from . import _metal_additions
from . import _metathesis
from . import _enone_addition
from . import _ether_cleavage
from . import _grignard_scope
from . import _alkyne_addition
from . import _conjugated_capture
from . import _dehydration_sites, _epoxy_sequence, _ionic_event, _tertiary_capture
from . import _diene_exchange, _substitution_sites, _tethered_acylation
from . import _alcohol_shift
from . import _allylic_competition as _competition
from ._borohydride import _carbonyl_plan
from ._acid_epoxide import _predict as _acid_epoxide, _terminal as _terminal_opening
from ._reagent_interpreter import _LDA
from . import _alkylate_reduce, _mixed_prediction
from . import _pair_paths
from . import _polar_prediction
from . import _reagent466
from . import _additional_paths
from ._reactivity import _compare_sites, _compatibility, _features, _multiple_acceptors, _roles, _organometals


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
_add(_VINYL_WORKUP + "|1) NaNH2 2) H3O+", "vinylic elimination",
     "Remove a vinylic hydrogen and expel halide before acidic workup.",
     "Single acyclic vinyl halide. One amide equivalent illustrated; no rate prediction.",
     "CC/C=C/Cl", "vinyl halide to alkyne")
_add(_VINYL_EXCESS, "vinylic elimination",
     "Eliminate, deprotonate the terminal alkyne, then restore it with acid.",
     "Single acyclic vinyl halide giving a terminal alkyne only.",
     r"Cl/C=C\C", "vinyl halide to alkyne")
_add("Me2Cu(CN)Li2|Me2Cu(CN)Li2 then H3O+|Me2Cu(CN)Li2/H3O+",
     "epoxide opening",
     "Methyl transfer opens the epoxide from behind. Protonate the retained alkoxide at workup.",
     "Simple saturated monoepoxides in dry ether or THF. Only the less substituted site is modeled; "
     "equally substituted sites and competing functional groups are outside scope.",
     "CC(C)[C@@H]1[C@@](C)(CC)O1", "epoxide methyl opening")
_add("NaOtBu|sodium tert-butoxide|tBuONa", "bulky base",
     "A bulky base can abstract an accessible anti beta hydrogen while the leaving group departs.",
     "E2 only. Ion pairing and substitution are not modeled.",
     "CC(Br)CC", _E2, _SULFONATE_E2)
_add("NaOPr|NaOnPr|nPrONa|PrONa|sodium propoxide|sodium n-propoxide", "small base",
     "Straight-chain propoxide can displace a halide or abstract an anti beta H.",
     "Monoalkyl chlorides, bromides or iodides. Branching impedes backside attack.",
     "C[C@H](Br)CC", "halide to propyl ether", _E2)
_add("NaCl|sodium chloride", "nucleophile",
     "Chloride can displace accessible bromide or iodide. Protic media can also permit ionization.",
     "No solubility or rate prediction. In methanol, check competing solvent capture.",
     "CCBr", "halide to chloride")
_add("D2/Pd-C|D2/Pd/C|D₂/Pd-C|D2/Pd|D2, Pd/C", "surface addition",
     "Surface delivery places one deuterium on each alkene carbon from the same face.",
     "One hydrocarbon alkene; specify E/Z where applicable. No exchange or arene reduction modeled.",
     "C/C=C/C")
for label, rx in (
    ("NaOEt|sodium ethoxide|EtONa", "halide to ethyl ether"),
    ("NaOMe|sodium methoxide|MeONa", "halide to methyl ether"),
    ("NaOH|KOH|sodium hydroxide|potassium hydroxide", "halide to alcohol"),
):
    _add(
        label,
        "small base",
        "Backside attack competes with anti beta-H abstraction. A small base often favors the more substituted accessible alkene within E2.",
        "Substrate branching, solvation, concentration and temperature can change the pathway."
        + (" Simple haloalcohols can also form three- to six-membered ethers."
           if label.startswith("NaOH") else ""),
        "CC(Br)CC",
        rx,
        _E2,
        rx.replace("halide", "sulfonate"),
        _SULFONATE_E2,
        *(("terminal epoxide methoxide opening",) if label.startswith("NaOMe") else ()),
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
         "Heat can favor elimination. Includes selected cyclic hydride shifts. No product ratios.",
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
    "Dienes may undergo 1,4 addition. No ratio or solvent trapping. Use HBr/ROOR for the radical pathway. "
    "Selected primary benzylic alcohols also support substitution under mild conditions.",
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
    "Selected shifts, tethered epoxide opening and simple acyl hydrolysis. Amides assume heat; no equilibrium estimates.",
    "CC=C",
    "alkene hydration",
    "imine hydrolysis",
    "enamine hydrolysis",
    "epoxide hydrolysis",
    "dimethyl acetal hydrolysis",
    "diethyl acetal hydrolysis",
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
    "Oxygen transfer to an alkene preserves relative geometry; thioethers can also accept oxygen.",
    "Competing oxidation of other functional groups is not ranked.",
    "C/C=C/C",
    "epoxidation",
    *_S_OXYGENS,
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
_add("OsO4 then H+", "dihydroxylation",
     "Hydrolyze the cyclic osmate ester to a syn diol. Acid can also catalyze ketalization.",
     "Compare the open diol with possible capture by a nearby ketone; water activity matters.",
     "CCC=C", "dihydroxylation")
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
_add("H2/Pt-C|H2 Pt/C|H2/Pt/C|H2/Pt|H2, Pt", "hydrogenation",
     "Platinum dissociates H2. The adsorbed alkene receives both H atoms from the metal-facing "
     "side (syn addition). The starting geometry constrains the relative configuration, "
     "but does not alone identify which face binds.",
     "Simple monoalkenes only. Assume no isotope exchange or preference between faces.",
     "CC/C(C)=C(/CC)C", "alkene hydrogenation")
_add("ICH2ZnI/ether|Simmons-Smith", "cyclopropanation",
     "A zinc carbenoid transfers a methylene across the alkene from one face.",
     "One isolated hydrocarbon alkene. Facial preference only for a trans-fused 6/6 system "
     "with a single adjacent junction methyl in ether.",
     "C/C=C/C", "alkene cyclopropanation")
_add(
    "Lindlar|Lindlar catalyst",
    "partial reduction",
    "Hydrogen is delivered from one catalyst surface. Internal alkynes give the cis alkene; "
    "a terminal CH2 has two identical hydrogens and no E/Z label.",
    "Assumes hydrogen and a poisoned catalyst. Compare other reducible sites separately.",
    "CC#CC",
    "Lindlar reduction",
)
_add(
    "Na/NH3|sodium in ammonia",
    "partial reduction",
    "Electron and proton transfers give trans alkenes from internal alkynes or nonconjugated dienes from selected arenes.",
    "Arene model assumes an alcohol proton donor and an alkoxy or ortho-dialkyl pattern. No competition ranking.",
    "CC#CC",
    "dissolving metal reduction",
    "alkoxybenzene Birch reduction",
    "ortho-dialkylbenzene Birch reduction",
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
    "LiAlH4 lactone reduction",
    "LiAlH4 nitrile reduction",
    "LiAlH4 amide reduction",
    "LiAlH4 acid chloride reduction",
    "carboxylic acid reduction",
    "epoxide reduction",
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
    "Assumes dry conditions to limit aldehyde hydration.",
    "CCO",
    "PCC primary alcohol oxidation",
    "PCC secondary alcohol oxidation",
    _SULFOXIDE,
)
_add(
    "Jones|Jones reagent",
    "oxidation",
    "An aqueous aldehyde hydrate can oxidize further to a carboxylic acid.",
    "Assumes sufficient aqueous oxidant. Only simple saturated single-site substrates are ranked. "
    "Secondary alcohols give ketones. Check acid-sensitive groups.",
    "CCO",
    "Jones primary alcohol oxidation",
    "Jones secondary alcohol oxidation",
    "Jones aldehyde oxidation",
    *_S_OXYGENS,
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
    "Wittig|phosphorus ylide|Wittig reaction",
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
    "Supply a covalent organolithium as second. Acid-base reactions can compete. "
    "Also compares terminal epoxide opening and tethered primary chloride displacement in dry ether.",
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
    "terminal epoxide Gilman opening",
)
_add(
    "Br2/hv|Br2/light|Br2, light|radical bromination",
    "radical substitution",
    "Compare the number of equivalent hydrogens and the relative rates of abstraction.",
    "Alkane weights are illustrative, not yields. Monoalkene rankings compare only direct substitution.",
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
    ("CH3COCl/AlCl3|AcCl/AlCl3|Friedel-Crafts acetylation", "c1ccccc1", "Friedel-Crafts acetylation", "Acetyl transfer installs a methyl ketone."),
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
    ("NaNO2/HCl|HNO2/HCl|nitrous acid/HCl", "Nc1ccccc1", "aniline diazotization",
     "Acidified nitrite supplies nitrous acid. Nitrosation of a primary aromatic amine "
     "followed by proton transfers and water loss gives the aryl diazonium ion.",
     "Assumes cold aqueous acid (0–5 °C). Reports the transient cation without chloride. "
     "Subsequent capture is a separate event."),
    ("CuCl", "N#[N+]c1ccccc1", "Sandmeyer chlorination", "Replace diazonium with chloride.", "Aryl diazonium substrates only."),
    ("CuBr", "N#[N+]c1ccccc1", "Sandmeyer bromination", "Replace diazonium with bromide.", "Aryl diazonium substrates only."),
    ("KI", "N#[N+]c1ccccc1", "diazonium iodination", "Iodide traps an aryl diazonium site or displaces a primary leaving group.", "Aryl diazonium or simple methyl/primary halide or sulfonate. No conversion estimate."),
    ("HBF4/heat", "N#[N+]c1ccccc1", "Balz-Schiemann reaction", "Replace the diazonium group with fluorine.", "Formal net transformation only."),
    ("H3PO2", "N#[N+]c1ccccc1", "diazonium reduction", "Replace the diazonium group with hydrogen.", "Aryl diazonium substrates only."),
    ("KMnO4/heat", "CCc1ccccc1", "benzylic oxidation",
     "Hot permanganate can cleave alkenes or oxidize side chains with a benzylic hydrogen.",
     "Assumes acidic workup. Cleavage of one to four separate hydrocarbon alkenes. "
     "Benzylic oxidation is a separate possibility; no order or preference inferred."),
    ("Zn(Hg)/HCl", "CC(=O)c1ccccc1", "Clemmensen reduction", "Replace ketone oxygen with two hydrogens.", "Ketones only; strongly acidic model."),
    ("NH2NH2/KOH/heat", "CCC(C)=O", "Wolff-Kishner reduction",
     "Hydrazone formation and nitrogen loss replace C=O with CH2 in a ketone or convert RCHO to RCH3.",
     "Aldehydes and ketones; check base and heat sensitivity."),
    ("H2/Pd-BaSO4", "CCC(=O)Cl", "Rosenmund reduction", "A moderated catalyst allows acid chloride reduction to an aldehyde.", "Other reducible groups are not assessed."),
    ("NaBH4/CeCl3|Luche", "C=CC(C)=O", "Luche reduction", "Carbonyl coordination promotes 1,2 reduction of an enone.", "Competing 1,4 products are not enumerated."),
    ("O3/Me2S|O3/DMS|O3/(CH3)2S|O3 then Me2S", "CC=CC", "reductive ozonolysis", "Split each alkene into two carbonyl sites.", "Reductive workup; excess ozone assumed for noncumulated hydrocarbon polyenes."),
    ("O3/H2O2", "CC=CC", "oxidative alkene cleavage", "Cleavage with oxidative workup further oxidizes aldehyde sites.", "One double bond per event."),
    ("NaNH2|sodium amide", "CCC#C", "terminal acetylide formation", "Amide can accept a proton from an alkyne, alcohol or carbonyl-adjacent site.", "Also considers vinyl halide elimination, haloalcohol closure and conditional anti elimination of simple beta-halo ketones."),
    ("NaI/acetone", "CCBr", "alkyl bromide iodide exchange", "Iodide displaces bromide by backside attack.", "Primary and methyl bromides only."),
    ("MsCl/base", "CCCO", "alcohol mesylation", "Activate the alcohol at oxygen while retaining its C-O bond.", "Substitution and elimination are separate steps."),
    ("PBr3", "CCCO", "PBr3 alcohol substitution", "Bromide displaces the activated alcohol with inversion.", "Methyl, primary and secondary alcohols only; crowding or ring constraints can impede backside attack."),
    ("SOCl2/acid", "CCC(=O)O", "acid chloride formation", "Exchange carboxyl OH for chloride.", "Carboxylic acid profile only; excludes alcohol chlorination."),
    ("TBSCl/imidazole", "CCCO", "TBS alcohol protection", "Mask an alcohol as a silyl ether.", "No preference between different alcohols is assumed."),
    ("PPh3/H2O", "CCN=[N+]=[N-]", "azide reduction", "Staudinger reduction converts an organic azide to an amine.", "Alkyl azide sites only."),
    ("Mg/ether", "CCCBr", "Grignard formation", "Magnesium insertion creates a carbon nucleophile.", "Requires compatible groups and a nonprotic medium."),
):
    _add(label, template, reason, limit, substrate, template)

_add("CO2/H3O+", "Grignard carboxylation", "Carbon dioxide extends the chain by one carbon.",
     "Grignard input; acid is added only at workup. Supply CO2 as second to trace its carbon.",
     "CC[Mg]Br", "Grignard carboxylation", "Grignard addition to CO2")

_add("9-BBN/H2O2", "bulky borane oxidation",
     "Boron adds at the less crowded terminus. Oxidation gives a primary alcohol from "
     "R–CH=CH2 or an enol that tautomerizes to an aldehyde from R–C≡CH.",
     "Net endpoints only. Assume alkaline peroxide after hydroboration in dry ether or THF. "
     "No borane-specific arrows or quantitative selectivity.",
     "CCC#C", "terminal alkyne hydroboration", "terminal alkene hydroboration")

_add("HgSO4/H2SO4/H2O", "alkyne hydration",
     "Water adds to an Hg(II)-activated alkyne. The enol tautomerizes to a ketone.",
     "One isolated alkyne. A substituted terminal alkyne gives a methyl ketone. "
     "Different internal orientations are not ranked.",
     "CCC#C", "terminal alkyne hydration", "internal alkyne hydration")
_add("MeOH/H+", "acid-catalyzed alcohol addition",
     "Acidic methanol can add to an alkene, open a simple epoxide, esterify an acid or protect a carbonyl.",
     "Assumes excess methanol and water removal. The first alcohol addition is reversible; "
     "the hemiacetal is an intermediate. Site competition and equilibrium unresolved.",
     "CCC(=O)O", "methyl ester formation", "aldehyde dimethyl acetal formation",
     "ketone dimethyl ketal formation")
_add("EtOH/H+", "acid-catalyzed alcohol addition",
     "Acidic ethanol can add to an alkene, open a simple epoxide, esterify an acid or protect a carbonyl.",
     "Assume excess ethanol and low water activity; equilibrium unresolved.",
     "CCC(=O)O", "ethyl ester formation", "aldehyde diethyl acetal formation",
     "ketone diethyl ketal formation")

_add("CuCN", "aryl cyanation", "Introduce a nitrile at a diazonium or aryl halide site.",
     "The two substrate classes require different conditions; competing sites are not ranked.",
     "N#[N+]c1ccccc1", "Sandmeyer cyanation", "aryl halide cyanation")
_add("NBS/hv", "resonance-stabilized radical substitution",
     "Allylic or benzylic H abstraction gives a resonance-stabilized radical.",
     "One local allylic shift; no general preference among abstraction sites or alkene geometries.",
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

_add("Beckmann|Beckmann rearrangement", "Beckmann rearrangement",
     "The group anti to the departing oxygen migrates to nitrogen as the N–O bond breaks.",
     "Acid activation of a free ketoxime, then aqueous workup. Unknown C=N geometry permits "
     "both orientations; no isomerization or fragmentation modeled.",
     r"C/C(=N\O)c1ccccc1", "Beckmann rearrangement")
_add("Curtius|Curtius rearrangement", "Curtius rearrangement",
     "Thermal migration to nitrogen releases N2 and produces an isocyanate.",
     "Thermal acyl azide model. Stop at the isocyanate; water, alcohols or a nearby amine "
     "may trap this intermediate. No trapping or hydrolysis is included.",
     "CC[C@H](C)C(=O)N=[N+]=[N-]", "Curtius rearrangement")
_add("Baeyer-Villiger|Baeyer-Villiger oxidation|mCPBA (ketone)", "Baeyer-Villiger oxidation",
     "Peracid addition gives a Criegee intermediate. Migration to oxygen accompanies O–O cleavage.",
     "Ketones with mCPBA only. The migrating bond must align anti to O–O; conformer "
     "availability, competing oxidations and product ratios are unresolved.",
     "CC(=O)[C@H](C)CC", "Baeyer-Villiger oxidation")

_optional_partners = {"CO2/H3O+"}
_partners = {
    "primary amine/H+": "CN",
    "secondary amine/H+": "CNC",
    "Grignard": "C[Mg]Br",
    "RLi": "C[Li]",
    "Wittig": "C[CH-][P+](c1ccccc1)(c1ccccc1)c1ccccc1",
    "Gilman": "C[Cu-]C",
}


_exam_rx._profiles(_add, _partners)
_excess._register(_add, _partners)
_repeated._register(_add)
_carbon_acid._register(_add)
_allylic._register(_add)
_cyclic_aldol._register(_add)
_self_aldol._register(_add)
_ion_pairs._register(_add)
_selective._register(_add)
_fetizon._register(_add)
_haloform._register(_add)
_carbonate_alkylation._register(_add)
_chromic_oxidation._register(_add)
_condition_products._register(_add)
_acid_endpoints._register(_add)
_proton_sites._register(_add)
_nitrogen_stages._register(_add)
_internal_capture._register(_add)
_aryne._register(_add)
_dipolar_capture._register(_add, _partners)
_nitrone._register(_add, _partners)
_carbonyl_roles._register(_add, _partners)
_thermal_roles._register(_add)
_imine_ring._register(_add)
_tertiary_capture._register(_add)
_dehydration_sites._register(_add)
_epoxy_sequence._register(_add)
_ionic_event._register(_add)
_tethered_acylation._register(_add)
_diene_exchange._register(_add)
_alcohol_shift._register(_add)
_substitution_sites._register(_add)
_anion_closure._register(_add)
_ketal_workup._register(_add, _partners)
_base_equilibria._register(_add)
_aryl_sequence._register(_add)
_exhaustive_hydride._register(_add)
_condensation_partners._register(_add, _partners)
from . import _aluminate_event, _carbon_transfer, _ester_enolate, _ketal_cleavage, _metal_sequence, _ylide_transfer

_carbon_transfer._register(_add, _partners)
_ylide_transfer._register(_add, _partners)
_add(_acyl_exchange._EXCESS, "nucleophilic acyl substitution",
     "Excess acetic anhydride acetylates accessible amines and alcohols.",
     "Assume dry pyridine and sufficient time. Each free nitrogen is acetylated once.",
     "NCCO", _acyl_exchange._ACETYLATION)
_add(_acyl_exchange._PRIMARY, "acid-catalyzed alcohol addition",
     "A primary alcohol adds to the protonated acid; proton transfer allows water to leave.",
     "Assume excess alcohol, catalytic acid and water removal. Reversible; no conversion estimated.",
     "CCC(=O)O", _acyl_exchange._FORMATION)
_partners[_acyl_exchange._PRIMARY] = "CCCO"
_add(_acyl_exchange._OPEN, "nucleophilic acyl substitution",
     "Open a five- or six-membered lactone with a free amine to give a hydroxy amide.",
     "Assume heating with a primary or secondary amine in a nonprotic medium.",
     "O=C1OCCC1", "heated lactone aminolysis")
_partners[_acyl_exchange._OPEN] = "CCN"
_aluminate_event._register(_add)
from . import _carbonyl_tautomer, _carbonyl_donors, _diester_closure, _enamine_acylation
_enamine_acylation._register(_add, _partners)
_carbonyl_donors._register(_add, _partners)
_add(_alkyne_addition._TERMINAL, _alkyne_addition._OXIDATION,
     "Compare both enol orientations after one syn hydroboration and oxidative workup.",
     "One terminal monoalkyne. Further borane addition is possible; no overall preference.",
     "CCCC#C", _alkyne_addition._OXIDATION)
_diester_closure._register(_add)
_add(_carbonyl_tautomer._KEY, "tautomerization", _carbonyl_tautomer._REASON,
     "One isolated imidic acid. Assumes proton exchange and neutral isolation.",
     "CC(O)=NC", _carbonyl_tautomer._KEY)
_add(_carbonyl_tautomer._ENOL, "tautomerization", _carbonyl_tautomer._ENOL_REASON,
     "One isolated enol, otherwise saturated hydrocarbon. Assume proton exchange.",
     "CC(O)=CC", _carbonyl_tautomer._ENOL)
_ester_enolate._register(_add)
_ketal_cleavage._register(_add)
_add(_acyl_exchange._HOT, "nucleophilic acyl substitution",
     "Heat a primary amide in aqueous hydrochloric acid. Ammonia is trapped as ammonium.",
     "Assumes prolonged heating and sufficient acid. Chloride omitted.", "CCC(N)=O", "amide hydrolysis")
_organometal_stages._register(_add, _partners)
_heck._register(_add, _partners)
_iminium_closure._register(_add)
_ionic_carbon._register(_add)
_cyanide_stages._register(_add)
_carbon_substitution._register(_add, _partners)
_diol_migration._register(_add)
_cope_elimination._register(_add)
_ring_conditions._register(_add)
_onium_elimination._register(_add)
for _size, _motion, _example in ((4, "Disrotatory", "C/C=C/C=C/C"),
                                  (6, "Conrotatory", r"C/C=C/C=C\C=C\C")):
    _closure = f"photochemical {_size}pi closure"
    _add(_closure, "electrocyclization", f"{_motion} closure under photochemical excitation.",
         "Conjugated chain with free termini; terminal geometry controls relative configuration. "
         "No rotation sense or competing photochemical pathway ranked.", _example, _closure)
_halohydrin._register(_add)
_metal_additions._register(_add, _partners)
_metathesis._register(_add)
_enone_addition._register(_add, _partners)
_ether_cleavage._register(_add)
_competition._register(_add)
_add(_LDA, "enolate C-alkylation",
     "LDA removes an alpha hydrogen. The enolate carbon attacks the alkyl halide by SN2 before workup.",
     "One simple ketone with an alpha H; methyl or accessible primary bromide or iodide. "
     "Compare possible alpha sites. No prediction of C/O ratio or repeated alkylation.",
     "O=C1CCCCC1", "enolate alkylation")
_partners[_LDA] = "CCBr"
_add(_alkylate_reduce._KEY, _alkylate_reduce._NAME,
     "Alkylate the planar enolate before reducing the isolated ketone.",
     "One saturated ketone, methyl or primary bromide/iodide. Solvent and temperature refer "
     "to enolization only. Neutral isolation; no site or face ranking.",
     "CCC(C)=O", "enolate alkylation", "NaBH4 ketone reduction")
_partners[_alkylate_reduce._KEY] = "CCBr"
_add(_williamson._KEY, "ether formation", "Hydride deprotonates oxygen before SN2 alkylation.",
     "One alcohol or phenol in dry ether or THF, then methyl or primary alkyl bromide or iodide.",
     "CC(C)O", _williamson._NAME)
_partners[_williamson._KEY] = "CI"
_pair_paths._register(_add, _partners)
_additional_paths._register(_add, _partners)
_polar_prediction._register(_add, _partners)
_reagent466._register(_add, _partners)
_add("BH3 then PCC", "hydroboration and oxidation",
     "Boron adds at the terminal carbon. Alkaline peroxide replaces C–B with C–OH. "
     "After isolation, PCC oxidizes the primary alcohol to an aldehyde.",
     "One terminal R–CH=CH2 in a hydrocarbon. THF refers to the first step only; dry PCC stage assumed.",
     "C=CC1CCCC1", "terminal alkene hydroboration", "PCC primary alcohol oxidation")


def _normalize(s):
    return re.sub(r"[\s-]", "", str(s).casefold())


_alias_index = {}
for _name, _profile in _profiles.items():
    for _alias in [_name, *_profile.aliases.split("|")]:
        if _alias:
            _alias_index.setdefault(_normalize(_alias), _name)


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
    """Opposite-face beta H sites on trans-fused 6/6 or 5/6 junction halides."""
    rings = m.GetRingInfo().AtomRings()
    if (sorted(map(len, rings)) not in ([5, 6], [6, 6]) or len(Chem.GetMolFrags(m)) != 1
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
        notes.append("External substitution requires one alkyl halide or sulfonate site; water solvolysis requires a halide.")
        return [], None
    alpha = m.GetAtomWithIdx((sites or sulfonates)[0][0])
    from ._site_reasoning import _displacement_site
    degree, beta, crowded, tight = _displacement_site(alpha)
    if degree + alpha.GetTotalNumHs() != 3:
        notes.append("The halide carbon must otherwise bear only carbon or H.")
        return [], None
    notes.append(f"C[{alpha.GetIdx()}] bears the leaving group; sp3 beta sites bearing H: {beta}.")
    if tight and not (degree == 3 and sites and key in {"NaOMe", "NaOEt", "KOtBu", "NaOtBu"}):
        notes.append("Three-membered ring constrains inversion at this carbon. Ordinary external SN2 "
                     "and ring-retaining elimination are outside the model; this is not a no-reaction claim.")
        return [], None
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
    if key in {"NaOPr", "NaCl"} and sulfonates:
        notes.append("This profile requires an alkyl halide.")
        return [], None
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
    if degree == 2 and key in {"NaOH", "NaOPr", "NaOEt", "NaOMe"} and crowded:
        notes.append("An adjacent quaternary carbon strongly hinders secondary backside attack; "
                     "favor E2 if an anti beta H is available.")
        can_sub = False
    if degree == 1 and crowded:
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
        if (sulfonates and key in {"NaOMe", "NaOEt", "KOtBu", "NaOtBu"}
                and len(Chem.GetMolFrags(m)) == 1 and m.GetRingInfo().NumRings() == 1
                and m.HasSubstructMatch(Chem.MolFromSmarts(
                    "[CH3][C;R1]1(OS(=O)(=O)[#6])[CH2][CH2][CH2][CH2][CH2]1"))):
            notes.append("With axial sulfonate both adjacent ring CH2 groups have an anti H. "
                         "The rotating methyl also permits elimination to the exocyclic alkene.")
            return [(_SULFONATE_E2, "E2", 0)], None
        if not sulfonates and key in {"NaOMe", "NaOEt", "KOtBu", "NaOtBu"}:
            if (tight and degree == 3 and m.GetRingInfo().NumRings() == 1
                    and len(Chem.GetMolFrags(m)) == 1
                    and solvent in {"", "etoh", "ethanol", "methanol", "meoh", "tbuoh", "tertbutanol"}
                    and all(a.GetIdx() == sites[0][1] or (a.GetAtomicNum() == 6
                            and a.GetHybridization() == Chem.HybridizationType.SP3
                            and not a.GetFormalCharge() and not a.GetNumRadicalElectrons()
                            and (not a.IsInRing() or a.GetIdx() == alpha.GetIdx() or a.GetTotalNumHs() == 2))
                            for a in m.GetAtoms())):
                outside = {i for i in beta if not m.GetAtomWithIdx(i).IsInRing()}
                if outside:
                    notes.append("Rotation outside the cyclopropane can align a beta H anti to the halide. "
                                 "A ring double bond would require a highly strained cyclopropene.")
                    return [(_E2, "E2", 0)], outside
            anti = _decalin_beta(m, *sites[0])
            if anti:
                notes.append("Trans-fused rings: the junction H opposes the leaving group. "
                             "Adjacent ring sites require an accessible anti H. The shared edge "
                             "can become a double bond without a small bridged alkene.")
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
        elif (key in {"NaOH", "NaOMe", "NaOEt"} and not solvent and temperature is None and allowed
              and alpha.IsInRingSize(6) and m.GetRingInfo().NumRings() == 1
              and all(a.GetIdx() == sites[0][1] or (a.GetAtomicNum() == 6 and
                      a.GetHybridization() == Chem.HybridizationType.SP3) for a in m.GetAtoms())
              and any(m.GetAtomWithIdx(i).GetDegree() == 3 for i in beta)):
            elim = 1
            notes.append("Assume strongly basic conditions. The ring and adjacent alkyl branch "
                         "hinder backside substitution. Favor E2 where a trans-diaxial H is available; "
                         "cool aqueous conditions can change this comparison.")
        elif alpha.IsInRingSize(6) and key in {"NaOPr", "NaOEt", "NaOMe"}:
            notes.append("Cyclohexyl backside attack is hindered. Compare accessible trans-diaxial "
                         "eliminations separately from substitution, even in aprotic solvent.")
        elif (key in {"NaOMe", "NaOEt"} and solvent in {"", "meoh", "methanol", "etoh", "ethanol"}
              and (temperature is None or temperature >= 20)
              and len(Chem.GetMolFrags(m)) == 1 and not m.GetRingInfo().NumRings()
              and [a.GetAtomicNum() for a in m.GetAtoms() if a.GetAtomicNum() != 6] in ([35], [53])
              and all(b.GetBondType() == Chem.BondType.SINGLE for b in m.GetBonds())
              and not any(a.GetFormalCharge() or a.GetIsotope() or a.GetNumRadicalElectrons() for a in m.GetAtoms())
              and any(m.GetAtomWithIdx(i).GetDegree() == 3 for i in beta)):
            elim = 1
            notes.append("Assuming ordinary alkoxide conditions: branching beside the secondary leaving "
                         "site hinders SN2. Rotation exposes an anti H and a small strong base favors "
                         "E2 to the more substituted alkene. Substitution remains possible.")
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


def _new_stereo(rx, products, trace, key, m, enumerate_faces):
    """Vary only the mapped site formed in this event, not remote unknown sites."""
    if rx.endswith("bromoetherification"):
        return _bromoether_variants(rx, products, trace)
    if (rx == "radical bromination" and enumerate_faces and _hydrocarbon(m)
            and all(b.GetBondType() == Chem.BondType.SINGLE for b in m.GetBonds())
            and all(len(ring) >= 5 for ring in m.GetRingInfo().AtomRings())
            and m.GetRingInfo().NumRings() <= 1):
        maps = (1,)
    elif key in _exam_rx._CYCLIC_HCL:
        maps = (1 if rx == "HCl addition" else 4,)
    elif (enumerate_faces and key in {"HCl", "HBr"} and rx in _DIRECT_HX
          and _simple_monoalkene(m) and m.GetRingInfo().NumRings() == 1
          and m.HasSubstructMatch(Chem.MolFromSmarts("[CH2]=[C;r5,r6]"))):
        # The methylene becomes CH3 or CH2X. Either orientation can make
        # the ring carbon stereogenic, depending on its two ring paths.
        maps = (next(i for i in (1, 2) if m.GetAtomWithIdx(trace["template_sites"][i][1]).IsInRing()),)
    elif (enumerate_faces and key in {"HCl", "HBr"} and _simple_monoalkene(m)
          and not m.GetRingInfo().NumRings()
          and m.HasSubstructMatch(Chem.MolFromSmarts("[CH2,CH]=[CH]"))):
        # Protonation gives CH3 or CH2; a hydride shift gives CH2 and
        # a methyl shift gives two identical methyl groups at the acceptor.
        # Only the carbon trapped by halide can acquire a new configuration.
        maps = (3 if rx.endswith(("hydride shift", "methyl shift")) else 1,)
    elif key == "PBr3 then Mg then carbonyl":
        maps = (1,)
    elif rx == "terminal alkene hydroboration":
        maps = (2,)
    elif rx == "alkene hydration":
        if enumerate_faces and (_aryl_alkene(m) or (_simple_monoalkene(m)
                and all(len(ring) >= 5 for ring in m.GetRingInfo().AtomRings()))):
            from ._exam_workups import _alcohols
            oh, other = (trace["template_sites"][i][1] for i in (1, 2))
            return sorted(set(_alcohols(m, oh, other, False)) - set(products))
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
            if rx == "radical bromination" or rx in _DIRECT_HX:
                # An isolated tag cannot specify a cis/trans pair when
                # the other ring substituent has no assigned face.
                Chem.AssignStereochemistry(copy, cleanIt=True, force=True)
            variants.append(copy)
    else:
        bond = mol.GetBondBetweenAtoms(*indices)
        if not bond or bond.IsInRing() or (Chem.StereoType.Bond_Double, bond.GetIdx()) not in unknown:
            return []
        refs = [next(n.GetIdx() for n in atom.GetNeighbors() if n.GetIdx() not in indices)
                for atom in (bond.GetBeginAtom(), bond.GetEndAtom())]
        variants = _bond_geometries(mol, bond, refs)
    return sorted({Chem.MolToSmiles(v) for v in variants})


def _profile_key(reagent, second):
    key = _alias_index.get(_normalize(reagent)) or _metathesis._loading_key(reagent)
    if not key and isinstance(reagent, str):
        from . import _role_engine
        if _role_engine._compile(reagent):
            key = _role_engine._KEY
        elif _metal_sequence._compile(reagent):
            key = _metal_sequence._KEY
    if not key:
        raise ValueError("Unsupported reagent. See reagent_reference() for names and aliases.")
    if key not in _optional_partners and (second is not None) != (key in _partners):
        raise ValueError("Supply second only for profiles with a partner; see reagent_reference().")
    return key


@_reagent466._named
@_audited
def predict_reaction(substrate, reagent, solvent="", temperature=None, second=None, show=False,
                     *, enumerate_faces=False, product_formula=""):
    """Compare candidates for a reagent profile. Excess Grignard additions include both steps.

    Use reagent_reference() for names and limits. Temperature is °C. Rankings are qualitative,
    not yields. geometry_options illustrates possible elimination geometries without ranking them.
    For ketone hydrides, enumerate_faces=True also shows enantiomeric alternatives
    for substrates without a specified stereocentre. For HCl/HBr on simple
    acyclic R–CH=CH2 or R–CH=CH–R it resolves the faces of stereogenic halide capture.
    With HBr on a simple internal alkyne it compares both E/Z possibilities per site.
    With heated phosphoric or sulfuric acid it resolves E/Z alternatives for
    direct dehydration of saturated open-chain monoalcohols.
    It also resolves new configurations in direct acid hydration of aryl alkenes.
    For supported acyclic Mg/Li carbonyl additions, malonate attack and cyclic
    enamine acylation it varies the new center only, without choosing a face.
    For LDA then alkyl halide then water it compares enolate faces at the reacting alpha site.
    If substitution and elimination cannot be ranked against each other,
    preferred_elimination reports any within-elimination preference separately.
    preferred_closure compares matched primary halide arms only within ether formation.
    carbonyl_selectivity lists input carbon indices for mild NaBH4 site comparisons.
    A preferred site does not establish a preferred stereoisomer or isolated product.
    Optional product_formula must match a neutral product in each retained group.
    Exclusions are reported separately; formula matches never assign a preference.
    Candidate assessment and assessment_reason distinguish qualitative pathway
    evidence from relative rank. minor_groups lists predicted minor products
    supported by all their modeled paths, without estimating abundance.
    """
    key = _profile_key(reagent, second)
    if temperature is not None:
        if (
            isinstance(temperature, bool)
            or not isinstance(temperature, (int, float))
            or not isfinite(temperature)
            or temperature <= -273.15
        ):
            raise ValueError("Enter temperature in °C above absolute zero.")
    hint = _formula(product_formula)
    m = molecule(substrate)
    partner = molecule(second) if second is not None else None
    assumed_workup = key == "Gilman" and _enone_addition._acceptor(m) is not None
    if assumed_workup:
        key = _enone_addition._CU
    from . import _role_engine
    profile = (_Profile("", key, "Follow the isolated intermediates in order.",
                        "Each operation must have a compatible site and pass an independent graph check.",
                        (), "") if key in {_role_engine._KEY, _metal_sequence._KEY} else _profiles[key])
    notes = [profile.limits]
    if key == "CH3COCl/AlCl3" and _normalize(reagent) == _normalize("Friedel-Crafts acetylation"):
        notes.append("Assuming acetyl chloride and AlCl3 followed by hydrolytic workup.")
    if assumed_workup:
        notes.append("Acid workup was not specified. The neutral ketone assumes later protonation.")
    from ._medium import _medium
    context = _medium(str(solvent))
    medium = _normalize(context.solvent)
    features = [_features(m)] + ([_features(partner)] if partner is not None else [])
    carbonyl_plan = _carbonyl_plan(m, features[0], key, medium, temperature)
    _mixed_prediction._mild_plan(m, features[0], carbonyl_plan, medium, temperature)
    medium_blocks = context.exclusions(key, _organometals)
    blocks, cautions = _compatibility(key, medium, features)
    blocks.extend(medium_blocks)
    blocks.extend(_mixed_prediction._conflicts(m, key, features[0], medium))
    water = medium in {"water", "h2o", "aqueous"}
    if key == "KMnO4/heat" and temperature is not None and temperature <= 25:
        blocks.append("A cold or room-temperature entry conflicts with the hot oxidation profile.")
    if key == "NaNO2/HCl" and (temperature is not None and not 0 <= temperature <= 5
                              or medium and not water):
        blocks.append("This model only reports the cold aqueous diazonium intermediate; "
                      "warming can lead to nitrogen loss and capture.")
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
    special = None
    if medium_blocks:
        special = []
    elif key in _reagent466._NET:
        special = _reagent466._net(m, key, medium, temperature, notes, enumerate_faces)
    elif key in _reagent466._CAPTURE:
        special = _reagent466._acyl(m, partner, key, medium, notes)
    elif key == _aluminate_event._KEY:
        special = _aluminate_event._predict(m, medium, temperature, notes)
    elif key in {_carbonyl_tautomer._KEY, _carbonyl_tautomer._ENOL}:
        special = _carbonyl_tautomer._predict(m, medium, temperature, notes, key)
    elif key == _enamine_acylation._KEY:
        special = _enamine_acylation._predict(m, partner, medium, temperature, notes, enumerate_faces)
    elif key == _diester_closure._KEY:
        special = _diester_closure._predict(m, medium, temperature, notes)
    elif key in _carbonyl_donors._KEYS:
        special = _carbonyl_donors._predict(m, partner, key, medium, temperature, notes, enumerate_faces)
    elif key in _ionic_event._DONORS and (event := _ionic_event._predict(
            m, key, medium, temperature, notes, enumerate_faces)) is not None:
        special = event
    elif key == "Grignard" and (scope := _grignard_scope._scope(m, partner, medium)):
        # A simple amide's N-H is the actual proton-transfer substrate.
        # The scope check separately excludes other acidic sites and wet solvents.
        blocks, cautions = [], []
        special = _grignard_scope._predict(m, partner, scope, notes)
    elif blocks:
        special = []
    elif key == _alkylate_reduce._KEY:
        special = _alkylate_reduce._predict(m, partner, medium, temperature, notes, enumerate_faces)
    elif key in {"NaOEt", "HCl", "HBr", "H2O/H+"} and (
            opening := _terminal_opening(m, key, medium, notes)) is not None:
        special = opening
        halide = False
    elif key == _diene_exchange._KEY:
        special = _diene_exchange._predict(m, medium, temperature, notes)
    elif key == "Diels-Alder":
        from ._pericyclic_selectivity import _alkyne_partner
        special = _alkyne_partner(m, partner, notes)
    elif key in _substitution_sites._DONOR and (substitution := _substitution_sites._predict(
            m, key, medium, temperature, enumerate_faces, notes)) is not None:
        special = substitution
    elif key == "NH2NH2/KOH/heat":
        special = _hot_deoxygenation(m, medium, temperature, notes)
    elif key == _role_engine._KEY:
        special = _role_engine._predict(m, reagent, medium, temperature, notes)
    elif key == _metal_sequence._KEY:
        special = _metal_sequence._predict(m, reagent, medium, temperature, notes, enumerate_faces)
    elif key in {*_alcohol_shift._HALIDES, _alcohol_shift._CAT} and (shifted_alcohol := _alcohol_shift._predict(
            m, key, medium, temperature, shift_notes := [])) is not None:
        notes[:] = shift_notes
        special = shifted_alcohol
    elif key in {"Cl2", "Br2", "BH3", _alkyne_addition._TERMINAL} and (
            alkyne := _alkyne_addition._predict(m, key, medium, alkyne_notes := [])) is not None:
        notes[:] = alkyne_notes
        special = alkyne
    elif key in {_enone_addition._CU, _enone_addition._AMINE}:
        special = _enone_addition._predict(m, partner, key, medium, notes)
    elif (exchange := _acyl_exchange._predict(m, key, medium, temperature, partner, notes)) is not None:
        special = exchange
        halide = False
    elif key == _acyl_exchange._HOT:
        special = []
    elif key == _ester_enolate._KEY:
        special = _ester_enolate._predict(m, medium, temperature, notes)
    elif key == _ketal_cleavage._KEY:
        special = _ketal_cleavage._predict(m, medium, temperature, notes)
    elif key == "Na2CO3":
        special = _halohydrin._predict(m, medium, notes)
    elif key == _carbonate_alkylation._KEY:
        special = _carbonate_alkylation._predict(m, medium, temperature, notes)
    elif key == _chromic_oxidation._KEY:
        special = _chromic_oxidation._predict(m, medium, temperature, notes)
    elif key == "HgSO4/H2SO4/H2O":
        from ._mercury_flow import _sulfate_rows
        special = _sulfate_rows(m, medium, notes)
    elif key in _cyanide_stages._KEYS:
        special = _cyanide_stages._predict(m, key, medium, temperature, notes)
    elif key in _iminium_closure._KEYS:
        special = _iminium_closure._predict(m, key, medium, temperature, notes)
    elif key == _carbon_transfer._KEY:
        special = _carbon_transfer._predict(m, partner, medium, temperature, notes)
    elif key == _carbon_transfer._PREPARE:
        special = _carbon_transfer._prepare(m, medium, temperature, notes)
    elif key == _ylide_transfer._STAGED:
        special = _ylide_transfer._staged(m, partner, medium, temperature, notes)
    elif key == _ylide_transfer._KEY:
        special = _ylide_transfer._predict(m, partner, medium, temperature, notes)
    elif key in _organometal_stages._NAMES:
        special = _organometal_stages._predict(m, partner, key, medium, notes)
    elif key == _aryl_sequence._KEY:
        special = _aryl_sequence._predict(m, medium, temperature, notes)
    elif key in _condensation_partners._NAMES:
        special = _condensation_partners._predict(m, partner, key, medium, notes)
    elif key == _exhaustive_hydride._KEY:
        special = _exhaustive_hydride._predict(m, medium, temperature, notes)
    elif key == _heck._KEY:
        special = _heck._predict(m, partner, medium, temperature, notes)
    elif key in _base_equilibria._KEYS:
        special = _base_equilibria._predict(m, key, medium, temperature, notes)
    elif key == _dipolar_capture._KEY:
        special = _dipolar_capture._predict(m, partner, notes)
    elif key == _nitrone._KEY:
        special = _nitrone._predict(m, partner, medium, temperature, notes)
    elif key in _thermal_roles._KEYS:
        special = _thermal_roles._predict(m, key, medium, temperature, notes)
    elif key == _imine_ring._KEY:
        special = _imine_ring._predict(m, medium, temperature, notes)
    elif key == _dehydration_sites._KEY:
        special = _dehydration_sites._predict(m, medium, temperature, notes)
    elif key == _epoxy_sequence._KEY:
        special = _epoxy_sequence._predict(m, medium, temperature, notes)
    elif key == _tethered_acylation._KEY:
        special = _tethered_acylation._predict(m, medium, temperature, notes)
    elif key == "NBS/hv":
        from ._radical_capture import _predict as brominate
        special = brominate(m, enumerate_faces, notes)
    elif key == _anion_closure._KEY:
        special = _anion_closure._predict(m, medium, temperature, notes)
    elif key == _ketal_workup._KEY:
        special = _ketal_workup._predict(m, partner, medium, temperature, notes)
    elif key in _carbonyl_roles._KEYS:
        special = _carbonyl_roles._predict(m, partner, key, medium, temperature, notes)
    elif key in _aryne._KEYS:
        special = _aryne._predict(m, key, medium, temperature, notes)
    elif key in _ionic_carbon._KEYS:
        special = _ionic_carbon._predict(m, key, medium, temperature, notes)
    elif key in _internal_capture._KEYS:
        special = _internal_capture._predict(m, key, medium, temperature, notes)
    elif key in _nitrogen_stages._KEYS:
        special = _nitrogen_stages._predict(m, key, medium, temperature, notes)
    elif key in _proton_sites._KEYS:
        special = _proton_sites._predict(m, key, medium, temperature, notes)
    elif key in _acid_endpoints._KEYS:
        special = _acid_endpoints._predict(m, key, medium, temperature, notes)
    elif key in _carbon_substitution._KEYS:
        special = _carbon_substitution._predict(m, partner, key, medium, temperature, notes)
    elif key in _condition_products._KEYS:
        if key == _condition_products._NITRILE and temperature is not None and temperature <= 25:
            raise ValueError("Conflicting temperature labels: nitrile hydrolysis requires heating.")
        if key == _condition_products._DIAZO and temperature is not None and temperature <= 5:
            notes.append("Cold diazonium solution: warming for hydrolysis was not established.")
            special = []
        else:
            special = _condition_products._predict(m, key, medium, notes)
    elif key == _diol_migration._KEY:
        special = _diol_migration._predict(m, medium, temperature, notes)
    elif key == _cope_elimination._KEY:
        special = _cope_elimination._predict(m, medium, temperature, notes)
    elif key in {_ring_conditions._BROMINE, _ring_conditions._DIENONE}:
        special = _ring_conditions._predict(m, key, temperature, notes)
    elif key == _onium_elimination._KEY:
        special = _onium_elimination._predict(m, medium, temperature, notes)
    elif key == _williamson._KEY:
        special = _williamson._predict(m, partner, medium, notes)
    elif key in _haloform._KEYS:
        special = _haloform._predict(m, key, medium, notes)
    elif key in _metal_additions._KEYS:
        special = _metal_additions._predict(m, key, medium, partner, notes)
    elif key in _metathesis._KEYS:
        special = _metathesis._predict(m, key, medium, temperature, notes)
    elif key == _fetizon._KEY:
        special = _fetizon._predict(m, medium, temperature, notes)
    elif key in _selective._KEYS:
        special = _selective._predict(m, key, medium, temperature, notes)
    elif key == "H2/Pd-C (excess)" and (cbz := _selective._cbz(m, medium, notes, excess=True)):
        special = cbz
    elif key == "DCl":
        special = _ion_pairs._diene(m, medium, notes)
    elif key == "HOAc":
        special = _ion_pairs._acetolysis(m, medium, notes)
    elif key in {"MeOH", "EtOH", "H2O", _tertiary_capture._HOT} and (
            capture := _tertiary_capture._predict(m, key, medium, temperature, notes)) is not None:
        special = capture
    elif key in _cyclic_aldol._KEYS:
        special = _cyclic_aldol._predict(m, key, medium, notes)
    elif key in _self_aldol._KEYS:
        special = _self_aldol._predict(m, key, medium, temperature, notes)
    elif key in {"KH", "NaH"}:
        special = _carbon_acid._deprotonate(m, medium, notes)
    elif key == "KF":
        special = _allylic._predict(m, medium, notes)
    elif key in _ether_cleavage._ACIDS and (
            ethers := _ether_cleavage._predict(m, key, medium, notes)) is not None:
        special = ethers
    elif key in {"HI", "TFA"}:
        special = []
    elif key == "HBr" and (benzyl := _tether._benzyl(m, medium, temperature)):
        special = [benzyl]
        notes = ["The replay illustrates direct displacement, not a measured reaction order."]
    elif key == "RLi" and (cascade := _tether._closures(m, key, partner, medium, notes)):
        special = cascade
    elif key in {"MeOH", "EtOH", "KI", "NaI", "NaBr"} and m.HasSubstructMatch(_polar_prediction._SULFONATE):
        special = _polar_prediction._sulfonate_paths(m, key, medium, notes)
    elif key == "KI" and m.HasSubstructMatch(Chem.MolFromSmarts("[CX4][Cl,Br,I]")):
        special = _polar_prediction._from_search(m, "NaI", medium, notes, partner, temperature)
    elif key == "AgNO3":
        special = _competition._predict(m, key, medium, notes)
    elif key in {_VINYL_WORKUP, _VINYL_EXCESS}:
        special = _vinyl_halide(m, medium, notes, key) or []
    elif key == "NaNH2" and (vinyl := _vinyl_halide(m, medium, notes, key)) is not None:
        special = vinyl
    elif key == "NaNH2" and (allylic := _competition._predict(m, key, medium, notes)):
        special = allylic
    elif key == "NaNH2" and (eliminations := _halo_ketone(m, medium, notes)) is not None:
        special = eliminations
    elif key == _polar_prediction._SHIFT:
        special = _polar_prediction._rearrange(m, medium, temperature, notes)
    elif key in _polar_prediction._NEW or key == _polar_prediction._ACYL:
        prior_notes = len(notes)
        special = _polar_prediction._from_search(m, key, medium, notes, partner, temperature)
        if key == _polar_prediction._ACYL and not special and m.HasSubstructMatch(
                Chem.MolFromSmarts("[#6]C(=O)Cl")):
            search_notes = len(notes)
            special = _reagent466._acyl(m, partner, key, medium, notes)
            if special:
                del notes[prior_notes:search_notes]
        if key == "NaNH2" and special is None:
            special = _haloalcohol(m, medium, notes)
    elif key == _pair_paths._PAIR:
        special = _pair_paths._pair_paths(m, partner, medium, temperature, notes)
    elif key == _excess._QUENCH:
        special = _excess._acid_quench(m, partner, medium, notes)
    elif key == _excess._ALPHA_BR:
        special = _excess._alpha_bromination(m, medium, notes)
    elif key in _repeated._ALKYL:
        special = _repeated._alkylate(m, key, medium, notes)
    elif key in _repeated._CLAISEN or key in {"NaOMe", "NaOEt"}:
        special = _repeated._claisen(m, key, medium, notes)
        if special is not None:
            halide = False
            if key not in _repeated._CLAISEN:
                profile = _profiles[key + " then H3O+"]
                notes[0] = profile.limits
    elif (key == "NaBH4 (excess)" and carbonyl_plan and carbonyl_plan["supported"]
          and len(carbonyl_plan["preferred_sites"]) == 1):
        profile = _profiles["NaBH4"]
    elif key in {"MeOH/H+", "EtOH/H+"} and _polar_prediction._ether_scope(m):
        notes.remove(profile.limits)
        special = _polar_prediction._ethers(m, key, medium, temperature, notes, enumerate_faces)
    elif key in {"MeOH/H+", "EtOH/H+"} and (ring := m.GetSubstructMatch(Chem.MolFromSmarts("C1CO1"))):
        special = _acid_epoxide(m, ring, key, medium, notes)
    elif key in {"H+ (cat)", "MeOH/H+", "EtOH/H+"} and water:
        notes.append("Added water opposes this condensation; no conversion assumed.")
        special = []
    elif key == _LDA and medium not in {"", "thf", "drythf", "ether", "dryether", "diethylether"}:
        notes.append("Use dry ether or THF. Water is added only after alkylation.")
        special = []
    elif key in _excess._ALL or key in _excess._HX:
        special = _excess._exhaustive(key, m, medium, enumerate_faces, notes, carbonyl_plan)
    elif key == "D2/Pd-C":
        special = _deuterate(m, notes)
    elif key == "O3/Me2S":
        special = _cleave_all(m, notes)
    elif key == "NaOH":
        special = _hydroxide(m, medium, notes)
    elif key in {"NaCl", "MeOH", "EtOH"}:
        special = _ring_capture(m, key, medium, notes, enumerate_faces=enumerate_faces)
    else:
        special = _additional_paths._special(key, m, medium, temperature, notes, partner,
                                             enumerate_faces=enumerate_faces)
        if key == "SOCl2/pyridine" and not special:
            special = _reagent466._chlorination(m, medium)
    from ._pericyclic_selectivity import _blocked_enyne
    blocked_enyne = (key == "Diels-Alder" and not blocks and not hint
                     and _blocked_enyne(m, partner, medium, temperature))
    if blocked_enyne:
        branches = []
        notes.remove(profile.limits)
        notes.append("No ordinary [4+2] reaction expected under mild conditions. The alkyne "
                     "keeps the four-atom component linear at one end and closure would require "
                     "a strained six-membered cyclic allene. Forcing conditions are outside this comparison.")
    elif special is not None:
        branches = []
    elif not _exam_rx._in_scope(key, m, partner):
        notes.append("The substrate or partner falls outside the stated reaction scope.")
        branches = []
    elif key == "9-BBN/H2O2":
        from ._reactivity import _isolated_terminal_alkene
        branches = []
        if medium not in {"", "thf", "drythf", "ether", "dryether"}:
            notes.append("Use dry THF or ether for hydroboration; aqueous peroxide belongs in the later stage.")
        else:
            template = ("terminal alkene hydroboration" if _isolated_terminal_alkene(m)
                        else "terminal alkyne hydroboration")
            branches = [(template, template, 0)]
    elif key == "NaOH then HCl":
        cyclic = m.HasSubstructMatch(Chem.MolFromSmarts("C(=O)@[N,O]"))
        branches = [(rx, rx, 0) for rx in profile.templates if rx.startswith("lact") == cyclic]
        if medium and not water:
            notes.append("This hydrolysis assumes aqueous hydroxide before acid workup.")
            branches = []
        elif not cyclic:
            notes.append("Separate the acid from the other fragment and dry it before an acid chloride step.")
    elif key == "Baeyer-Villiger" and m.HasSubstructMatch(Chem.MolFromSmarts("[CH]=O")):
        notes.append("For aldehyde candidates use reaction_outcomes; this replay requires a ketone.")
        branches = []
    elif _aqueous_ring_capture(m, key, medium):
        # Symmetric, unsubstituted small cycloalkenes only: no site or shift competition.
        halogenation = "HCl addition" if key == "HCl" else "alkene hydrohalogenation"
        branches = [(rx, "polar addition", 0) for rx in (halogenation, "alkene hydration")]
        notes.append("Water and halide can trap the same cation. Concentration and reversibility "
                     "are unresolved. Neither route adds OH and halogen together.")
    elif (key in {"NaOH/H2O (excess)", "NaOH/H2O then H3O+"}
          or (key == "NaOH" and water and m.HasSubstructMatch(_exam_rx._ESTER))):
        branches = []
        halide = False
        acidified = key == "NaOH/H2O then H3O+"
        profile = _profiles[key if acidified else "NaOH/H2O (excess)"]
        notes = [profile.limits]
        if not medium or water:
            hydrolysis = _exam_rx._hydrolysis_row(m, acidified=acidified)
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
    elif key == "primary amine/H+" and not partner.HasSubstructMatch(Chem.MolFromSmarts(_PRIMARY_AMINE_SITE)):
        notes.append("Requires a free primary alkylamine or arylamine. An amide or urea nitrogen cannot serve as that site.")
        branches = []
    elif key == "secondary amine/H+" and partner.HasSubstructMatch(
            Chem.MolFromSmarts("[N]-[C,S,P](=[O,S,N])")):
        notes.append("Acylated or related deactivated nitrogen partners are outside the amine model.")
        branches = []
    elif key == "Me2Cu(CN)Li2":
        branches = []
        if (medium in {"", "ether", "thf", "diethylether"} and len(Chem.GetMolFrags(m)) == 1
                and m.GetRingInfo().NumRings() == 1
                and m.HasSubstructMatch(Chem.MolFromSmarts("[O;X2]1[CX4][CX4]1"))
                and sum(a.GetAtomicNum() == 8 for a in m.GetAtoms()) == 1
                and all(a.GetAtomicNum() in (6, 8) and not a.GetFormalCharge()
                        and not a.GetNumRadicalElectrons() and not a.GetIsotope() for a in m.GetAtoms())
                and all(b.GetBondType() == Chem.BondType.SINGLE for b in m.GetBonds())):
            branches = [(profile.templates[0], profile.family, 0)]
    elif key in {"NaOMe", "Gilman"} and m.HasSubstructMatch(Chem.MolFromSmarts("[CH2]1CO1")):
        from .planning import _symmetric_dialkylcuprate
        halide = False
        branches = []
        notes = ["Backside attack at the less hindered terminal carbon; protonation at workup."]
        if (len(Chem.GetMolFrags(m)) == 1 and sum(a.GetAtomicNum() == 8 for a in m.GetAtoms()) == 1
                and all(a.GetAtomicNum() in (6, 8) and not a.GetFormalCharge() for a in m.GetAtoms())
                and (key == "NaOMe" or _symmetric_dialkylcuprate(partner))):
            branches = [(profile.templates[-1], "epoxide opening", 0)]
        else:
            notes.append("Requires a simple monoepoxide and, for Gilman, a symmetric dialkylcuprate.")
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
        if key == "Br2" and _conjugated_capture._remote_possible(m, medium):
            branches.append((_conjugated_capture._REMOTE, "1,4 addition", 0))
            notes.append("One equivalent: compare local anti addition with remote allylic capture. "
                         "The open ion pair is a formal representation, not a measured intermediate.")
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
    elif key == "CO2/H3O+":
        branches = [(profile.templates[int(partner is not None)], profile.family, 0)]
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
            (rx, profile.family, int(bool(key == "NaBH4" and "aldehyde" in rx
                                         and carbonyl_plan and carbonyl_plan["preferred_sites"])))
            for rx in profile.templates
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
    rows = special or []
    if key == "OsO4 then H+" and not blocks:
        from ._diol_trap import _predict as trap_diol
        rows.extend(trap_diol(m, medium, temperature, notes, enumerate_faces))
    if key == "NaOH" and not blocks:
        rows.extend(_tether._closures(m, key, partner, medium, notes))
    if key == "H2/Pd-C" and not blocks:
        rows.extend(_selective._cbz(m, medium, notes))
    if key == "HBr" and not blocks:
        rows.extend(_competition._predict(m, key, medium, notes))
    if key == "KMnO4/heat" and not blocks and (water or not medium):
        rows.extend(_permanganate(m, notes))
    notes.extend(blocks + cautions)
    if key in _exam_rx._WORKUPS and not blocks:
        rows = _exam_rx._workup_rows(key, m, medium, notes)
        if key == "Hg(OAc)2 then NaBH4" and not rows:
            rows = _aryl_hydration(m, medium)
    if key == "NaOAc" and not blocks and (loss := _conjugated_capture._acetate_loss(m, medium, notes)):
        rows.append(loss)
    if rows:
        from rdkit.Chem.rdMolDescriptors import CalcMolFormula
        for row in rows:
            row["formula"] = tuple(CalcMolFormula(Chem.MolFromSmiles(s), separateIsotopes=True)
                                   for s in row["products"])
    if hydrolysis:
        hydrolysis["formula"] = tuple(verify_smiles(s)["formula"] for s in hydrolysis["products"])
        rows.append(hydrolysis)
    incomplete = False
    shift_risk = False
    for rx, mechanism, priority in branches:
        if rx in _S_OXYGENS:
            if not any(a.GetAtomicNum() == 16 for a in m.GetAtoms()):
                continue
            mechanism = "sulfur oxidation"
        if rx == "epoxide reduction":
            from ._reactivity import _remote_spectators
            rings = m.GetSubstructMatches(Chem.MolFromSmarts("[CH2]1[CH,C;!H2][OX2]1"))
            if (len(rings) != 1 or len(Chem.GetMolFrags(m)) != 1 or partner is not None
                    or medium not in {"", "dryether", "ether", "drythf", "thf", "diethylether"}
                    or any(a.GetIsotope() for a in m.GetAtoms())
                    or any(not b.GetIsAromatic() and b.GetBondType() != Chem.BondType.SINGLE for b in m.GetBonds())
                    or not _remote_spectators(m, rings[0][0], (rings[0][2],))):
                continue
            mechanism = "epoxide opening"
        if rx in {"halide to propyl ether", "halide to chloride"}:
            for row in _displace(m, key == "NaCl"):
                row.update(priority=priority, formula=tuple(verify_smiles(s)["formula"] for s in row["products"]))
                rows.append(row)
            continue
        if rx == "alkene hydration with hydride shift" and not (
            (water or not medium) and _single_branch_alkene(m)
        ):
            continue
        if rx.endswith("Birch reduction") or rx in ("enone conjugate hydride reduction",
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
        if rx == "aromatic bromination" and key == "Br2/FeBr3" and m.HasSubstructMatch(
                Chem.MolFromSmarts("o1cccc1")):
            notes.append("The furan ring is Lewis acid sensitive. Do not assume FeBr3 compatibility.")
            continue
        # E1 reuses the connectivity rule but cannot inherit an E2 constraint.
        # For E2 the profile checks chairs and mapped anti geometry below.
        report = sequence or _reaction_outcomes(
            m, rx, partner, explain=True, apply_anti=False, single_event_profile=True,
            bulky_base=profile.family == "bulky base" and rx in {_E2, _SULFONATE_E2},
            enumerate_faces=enumerate_faces)
        irrelevant = ((rx.endswith(" secondary alcohol oxidation")
                       and not m.HasSubstructMatch(Chem.MolFromSmarts("[CH;X4][OH]")))
                      or (rx == "Grignard nitrile addition" and "nitrile" not in features[0]))
        if report["blocked"] and not irrelevant:
            notes.extend(report["blocked_reasons"])
        if report.get("conditional_site"):
            notes.append("The competing primary alcohol can also oxidize. Each product assumes only "
                         "one site reacts; selective isolation is not established. Protect the other "
                         "alcohol for a selective route or consider further oxidation.")
        ranked_rows = (
            _second_addition(report, partner) if rx in _ACYL_STEPS else report["ranked_outcomes"]
        )
        incomplete |= bool(report["hit_match_cap"] or report["invalid_outcomes"])
        allylic_sites = set()
        if (key == "Br2/hv" and rx == "radical bromination" and not medium and temperature is None
                and _hydrocarbon(m) and sum(b.GetBondType() != Chem.BondType.SINGLE for b in m.GetBonds()) == 1):
            allylic_sites = {i for i, _, _ in m.GetSubstructMatches(Chem.MolFromSmarts("[CX4;!H0]-C=C"))}
            notes.append("Br2 can also add across C=C. This radical substitution comparison "
                         "does not rank addition or model allylic transposition.")
        for row in ranked_rows:
            if row.get("replay_only") and (rx == "Diels-Alder" or rx in _S_OXYGENS):
                continue
            trace = row["why"]["changes"]
            if rx == "epoxide reduction" and trace["template_sites"][1][1] != rings[0][0]:
                continue
            if key == "Beckmann":
                nitrogen = m.GetAtomWithIdx(trace["template_sites"][3][1])
                if not any(a.GetAtomicNum() == 8 and a.GetTotalNumHs() == 1 for a in nitrogen.GetNeighbors()):
                    notes.append("This acid activation sequence requires a free oxime OH.")
                    continue
            if key == "Me2Cu(CN)Li2":
                attacked, retained = (m.GetAtomWithIdx(trace["template_sites"][i][1]) for i in (1, 2))
                if attacked.GetDegree() >= retained.GetDegree():
                    continue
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
            if allylic_sites:
                within = int(trace["template_sites"][1][1] in allylic_sites)
                reason = ("Within direct radical substitution, abstraction of an allylic H gives "
                          "a resonance-stabilized radical. No order among allylic sites.")
            if key == _LDA:
                within = 0
                reason = "Alpha sites and faces are alternatives; no kinetic or equilibrium ratio assigned."
                if enumerate_faces:
                    center = trace["product_origins"][0].index(trace["template_sites"][1])
                    if any(site.centeredOn == center and site.type == Chem.StereoType.Atom_Tetrahedral
                           and site.specified == Chem.StereoSpecified.Unspecified
                           for site in Chem.FindPotentialStereo(Chem.MolFromSmiles(products[0]))):
                        continue  # Do not count the connectivity preview as an additional isomer.
            if key in {"Curtius", "Beckmann", "Baeyer-Villiger"}:
                migrating = trace["template_sites"][4 if key == "Baeyer-Villiger" else 1][1]
                stereo = (f"Migration of C[{migrating}] with spatial retention; CIP labels may change. "
                          + (stereo or "")).strip()
                reason = profile.reasoning
                # The generic migratory aptitude score cannot assess the
                # antiperiplanar alignment of a specific peroxide conformer.
                within = 0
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
            if key in {"Furan [4+2]", "Diels-Alder"}:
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
                mechanism == "polar addition" and rx in _DIRECT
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
                if key == "NaOH" and any(
                        n.GetAtomicNum() == 6 and n.GetHybridization() == Chem.HybridizationType.SP2
                        and any(b.GetBondType() == Chem.BondType.DOUBLE for b in n.GetBonds())
                        for n in m.GetAtomWithIdx(sites[1][1]).GetNeighbors()):
                    within += 5
                    reason += " The new double bond gains conjugation."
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
            if carbonyl_plan and "aldehyde" in rx:
                reason += " " + carbonyl_plan["reason"]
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
            elif (key == "H2O/H+" and water and rx in {"cyclic acetal deprotection", "cyclic ketal deprotection"}
                  and not any(a.GetIsotope() for a in m.GetAtoms())
                  and any(ring[0] == sites[2 if rx == "cyclic ketal deprotection" else 1][1]
                          for ring in m.GetSubstructMatches(Chem.MolFromSmarts("[CX4]1[OX2][CH2][CH2][OX2]1")))):
                products = (*products, "OCCO")
                changes.update(net_inputs="O.[OH3+]", coproducts=("[OH3+]",))
                checks = [verify_smiles(s) for s in products]
                trace = dict(trace, product_origins=[])
                reason = "Aqueous cleavage releases ethylene glycol and restores the carbonyl."
                notes.append(reason)
            elif key == "H2O/H+" and rx in {"dimethyl acetal hydrolysis", "diethyl acetal hydrolysis"} and not any(
                    a.GetIsotope() for a in m.GetAtoms()):
                alcohol, label = ("CO", "methanol") if rx.startswith("dimethyl") else ("CCO", "ethanol")
                if water:
                    products = (*products, alcohol, alcohol)
                changes.update(net_inputs="O.[OH3+]", coproducts=("[OH3+]",) if water else (alcohol, alcohol, "[OH3+]"))
                checks = [verify_smiles(s) for s in products]
                trace = dict(trace, product_origins=[])
                reason = f"Water supplies the carbonyl oxygen. Both alkoxy groups leave as {label}."
                notes.append(reason)
            elif key in {"MeOH/H+", "EtOH/H+"}:
                if rx in _acyl_exchange._FISCHER:
                    products, changes = _acyl_exchange._fischer(m, rx, sites)
                    checks = [verify_smiles(products[0])]
                    trace = dict(trace, product_origins=[])
                    reason = ("Fischer esterification is reversible. The alcohol supplies the ester "
                              "oxygen; the acid OH leaves as water. Hydronium models the acid shuttle.")
                    notes.append(reason)
                else:
                    alcohol = "CO" if key == "MeOH/H+" else "CCO"
                    changes.update(net_inputs=f"{alcohol}.{alcohol}", coproducts=("O",))
            elif mechanism == "alkyne addition" and key == "HBr" and _alkyne_addition._sites(m, key):
                geometry = _alkyne_addition._hbr_geometry(products[0])
                changes.update(vinyl_bromide=geometry, net_inputs="Br", coproducts=())
                notes.append("The vinyl cation is a formal electron-counting step; addition can follow "
                             "a more complex path. The arrows alone do not establish E/Z preference.")
                notes.append(reaction_conditions[rx])
                if geometry:
                    if temperature is not None or medium not in _alkyne_addition._INERT:
                        within = 0
                        stereo = "No geometry preference assigned under the supplied conditions."
                    reason = stereo
                    stereo = geometry + ": incoming H and Br are " + (
                        "opposite." if geometry == "Z" else "on the same side.")
            elif rx == _conjugated_capture._REMOTE:
                reason = "Allylic delocalization allows bromide capture at the remote end as the pi bond shifts."
                stereo = "No remote face or new double-bond geometry assigned."
                changes.update(net_inputs="BrBr", coproducts=())
            elif rx == "PBr3 alcohol substitution":
                carbon = m.GetAtomWithIdx(sites[1][1])
                oxygens = [a for a in carbon.GetNeighbors() if a.GetAtomicNum() == 8 and a.GetTotalNumHs() == 1]
                if len(oxygens) != 1:
                    notes.append("A unique alcohol oxygen is required at the reacting carbon.")
                    continue
                sites = {**sites, 2: (0, oxygens[0].GetIdx())}
                isotope = oxygens[0].GetIsotope()
                hydroxyl = f"[{isotope}OH]" if isotope else "O"
                changes.update(net_inputs="P(Br)(Br)Br", coproducts=(hydroxyl + "P(Br)Br",))
            elif key == "H2O/H+" and rx == "epoxide hydrolysis":
                from ._acid_epoxide import _hydrolysis
                changes.update(_hydrolysis(m, sites, medium, products))
            elif rx == "epoxide reduction":
                changes.update(net_inputs="[AlH4-].O", coproducts=("[AlH3]", "[OH-]"))
                reason = ("Backside hydride delivery at the less hindered terminal CH2 releases ring strain. "
                          "Water protonates the retained alkoxide in a separate workup.")
                stereo = "The attacked CH2 becomes CH3. The other ring carbon retains its spatial configuration."
                notes.append(reason + " Only the terminal attack pathway is modeled.")
            elif key == "9-BBN/H2O2" and rx == "terminal alkene hydroboration":
                stereo = "Syn H and B addition; oxidation replaces B with O with retention."
            elif mechanism != profile.family and not halide and mechanism != "E1":
                notes.append(reaction_conditions[rx])
            if allylic_sites:
                changes["allylic_abstraction"] = trace["template_sites"][1][1] in allylic_sites
            if key == "Br2/hv" and _hydrocarbon(m):
                changes.update(net_inputs="[Br].BrBr", coproducts=("Br", "[Br]"))
            if (key == "secondary amine/H+" and rx == "enamine formation"
                    and sites.get(4, (None,))[0] == 1
                    and not any(a.GetIsotope() for mol in (m, partner) for a in mol.GetAtoms())):
                changes.update(net_inputs="[OH3+]", coproducts=("O", "[OH3+]"))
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
            if enumerate_faces and rx in {"Grignard addition", "organolithium addition"} and not sequence:
                if pair := _carbonyl_donors._metal_faces(m, partner, candidate):
                    rows.extend(pair)
                    continue
            if rx == "NaBH4 ketone reduction" and not face:
                from ._chair_reduction import _chair_candidates
                chairs = _chair_candidates(m, candidate, medium, temperature, notes,
                                           compare_relative=bool(enumerate_faces and carbonyl_plan
                                                                 and carbonyl_plan["supported"]))
                if chairs:
                    rows.extend(chairs)
                    continue
            if local:
                variants = local
                description = ("Br addition and hydrogen abstraction are separate steps. Compare both faces."
                               if key == "HBr/ROOR" else "The two starting configurations fix the alkene geometry.")
            elif rx in {"alkene hydrogenation", "alkene cyclopropanation"}:
                variants = _syn_products(m, products[0], trace, 1 if rx == "alkene hydrogenation" else 6)
                description = ("Syn addition from either face gives the same stereoisomer."
                               if len(variants) == 1 else "Both faces are candidates for syn addition.")
            else:
                variants = _new_stereo(rx, products, trace, key, m, enumerate_faces)
                description = ("Both double-bond geometries are candidates."
                               if rx in {"imine formation", "enamine formation"}
                               else "Both configurations at the new stereocenter are candidates.")
                if rx == "alkene hydration" and len(variants) > 2:
                    description = "Stepwise protonation and water capture leave both new centers unrestricted."
            if variants:
                if key in {"HCl", "HBr"}:
                    description = "Halide can attack either face of the planar carbocation."
                    if (rx in _DIRECT_HX
                            and m.GetAtomWithIdx(trace["template_sites"][2][1]).IsInRing()):
                        description = "Protonation at the ring carbon can occur on either face before terminal capture."
                    if not Chem.FindPotentialStereo(m) and len(Chem.FindPotentialStereo(
                            Chem.MolFromSmiles(variants[0]))) == 1:
                        description += (" In an achiral environment the enantiomers of this connectivity "
                                        "are expected in equal amounts. This does not compare different connectivities.")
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
    if key in {"PCC", "Jones"} and {r["template"] for r in rows} == {
            f"{key} primary alcohol oxidation", f"{key} secondary alcohol oxidation"}:
        for row in rows:
            row["changes"]["conditional_site"] = True
            row["selectivity"] = "Conditional single-site oxidation; the other alcohol remains available."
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
    shift_pair = False
    if shift_risk:
        preferred = None
        if (key in {"HCl", "HBr"} and medium in {"chcl3", "ch2cl2", "dcm"} and temperature is None
                and not incomplete and len(Chem.GetMolFrags(m)) == 1
                and not any(a.GetIsotope() for a in m.GetAtoms())):
            shifted = [r for r in rows if r["template"] == f"cyclohexyl {key} addition with hydride shift"]
            if len(shifted) == 1:
                preferred = shifted[0]
        if (temperature is None and not incomplete and _single_branch_alkene(m)
                and m.HasSubstructMatch(Chem.MolFromSmarts("[CH2]=[CH]"))):
            if key in {"HBr", "HCl"} and medium in {"chcl3", "ch2cl2", "dcm"}:
                shifted = [r for r in rows if r["template"] == key + " addition with hydride shift"]
                # Two capture faces of one mapped migration are one pathway.
                shift_pair = enumerate_faces and len(shifted) == 2 and shifted[0]["sites"] == shifted[1]["sites"]
                if len(shifted) == 1 or shift_pair:
                    preferred = shifted[0]
                elif not shifted:
                    preferred = _equivalent_alkyl_shift(m, rows, key)
            elif key == "H2O/H+" and (water or not medium):
                preferred = _equivalent_alkyl_shift(m, rows)
        if preferred is not None:
            shift_risk = False
            migration = preferred["template"].split(" with ")[1]
            comparison = (f"A 1,2 {migration} converts the secondary cation to a "
                          "tertiary cation before capture. Direct capture can compete.")
            for route in shifted if shift_pair else [preferred]:
                route["priority"] = 1
                route["selectivity"] = (route["selectivity"] + " " + comparison).strip()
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
    if key == "H2O/H+" and not blocks and (water or not medium):
        from ._dual_hydrolysis import _complete
        if combined := _complete(m, temperature, notes):
            combined["formula"] = tuple(verify_smiles(s)["formula"] for s in combined["products"])
            rows.append(combined)
        opening = _additional_paths._tethered_acetal(m)
        if opening:
            # The generic cyclic cleavage can find the same bond edits but
            # assumes a separate diol. Keep the single, fully mapped path.
            rows = [r for r in rows if not (
                r["template"] in {"cyclic acetal deprotection", "cyclic ketal deprotection"}
                and r["products"] == opening["products"])]
            opening["formula"] = (verify_smiles(opening["products"][0])["formula"],)
            rows.append(opening)
            notes.append("Both alcohol arms stay attached after acetal hydrolysis. "
                         "Acid may also react with other sites; no relative rates assumed.")
    complete = _excess._complete_hydrogenation(m, notes) if key == "H2/Pd-C" and not blocks else []
    if complete:
        notes.append("H2 amount unspecified: compare single-site products with the fully reduced endpoint. "
                     "Neither partial conversion nor selective stopping is assumed.")
        for r in rows:
            r["selectivity"] = "One site only. " + r["selectivity"]
        for r in complete:
            r["formula"] = (verify_smiles(r["products"][0])["formula"],)
        rows.extend(complete)
    elif any(r["mechanism"] == "Cbz hydrogenolysis" for r in rows):
        if len(rows) > 1:
            notes.append("Compare partial and combined endpoints. The extent of hydrogenation is unresolved.")
    elif (len({r["template"] for r in rows}) > 1 and not halide and special is None
          and not any({"dual_hydrolysis", "diol_trap"}.intersection(r["changes"]) for r in rows)):
        notes.append(
            "Several sites can react. Candidates represent individual events, not exhaustive conversion."
        )
    if not rows and not blocked_enyne:
        notes.append(
            "No supported pathway for this input. This does not establish that no reaction occurs."
        )
    from ._reactivity import _compare_pi_sites
    _compare_pi_sites(m, key, rows, medium, temperature, notes)
    _conjugated_capture._hx_comparison(m, key, medium, temperature, rows, notes)
    competing_effects = _compare_sites(m, key, rows, notes)
    if rows and _mixed_prediction._competition(m, key, features[0], rows, medium, temperature, notes):
        competing_effects = True
    convergent = _conjugated_capture._convergent_capture(m, key, medium, temperature, rows, notes)
    if key == "HCl":
        _conjugated_capture._aryl_priority(m, medium, temperature, rows, notes)
    if carbonyl_plan:
        notes.append(carbonyl_plan["reason"])
        if carbonyl_plan["aldehydes"] and carbonyl_plan["ketones"] and key == "NaBH4":
            competing_effects = not carbonyl_plan["preferred_sites"]
        if "retained_amides" in carbonyl_plan and len(rows) > 1:
            # A site preference does not distinguish faces of that carbonyl.
            competing_effects = True
    if key == "KMnO4/heat" and m.HasSubstructMatch(Chem.MolFromSmarts("C=C")):
        competing_effects = True
        if any(r["template"] == "benzylic oxidation" for r in rows):
            notes.append("Benzylic oxidation can compete with cleavage or continue after it. "
                         "The alternatives do not establish a single major product.")
    if (key == "H2O/H+" and "acetal or ketal" in features[0]
            and m.HasSubstructMatch(Chem.MolFromSmarts("C=C"))):
        competing_effects = True
    if key == "NaOAc" and rows and m.HasSubstructMatch(Chem.MolFromSmarts("C=C-[CX4][Cl,Br,I]")):
        competing_effects = True
        notes.append("Allylic halide: direct acetate displacement is only one possibility. "
                     "Allylic transposition and competing pathways are unresolved; no major product assigned.")
    # Compare scores only inside a template. Different mechanisms use different scales.
    best = {
        rx: max(r["within"] for r in rows if r["template"] == rx) for rx in {r["template"] for r in rows}
    }
    priority = max((r["priority"] for r in rows), default=0)
    for r in rows:
        r["top"] = r["priority"] == priority and r["within"] == best[r["template"]]
        if key == "NH2NH2/KOH/heat" and r["template"] == "Wolff-Kishner reduction":
            r["changes"].update(deoxygenation=True, net_inputs="NN", coproducts=("O", "N#N"))
            r["stereo"] = ("Remote configurations are carried through. An enolizable alpha center "
                           "may epimerize under hot basic conditions.")
    unique = sum(r["top"] for r in rows) == 1
    # A regioselective elimination does not settle the SN/E competition.
    # Keep capture alongside the best alkene, never report an overall winner.
    within_path = (key in {"NaOH", "NaOPr", "NaCl", "MeOH", "EtOH", _pair_paths._PAIR}
                   and (special is not None or halide)
                   and any(r["top"] and r["mechanism"] in {"E1", "E2"} for r in rows)
                   and any(r["top"] and r["mechanism"] in {"SN1", "SN2"} for r in rows)
                   and any(not r["top"] and r["mechanism"] in {"E1", "E2"} for r in rows))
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
    capture_pair = (key == "MeOH" and sum(r["top"] for r in rows) == 2
                    and all("tertiary_capture" in r["changes"] and r["mechanism"] == "SN1"
                            for r in rows if r["top"]))
    evidence = _endpoint_preference._preference(m, partner, key, rows, medium, temperature)
    if (carbonyl_plan and carbonyl_plan["supported"]
            and (carbonyl_plan["retained_esters"] or carbonyl_plan["retained_acetals"]
                 or carbonyl_plan.get("retained_amides") or carbonyl_plan.get("retained_nitriles"))
            and medium in {"meoh", "methanol", "ch3oh", "etoh", "ethanol", "ch3ch2oh"}
            and len(carbonyl_plan["preferred_sites"]) == 1 and rows
            and all(r["top"] and r["template"] in {"NaBH4 ketone reduction", "NaBH4 aldehyde reduction"}
                    for r in rows)):
        group = "aldehyde" if carbonyl_plan["aldehydes"] else "ketone"
        spectator = "protected site" if carbonyl_plan["retained_acetals"] else "resonance-stabilized ester"
        if "retained_amides" in carbonyl_plan:
            spectator = "isolated " + " and ".join(label for label, field in (
                ("amide", "retained_amides"), ("nitrile", "retained_nitriles")) if carbonyl_plan[field])
        evidence = (f"The {group} is favored over the {spectator} under mild conditions. "
                    "This preference concerns connectivity only; no face or diastereomer ratio is assigned.")
    ranked = (
        (bool(evidence) or unique or convergent or diaryl_pair or kinetic_pair or shift_pair or within_path or capture_pair
         or ((len(best) == 1 or solvent_capture) and any(not r["top"] for r in rows)))
        and not incomplete
        and not competing_sites
        and not competing_effects
        and not any(r["changes"].get("conditional_site") for r in rows)
        and not any(r["changes"].get("fused_epoxide") or "terminal_opening" in r["changes"] for r in rows)
        and not shift_risk
        and key not in {"Furan [4+2]", "Diels-Alder", _dipolar_capture._KEY, _nitrone._KEY}
        and key not in _base_equilibria._KEYS
        and key != _alkylate_reduce._KEY
        and key not in _metathesis._KEYS
        and (key not in _exam_rx._CYCLIC_HCL or kinetic_pair)
        and not (water and key in {"HCl", "HBr"})
        and not (key == "DIBAL-H" and temperature is not None and temperature > -50)
    )
    if any(r["template"] in _S_OXYGENS for r in rows):
        ranked = False
        notes.append("Sulfur can also accept oxygen. Individual site changes are shown separately; "
                     "oxidant amount and conditions determine whether oxidation continues to the sulfone. "
                     "No selective isolation or sulfur configuration is inferred.")
    if complete or any("allylic_path" in r["changes"] or r["mechanism"] == "bridged elimination" or
                       r["template"] in {_tether._CLOSE, _tether._CASCADE, _tether._BENZYL} for r in rows):
        ranked = False
    if ranked and evidence:
        if evidence not in notes:
            notes.append(evidence)
    elif len(rows) == 1 and allowed is None and not (halide and key != "H2O"):
        if key == "Jones":
            ranked = ranked and temperature is None and _excess._jones_endpoint(m, rows[0], medium)
        else:
            ranked = ranked and _excess._simple_lactone_endpoint(m, rows[0], medium)
    inventory = Chem.CombineMols(m, partner) if key in {
        "Furan [4+2]", "Diels-Alder", "PBr3 then Mg then carbonyl", "primary amine/H+"
    } else m
    if enumerate_faces and key in {"NaOEt", "NaOMe", "NaOPr", "KOtBu", "NaOtBu", "NaOH", _pair_paths._PAIR}:
        expanded = [v for r in rows for v in _methylene_variants(m, r)]
        if len(expanded) > len(rows):
            notes.append("Both anti alignments are shown. A site preference does not rank E against Z.")
            rows = expanded
            unique = sum(r["top"] for r in rows) == 1
    if any(r["geometry_options"] for r in rows):
        notes.append("geometry_options lists possible E/Z drawings. The product ranking does not rank those geometries.")
    rows, excluded = _review(inventory, rows, hint, key, medium, partner=partner)
    if key in _self_aldol._KEYS or key in _substitution_sites._HOT or key == _diene_exchange._KEY or (
            key == "NaCN" and any("solvent_substitution" in r["changes"] for r in rows)):
        ranked = False
    if key in {"Grignard", "RLi", "Gilman"} and _multiple_acceptors(features):
        ranked = False
    if key in {"NaBH4", "NaBH4 (excess)"} and "acid" in features[0]:
        ranked = False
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
    preferred_elimination = []
    preferred_ring = []
    if key == _ring_conditions._BROMINE:
        if ranked and unique and not hint and rows[0]["within"]:
            preferred_ring = [rows[0]["products"]]
            notes.append(f"Among ring monobromides only, prefer {preferred_ring[0][0]}: "
                         "beta to nitrogen and less crowded where the beta positions differ.")
        ranked = False
    elif key == "HOAc":
        ranked = False
        alkenes = [r for r in rows if r["mechanism"] == "E1"]
        if len(alkenes) > 1 and sum(r["top"] for r in alkenes) == 1:
            preferred_elimination = [r["products"] for r in alkenes if r["top"]]
            notes.append("Within E1 only, the more substituted alkene is preferred.")
    elif rows and "conjugated_enone" in rows[0]["changes"]:
        ranked = False
        preferred_elimination = [r["products"] for r in rows if r["changes"]["conjugated_enone"]]
        notes.append("Within direct elimination, the carbonyl-adjacent H and conjugation support "
                     "the enone. No overall major product assigned.")
    elif within_path and ranked:
        preferred_elimination = list(dict.fromkeys(
            r["products"] for r in rows if r["top"] and r["mechanism"] in {"E1", "E2"}
        ))
        ranked = False
        if preferred_elimination:
            groups = " or ".join(" + ".join(group) for group in preferred_elimination)
            notes.append(f"Ranked within elimination only: {groups}. "
                         "No overall preference over substitution is established.")
    favored_groups = [r["products"] for r in rows if ranked and r["top"]]
    if convergent or key == _alcohol_shift._CAT:
        favored_groups = list(dict.fromkeys(favored_groups))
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
    minor_groups = _minor_groups(rows)
    if show and rows:
        drawings = [
            (Chem.MolFromSmiles(s), f"{i}. " + ("Predicted minor" if r["products"] in minor_groups else r["rank"]))
            for i, r in enumerate(rows, 1)
            for s in r["products"]
        ]
        display(
            Draw.MolsToGridImage(
                [x for x, _ in drawings[:12]], legends=[s for _, s in drawings[:12]], molsPerRow=3
            )
        )
    if (key in {"BH3", "BD3"} and _endpoint_preference._mirror_pair(rows)
            and all(len(row["products"]) == 1 for row in rows)
            and not any(site.type == Chem.StereoType.Atom_Tetrahedral for site in Chem.FindPotentialStereo(m))):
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
        discovered_paths={i: r["_history"] for i, r in enumerate(rows, 1) if "_history" in r},
        reactivity={"features": features, "roles": _roles(key, (
            rows[0]["mechanism"] if rows and "terminal_opening" in rows[0]["changes"] else
            rows[0]["mechanism"] if rows and "alkyne_path" in rows[0]["changes"] else
            "ether cleavage" if rows and "ether_site" in rows[0]["changes"] else
            "vinylic elimination" if rows and "vinyl_elimination" in rows[0]["changes"] else
            "acyl substitution" if rows and "acyl_exchange" in rows[0]["changes"] else
            "benzylic substitution" if special and special[0]["template"] == _tether._BENZYL else
            "epoxide opening and closure" if special and special[0]["template"] == _tether._CASCADE else
            profile.family), medium),
                    "blocked": blocks, "cautions": cautions},
        surface_paths=surface_paths,
        thermal_comparisons=_competition._thermal(m, rows) if key == "AgNO3" else [],
        product_formula=hint,
        excluded=excluded,
        reasoning=(
            "The enyne cannot adopt the diene geometry needed for ordinary thermal cycloaddition."
            if blocked_enyne else
            rows[0]["selectivity"] if rows and {"terminal_opening", "acyl_exchange", "haloform", "vinyl_elimination", "enone_site",
                                               "ether_site", "grignard_scope", "alkyne_path",
                                               "tertiary_capture", "alcohol_shift", "acid_epoxide", "role_plan"} & rows[0]["changes"].keys() else
            "Compare bromide capture and loss of water from the protonated allylic alcohol. "
            "Both ends of the allylic ion can participate." if key == "HBr" and any(
                "allylic_path" in r["changes"] for r in rows) else
            "Amide can donate a lone pair at either allylic end or remove a proton. "
            "An alpha proton beside the ketone enables a conjugated elimination." if key == "NaNH2"
            and any("allylic_path" in r["changes"] for r in rows) else
            "Palladium can cleave the benzyl–oxygen bond in N-Cbz and can also reduce an alkene. "
            "Compare possible extents separately." if any(r["mechanism"] == "Cbz hydrogenolysis" for r in rows) else
            rows[0]["selectivity"] if rows and rows[0]["template"] == _tether._BENZYL else
            "Opening the strained epoxide leaves an alkoxide. Before workup, check whether it "
            "can displace a tethered chloride." if rows and rows[0]["template"] == _tether._CASCADE else
            "Compare external hydroxide attack with internal attack by the alcohol's conjugate base. "
            "Count the oxygen and all carbons along the tether to find the ring size."
            if any(r["template"] == _tether._CLOSE for r in rows) else
            "Alkoxide closure at a primary site is favored by a five- or six-membered tether."
            if rows and rows[0]["template"] == "alkoxide ring closure" else
            "The rigid cage prevents free rotation into the usual anti-periplanar E2 geometry. "
            "A near-syn beta C–H alignment is only a conditional route; the base alone does not prove it."
            if rows and rows[0]["mechanism"] == "bridged elimination" else
            "Ethoxide forms a thiolate. Backside attack closes a sulfide ring with inversion at the attacked carbon."
            if rows and rows[0]["mechanism"] == "intramolecular SN2" else
            "Backside attack opens the epoxide with inversion at the attacked carbon; workup gives an alcohol."
            if epoxide_attack or (rows and rows[0]["mechanism"] == "epoxide opening") else
            "Cyanide adds to the nitro-activated aromatic carbon before halide leaves."
            if key == "NaCN" and not halide else
            "Acid activates the C=N or enamine group. Water addition and amine departure restore a carbonyl."
            if rows and all(r["mechanism"] in {"imine hydrolysis", "enamine hydrolysis"} for r in rows)
            else profile.reasoning
        ),
        notes=list(dict.fromkeys(notes)),
        status=(
            "no reaction" if blocked_enyne else "incomplete"
            if incomplete
            else "no prediction" if not rows else "ranked" if ranked else "unranked"
        ),
        favored=rows[0]["products"] if ranked and (unique or convergent) else None,
        favored_groups=favored_groups,
        minor_groups=minor_groups,
        preferred_elimination=preferred_elimination,
        preferred_ring=preferred_ring,
        preferred_closure=[r["products"] for r in rows if r["template"] == _tether._CLOSE
                           and r["changes"].get("preferred_closure") and not incomplete],
        carbonyl_selectivity=carbonyl_plan,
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
