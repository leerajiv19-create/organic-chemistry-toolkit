"""Qualitative predictions built from reagent profiles and the shared reaction registry."""

from dataclasses import dataclass
import re
from math import isfinite

import pandas as pd
from rdkit import Chem
from rdkit.Chem import Draw
from IPython.display import display

from .core import molecule
from .chmc42 import trans_diaxial
from .planning import _alkene_substitution_score, reaction_outcomes
from .templates import reaction_conditions
from .composition import verify_smiles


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
    group + " Grignard acyl substitution" for group in ("ester", "acid chloride", "anhydride")
)
_profiles = {}


def _add(label, family, reasoning, limits, substrate, *templates):
    key, _, aliases = label.partition("|")
    _profiles[key] = _Profile(aliases, family, reasoning, limits, templates, substrate)


_add(
    "KOtBu|potassium tert-butoxide|tBuOK|potassium t-butoxide",
    "bulky base",
    "Steric crowding penalizes backside attack. An accessible anti beta H favors E2 and often the less substituted alkene.",
    "Methyl halides have no beta H; substitution by tert-butoxide is not modeled.",
    "CC(Br)CC",
    _E2,
    _SULFONATE_E2,
)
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
         f"{solvent} allylic substitution", f"{solvent} allylic transposition", _E2)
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
     "CC=C", "HCl addition", "conjugated diene 1,4 HCl addition")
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
)
_add(
    "HBr/ROOR|HBr + peroxide|HBr peroxide",
    "radical addition",
    "Br radical adds to leave the more substituted carbon radical, which abstracts H from HBr.",
    "Assumes initiation and successful chain propagation; not a general rule for other HX.",
    "CC=C",
    "anti-Markovnikov HBr addition",
)
_add(
    "H2O/H+|acid hydration|H3O+",
    "polar addition",
    "Water can trap a protonated alkene or hydrolyze an acid-sensitive functional group.",
    "Includes a possible 1,2 methyl shift and tethered epoxide opening; no equilibrium estimates.",
    "CC=C",
    "alkene hydration",
    "imine hydrolysis",
    "enamine hydrolysis",
    "epoxide hydrolysis",
    "cyclic acetal deprotection",
    "cyclic ketal deprotection",
    "six-membered acetal deprotection",
    "alkene hydration with methyl shift",
    "5-membered epoxyalkene cyclization",
    "6-membered epoxyalkene cyclization",
)
_add(
    "BH3|hydroboration oxidation|BH3/THF",
    "hydroboration",
    "Boron favors the less hindered carbon. Syn addition and oxidative replacement of B by OH give an alcohol.",
    "Includes oxidative workup. Fully substituted alkenes are outside this model.",
    "CC=C",
    "terminal alkene hydroboration",
    "internal alkene hydroboration",
)
_add(
    "Br2|bromine",
    "halogenation",
    "A bromonium ion is opened from the opposite face by bromide.",
    "Assumes a non-nucleophilic medium unless water is selected. Radical substitution is excluded.",
    "C/C=C/C",
    "bromination",
    "alkene bromohydrin formation",
    "5-membered bromoetherification",
    "6-membered bromoetherification",
)
_add(
    "Cl2|chlorine",
    "halogenation",
    "A bridged halonium intermediate favors anti opening by halide or water.",
    "Alkene model only; excludes radical pathways.",
    "C/C=C/C",
    "alkene chlorination",
    "alkene chlorohydrin formation",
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
    "A cyclic osmate intermediate delivers both C–O bonds to one face.",
    "Assumes hydrolysis; no enantiofacial preference.",
    "C/C=C/C",
    "dihydroxylation",
)
_add(
    "H2/Pd-C|H2 Pd/C|Pd/C",
    "hydrogenation",
    "Surface-bound hydrogen reduces pi bonds.",
    "Connectivity only; hydrogenolysis may compete.",
    "CC=C",
    "alkene hydrogenation",
    "alkyne complete hydrogenation",
)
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
    "Stepwise electron and proton transfer favors opposite-face delivery.",
    "Internal alkynes only; competing aromatic reductions excluded.",
    "CC#CC",
    "dissolving metal reduction",
)
_add(
    "NaBH4|sodium borohydride",
    "hydride addition",
    "Hydride attacks the electrophilic carbonyl carbon. Protonation of the alkoxide gives an alcohol.",
    "Aldehydes are generally more accessible than ketones. Ordinary esters usually survive mild conditions.",
    "CC(=O)C",
    "NaBH4 aldehyde reduction",
    "NaBH4 ketone reduction",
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
    "Supply a charge-separated ylide as second. Geometry model limited to simple aldehydes and monosubstituted ylides.",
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
    "A diorganocuprate transfers one carbon group to an activated acyl center, giving a ketone.",
    "Use a symmetric cuprate anion as second. Acid chlorides and acyclic anhydrides only.",
    "CCC(=O)Cl",
    "acid chloride Gilman acylation",
    "anhydride Gilman acylation",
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
    ("ethylene glycol/H+", "CCC=O", "cyclic acetal protection", "Capture an aldehyde as a five-membered acetal.", "Equilibrium and selectivity are not guaranteed."),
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

_partners = {
    "Grignard": "C[Mg]Br",
    "RLi": "C[Li]",
    "Wittig": "C[CH-][P+](c1ccccc1)(c1ccccc1)c1ccccc1",
    "Gilman": "C[Cu-]C",
}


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


def _wittig(m, partner, group, trace):
    """Only assign geometry across the new double bond, never a pre-existing one."""
    if len(m.GetSubstructMatches(Chem.MolFromSmarts("[CH](=O)[#6]"))) != 1:
        return None
    if partner.HasSubstructMatch(
        Chem.MolFromSmarts("[P+][CH-][C](=O)[#6,O]")
    ) or partner.HasSubstructMatch(Chem.MolFromSmarts("[P+][CH-]C#N")):
        first, why = "E", "conjugating carbonyl or nitrile stabilizes the ylide"
    elif partner.HasSubstructMatch(Chem.MolFromSmarts("[P+][CH-][CX4]")):
        first, why = "Z", "unstabilized alkyl ylide under conventional salt-free conditions"
    else:
        return None
    for k, origins in enumerate(trace["product_origins"]):
        if not all(trace["template_sites"][j] in origins for j in (1, 4)):
            continue
        a, b = [origins.index(trace["template_sites"][j]) for j in (1, 4)]
        mol = Chem.MolFromSmiles(group[k])
        bond = mol.GetBondBetweenAtoms(a, b)
        if bond is None or bond.IsInRing():
            return None
        x, y = bond.GetBeginAtom(), bond.GetEndAtom()
        if any(t.GetDegree() != 2 or t.GetTotalNumHs() != 1 for t in (x, y)):
            return None
        ligands = [
            next(n.GetIdx() for n in t.GetNeighbors() if n.GetIdx() not in (a, b)) for t in (x, y)
        ]
        variants = []
        for label in [first, "Z" if first == "E" else "E"]:
            v = Chem.Mol(mol)
            alkene = v.GetBondWithIdx(bond.GetIdx())
            alkene.SetStereoAtoms(*ligands)
            alkene.SetStereo(Chem.BondStereo.STEREOE if label == "E" else Chem.BondStereo.STEREOZ)
            Chem.SetDoubleBondNeighborDirections(v)
            products = list(group)
            products[k] = Chem.MolToSmiles(v)
            variants.append((tuple(products), f"{label}; {first} tendency: {why}."))
        return variants


def _halide_model(m, key, profile, solvent, temperature, notes):
    sites = m.GetSubstructMatches(Chem.MolFromSmarts("[CX4][Cl,Br,I]"))
    sulfonates = m.GetSubstructMatches(Chem.MolFromSmarts("[CX4]OS(=O)(=O)[#6]"))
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
            return [(profile.templates[2], "SN1 with hydride shift", 0)], None
        if degree != 3:
            notes.append("Requires a tertiary halide or a supported hydride migration.")
            return [], None
        return [(profile.templates[0], "SN1", 0), (_E2, "E1", 0)], None
    bulky = key == "KOtBu"
    weak = profile.family == "nucleophile"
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
                final.append(dict(row, first=trace, intermediate=ketone))
    return final


def predict_reaction(substrate, reagent, solvent="", temperature=None, second=None, show=False):
    """Compare candidates for a reagent profile. Excess Grignard additions include both steps.

    Use reagent_reference() for names and limits. Temperature is °C. Rankings are qualitative,
    not yields. geometry_options illustrates possible elimination geometries without ranking them.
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
            "Supply second only for Grignard, Gilman, RLi or Wittig; see reagent_reference()."
        )
    m = molecule(substrate)
    partner = molecule(second) if second is not None else None
    profile = _profiles[key]
    notes = [profile.limits]
    medium = _normalize(solvent)
    water = medium in {"water", "h2o", "aqueous"}
    allowed = None
    equilibrating = key.endswith(" (thermodynamic)")
    halide = profile.family in {"bulky base", "small base", "nucleophile", "solvolysis"}
    if halide:
        branches, allowed = _halide_model(m, key, profile, medium, temperature, notes)
    elif key in {"Br2", "Cl2"}:
        branches = [(profile.templates[int(water)], "halohydrin" if water else profile.family, 0)]
        branches.extend((rx, "intramolecular bromonium opening", 0) for rx in profile.templates[2:])
        if water:
            notes.append("Water opens the halonium ion from the opposite face.")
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
    if key in {"Grignard", "Gilman", "RLi", "LiAlH4", "DIBAL-H", "KOtBu", "PCC",
               "Mg/ether", "CO2/H3O+", "NaNH2"} and (
        water or medium in {"methanol", "ethanol", "meoh", "etoh"}
    ):
        notes.append("Incompatible reaction medium for this model. Do not enter the workup solvent.")
        branches = []
    if key == "DIBAL-H" and temperature is not None and temperature > -50:
        notes.append("Partial reduction is uncertain outside the cold model; no preference assigned.")
    rows = []
    incomplete = False
    shift_risk = False
    for rx, mechanism, priority in branches:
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
        elif rx in _ACYL_STEPS:
            mechanism = "acyl substitution then Grignard addition"
        elif rx == "tertiary alcohol bromination":
            mechanism = "SN1"
        elif rx == "secondary alcohol bromination":
            mechanism = "alcohol substitution"
        elif rx.endswith("alkyne hydrobromination"):
            mechanism = "alkyne addition"
        report = reaction_outcomes(m, rx, partner, explain=True, bulky_base=key == "KOtBu")
        if report["blocked"]:
            notes.extend(report["blocked_reasons"])
        ranked_rows = (
            _second_addition(report, partner) if rx in _ACYL_STEPS else report["ranked_outcomes"]
        )
        incomplete |= bool(report["hit_match_cap"] or report["invalid_outcomes"])
        candidates = [
            r for r in ranked_rows if allowed is None or rx != _E2 or r["products"][0] in allowed
        ]
        for row in candidates:
            trace = row["why"]["changes"]
            if equilibrating and rx == profile.templates[0]:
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
            group = row["products"]
            variants = (
                _wittig(m, partner, group, trace) if key == "Wittig" and trace.get("available") else None
            )
            reason = report["selectivity"]
            if row["why"]["site_explanation"]:
                reason += " " + row["why"]["site_explanation"]
            if (
                mechanism == "polar addition" and rx in {"alkene hydration", "alkene hydrohalogenation", "HCl addition"}
                and row["label"] != "minor"
                and _rearrangement_risk(m, trace)
            ):
                shift_risk = True
                notes.append(
                    "Check a possible 1,2 shift to a more substituted carbocation. Rearrangement coverage is limited; ranking withheld."
                )
            if mechanism == "E2":
                sites = trace["template_sites"]
                reason += f" Requires an anti-periplanar H on C[{sites[1][1]}] opposite the leaving group on C[{sites[2][1]}]; alkene E/Z not assigned."
            if key == "NaBH4" and "aldehyde" in rx:
                reason += " Aldehyde generally less hindered than ketone."
            for index, (products, stereo) in enumerate(variants or [(group, report["stereochemistry"])]):
                checks = [verify_smiles(s) for s in products]
                changes = {
                    k: trace.get(k, []) for k in ("formed_bonds", "broken_bonds", "changed_bonds")
                }
                if not any(changes.values()) and trace.get("atom_changes"):
                    changes["atom_changes"] = trace["atom_changes"]
                sites = trace.get("template_sites", {})
                if "first" in row:
                    sites = row["first"]["template_sites"]
                    changes = {
                        "acyl substitution": row["first"],
                        "ketone": row["intermediate"],
                        "second addition": trace,
                    }
                    reason = "Two equivalents; atom indices restart at the ketone intermediate."
                    notes.append(
                        "The ketone is an intermediate. The same Grignard reagent adds again before workup."
                    )
                elif mechanism != profile.family and not halide and mechanism != "E1":
                    notes.append(reaction_conditions[rx])
                rows.append(
                    dict(
                        products=products,
                        mechanism=mechanism,
                        template=rx,
                        selectivity=reason.strip(),
                        stereo=stereo,
                        geometry_options=row.get("geometry_options", ()),
                        formula=tuple(c["formula"] for c in checks),
                        changes=changes,
                        sites=sites,
                        priority=priority,
                        within=(row["score"] or 0) - index,
                    )
                )
    if any(r["geometry_options"] for r in rows):
        notes.append("geometry_options lists possible E/Z drawings. The product ranking does not rank those geometries.")
    if incomplete:
        notes.append("Incomplete or invalid enumeration; rankings withheld.")
    if equilibrating:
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
    ranked = (
        (unique or (len(best) == 1 and any(not r["top"] for r in rows)))
        and not incomplete
        and not shift_risk
        and not (key == "DIBAL-H" and temperature is not None and temperature > -50)
    )
    if len(rows) == 1 and allowed is None and not (halide and key != "H2O"):
        ranked = False
    rows.sort(key=lambda r: (not r["top"], -r["priority"]))
    favored_groups = [r["products"] for r in rows if ranked and r["top"]]
    for r in rows:
        top = r.pop("top")
        del r["priority"], r["within"]
        r["rank"] = ("favored" if top else "alternative") if ranked else "unranked"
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
    return dict(
        reagent=key,
        reasoning=(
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
            ],
        ),
    )
