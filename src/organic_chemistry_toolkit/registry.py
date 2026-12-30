from rdkit import Chem
from collections import Counter
import pandas as pd
import re
from .reactions import (
    _RETRO_TEMPLATES,
    _SYNTHESIS_ALIASES,
    coupling_library,
    protection_library,
    retrosynthesis,
    synthesis_library,
)
from .core import _group_patterns, molecule
from .planning import _syn_key, _syn_reaction, explain_product, reaction_outcomes
from .mechanisms import mechanism_library
from .templates import (
    reaction_conditions,
    reaction_restrictions,
    reaction_selectivity_notes,
    reaction_stereochemistry,
)
from .lookup import validate_reactions

reaction_conditions.update(
    {
        "primary alcohol to aldehyde": "Mild oxidation (PCC model)",
        "secondary alcohol to ketone": "Secondary alcohol oxidation (PCC model)",
        "aldehyde to carboxylic acid": "Aqueous oxidation",
        "carbonyl reduction": "NaBH4 model",
        "ester reduction": "LiAlH4 model, aqueous workup",
        "carboxylic acid reduction": "LiAlH4 model, aqueous workup",
        "borane carboxylic acid reduction": "Borane, aqueous workup. Formal carbonyl oxygen retention; oxygen exchange is not modeled.",
        "lactone hydrolysis": "Aqueous hydrolysis; neutral product convention",
        "lactam hydrolysis": "Hydrolysis; neutral product convention",
        "acid chloride hydrolysis": "Water",
        "methyl ester formation": "Methanol, acid catalysis",
        "ethyl ester formation": "Ethanol, acid catalysis",
        "ethyl ester to methyl ester": "Methanol, transesterification",
        "methyl ester to ethyl ester": "Ethanol, transesterification",
        "epoxide hydrolysis": "Aqueous acid or base",
        "ester ammonolysis": "Ammonia",
        "acid chloride to methyl ester": "Methanol",
        "acid chloride to ethyl ester": "Ethanol",
        "oxime formation": "Hydroxylamine",
        "hydrazone formation": "Hydrazine",
        "imine reduction": "Hydride reduction",
        "alkyne complete hydrogenation": "Catalytic hydrogenation",
        "alkyne partial hydrogenation": "Partial hydrogenation; geometry unspecified",
        "terminal alkene bromohydrin formation": "Bromine in water",
        "acetyl alcohol protection": "Acetic anhydride / base",
        "acetyl alcohol deprotection": "Ester hydrolysis",
        "THP alcohol protection": "Dihydropyran, acid catalysis",
        "benzoyl alcohol protection": "Benzoyl chloride / base",
        "benzoyl alcohol deprotection": "Ester hydrolysis",
        "benzyl deprotection": "Hydrogenolysis",
        "benzyl ester deprotection": "Hydrogenolysis",
        "Cbz amine deprotection": "Hydrogenolysis",
        "nitrile reduction": "Hydride reduction and workup",
        "benzyl alcohol protection": "Benzyl halide / base",
        "nitrile partial hydrolysis": "Controlled hydration to amide",
        "aromatic dehalogenation": "Catalytic hydrogenolysis",
        "terminal alkyne hydration": "Acidic mercury(II) hydration model",
        "terminal alkyne hydroboration": "Bulky borane, oxidative workup",
        "internal alkyne hydration": "Acid-catalysed hydration",
        "anti-Markovnikov HBr addition": "Radical HBr addition",
        "Markovnikov HBr addition": "Ionic HBr addition",
        "double dehydrohalogenation": "Strong base, then protonation",
        "allylic bromination": "Radical allylic substitution",
        "alkene cyclopropanation": "Simmons–Smith model",
        "terminal acetylide formation": "Strong base",
        "Friedel-Crafts methylation": "Methyl halide / Lewis acid",
        "Friedel-Crafts ethylation": "Ethyl halide / Lewis acid",
        "Friedel-Crafts acetylation": "Acetyl chloride / Lewis acid",
        "beta-keto acid decarboxylation": "Thermal decarboxylation",
        "malonic acid derivative decarboxylation": "Thermal decarboxylation",
        "alcohol debenzoylation": "Ester hydrolysis",
        "sulfonate to bromide": "Bromide displacement",
        "sulfonate to nitrile": "Cyanide displacement",
        "alcohol methylation": "Williamson methylation",
        "phenol methylation": "Williamson methylation",
        "aryl methyl ether cleavage": "Lewis acid demethylation",
        "carboxylic acid to amide": "Acid activation, ammonia",
        "carboxylic acid to anhydride": "Acetylation to mixed anhydride",
        "amide dehydration": "Dehydrating agent",
        "aromatic desulfonation": "Aqueous acid, heat",
        "diazonium iodination": "Iodide displacement",
        "diazonium hydrolysis": "Aqueous solvolysis",
        "diazonium reduction": "Reductive dediazoniation",
        "aniline acetylation": "Acetic anhydride",
        "acetanilide hydrolysis": "Amide hydrolysis",
        "Wittig ethylidenation": "Ethylidene phosphorane",
        "cyanohydrin formation": "Cyanide addition / protonation",
        "cyanohydrin hydrolysis": "Aqueous acid",
        "aldehyde to nitrile": "Oxime formation and dehydration",
        "Cbz amine protection": "Benzyl chloroformate / base",
        "benzyl ester protection": "Benzylation of carboxylate",
        "acetylide carbonyl addition": "Prepare or supply the acetylide. Add an aldehyde or ketone, then protonate the alkoxide.",
        **{
            f"Grignard {s} addition": s.capitalize() + " addition, aqueous workup"
            for s in ("formaldehyde", "ethylene oxide", "acetaldehyde", "acetone")
        },
        **{
            n: "Enolate generation, alkyl halide"
            for n in (
                "enolate alkylation",
                "malonic ester alkylation",
                "acetoacetic ester alkylation",
                "ketone alpha methylation",
                "ketone alpha ethylation",
            )
        },
        **{f"acetylide {s}ation": s.capitalize() + " halide displacement" for s in ("methyl", "ethyl")},
        **{
            n: f"{n.split()[1].capitalize()} Grignard model, aqueous workup"
            for n in (
                "aldehyde methyl addition",
                "ketone methyl addition",
                "ketone ethyl addition",
                "ketone phenyl addition",
            )
        },
    }
)


def _category(n):
    if n in protection_library or "debenzoylation" in n:
        return "protection"
    if n in coupling_library:
        return "coupling"
    for key, pattern in {
        "oxidation": "oxidative alkene cleavage|cyclic glycol cleavage|oxidation|alcohol to (aldehyde|ketone)|aldehyde to carboxylic|ozonolysis|epoxidation|dihydroxylation",
        "reduction": "reduction|hydrogenation",
        "hydrolysis": "hydrolysis",
        "elimination": "elimination|dehydrohalogenation|dehydration",
        "addition": "addition|hydration|hydroboration|hydrohalogenation|^bromination$|alkene chlorination",
        "substitution": "halide to|sulfonate to|aromatic|Friedel|alcohol to",
    }.items():
        if re.search(pattern, n, re.I):
            return key
    return "conversion"


def build_registry():
    """Join forward and reverse SMARTS, scope, conditions and mechanism references by canonical name."""
    links = {
        "bromination": "alkene bromination",
        "esterification": "Fischer esterification",
        "halide to alcohol": "SN2",
        "dehydrohalogenation": "E2",
        "Friedel-Crafts acetylation": "Friedel-Crafts acylation",
    }
    return {
        n: dict(
            category=_category(n),
            smarts=s,
            reactants=1 + int(n in coupling_library),
            conditions=reaction_conditions.get(n),
            stereochemistry=reaction_stereochemistry.get(n),
            selectivity=reaction_selectivity_notes.get(n),
            restrictions=reaction_restrictions.get(n, {}),
            reverse_templates=[r for r in _RETRO_TEMPLATES if r[2] == n],
            mechanism=links.get(
                n,
                "SN2"
                if n.startswith("halide to ") and "Backside" in reaction_stereochemistry.get(n, "")
                else n
                if n in mechanism_library
                else None,
            ),
            examples=[x for x in _cases if x[1] == n],
        )
        for n, s in (synthesis_library | coupling_library).items()
    }


_cases = [
    ("CC(=O)CCCC(C)=O", "intramolecular aldol addition", ("CC1(O)CCCC(=O)C1",)),
    ("CC(=O)CCCC(C)=O", "intramolecular aldol condensation", ("CC1=CC(=O)CCC1",)),
    ("CCBr", "halide to azide", ("CCN=[N+]=[N-]",)),
    ("CBr", "halide to methyl ether", ("COC",)),
    ("CCBr", "halide to ethyl ether", ("CCOCC",)),
    ("CI", "halide to tert-butyl ether", ("COC(C)(C)C",)),
    ("CCCl", "halide to acetate", ("CCOC(C)=O",)),
    ("CCI", "halide to thiol", ("CCS",)),
    ("CCN=[N+]=[N-]", "azide reduction", ("CCN",)),
    ("CC=O", "LiAlH4 aldehyde reduction", ("CCO",)),
    ("CCC=O", "Jones aldehyde oxidation", ("CCC(=O)O",)),
    ("C=C", "alkene bromohydrin formation", ("OCCBr",)),
    ("CC(N)=O", "amide hydrolysis", ("CC(=O)O", "N")),
    ("CC(=O)NC", "amide hydrolysis", ("CC(=O)O", "CN")),
    ("CC(=O)N(C)C", "amide hydrolysis", ("CC(=O)O", "CNC")),
    ("O=C1NCCC1", "amide hydrolysis", ("NCCCC(=O)O",)),
    ("O=C1OCCC1", "ester hydrolysis", ("OCCCC(=O)O",)),
    ("CC(=O)Oc1ccccc1", "ester hydrolysis", ("CC(=O)O", "Oc1ccccc1")),
    ("CCOC(C)=O", "ester hydrolysis", ("CCO", "CC(=O)O")),
    ("CC(=O)OC(C)=O", "ester hydrolysis", ()),
    ("COC=O", "NaBH4 aldehyde reduction", ()),
    ("OC=O", "aldehyde to carboxylic acid", ()),
    ("NC=O", "aldehyde methyl addition", ()),
    ("CC=O", "NaBH4 aldehyde reduction", ("CCO",)),
    ("CC(=O)OC", "carboxylic acid reduction", ()),
    ("CC(=O)O", "ester hydrolysis", ()),
    ("CCO", "primary alcohol to aldehyde", ("CC=O",)),
    ("C[C@H](Br)CC", "halide to alcohol", ("C[C@@H](O)CC",)),
]
reaction_registry = build_registry()


def compatibility_report(name, reaction, second=None):
    """Return matched atom indices by input, competing sites, restrictions and explained products in template order."""
    n = _SYNTHESIS_ALIASES.get(reaction, reaction)
    info = reaction_registry[n]
    report = reaction_outcomes(name, n, second, explain=True)
    rx = _syn_reaction(n, synthesis_library if second is None else coupling_library, info["reactants"])
    sites = []
    for i, x in enumerate([name] if second is None else [name, second]):
        m = molecule(x)
        matches = list(m.GetSubstructMatches(rx.GetReactantTemplate(i)))
        if n.startswith("intramolecular aldol "):
            from ._cyclic_aldol import _sites
            matches = [sites for sites, size, h in _sites(m)
                       if size in (5, 6) and h > int(n.endswith("condensation"))]
        if n in ("ester hydrolysis", "amide hydrolysis"):
            ring = "lactone hydrolysis" if n.startswith("ester") else "lactam hydrolysis"
            matches.extend(
                m.GetSubstructMatches(_syn_reaction(ring, synthesis_library, 1).GetReactantTemplate(0))
            )
        groups = {g: m.GetSubstructMatches(Chem.MolFromSmarts(p)) for g, p in _group_patterns.items()}
        sites.append(
            dict(
                matches=matches,
                competing=len(matches) > 1,
                groups={k: v for k, v in groups.items() if v},
            )
        )
    return dict(
        **report,
        sites=sites,
        restrictions=info["restrictions"],
        scope="Listed restrictions only" if info["restrictions"] else "No compatibility rules recorded",
        protection_review=report["blocked_reasons"]
        or (["Multiple sites: review selectivity"] if any(s["competing"] for s in sites) else []),
    )


def possible_reactions(name, category=None, *, second=None, show_products=False, include_blocked=False):
    """List matching single-input templates or, with second, couplings in supplied order. Optional product grid."""
    rows = []
    for n, d in reaction_registry.items():
        if d["reactants"] != 1 + int(second is not None) or (
            category and category.casefold() != d["category"]
        ):
            continue
        r = reaction_outcomes(name, n, second)
        if not r["outcomes"] and not (
            include_blocked
            and r["blocked"]
            and all(s["matches"] for s in compatibility_report(name, n, second)["sites"])
        ):
            continue
        rows.append(
            [
                n,
                d["category"],
                r["blocked"],
                r["outcomes"],
                r["selectivity"],
                d["conditions"],
                r["hit_match_cap"],
            ]
        )
    if show_products and rows:
        compare_reactions(name, [r[0] for r in rows], second)
    return pd.DataFrame(
        rows,
        columns=["Reaction", "Category", "Blocked", "Products", "Selectivity", "Conditions", "Capped"],
    )


def compare_reactions(name, reactions, second=None, *, show=True, max_display=3):
    """Compare products and bond changes. max_display limits illustrated sets per reaction, not table rows."""
    rows = []
    for n in reactions:
        r = compatibility_report(name, n, second)
        if show:
            explain_product(name, n, second, max_display=max_display)
        for item in r["ranked_outcomes"] or [{}]:
            rows.append(
                [
                    n,
                    _category(r["reaction"]),
                    item.get("products"),
                    "replay only" if item.get("replay_only") else item.get("label"),
                    item.get("why", {}).get("changes"),
                    r["stereochemistry"],
                    r["selectivity"],
                    r["blocked_reasons"],
                ]
            )
    return pd.DataFrame(
        rows,
        columns=[
            "Reaction",
            "Class",
            "Products",
            "Preference",
            "Changes",
            "Stereo",
            "Selectivity",
            "Blocks",
        ],
    )


def validate_chemistry():
    """Run curated positive, negative, atom-balance, stereochemical and reverse checks; report untested and undocumented templates."""
    rows = []
    for smi, n, expected in _cases:
        r = reaction_outcomes(smi, n)
        want = [tuple(sorted(_syn_key(molecule(s)) for s in expected))] if expected else []
        ok = r["outcomes"] == want and not r["invalid_outcomes"]
        if expected and n.endswith("hydrolysis"):

            def atoms(s):
                return Counter(a.GetSymbol() for a in Chem.AddHs(molecule(s)).GetAtoms())

            ok = ok and all(
                sum((atoms(s) for s in group), Counter()) == atoms(smi) + atoms("O")
                for group in r["outcomes"]
            )
        rows.append((n, smi, ok, r["outcomes"]))
    for target, n in [
        ("CC(=O)NC", "amide formation"),
        ("CCOC(C)=O", "esterification"),
        ("CCC(C)=O", "PCC secondary alcohol oxidation"),
    ]:
        hits = [
            x["forward_status"]
            for x in retrosynthesis(target, return_details=True)
            if x["forward_reaction"] == n
        ]
        rows.append(("reverse: " + n, target, "exact_match" in hits, hits))
    return dict(
        checks=pd.DataFrame(rows, columns=["Reaction", "Input", "Passed", "Actual"]),
        missing_conditions=[n for n, d in reaction_registry.items() if not d["conditions"]],
        without_fixture=[n for n, d in reaction_registry.items() if not d["examples"]],
        template_validation=validate_reactions(),
    )


_exercise_data = r"""
1 C=CC1CCCCC1 CC/C=C\C1CCCCC1 bromination;double dehydrohalogenation;acetylide alkylation|CCBr;Lindlar reduction
2 CC1CCCC1Cl CC1(Cl)CCCC1 dehydrohalogenation;HCl addition
3 CCC(=O)CC=O CCC(=C)CC=O cyclic acetal protection;Wittig methylenation;cyclic acetal deprotection
4 CC=O CCCC(C)C(=O)O Grignard addition|CCC[Mg]Br;alcohol to chloride;Grignard formation;Grignard carboxylation
5 C1CCC2C=CCC2C1 CC(C)=CC1CCCCC1CC=C(C)C reductive ozonolysis;Wittig isopropylidenation;Wittig isopropylidenation
6 CCCO CC(C)=C(C)C alcohol dehydration;Markovnikov HBr addition;Wittig ylide formation;^Wittig reaction|CC(C)=O
7 CCCc1ccc(Cl)cc1 OCc1ccc(Cl)cc1 benzylic oxidation;carboxylic acid reduction
8question O=CCC1CCCC1 C=CC1CCCC1 NaBH4 aldehyde reduction;alcohol dehydration
8solution C=CC1CCCC1 O=CCC1CCCC1 bromination;double dehydrohalogenation;terminal alkyne hydroboration
9 CC(=O)CCCO CC(=O)CCC=CCCC(C)C cyclic ketal protection;PCC primary alcohol oxidation;Wittig reaction|CC(C)CC[CH-][P+](c1ccccc1)(c1ccccc1)c1ccccc1;cyclic ketal deprotection
10 C=CC(C)=O CC1=CCC(C(=C)C)CC1 ^Diels-Alder|C=C(C)C=C;Wittig methylenation
11Z C#C CC/C=C\CC(C)C acetylide alkylation|CCBr;acetylide alkylation|BrCC(C)C;Lindlar reduction
11E C#C CC/C=C/CC(C)C acetylide alkylation|CCBr;acetylide alkylation|BrCC(C)C;dissolving metal reduction
12 BrCc1ccccc1 CC(=O)Cc1ccccc1 Grignard formation;Grignard acetaldehyde addition;secondary alcohol to ketone
13 Brc1ccccc1 NC(=O)Cc1ccccc1 Grignard formation;Grignard ethylene oxide addition;Jones primary alcohol oxidation;acid chloride formation;acid chloride to amide
14A CC(=O)C1=CCCCC1 CC(=O)C1CCCCC1 alkene hydrogenation
14B CC(=O)C1=CCCCC1 CC(O)C1=CCCCC1 Luche reduction
14C CC(=O)C1=CCCCC1 CC(O)C1CCCCC1 alkene hydrogenation;carbonyl reduction
14D CC(=O)C1=CCCCC1 CC(=O)C1C(C)CCCC1 conjugate methyl addition
15 CCCCCBr CCCCCCC(O)c1ccccc1 Grignard formation;Grignard ethylene oxide addition;PCC primary alcohol oxidation;Grignard addition|Br[Mg]c1ccccc1
16 O=CCCCBr CC1CCCC(=O)O1 cyclic acetal protection;Grignard formation;Grignard acetaldehyde addition;cyclic acetal deprotection;aldehyde to carboxylic acid;delta lactonization
17 O=C1C=CCCC1 O=C1C=CC(C(=O)O)CC1 cyclic ketal protection;allylic bromination;Grignard formation;Grignard carboxylation;cyclic ketal deprotection
18 c1ccccc1 CCOC(=O)c1ccc(N)cc1 Friedel-Crafts methylation;aromatic nitration;benzylic oxidation;ethyl ester formation;aromatic nitro reduction
19a CCCCBr CCCCC(=O)OC halide to nitrile;nitrile hydrolysis;methyl ester formation
19b CCCCBr CCCCC(=O)OC Grignard formation;Grignard carboxylation;methyl ester formation
20a CO CCN alcohol to bromide;halide to nitrile;nitrile reduction
20b CCO CCC(C)NCC alcohol to chloride;Grignard formation;Grignard formaldehyde addition;PCC primary alcohol oxidation;aldehyde methyl addition;PCC secondary alcohol oxidation;imine formation|CCN;imine reduction
20c CCO CCCC(N)=O alcohol to chloride;Grignard formation;Grignard formaldehyde addition;alcohol to bromide;Grignard formation;Grignard carboxylation;acid chloride formation;acid chloride to amide
21a CCO CCC(CC)C(C)=O Jones primary alcohol oxidation;esterification|CCO;Claisen condensation|CCOC(C)=O;acetoacetic ester alkylation|CCBr;acetoacetic ester alkylation|CCBr;ester hydrolysis;beta-keto acid decarboxylation
21b CCO CCOC(=O)C(C(C)=O)C(C)CC=O PCC primary alcohol oxidation;aldol addition|CC=O;aldol dehydration;^Michael addition|CCOC(=O)CC(C)=O
22I CCOC(=O)CC(=O)OCC CCCC(=O)O malonic ester alkylation|CCBr;ester hydrolysis;ester hydrolysis;malonic acid derivative decarboxylation
22II CCOC(=O)CC(=O)OCC O=C(O)C1CCCC1 malonic ester alkylation|BrCCCCCl;five-membered enolate closure;ester hydrolysis;ester hydrolysis;malonic acid derivative decarboxylation
22III CCOC(=O)CC(=O)OCC - malonic ester alkylation|Brc1ccccc1
22IV CCOC(=O)CC(=O)OCC - malonic ester alkylation|CC(C)(C)Br
22V CCOC(=O)CC(=O)OCC O=C(O)C1CCC1 malonic ester alkylation|BrCCCCl;four-membered enolate closure;ester hydrolysis;ester hydrolysis;malonic acid derivative decarboxylation
23a CC/C=C/CC CCC=O&CCC=O reductive ozonolysis
23b CC/C=C/CC CC[C@H]1O[C@@H]1CC epoxidation
23c CC/C=C/CC CC[C@@H]1O[C@H]1CC epoxidation
24A C/C=C(/C)CC CC[C@@](C)(Br)[C@@H](C)Br bromination
24B C/C=C(/C)CC CC[C@@](C)(O)[C@H](C)O dihydroxylation
24C C/C=C(/C)CC CC=O&CCC(C)=O reductive ozonolysis
24D C/C=C(/C)CC CC(=O)O&CCC(C)=O oxidative alkene cleavage
24E C/C=C(/C)CC CC[C@@]1(C)O[C@H]1C epoxidation
24F C/C=C(/C)CC CC(Br)C(C)CC anti-Markovnikov HBr addition
24G CC/C=C/C CC[C@@H](Br)[C@H](C)Br bromination
24H CC/C=C/C CC[C@@H](O)[C@@H](C)O dihydroxylation
24I CC/C=C/C CCC=O&CC=O reductive ozonolysis
24J CC/C=C/C CCC(=O)O&CC(=O)O oxidative alkene cleavage
24K CC/C=C/C CC[C@@H]1O[C@H]1C epoxidation
24L CC/C=C/C CCCC(Br)C anti-Markovnikov HBr addition
24M C1=CC[C@H]2CCCC[C@@H]2C1 BrC1C(Br)CC2CCCCC2C1 bromination
24N C1=CC[C@H]2CCCC[C@@H]2C1 OC1C(O)CC2CCCCC2C1 dihydroxylation
24O C1=CC[C@H]2CCCC[C@@H]2C1 O=CC[C@H]1CCCC[C@@H]1CC=O reductive ozonolysis
24P C1=CC[C@H]2CCCC[C@@H]2C1 O=C(O)C[C@H]1CCCC[C@@H]1CC(=O)O oxidative alkene cleavage
24Q C1=CC[C@H]2CCCC[C@@H]2C1 C12OC1CC1CCCCC1C2 epoxidation
24R C1=CC[C@H]2CCCC[C@@H]2C1 BrC1CCC2CCCCC2C1 anti-Markovnikov HBr addition
24S C=C1CCCCC1 BrCC1(Br)CCCCC1 bromination
24T C=C1CCCCC1 OCC1(O)CCCCC1 dihydroxylation
24U C=C1CCCCC1 O=C1CCCCC1&C=O reductive ozonolysis
24V C=C1CCCCC1 O=C1CCCCC1&O=C=O oxidative alkene cleavage
24W C=C1CCCCC1 C1OC12CCCCC2 epoxidation
24X C=C1CCCCC1 BrCC1CCCCC1 anti-Markovnikov HBr addition
25A CC[C@H](O)c1ccccc1 CCC(=O)c1ccccc1 PCC secondary alcohol oxidation
25B CC[C@H](O)c1ccccc1 CCC(=O)c1ccccc1 Jones secondary alcohol oxidation
25C CC[C@H](O)c1ccccc1 CCC(=O)c1ccccc1 permanganate secondary alcohol oxidation
25D CCC(C)CO CCC(C)C=O PCC primary alcohol oxidation
25E CCC(C)CO CCC(C)C(=O)O Jones primary alcohol oxidation
25F CCC(C)CO CCC(C)C(=O)O permanganate primary alcohol oxidation
25G CCC(C)C(C)O CCC(C)C(C)=O PCC secondary alcohol oxidation
25H CCC(C)C(C)O CCC(C)C(C)=O Jones secondary alcohol oxidation
25I CCC(C)C(C)O CCC(C)C(C)=O permanganate secondary alcohol oxidation
26A CC(C)CC(=O)OCC CC(C)CCO LiAlH4 ester reduction
26B CC(C)CC(=O)OCC - NaBH4 ketone reduction
26D CC(C)CC(=O)OCC CC(C)CC=O DIBAL-H ester reduction
26E N#CC1CCCC1 NCC1CCCC1 LiAlH4 nitrile reduction
26F N#CC1CCCC1 - NaBH4 ketone reduction
26G N#CC1CCCC1 NCC1CCCC1 borane nitrile reduction
26H N#CC1CCCC1 O=CC1CCCC1 DIBAL-H nitrile reduction
26I CCC(C)=O CCC(C)O LiAlH4 ketone reduction
26J CCC(C)=O CCC(C)O NaBH4 ketone reduction
26K CCC(C)=O CCC(C)O borane ketone reduction
26L CCC(C)=O CCC(C)O DIBAL-H ketone reduction
26M CC(C)C(=O)Cl CC(C)CO LiAlH4 acid chloride reduction
26P CC(C)C(=O)Cl CC(C)C=O DIBAL-H acid chloride reduction
27A CCC(C)=C CCC(C)CO terminal alkene hydroboration
27C CCC(C)=C CCC(C)(C)O alkene hydration
27D CCC(C)(C)Br CCC(C)(C)O tertiary halide solvolysis
27E CCC(C)=C CCC(C)(C)Br Markovnikov HBr addition
27F CCC(C)=C CCC(C)(O)CBr terminal alkene bromohydrin formation
27G CCC(C)=C CCC1(C)CO1 epoxidation
27H CCC(C)=C CCC(C)C alkene hydrogenation
27I CCC(C)CBr CCC(C)C alkyl halide reduction
27J CCC(C)=C CCC(C)CBr anti-Markovnikov HBr addition
27K CCC(C)CBr CCC(C)CC cuprate methyl substitution
28A CC1=CCCC1 CC1(Br)CCCC1 alkene hydrohalogenation
28B CC1=CCCC1 CC1(I)CCCC1 HI addition
28C CC1=CCCC1 CC(=O)CCCC(=O)O oxidative alkene cleavage
28D CC1=CCCC1 C[C@@]1(Cl)CCC[C@H]1Cl alkene chlorination
28E CC1=CCCC1 C[C@@]12CCC[C@@H]1O2 epoxidation
28F CC1=CCCC1 C[C@@]1(O)CCC[C@H]1Cl alkene chlorohydrin formation
28G CC1=CCCC1 CC1(O)CCCC1 alkene hydration
28H CC1=CCCC1 CC1CCCC1 alkene hydrogenation
28I CC1(Br)CCCC1 CC1CCCC1 alkyl halide reduction
28J CC1=CCCC1 CC(=O)CCCC(=O)OC oxidative alkene cleavage;methyl ester formation
28K CC12OC2CCC1 CC1(O)C(c2ccccc2)CCC1 ^Grignard epoxide opening|Br[Mg]c1ccccc1
28L C[C@@]1(O)CCC[C@H]1Cl C[C@@]12CCC[C@@H]1O2 halohydrin closure
28M CC1(O)C(c2ccccc2)CCC1 C=C1C(c2ccccc2)CCC1 alcohol dehydration
29A CC(C)CC=C CC(C)CCCO terminal alkene hydroboration
29B CC(C)CC=C CC(C)CC(C)O alkene hydration
29C CC(C)CCCO CC(C)CCC=O PCC primary alcohol oxidation
29D CC(C)CCCO CC(C)CCC(=O)O Jones primary alcohol oxidation
29E CC(C)CC(C)O CC(C)CC(C)=O PCC secondary alcohol oxidation
29F CC(C)CC(C)O CC(C)CC(C)=O Jones secondary alcohol oxidation
30A C1=CCCCC1 C1=CC(Br)CCC1 allylic bromination
30B C1=CCCCC1 C1=CC(C)CCC1 allylic bromination;cuprate methyl substitution
30C C1=CC(C)CCC1 C1=CC(C)(Br)CCC1 allylic bromination
30D C1=CCCCC1 C=C1C=CCCC1 allylic bromination;cuprate methyl substitution;allylic bromination;dehydrohalogenation
30E C1=CCCCC1 N#CC1C2C=CC(CC2)C1C#N allylic bromination;dehydrohalogenation;Diels-Alder|N#CC=CC#N
30F C1=CC=CCC1 BrC1C=CC(Br)CC1 conjugated diene 1,4 bromination
30G BrC1C=CC(Br)CC1 NC1C=CC(N)CC1 halide to primary amine;halide to primary amine
31 c1ccccc1 O=C1CCCc2ccccc21 aromatic chlorination;Grignard formation;Grignard ethylene oxide addition;alcohol to bromide;^malonic ester alkylation|CCOC(=O)CC(=O)OCC;ester hydrolysis;ester hydrolysis;malonic acid derivative decarboxylation;acid chloride formation;intramolecular aryl acylation
32a CC(C)CC(Br)C CC(C)CCCC(=O)O dehydrohalogenation;anti-Markovnikov HBr addition;halide to nitrile;nitrile hydrolysis
32b C=C(C)C1CCCC1 CC(C=O)C1CCCC1 terminal alkene hydroboration;PCC primary alcohol oxidation
32c c1ccccc1Cc1ccccc1 C/C=C\C(c1ccccc1)c1ccccc1 benzylic bromination;^benzhydryl acetylide substitution|CC#C;Lindlar reduction
32d CC(C)O C=C(C)CC PCC secondary alcohol oxidation;ketone alpha methylation;Wittig methylenation
33A C#CCC CCC#CCC acetylide alkylation|CCBr
33B CCC#CCC CC/C=C/CC dissolving metal reduction
33C CC/C=C/CC CC[C@@H](Cl)[C@H](CC)OC alkene chloromethoxylation
33D CCC#CCC CCCCCC alkyne complete hydrogenation
33E CCC#CCC CCC(=O)CCC internal alkyne hydration
33F C#CCC CCC#CC(C)(O)CC acetylide carbonyl addition|CCC(C)=O
33G C#CCC CCCC=O terminal alkyne hydroboration
34A CN1C2CCCC1CC(=O)C2 CN1C2CCCC1CC=C2 NaBH4 ketone reduction;alcohol dehydration
34B CN1C2CCCC1CC=C2 CN(C)C1C=CC=CCCC1 bridged amine Hofmann opening
34C CN(C)C1C=CC=CCCC1 C1=CC=CC=CCC1 dimethylamine Hofmann elimination
34D C1=CC=CC=CCC1 CN(C)C1C=CC=CC(N(C)C)CC1 conjugated triene 1,6 bromination;halide to dimethylamine;halide to dimethylamine
34E CN(C)C1C=CC=CC(N(C)C)CC1 C1=CC=CC=CC=C1 dimethylamine Hofmann elimination;dimethylamine Hofmann elimination
35a CC(Br)CCCc1ccccc1 CC=CC=Cc1ccccc1 benzylic bromination;dehydrohalogenation;dehydrohalogenation
35b CC=CC=Cc1ccccc1 CC1C=CC(c2ccccc2)C2CCCC(=O)C12 Diels-Alder|O=C1C=CCCC1
36 C=CCBr OCCCCC(CC)C(C)(C)O Grignard formation;Grignard epoxide opening|CCC1CO1;alcohol to bromide;Grignard formation;Grignard acetone addition;terminal alkene hydroboration
37 CC(=O)CCCCC(=O)OC CC(=O)CCCCCOC(=O)c1ccccc1 cyclic ketal protection;LiAlH4 ester reduction;alcohol benzoylation;cyclic ketal deprotection
38 CC(=O)O O=C(O)CCc1ccccc1 Hell-Volhard-Zelinsky reaction;halide to nitrile;nitrile hydrolysis;ethyl ester formation;ethyl ester formation;malonic ester alkylation|BrCc1ccccc1;ester hydrolysis;ester hydrolysis;malonic acid derivative decarboxylation
39a C1=CCCCC1 C[C@H]1CCCC[C@@H]1O epoxidation;epoxide methyl opening
39b CC1=CCCCC1 C[C@H]1CCCC[C@@H]1O internal alkene hydroboration
39c C1=CCCCC1 C[C@@H]1CCCC[C@H]1O epoxidation;epoxide methyl opening
39d CC1=CCCCC1 C[C@@H]1CCCC[C@H]1O internal alkene hydroboration
40 Brc1ccccc1 OC(c1ccccc1)(c1ccccc1)c1ccccc1 Grignard formation;Grignard carboxylation;methyl ester formation;ester Grignard acyl substitution|Br[Mg]c1ccccc1;Grignard addition|Br[Mg]c1ccccc1
41 CC(O)CCCCO CC(=O)CCCCO TBS alcohol protection;PCC secondary alcohol oxidation;TBS deprotection
42 C1=CCCC1 O=C1CCCCO1 alkene hydration;secondary alcohol to ketone;Baeyer-Villiger oxidation
43a CCOC(=O)CC(C)=O CC(=O)CCCC acetoacetic ester alkylation|CCCBr;ester hydrolysis;beta-keto acid decarboxylation
43b O=C1CC(=O)C(C(=O)OCC)C(C)(C)C1 O=C1CC(=O)CC(C)(C)C1 ester hydrolysis;beta-keto acid decarboxylation
43c CCC(C)=O CC(=O)C(C)CC(=O)c1ccccc1 enolate alkylation|BrCC(=O)c1ccccc1
44a CC(C)CCBr CC(C)CCCCBr Grignard formation;Grignard ethylene oxide addition;alcohol to bromide
44b CCCCCCCCCCC#C CCCCCCCCCC/C=C\CCCCC(C)C acetylide alkylation|CC(C)CCCCBr;Lindlar reduction
44c CCCCCCCCCC/C=C\CCCCC(C)C CCCCCCCCCCC1OC1CCCCC(C)C epoxidation
45a O=C1CCCCC1 C1CCC(=C2CCCCC2)CC1 NaBH4 ketone reduction;alcohol to chloride;Grignard formation;^Grignard addition|O=C1CCCCC1;alcohol dehydration
45b O=C1CCCCC1 O=C1CCCCC12CCCC2 enolate alkylation|BrCCCCCl;five-membered enolate closure
45c O=C1CCCCC1 C1=C(N2CCOCC2)CCCC1 enamine formation|N1CCOCC1
45d O=C1CCCCC1 O=C(O)CCCCC(=O)O NaBH4 ketone reduction;alcohol dehydration;oxidative alkene cleavage
46 N#Cc1ccccc1 CCCN(CCC)Cc1ccccc1 LiAlH4 nitrile reduction;amine alkylation|CCCBr;amine alkylation|CCCBr
47a C1=CCCC1 CC(C)=CCCCC=C(C)C reductive ozonolysis;Wittig isopropylidenation;Wittig isopropylidenation
47b C1=CCCC1 O=C(O)C1C2C=CC(C2)C1C(=O)O allylic bromination;dehydrohalogenation;Diels-Alder|O=C(O)C=CC(=O)O
47c O=C(O)C1C2C=CC(C2)C1C(=O)O OCC1C(CO)C(CO)CC1CO dihydroxylation;cyclic glycol cleavage;NaBH4 aldehyde reduction;NaBH4 aldehyde reduction;LiAlH4 diacid reduction
48A CC#CC C/C=C\C Lindlar reduction
48B C/C=C\C C[C@H]1O[C@H]1C epoxidation
48C CC#CC C/C=C/C dissolving metal reduction
48D C/C=C/C C[C@H](O)[C@@H](O)C dihydroxylation
48E C/C=C/C C[C@H](Br)[C@H](Br)C bromination
48F C/C=C/C CC=O&CC=O reductive ozonolysis
"""


def _exercise_routes():
    """Inputs for focused route search. Never pass expected intermediates or a step order to the planner."""
    routes = {}
    for line in _exercise_data.strip().splitlines():
        part, start, target, steps = line.split(" ", 3)
        if ";" not in steps or "&" in target or target == "-":
            continue
        sequence = [step.lstrip("^").partition("|") for step in steps.split(";")]
        routes[part] = dict(
            starting=start,
            target=target,
            max_steps=len(sequence),
            max_nodes=500,
            reactions=sorted({r for r, _, p in sequence}),
            reagents=sorted({p for r, _, p in sequence if p}),
        )
    return routes


def _exercise_checks():
    """Replay specified sequences, branching over candidates. & requires co-products in the same outcome."""
    import pandas as pd

    rows = []

    def key(s, exact):
        mol = Chem.MolFromSmiles(s)
        if mol is None:
            raise ValueError(s)
        if not exact:
            Chem.RemoveStereochemistry(mol)
        return Chem.MolToSmiles(mol)

    for line in _exercise_data.strip().splitlines():
        part, start, goal, sequence = line.split(" ", 3)
        exact = any(c in goal for c in "@/\\")
        current = {key(start, True)}
        why = ""
        for step in sequence.split(";"):
            name, _, partner = step.lstrip("^").partition("|")
            if name not in synthesis_library and name not in coupling_library:
                why = "Missing: " + name
                break
            groups = set()
            for smi in sorted(current):
                a, b = (partner, smi) if step.startswith("^") else (smi, partner or None)
                report = reaction_outcomes(a, name, b)
                groups.update(report["outcomes"])
                if report["hit_match_cap"] or report["invalid_outcomes"]:
                    why = "Review product validation: " + name
            current = {x for g in groups for x in g}
            if not current:
                if goal != "-":
                    why = "No match: " + name
                break
        if not why:
            if goal == "-":
                passed = not groups
            elif "&" in goal:
                passed = any(
                    sorted(key(s, exact) for s in g) == sorted(key(s, exact) for s in goal.split("&"))
                    for g in groups
                )
            else:
                passed = key(goal, exact) in {key(s, exact) for s in current}
            if not passed:
                why = "Got: " + str(sorted(groups))[:230]
        rows.append(
            dict(
                Part=part,
                Result=why or "Pass",
                Test="No match" if goal == "-" else "Stereo" if exact else "Connectivity",
                Start=start,
                Expected=goal,
                Steps=sequence,
            )
        )
    return pd.DataFrame(rows)
