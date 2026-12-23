"""Cyanide as a carbon donor in staged conjugate addition or displacement."""

from rdkit import Chem
from rdkit.Chem import rdChemReactions

from ._exam_workups import _row
from .planning import _reaction_outcomes

_KEY = "KCN then H3O+ then BH3 then H3O+"
_ACTIVATE = {"TsCl": ("alcohol tosylation", "Cc1ccc(S(=O)(=O)", ")cc1"),
             "MsCl": ("alcohol mesylation", "CS(=O)(=O)", "")}
_CHAINS = {f"{agent}, Et3N then NaCN" + (" then LiAlH4 then H3O+" if reduce else ""):
           (agent, reduce) for agent in _ACTIVATE for reduce in (False, True)}
_KEYS = {_KEY, *_CHAINS}
_NAME = "enone cyanide addition, nitrile hydrolysis and selective acid reduction"
_ENONE = Chem.MolFromSmarts("[#6]-[CX3](=[OX1])-[CX3]=[CX3]")
_NET = rdChemReactions.ReactionFromSmarts(
    "[C:1](=[O:2])-[C:3]=[C:4]>>[C:1](=[O:2])-[C:3]-[C:4]-[CH2]-[OH]")
# Two acid equivalents for enolate protonation and NH4+ formation.
# RCOOH + BH3 + 2 H2O -> RCH2OH + B(OH)3 + H2.
_INPUTS = "[K+].[C-]#N.[OH3+].[OH3+].[BH3].O.O"
_EXTRAS = ("[K+]", "[NH4+]", "OB(O)O", "[H][H]")


def _register(add):
    for label, (_, reduce) in _CHAINS.items():
        add(label, "alcohol homologation via cyanide",
            "Sulfonylation retains the C–O bond. Cyanide displaces sulfonate from behind."
            + (" Reduction converts the new nitrile carbon into CH2NH2." if reduce else ""),
            "Separate stages on one unhindered primary or secondary alcohol. "
            "Assume polar aprotic displacement and isolation between stages.",
            "C[C@H](O)CC", "alcohol to aminomethyl" if reduce else "alcohol to nitrile")
    add(_KEY, _NAME,
        "Cyanide adds at beta. Protonation restores the ketone; complete nitrile "
        "hydrolysis gives a carboxylic acid. Borane reduction and workup give CH2OH.",
        "One enone. Assume separate aqueous hydrolysis, dry selective reduction "
        "and aqueous workup; any remote alcohol survives.",
        "O=C1C=CCCC1", _NAME)


def _chain_key(stages):
    if len(stages) not in (2, 4) or stages[1] not in {
            ("nacn",), ("kcn",), ("sodium cyanide",), ("potassium cyanide",)}:
        return None
    if len(stages) == 4 and (stages[2] != ("lialh4",) or stages[3] not in {
            ("h3o+",), ("h2o",), ("aqueous workup",), ("dilute h3o+",)}):
        return None
    for key, (agent, reduce) in _CHAINS.items():
        if reduce == (len(stages) == 4) and any(
                tuple(sorted((agent.lower(), base))) == stages[0] for base in ("et3n", "triethylamine")):
            return key
    return None


def _alcohol(m):
    hits = m.GetSubstructMatches(Chem.MolFromSmarts("[CH2,CH;X4;!R]-[OH]"))
    if len(hits) != 1 or len(Chem.GetMolFrags(m)) != 1 or m.GetStereoGroups():
        return None
    center, oxygen = hits[0]
    for a in m.GetAtoms():
        if a.GetFormalCharge() or a.GetNumRadicalElectrons() or a.GetIsotope() or a.GetAtomMapNum():
            return None
        if a.GetIdx() != oxygen and (a.GetAtomicNum() != 6 or not (
                a.GetIsAromatic() or a.GetHybridization() == Chem.HybridizationType.SP3)):
            return None
    if any(a.GetIsAromatic() or a.GetTotalNumHs() < 2
           for a in m.GetAtomWithIdx(center).GetNeighbors() if a.GetIdx() != oxygen):
        return None
    return center, oxygen


def _inventory(key):
    agent, reduce = _CHAINS[key]
    _, prefix, suffix = _ACTIVATE[agent]
    inputs = prefix + "Cl" + suffix + ".CCN(CC)CC.[C-]#N"
    extras = (prefix + "[O-]" + suffix, "CC[NH+](CC)CC", "[Cl-]")
    if reduce:
        inputs += ".[H-].[H-].[OH3+].[OH3+]"
        extras += ("O", "O")
    return inputs, extras


def _compose(m, key, medium, temperature, notes):
    site = _alcohol(m)
    if not site or medium or temperature is not None:
        notes.append("Require one unhindered acyclic alcohol site and separate stage conditions.")
        return []
    agent, reduce = _CHAINS[key]
    templates = [_ACTIVATE[agent][0], "sulfonate to nitrile"]
    if reduce:
        templates.append("LiAlH4 nitrile reduction")
    steps = []
    current = m
    for template in templates:
        report = _reaction_outcomes(current, template, explain=True)
        if (report["hit_match_cap"] or report["invalid_outcomes"] or len(report["outcomes"]) != 1
                or len(report["outcomes"][0]) != 1):
            notes.append(f"No unique supported intermediate at {template}.")
            return []
        product, = report["outcomes"][0]
        steps.append({"template": template, "product": product})
        current = Chem.MolFromSmiles(product)
    c, o = site
    inputs, extras = _inventory(key)
    cn = m.GetNumAtoms() + Chem.MolFromSmiles(inputs.split(".[C-]")[0]).GetNumAtoms()
    changes = {"cyanide_stages": key, "net_inputs": inputs, "coproducts": extras, "steps": steps,
               "broken_bonds": [(c, o)], "formed_bonds": [(c, cn)],
               "bond_order_changes": [(cn, cn + 1, 3, 1)] if reduce else []}
    row = _row(product, "alcohol homologation via cyanide",
               "alcohol to aminomethyl" if reduce else "alcohol to nitrile",
               f"Activate O[{o}] without breaking C[{c}]–O. Cyanide carbon replaces O at C[{c}] by SN2.",
               "Invert the attacked carbon once; retain remote configurations.", changes)
    row["sites"] = {1: (0, c), 2: (0, o)}
    notes.append("Net stages, not elementary arrows. Model NaCN/KCN as cyanide without counterion; "
                 "elimination may compete at secondary sites.")
    if reduce:
        notes.append("Isolate the nitrile before dry reduction. Count two hydride and two proton "
                     "equivalents; omit aluminum salts. Acid gives ammonium; free amine assumes basification.")
    return [row]


def _site(m):
    sites = m.GetSubstructMatches(_ENONE)
    if len(sites) != 1 or len(Chem.GetMolFrags(m)) != 1 or m.GetStereoGroups():
        return None
    _, carbon, oxygen, alpha, beta = sites[0]
    for a in m.GetAtoms():
        if a.GetFormalCharge() or a.GetIsotope() or a.GetNumRadicalElectrons() or a.GetAtomMapNum():
            return None
        if a.GetAtomicNum() == 6:
            if (a.GetIdx() not in (carbon, alpha, beta) and not a.GetIsAromatic()
                    and a.GetHybridization() != Chem.HybridizationType.SP3):
                return None
        elif a.GetIdx() != oxygen and (
                a.GetAtomicNum() != 8 or a.GetTotalNumHs() != 1
                or a.GetNeighbors()[0].GetHybridization() != Chem.HybridizationType.SP3):
            return None
    return sites[0]


def _predict(m, key, medium, temperature, notes):
    if key in _CHAINS:
        return _compose(m, key, medium, temperature, notes)
    site = _site(m)
    if key != _KEY or not site:
        notes.append("Require a single neutral enone without competing unsaturation or carbonyls.")
        return []
    if medium not in {"", "thf", "drythf", "ether", "diethylether", "dryether"} or temperature is not None:
        notes.append("Require separate stage conditions. Specify only the dry borane solvent "
                     "and leave the overall temperature unset.")
        return []
    _, _, _, alpha, beta = site
    # Bracketed [CH] otherwise keeps a fixed H count after the pi bond is lost.
    source = Chem.Mol(m)
    atom = source.GetAtomWithIdx(alpha)
    atom.SetNumExplicitHs(0)
    atom.SetNoImplicit(False)
    source.UpdatePropertyCache()
    (product,), = _NET.RunReactants((source,))
    Chem.SanitizeMol(product)
    cn = m.GetNumAtoms() + 1
    changes = {"cyanide_stages": key, "net_inputs": _INPUTS, "coproducts": _EXTRAS,
               "bond_order_changes": [(alpha, beta, 2, 1)], "broken_bonds": [(cn, cn + 1)],
               "formed_bonds": [(beta, cn), (cn, cn + 2)]}
    row = _row(Chem.MolToSmiles(product), _NAME, _NAME,
               f"Cyanide carbon becomes CH2OH at beta C[{beta}]; alpha C[{alpha}] gains H.",
               "No face or new configuration assigned. Preserve remote spatial configuration.",
               changes)
    row["sites"] = {i: (0, j) for i, j in enumerate(site, 1)}
    notes.append("Conditional net product only: assume 1,4 rather than 1,2 addition, "
                 "complete acidic hydrolysis beyond the amide, isolation and drying, then "
                 "controlled BH3 reduction of COOH without ketone reduction. Assume any "
                 "alcohol survives workup; extra reagent consumption and cyclic hemiacetal "
                 "equilibria are not modeled. Acid counterions omitted; no elementary replay.")
    return [row]


def _endpoint(m, row, key):
    """Rebuild from the substrate independently of the reaction SMARTS."""
    if key in _CHAINS:
        site = _alcohol(m)
        inputs, extras = _inventory(key)
        if (not site or row.sites != {1: (0, site[0]), 2: (0, site[1])}
                or row.changes.get("net_inputs") != inputs or row.changes.get("coproducts") != extras):
            return None, "", "Inconsistent substitution site or cyanide inventory."
        from ._independent_review import _replace
        graph = Chem.RWMol(m)
        _replace(graph, *site, "CN" if _CHAINS[key][1] else "C#N")
        Chem.SanitizeMol(graph)
        Chem.AssignStereochemistry(graph, cleanIt=True, force=True)
        return graph, "alcohol homologation via cyanide", "Checked one inversion and one new carbon."
    invalid = None, "", "Inconsistent enone site, cyanide stages or inventory."
    site = _site(m)
    if (not site or key != _KEY or row.template != _NAME
            or row.sites != {i: (0, j) for i, j in enumerate(site, 1)}):
        return invalid
    alpha, beta = site[-2:]
    cn = m.GetNumAtoms() + 1
    edits = row.changes
    if (edits.get("cyanide_stages") != key or edits.get("net_inputs") != _INPUTS
            or edits.get("coproducts") != _EXTRAS
            or edits.get("bond_order_changes") != [(alpha, beta, 2, 1)]
            or edits.get("broken_bonds") != [(cn, cn + 1)]
            or edits.get("formed_bonds") != [(beta, cn), (cn, cn + 2)]):
        return invalid
    graph = Chem.RWMol(m)
    graph.RemoveBond(alpha, beta)
    graph.AddBond(alpha, beta, Chem.BondType.SINGLE)
    for idx in (alpha, beta):
        graph.ReplaceAtom(idx, Chem.Atom(6))
        for bond in graph.GetAtomWithIdx(idx).GetBonds():
            if bond.GetBondDir() in (Chem.BondDir.ENDUPRIGHT, Chem.BondDir.ENDDOWNRIGHT):
                bond.SetBondDir(Chem.BondDir.NONE)
    carbon = graph.AddAtom(Chem.Atom(6))
    graph.AddBond(beta, carbon, Chem.BondType.SINGLE)
    graph.AddBond(carbon, graph.AddAtom(Chem.Atom(8)), Chem.BondType.SINGLE)
    Chem.SanitizeMol(graph)
    Chem.AssignStereochemistry(graph, cleanIt=True, force=True)
    return graph, _NAME, "Checked beta hydroxymethylation, retained ketone, K+, NH4+, boric acid and H2."
