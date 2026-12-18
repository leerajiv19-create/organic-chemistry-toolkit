"""Bounded forward inventory expansion and priorities for the AND–OR planner."""

from collections import defaultdict
from functools import lru_cache

from rdkit import Chem
from rdkit.Chem import rdChemReactions

from ._skeleton import _skeleton
from .planning import reaction_outcomes
from .registry import reaction_registry


# Use explicit forward rules, including reactions with no useful finite inverse
# (cleavages, hydrogenations, and deprotections). Never invert by guessing a
# discarded fragment. Level two can join independently prepared partners.
_bridges = (
    "alkene hydrogenation", "alkyne complete hydrogenation", "alkyne partial hydrogenation",
    "alkene hydration", "terminal alkene hydroboration", "alkene hydrohalogenation",
    "anti-Markovnikov HBr addition", "HCl addition", "bromination", "epoxidation",
    "epoxide hydrolysis", "reductive ozonolysis", "oxidative alkene cleavage",
    "allylic bromination", "benzylic bromination", "radical bromination",
    "dehydrohalogenation", "halide to alcohol", "halide to nitrile",
    "PBr3 alcohol substitution", "alcohol to chloride", "alcohol dehydration",
    "Grignard formation", "organolithium formation", "Wittig ylide formation",
    "Grignard carboxylation", "Grignard epoxide opening", "Grignard addition",
    "Grignard nitrile addition", "Kumada coupling", "Suzuki coupling",
    "Wittig reaction", "Diels-Alder", "Friedel-Crafts acylation",
    "Friedel-Crafts methylation", "Friedel-Crafts ethylation",
    "Friedel-Crafts cyclopentylation", "Friedel-Crafts cyclohexylation",
    "Friedel-Crafts propionylation", "Friedel-Crafts isobutyrylation",
    "Friedel-Crafts sec-butylation", "Friedel-Crafts isopropylation",
    "Gattermann-Koch formylation", "aromatic bromination", "aromatic chlorination",
    "aromatic nitration", "aromatic nitro reduction", "aromatic dehalogenation",
    "benzylic oxidation", "aniline diazotization", "diazonium hydrolysis",
    "Balz-Schiemann reaction", "Sandmeyer cyanation", "aryl methyl ether cleavage",
    "PCC primary alcohol oxidation", "PCC secondary alcohol oxidation",
    "Jones primary alcohol oxidation", "NaBH4 aldehyde reduction",
    "nitrile hydrolysis", "carboxylic acid reduction", "acid chloride formation",
    "ester hydrolysis", "amide hydrolysis", "LiAlH4 ester reduction",
    "esterification", "amide formation", "Williamson ether synthesis",
    "phenol acylation with anhydride", "phenol acylation with acid chloride",
    "alcohol acylation with acid chloride",
    "TMS deprotection", "TBS deprotection", "cyclic acetal deprotection",
    "cyclic ketal deprotection", "benzyl deprotection", "Boc deprotection",
    "MOM deprotection", "PMB deprotection", "TBDPS deprotection",
    "dimethyl acetal hydrolysis", "dithiane hydrolysis", "Mozingo reduction",
    "haloform cleavage", "terminal alkene metathesis", "primary amine sulfonyl deprotection",
    "ester aminolysis", "transesterification", "lactone alcoholysis",
    "acid chloride aminolysis", "acid chloride Gilman acylation",
    "ester enolate acylation", "malonic ester alkylation", "acetoacetic ester alkylation",
    "internal primary amine epoxide opening", "amine alkylation", "enamine formation",
    "reductive amination", "Gilman substitution", "Gilman conjugate addition",
    "Sonogashira coupling", "Heck coupling",
    "halide to primary amine", "azide reduction", "NaBH4 ketone reduction",
    "Cbz alcohol deprotection", "Fmoc alcohol deprotection",
    "aryl alkyl urea formation", "aryl alkyl thiourea formation", "diaryl sulfide coupling",
    "acetylide alkylation", "internal alkene hydroboration", "sulfonate elimination",
    "Lindlar reduction", "dissolving metal reduction", "terminal alkyne hydration",
    "terminal alkyne hydroboration", "alkyne dibromination", "halohydrin closure",
    "terminal epoxide methoxide opening", "terminal epoxide cyanation",
    "halide to azide", "primary alcohol to azide", "azide alkyne cycloaddition",
    "Miyaura borylation", "aryl pinacol boronate Suzuki coupling",
)


@lru_cache(None)
def _patterns(name):
    rule = rdChemReactions.ReactionFromSmarts(reaction_registry[name]["smarts"])
    return tuple(rule.GetReactants())


def _forward_index(stock, depth, budget, issues, excluded=(), target=None):
    """Map exact products to incoming edges. Search joins one edge at a time."""
    incoming = defaultdict(list)
    expanded = set()
    level = sorted(stock)
    truncated = False
    if not depth or not level:
        return incoming, expanded, False
    # Limit forward work even for a large user inventory.
    inventory = [(s, Chem.MolFromSmiles(s)) for s in level[:budget]]
    goal = Chem.MolFromSmiles(target) if target else None

    def relevance(s):
        fragment = Chem.MolFromSmiles(s)
        # A retained fragment takes priority over an arbitrary SMILES sort.
        # This is a queue heuristic only, never a match or a pruning rule.
        retained = goal is not None and goal.HasSubstructMatch(fragment, useChirality=True)
        return not retained, -fragment.GetNumHeavyAtoms() if retained else 0, s
    for layer in range(depth):
        remaining = budget - len(expanded)
        prepared = [(s, Chem.MolFromSmiles(s)) for s in level[:remaining]] if layer else []
        partners = inventory + prepared
        following = set()
        for s in level:
            if len(expanded) >= budget:
                truncated = True
                break
            expanded.add(s)
            mol = Chem.MolFromSmiles(s)
            for name in _bridges:
                if name in excluded:
                    continue
                patterns = _patterns(name)
                pairs = []
                if mol.HasSubstructMatch(patterns[0]):
                    pairs = [(s,)] if len(patterns) == 1 else [
                        (s, p) for p, m in partners if m.HasSubstructMatch(patterns[1])
                    ]
                # The prepared partner may occupy the second template slot.
                if layer and len(patterns) == 2 and mol.HasSubstructMatch(patterns[1]):
                    pairs.extend((p, s) for p, m in inventory if m.HasSubstructMatch(patterns[0]))
                for inputs in pairs:
                    report = reaction_outcomes(inputs[0], name, *inputs[1:], max_outcomes=32)
                    if report["hit_match_cap"]:
                        truncated = True
                    if report["blocked"] or report["hit_match_cap"] or report["invalid_outcomes"]:
                        continue
                    for group in report["outcomes"]:
                        for product in group:
                            if product not in stock and product not in inputs:
                                incoming[product].append((inputs, name))
                                following.add(product)
        if truncated and len(expanded) >= budget:
            break
        if layer + 1 < depth:
            level = sorted(following - expanded, key=relevance)
    if truncated:
        issues.add("Forward frontier capped; some stock expansions or products were omitted.")
    return incoming, expanded, truncated


def _priority_function(search, stock, incoming):
    graphs = {_skeleton(s)[0] for s in stock} - {""}
    nearby = {_skeleton(s)[0] for s in incoming} - {""}
    counts = {_skeleton(s)[1] for s in stock}

    def environments(s):
        # Count local bonding patterns rather than treating every carbon
        # skeleton of the same size as equally close to the inventory.
        mol = Chem.MolFromSmiles(s)
        for atom in mol.GetAtoms():
            yield atom.GetAtomicNum(), tuple(sorted(
                (b.GetOtherAtom(atom).GetAtomicNum(), b.GetBondTypeAsDouble())
                for b in atom.GetBonds()))

    known = {env for s in stock for env in environments(s)} if search == "guided" else set()

    @lru_cache(None)
    def distance(s):
        if s in incoming:
            return 1
        graph, size, _, rings, _ = _skeleton(s)
        if graph in graphs:
            return 2
        if graph in nearby:
            return 3
        # A guide, not a lower bound: large fragments and rings are often
        # cheaper to obtain by coupling than by changing one group at a time.
        if known:
            return 4 + sum(env not in known for env in environments(s))
        gap = min((abs(size - n) for n in counts), default=0)
        return 4 + min(gap, 8) + min(rings, 3)

    def priority(chain, missing):
        if search == "breadth":
            return (len(chain),)
        cost = sum(_cost(step) for step in chain)
        # Each distinct unsatisfied molecule needs at least one producing step.
        bound = cost + len(missing)
        guide = sum(distance(s) for s in missing)
        if search == "astar":
            return (bound, guide)
        # Keep following a convergent disconnection that has already solved
        # one branch. Count distinct stock, not repeated use of the same feed.
        anchored = {s for step in chain if len(step["inputs"]) == 2
                    for s in step["inputs"] if s in stock}
        return (len(chain) + 2 * guide - 4 * len(anchored), bound)

    return priority


def _cost(step):
    return 1 + 4 * (step["selectivity"] in ("minor", "alternative")) + (step["alternatives"] > 0)
