"""Bounded forward inventory expansion and priorities for the AND–OR planner."""

from collections import Counter, defaultdict
from functools import lru_cache
from itertools import product

from rdkit import Chem
from rdkit.Chem import rdChemReactions

from ._skeleton import _carbon_graphs, _skeleton
from ._site_competition import _conflict
from ._ring_extensions import _STEPS as _RING_EXTENSIONS
from ._thp_routes import _STEPS as _THP_STEPS
from ._isoxazole_routes import _STEPS as _ISOXAZOLE_STEPS
from ._advanced_families import (
    _DISCOVERY_STEPS,
    _NBH, _AUX_RELEASE, _ACYL_AUX, _SULFIDE_ROUTE, _BENZYLIC_HYDROGENOLYSIS, _ALKYNE_RELEASE,
    _SULFAMATE_STEPS, _DMP_STEPS, _PYRAZOLE_CHLORINATION, _SCN_STEPS, _SCN_ACTIVATION,
    _THIOETHER_STEPS, _NBS_METHYL, _BENZOTHIOPHENE, _URACIL_STEPS, _RING_DONORS, _THIO_KETONE,
    _EXPLICIT_PARTNERS, _AMINE_ANHYDRIDE, _KETONE_ACYL, _PYRAZOLE_CLOSURES, _ISOINDOLINE_STEPS,
    _FORMAMIDE_IMIDE, _PHTHALIC, _CAPTURE_STEPS,
    _SULFONYL_STEPS, _CN_SULFONATE, _O_SULFONYL, _VINYL_ETHER,
    _AMMONIA, _CN_ACTIVATION, _CN_ALKYL, _CN_ARYL, _FURTHER_OXIDATION, _LACTAM, _NBZ, _NBZ2,
    _ARYL_OBZ, _ARYL_ALCOHOL, _AZA_STEPS, _DOEBNER, _HCN_STEPS, _IMIDE_STEPS, _OXADIAZOLE, _HANTZSCH, _THIENOIC,
)
from .planning import reaction_outcomes
from .registry import reaction_registry


# Use explicit forward rules, including reactions with no useful finite inverse
# (cleavages, hydrogenations, and deprotections). Never invert by guessing a
# discarded fragment. Level two can join independently prepared partners.
_bridges = (
    *_DISCOVERY_STEPS, "SNAr amination", "aza-Michael addition",
    *_RING_EXTENSIONS, *_THP_STEPS, *_ISOXAZOLE_STEPS,
    _KETONE_ACYL, *_PYRAZOLE_CLOSURES, *_ISOINDOLINE_STEPS, *_CAPTURE_STEPS,
    *_THIOETHER_STEPS, _NBS_METHYL, *_URACIL_STEPS, *_EXPLICIT_PARTNERS,
    *_SULFAMATE_STEPS, *_DMP_STEPS, _PYRAZOLE_CHLORINATION, *_SCN_STEPS,
    _BENZYLIC_HYDROGENOLYSIS, _ALKYNE_RELEASE,
    *_SULFIDE_ROUTE,
    _NBH, _AUX_RELEASE, "secondary amine reductive amination", "LiAlH4 nitrile reduction",
    *_SULFONYL_STEPS, _O_SULFONYL, _CN_SULFONATE, _VINYL_ETHER,
    *_IMIDE_STEPS, *_HCN_STEPS, _ARYL_OBZ, _ARYL_ALCOHOL, *_AZA_STEPS, _DOEBNER,
    _LACTAM, *_HANTZSCH, *_RING_DONORS, _OXADIAZOLE, _NBZ, _NBZ2, _AMMONIA, _FURTHER_OXIDATION, _THIENOIC,
    _CN_ACTIVATION, _CN_ALKYL, _CN_ARYL, "nitrile alpha alkylation",
    "alkene hydrogenation", "alkyne complete hydrogenation", "alkyne partial hydrogenation",
    "alkene hydration", "terminal alkene hydroboration", "alkene hydrohalogenation",
    "anti-Markovnikov HBr addition", "HCl addition", "bromination", "epoxidation",
    "epoxide hydrolysis", "reductive ozonolysis", "oxidative alkene cleavage",
    "allylic bromination", "benzylic bromination", "radical bromination",
    "dehydrohalogenation", "halide to alcohol", "halide to nitrile",
    "PBr3 alcohol substitution", "alcohol to chloride", "alcohol dehydration",
    "Grignard formation", "organolithium formation", "Wittig ylide formation",
    "Grignard carboxylation", "Grignard addition to CO2", "Grignard epoxide opening", "Grignard addition",
    "Grignard nitrile addition", "Kumada coupling", "Suzuki coupling",
    "Wittig reaction", "Diels-Alder", "Friedel-Crafts acylation",
    "Friedel-Crafts methylation", "Friedel-Crafts ethylation",
    "Friedel-Crafts cyclopentylation", "Friedel-Crafts cyclohexylation",
    "Friedel-Crafts propionylation", "Friedel-Crafts isobutyrylation",
    "Friedel-Crafts sec-butylation", "Friedel-Crafts isopropylation",
    "Gattermann-Koch formylation", "Gattermann-Koch formylation with CO",
    "aromatic bromination", "aromatic chlorination",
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
    "dimethyl acetal hydrolysis", "diethyl acetal hydrolysis", "dithiane hydrolysis", "Mozingo reduction",
    "haloform cleavage", "terminal alkene metathesis", "primary amine sulfonyl deprotection",
    "ester aminolysis", "transesterification", "lactone alcoholysis",
    "acid chloride aminolysis", "acid chloride Gilman acylation",
    "ester enolate acylation", "malonic ester alkylation", "acetoacetic ester alkylation",
    "internal primary amine epoxide opening", "amine alkylation", "enamine formation",
    "reductive amination", "Gilman substitution", "Gilman conjugate addition",
    "Sonogashira coupling", "Heck coupling",
    "halide to primary amine", "azide reduction", "NaBH4 ketone reduction",
    "Cbz alcohol deprotection", "Fmoc alcohol deprotection", "Cbz amine deprotection",
    "Fmoc deprotection",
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


def _frontier_priority(target, mandatory, waypoint, cuts):
    """Order proposals only. Skeleton keys must never stand in for inventory."""
    goal = Chem.MolFromSmiles(target)
    needed = {s for cut in cuts for s in cut}
    graphs = _carbon_graphs(needed)
    # A protected precursor may still lack fragments attached via N or O.
    # Keep repeated fragments distinct when comparing it with a reverse cut.
    split_cuts = [Counter(g.split(".")) for g in graphs if "." in g]
    pieces = set(_skeleton(target)[0].split(".")) - {""}

    def priority(s):
        mol = Chem.MolFromSmiles(s)
        graph, size, *_ = _skeleton(s)
        retained = goal.HasSubstructMatch(mol, useChirality=True)
        # A leaving group or mask can contribute a separate carbon fragment.
        # Compare connected components before considering whole-feed size.
        shared = pieces.intersection(graph.split("."))
        coverage = max((part.count("C") for part in shared), default=0)
        partial = False
        if coverage and split_cuts:
            parts = Counter(graph.split("."))
            partial = any(parts <= cut for cut in split_cuts)
        return (s != mandatory, s != waypoint, s not in needed, -coverage,
                graph not in graphs, not retained, not partial,
                -size if retained or graph in graphs or partial else 0, s)

    return priority


def _reactant_sets(patterns, partners, batch):
    """Match each slot once per molecule. Include new partners in either slot."""
    slots = []
    for pattern in patterns:
        pool = batch if len(patterns) == 1 else partners
        matches = [s for s, mol in pool.items() if mol.HasSubstructMatch(pattern)]
        if not matches:
            return
        slots.append(matches)
    for inputs in product(*slots):
        if any(s in batch for s in inputs):
            yield inputs


def _forward_index(stock, depth, budget, issues, excluded, priority):
    """Map exact products to incoming edges. Search joins one edge at a time."""
    incoming = defaultdict(list)
    expanded = set()
    truncated = False
    if not depth or not stock:
        return incoming, expanded, False
    level = sorted(stock, key=priority if len(stock) > budget else None)
    inventory = {}
    rules = [(name, _patterns(name)) for name in _bridges if name not in excluded]
    if "enolate alkylation" not in excluded:
        # An auxiliary has no unique inverse. Follow the exact supplied ring
        # and its configuration from the stock side of the search.
        rules.append(("enolate alkylation", (Chem.MolFromSmarts(_ACYL_AUX),
                                              _patterns("enolate alkylation")[1])))
    for layer in range(depth):
        remaining = budget - len(expanded)
        batch = {s: Chem.MolFromSmiles(s) for s in level[:remaining]}
        truncated |= len(level) > remaining
        partners = {**inventory, **batch}
        following = set()
        expanded.update(batch)
        for name, patterns in rules:
            for inputs in _reactant_sets(patterns, partners, batch):
                report = reaction_outcomes(inputs[0], name, *inputs[1:], max_outcomes=32)
                truncated |= report["hit_match_cap"]
                if report["blocked"] or report["hit_match_cap"] or report["invalid_outcomes"]:
                    continue
                for product in dict.fromkeys(p for group in report["outcomes"] for p in group):
                    # A site conflict that would fail reverse replay cannot
                    # count as an exact meeting or seed the next layer.
                    if (product not in stock and product not in inputs
                            and not any(_conflict(partners[s], name, product) for s in inputs)):
                        incoming[product].append((inputs, name))
                        following.add(product)
        inventory = partners
        if truncated and len(expanded) >= budget:
            break
        if layer + 1 < depth:
            # A newly activated one-carbon donor can be crowded out by many
            # derivatives of a large ring. Only promote it when an existing
            # partner matches the other slot of a permitted coupling.
            closures = [patterns[0] for name, patterns in rules if name in (
                _BENZOTHIOPHENE, _THIO_KETONE, _OXADIAZOLE, "halohydrin closure", _NBZ)]
            # Esterification can remove a competing OH while leaving a free
            # amine. Only prioritize that handle if an acyl donor is present.
            handles = [patterns[0] for name, patterns in rules
                       if name in (_AMINE_ANHYDRIDE, "alcohol acylation with acid chloride",
                                   *_PYRAZOLE_CLOSURES, _FORMAMIDE_IMIDE)
                       and any(m.HasSubstructMatch(patterns[1]) for m in inventory.values())]
            ready = set()
            for s in following - expanded:
                # A coupling can assemble a cyclization substrate whose
                # skeleton still differs from the target by the closing bond.
                if any(len(inputs) == 2 or rx == _PHTHALIC for inputs, rx in incoming[s]):
                    mol = Chem.MolFromSmiles(s)
                    if any(mol.HasSubstructMatch(pattern) for pattern in closures + handles):
                        ready.add(s)
                if not any(rx in (_CN_ACTIVATION, _SCN_ACTIVATION) for _, rx in incoming[s]):
                    continue
                ion = Chem.MolFromSmiles(s)
                if any(len(patterns) == 2 and ion.HasSubstructMatch(patterns[1])
                       and any(m.HasSubstructMatch(patterns[0]) for m in inventory.values())
                       for _, patterns in rules):
                    ready.add(s)
            level = sorted(following - expanded, key=lambda s: (s not in ready, priority(s)))
    if truncated:
        issues.add("Forward frontier capped; some stock expansions or products were omitted.")
    return incoming, expanded, truncated


def _retained_partner(mol, partner):
    """Recognize one new C–X bond to an otherwise intact stock X–H partner."""
    # Symmetry can map the same atom set with the original NH on a
    # different ring nitrogen. Check embeddings, not just sets of atoms.
    for match in mol.GetSubstructMatches(partner, useChirality=True, uniquify=False):
        joined = False
        for atom, index in zip(partner.GetAtoms(), match):
            actual = mol.GetAtomWithIdx(index)
            if atom.GetIsotope() != actual.GetIsotope() or atom.GetFormalCharge() != actual.GetFormalCharge():
                break
            if actual.GetDegree() == atom.GetDegree() and actual.GetTotalNumHs() == atom.GetTotalNumHs():
                continue
            if (joined or atom.GetAtomicNum() not in (7, 8, 16)
                    or actual.GetTotalNumHs() + 1 != atom.GetTotalNumHs()
                    or actual.GetDegree() != atom.GetDegree() + 1):
                break
            joined = any(b.GetOtherAtomIdx(index) not in match and b.GetOtherAtom(actual).GetAtomicNum() == 6
                         and b.GetBondType() == Chem.BondType.SINGLE for b in actual.GetBonds())
            if not joined:
                break
        else:
            if joined:
                return True
    return False


# Require two carbon neighbours: the carbonyl itself satisfies a one-carbon query.
_ACYL_DONOR = Chem.MolFromSmarts("[#6]-[CX3;+0](=[O;D1])-!@[Cl,Br,$([OX2;+0](-[#6])-[#6])]")
_ACYL_JOIN = Chem.MolFromSmarts("[#6]-[CX3;+0](=[O;D1])-!@[c,n,N,O,S;H0,H1;+0]")
_SULFONYL_PAIR = (
    Chem.MolFromSmarts("[#6]-[S;+0](=O)(=O)-!@Cl"),
    Chem.MolFromSmarts("[#6]-[S;+0](=O)(=O)-!@[N;+0;H0,H1]"),
)
_BOC_PAIR = (
    Chem.MolFromSmarts("[CH3]C([CH3])([CH3])OC(=O)-!@OC(=O)OC([CH3])([CH3])[CH3]"),
    Chem.MolFromSmarts("[CH3]C([CH3])([CH3])OC(=O)-!@[N;+0;H0,H1]"),
)
_HALIDE_DONOR = Chem.MolFromSmarts("[CH2,CH3,c;+0]-!@[F,Cl,Br,I;D1]")
_HETERO_JOIN = Chem.MolFromSmarts("[CH2,CH3,c;+0]-!@[N,O,S,n;H0,H1;+0]")
_METAL_ARM = Chem.MolFromSmarts("[#6]-!@[Li,Mg,Zn,Sn,B]")
_CARBON_JOIN = Chem.MolFromSmarts("[CH2,CH3,c;+0]-!@[#6]")


def _joined_parts(mol, carbon, site):
    """Label the donor end and return the intact hydrogen-capped partner."""
    bond = mol.GetBondBetweenAtoms(carbon, site)
    split = Chem.FragmentOnBonds(mol, [bond.GetIdx()], dummyLabels=[(0, 0)])
    dummy = next(a for a in split.GetAtomWithIdx(site).GetNeighbors() if not a.GetAtomicNum())
    dummy.SetAtomicNum(1)
    indices = []
    arm, partner = Chem.GetMolFrags(split, asMols=True, sanitizeFrags=False, fragsMolAtomMapping=indices)
    if site in indices[0]:
        arm, partner = partner, arm
    return Chem.MolToSmiles(arm), partner


def _halide_arms(feeds, *, include_fluoride=True):
    for feed in feeds:
        if "." in feed or "*" in feed or not any(x in feed for x in ("Cl", "Br", "I", "F")):
            continue
        mol = Chem.MolFromSmiles(feed)
        for carbon, halogen in mol.GetSubstructMatches(_HALIDE_DONOR):
            # A primary alkyl fluoride is not an ordinary SN2 donor.
            if mol.GetAtomWithIdx(halogen).GetAtomicNum() == 9 and (
                    not include_fluoride or not mol.GetAtomWithIdx(carbon).GetIsAromatic()):
                continue
            yield _joined_parts(mol, carbon, halogen)[0]


def _metal_arms(feeds):
    for feed in feeds:
        if "." in feed or "*" in feed or not any(x in feed.replace("Br", "") for x in ("Li", "Mg", "Zn", "Sn", "B")):
            continue
        mol = Chem.MolFromSmiles(feed)
        for carbon, metal in mol.GetSubstructMatches(_METAL_ARM):
            yield _joined_parts(mol, carbon, metal)[0]


def _carbon_pairs(stock, prepared):
    # Keep the two orientations separate without building a Cartesian product.
    for donors, partners in ((stock, prepared), (prepared, stock)):
        metals = set(_metal_arms(partners))
        if metals:
            arms = set(_halide_arms(donors, include_fluoride=False))
            if arms:
                yield arms, metals


def _carbon_meeting(smiles, pairs):
    """Match both attachment points; a plausible join is only a queue hint."""
    if not pairs or "." in smiles or "*" in smiles:
        return False
    mol = Chem.MolFromSmiles(smiles)
    for carbon, site in mol.GetSubstructMatches(_CARBON_JOIN, uniquify=False):
        arm = _joined_parts(mol, carbon, site)[0]
        if any(arm in donors and _joined_parts(mol, site, carbon)[0] in metals
               for donors, metals in pairs):
            return True
    return False


def _halide_meeting(smiles, arms, prepared):
    """Order a substitution when both full fragments meet, not just carbon graphs."""
    if "." in smiles or "*" in smiles:
        return False
    mol = Chem.MolFromSmiles(smiles)
    for carbon, site in mol.GetSubstructMatches(_HETERO_JOIN):
        arm, partner = _joined_parts(mol, carbon, site)
        if arm in arms and not Chem.SanitizeMol(partner, catchErrors=True):
            if Chem.MolToSmiles(Chem.RemoveHs(partner)) in prepared:
                return True
    return False


def _acyl_splits(smiles, pattern):
    """Key a transferable arm at its attachment point; cap the other side with H."""
    if "." in smiles or "*" in smiles or "O" not in smiles or "=" not in smiles:
        return
    mol = Chem.MolFromSmiles(smiles)
    # Either side of a diaryl ketone can be the transferred arm.
    for _, carbon, _, site in mol.GetSubstructMatches(pattern, uniquify=False):
        yield _joined_parts(mol, carbon, site)
    # Keep the complete labelled arm, including both sulfonyl oxygens.
    # Boc2O can transfer either half; do not merge isotope-distinct arms.
    side = int(pattern is _ACYL_JOIN)
    if "S" in smiles:
        for _, sulfur, _, _, site in mol.GetSubstructMatches(_SULFONYL_PAIR[side]):
            yield _joined_parts(mol, sulfur, site)
    if smiles.count("O") >= (2 if side else 5):
        sites = {(m[5], m[7]) for m in mol.GetSubstructMatches(_BOC_PAIR[side], uniquify=False)}
        for carbon, site in sorted(sites):
            yield _joined_parts(mol, carbon, site)


def _acyl_meeting(smiles, arms, prepared):
    """Match an intact one-step product before acylation, never accept a route."""
    for arm, partner in _acyl_splits(smiles, _ACYL_JOIN):
        if arm not in arms:
            continue
        if Chem.SanitizeMol(partner, catchErrors=True):
            continue
        if Chem.MolToSmiles(Chem.RemoveHs(partner)) in prepared:
            return True
    return False


@lru_cache(None)
def _mapped_motifs(name):
    """Join query positions by template map, never by serialized atom order."""
    if len(_patterns(name)) != 2:
        return ()
    rule = rdChemReactions.ReactionFromSmarts(reaction_registry[name]["smarts"])
    # GetProductTemplate returns a view owned by the reaction.
    product = Chem.Mol(rule.GetProductTemplate(0))
    positions = {a.GetAtomMapNum(): a.GetIdx() for a in product.GetAtoms() if a.GetAtomMapNum()}
    if len(positions) < 7:
        return ()
    slots = []
    for slot in _patterns(name):
        pairs = [(a.GetIdx(), positions[a.GetAtomMapNum()]) for a in slot.GetAtoms()
                 if a.GetAtomMapNum() in positions]
        if 3 <= len(pairs) < len(positions):
            slots.append((slot, product, pairs))
    return tuple(slots)


def _stock_motifs(stock, excluded):
    """Index full donor matches, including the labels on the surviving atoms."""
    by_size = defaultdict(list)
    for s in sorted(stock):
        if "." not in s and "*" not in s:
            mol = Chem.MolFromSmiles(s)
            by_size[mol.GetNumAtoms()].append(mol)
    for name in _DISCOVERY_STEPS:
        if name in excluded:
            continue
        for query, product, pairs in _mapped_motifs(name):
            for mol in by_size[query.GetNumAtoms()]:
                seen = set()
                for match in mol.GetSubstructMatches(query, useChirality=True, uniquify=False, maxMatches=64):
                    labels = tuple((j, mol.GetAtomWithIdx(match[i]).GetAtomicNum(),
                                    mol.GetAtomWithIdx(match[i]).GetIsotope()) for i, j in pairs)
                    if labels not in seen:
                        seen.add(labels)
                        yield product, labels


def _has_stock_motif(mol, motifs):
    for query, labels in motifs:
        for match in mol.GetSubstructMatches(query, uniquify=False, maxMatches=64):
            if all(mol.GetAtomWithIdx(match[i]).GetAtomicNum() == element and
                   mol.GetAtomWithIdx(match[i]).GetIsotope() == isotope for i, element, isotope in labels):
                return True
    return False


def _priority_function(search, stock, incoming, *, max_steps=None, excluded=(), supported_joins=()):
    # Only a direct edge from actual stock qualifies. A deeper forward
    # proposal may itself require several unresolved preparations.
    ready = {s for s, edges in incoming.items()
             if any(all(feed in stock for feed in inputs) for inputs, _ in edges)}
    graphs = _carbon_graphs(stock)
    nearby = _carbon_graphs(incoming)
    split_feeds = [Counter(g.split(".")) for g in graphs if "." in g]
    # A complete N/O/S partner plus the skeleton of a one-step stock
    # product is stronger evidence than an arbitrary carbon partition.
    partners = defaultdict(list)
    ready_graphs = _carbon_graphs(ready)
    acyl_arms = set()
    halide_arms = set()
    prepared_halides = set()
    carbon_pairs = ()
    prepared_acyl = set()
    prepared = set()
    motifs = ()
    if ready_graphs and search in ("guided", "hybrid", "learned"):
        if max_steps is not None and max_steps >= 3:
            motifs = tuple(_stock_motifs(stock, excluded))
        acyl_arms = {arm for feed in stock for arm, _ in _acyl_splits(feed, _ACYL_DONOR)}
        halide_arms = set(_halide_arms(stock))
        if acyl_arms or halide_arms or (max_steps and max_steps >= 3):
            # A net carbon deficit rules out this edge as evidence for a
            # fully supplied partner. Equal counts are not proof of tracing.
            prepared = {s for s in ready if any(
                all(x in stock for x in inputs) and sum(_skeleton(x)[1] for x in inputs) >= _skeleton(s)[1]
                for inputs, _ in incoming[s])}
            if max_steps and max_steps >= 3:
                # Either side may be made first. Keep the orientations
                # separate: two prepared partners would need an extra step.
                prepared_halides = set(_halide_arms(prepared))
                carbon_pairs = tuple(_carbon_pairs(stock, prepared))
                prepared_acyl = {arm for s in prepared for arm, _ in _acyl_splits(s, _ACYL_DONOR)}
        for feed in stock:
            graph = _skeleton(feed)[0]
            if graph and "." not in feed and any(x in feed for x in ("N", "O", "S", "nH")):
                partner = Chem.MolFromSmiles(feed)
                if any(a.GetAtomicNum() in (7, 8, 16) and a.GetTotalNumHs() for a in partner.GetAtoms()):
                    partners[graph].append(partner)
    partner_parts = [(Counter(g.split(".")), candidates) for g, candidates in partners.items()]
    counts = {_skeleton(s)[1] for s in stock}

    def environments(s):
        # Count local bonding patterns rather than treating every carbon
        # skeleton of the same size as equally close to the inventory.
        mol = Chem.MolFromSmiles(s)
        for atom in mol.GetAtoms():
            yield atom.GetAtomicNum(), tuple(sorted(
                (b.GetOtherAtom(atom).GetAtomicNum(), b.GetBondTypeAsDouble())
                for b in atom.GetBonds()))

    known = {env for s in stock for env in environments(s)} if search in ("guided", "learned", "hybrid") else set()
    hint = None
    if search == "learned" and stock:
        from ._route_ranker import _stock_hint

        hint = _stock_hint(stock)

    @lru_cache(None)
    def distance(s, allow_join, allow_acyl):
        if s in incoming:
            return 1
        if allow_join and s in supported_joins and search in ("guided", "hybrid", "learned"):
            return 0
        if allow_acyl and _carbon_meeting(s, carbon_pairs):
            return 0
        if allow_acyl and ((prepared_halides and _halide_meeting(s, prepared_halides, stock)) or
                           (prepared_acyl and _acyl_meeting(s, prepared_acyl, stock))):
            # Both fragments match exactly. A real one-step meeting still
            # has the separate ready bonus, and replay charges both steps.
            return 0
        if allow_acyl and prepared and (
                (acyl_arms and _acyl_meeting(s, acyl_arms, prepared)) or
                (halide_arms and _halide_meeting(s, halide_arms, prepared))):
            # Stronger than a skeleton match but no exact-meeting bonus.
            return 1
        graph, size, _, rings, _ = _skeleton(s)
        if graph in graphs:
            return 2
        # A multi-atom stock partner can enter a new ring or form C-C
        # bonds, destroying a skeleton match. This is only a queue hint:
        # no second forward layer, new intermediate or free reaction.
        if allow_acyl and motifs and _has_stock_motif(Chem.MolFromSmiles(s), motifs):
            return 2
        if graph in nearby:
            return 3
        # One heteroatom coupling can join a prepared skeleton and a stock
        # fragment without changing their C-C edges (e.g. N-alkylation).
        if "." in graph:
            parts = graph.split(".")
            components = Counter(parts)
            if allow_join:
                for fragment, candidates in partner_parts:
                    if fragment < components and ".".join(sorted((components - fragment).elements())) in ready_graphs:
                        mol = Chem.MolFromSmiles(s)
                        if any(_retained_partner(mol, partner) for partner in candidates):
                            return 2
            for part in set(parts) & graphs:
                rest = parts.copy()
                rest.remove(part)
                if ".".join(rest) in nearby:
                    return 4
            # Removing heteroatoms can split a single stock molecule into
            # several carbon components. Consume the entire multiset once.
            if split_feeds:
                for feed in split_feeds:
                    if feed < components and ".".join(sorted((components - feed).elements())) in nearby:
                        return 4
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
        # Preparing a partner and then coupling it takes at least two
        # operations. With one left, keep only the ordinary distance hint.
        allow_join = max_steps is None or len(chain) + 2 <= max_steps
        allow_acyl = max_steps is None or len(chain) + len(missing) + 1 <= max_steps
        guide = sum(distance(s, allow_join, allow_acyl) for s in missing)
        if search == "astar":
            return (bound, guide)
        if search == "hybrid" and chain and any(s not in incoming for s in missing):
            from ._bond_ranker import _bonus
            guide -= _bonus(chain[-1])
        if hint:
            # Never override an exact forward meeting or change the step
            # bound. Learned distances only reorder pending reverse states.
            guide += sum(hint(s) for s in sorted(missing) if s not in incoming)
        # Keep following a convergent disconnection that has already solved
        # one branch. Count distinct stock, not repeated use of the same feed.
        anchored = {s for step in chain if len(step["inputs"]) == 2
                    for s in step["inputs"] if s in stock}
        # A stock partner alone should not outweigh an exact meeting for
        # every leaf. This orders pending states; replay still decides.
        bonus = 4 if missing and missing <= ready else 0
        # Among exact meetings, follow a stocked, already masked coupling
        # before exposing a second nitrogen to the acylating agent.
        if (bonus and len(chain) == 1 and chain[0]["reaction"] in
                ("Boc deprotection", "Cbz amine deprotection") and
                any(rx in ("acid chloride aminolysis", "amide formation", "ester aminolysis")
                    and all(feed in stock for feed in inputs)
                    for s in missing for inputs, rx in incoming[s])):
            bonus += 5
        return (len(chain) + 2 * guide - 4 * len(anchored) - bonus, bound)

    return priority


def _cost(step):
    return 1 + 4 * (step["selectivity"] in ("minor", "alternative")) + (step["alternatives"] > 0)
