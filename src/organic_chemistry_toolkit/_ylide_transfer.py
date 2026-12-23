"""Formal Wittig exchange with a preformed or sequentially generated ylide."""

import re
from rdkit import Chem
from rdkit.Chem import rdChemReactions

from ._acyl_exchange import _fragments
from ._carbonyl_flow import _Replay
from ._carbonyl_names import _CHAINS, _aldehyde
from ._carbon_substitution import _DRY
from ._exam_names import _phenyl
from ._exam_stereo import _parity
from ._exam_workups import _row

_KEY = "drawn ylide olefination"
_STAGED = "PPh3 then n-BuLi then aldehyde"
_NAME = "Wittig oxaphosphetane exchange"
_PH3 = "(c1ccccc1)(c1ccccc1)c1ccccc1"
_OXIDE = "O=P" + _PH3
_FEED = "P" + _PH3 + ".[Li]CCCC"
_PRIMARY = Chem.MolFromSmarts("[Br,I;D1]-[CH2;!R]-[#6]")
_ACTIVATED = Chem.MolFromSmarts("[Br,I]-[CH2]-[CX3](=[OX1])-[#6,$([OX2]-[CX4])]")
_ALDEHYDE = Chem.MolFromSmarts("[CH](=[OX1])-[CX4]")
_PHENYL = "c1[cH][cH][cH][cH][cH]1"
_YLIDE = Chem.MolFromSmarts(
    f"[#6]-[CH-]-[P+;D4](-{_PHENYL})(-{_PHENYL})-{_PHENYL}")
_ACYL = Chem.MolFromSmarts("[CH-]-[CX3](=[OX1])")
_ESTER_YLIDE = Chem.MolFromSmarts("[CH-]-[CX3](=[OX1])-[OX2]-[CX4]")
_ARYL_ALDEHYDE = Chem.MolFromSmarts("[CH](=[OX1])-c")
_ESTER = Chem.MolFromSmarts("[#6]-[CX3](=[OX1])-[OX2]-[CX4]")
_EXCHANGE = {
    label: rdChemReactions.ReactionFromSmarts(
        "[#6:1]-[CH:2]=[O:3].[P+:4]-[CH-:5]-[#6:6]>>"
        f"[*:1]/[CH:2]=[CH+0:5]{direction}[*:6].[O:3]=[P+0:4]")
    for label, direction in (("E", "/"), ("Z", "\\"))
}


def _named(label):
    match = re.fullmatch(r"([a-z]+)yl (?:2-)?\(triphenylphosphoranylidene\)acetate", label)
    if match and (chain := _CHAINS.get(match[1])):
        return chain + "OC(=O)[CH-][P+]" + _PH3
    if label == "benzylidenetriphenylphosphorane":
        label = "(benzylidene)triphenylphosphorane"
    match = re.fullmatch(r"\(([^()]*)benzylidene\)triphenylphosphorane", label)
    if match and (aryl := _phenyl(match[1])):
        return "[CH-](" + aryl + ")[P+]" + _PH3


def _ordered_partner(stages):
    if (len(stages) == 3 and stages[0] in {("pph3",), ("p(ph)3",), ("triphenylphosphine",)}
            and stages[1] in {("nbuli",), ("n-buli",), ("n-butyllithium",)}
            and len(stages[2]) == 1):
        return _aldehyde(stages[2][0])


def _register(add, partners):
    add(_KEY, "olefination",
        "Join the aldehyde and ylide carbons; the aldehyde oxygen becomes part of triphenylphosphine oxide.",
        "Use an aliphatic aldehyde and preformed Ph3P+–CH−R under dry conditions. "
        "Aryl aldehydes accept ester-stabilized or benzylidene ylides.",
        "CCC=O", _NAME)
    partners[_KEY] = "C[CH-][P+]" + _PH3
    add(_STAGED, "olefination",
        "Form the phosphonium salt, remove an alpha proton, then add the aldehyde.",
        "Primary alkyl bromide or iodide, optionally alpha to an ester or ketone. "
        "Supply one saturated aldehyde as Partner. Assume complete salt formation and dry conditions.",
        "CCOC(=O)CBr", _NAME)
    partners[_STAGED] = "CCC=O"


def _sites(m, p):
    if p is None or any(len(Chem.GetMolFrags(g)) != 1 or g.GetStereoGroups()
                        or any(a.GetIsotope() or a.GetAtomMapNum() or a.GetNumRadicalElectrons()
                               for a in g.GetAtoms()) for g in (m, p)):
        return
    ester = p.GetSubstructMatch(_ESTER_YLIDE)
    ylide = p.GetSubstructMatch(_YLIDE)
    benzylidene = ylide and p.GetAtomWithIdx(ylide[0]).GetIsAromatic()
    aldehyde = m.GetSubstructMatch(_ALDEHYDE)
    if benzylidene or (ester and not aldehyde):
        aldehyde = m.GetSubstructMatch(_ARYL_ALDEHYDE)
    if not aldehyde or not ylide:
        return
    c, o, left = aldehyde
    right, y, phosphorus, *rings = ylide
    acyl = p.GetSubstructMatch(_ACYL)
    # A preformed ester ylide can olefinate an aldehyde in the presence of
    # an ordinary ester. Exclude other electrophiles and proton donors.
    def spectators(graph):
        allowed = set()
        for match in graph.GetSubstructMatches(_ESTER):
            allowed.update(match[1:4])
        for a in graph.GetAtoms():
            if a.GetAtomicNum() == 6 and (a.GetIsAromatic() or a.GetHybridization() == Chem.HybridizationType.SP3):
                allowed.add(a.GetIdx())
            elif a.GetAtomicNum() in (9, 17, 35, 53) and a.GetDegree() == 1 and a.GetNeighbors()[0].GetIsAromatic():
                allowed.add(a.GetIdx())
            elif (a.GetAtomicNum() == 8 and a.GetDegree() == 2 and not a.IsInRingSize(3)
                  and all(n.GetAtomicNum() == 6 for n in a.GetNeighbors())):
                allowed.add(a.GetIdx())
        return allowed

    aryl = m.GetAtomWithIdx(left).GetIsAromatic()
    if benzylidene and (p.GetRingInfo().NumRings() != 4 or p.HasSubstructMatch(_ESTER)):
        return
    for graph, core, charges in (
        (m, {c, o} | (spectators(m) if aryl else set()), {}),
        (p, {y, phosphorus, *rings, *acyl, *ester[:4]} | (spectators(p) if benzylidene else set()),
         {y: -1, phosphorus: 1}),
    ):
        for atom in graph.GetAtoms():
            i = atom.GetIdx()
            if atom.GetFormalCharge() != charges.get(i, 0):
                return
            if i not in core and (atom.GetAtomicNum() != 6 or atom.IsInRing()
                                  or atom.GetHybridization() != Chem.HybridizationType.SP3):
                return
    return {1: (0, c), 2: (0, o), 3: (1, phosphorus), 4: (1, y),
            5: (0, left), 6: (1, right)}


def _flow(m, p, sites, label):
    c, o, phosphorus, y, left, right = (
        i + slot * m.GetNumAtoms() for slot, i in (sites[k] for k in range(1, 7)))
    path = _Replay(Chem.CombineMols(m, p), None)
    return _exchange(path, label, c, o, phosphorus, y, left, right)


def _exchange(path, label, c, o, phosphorus, y, left, right):
    relative = "cis" if label == "Z" else "trans"
    path.step(f"Formal {relative} oxaphosphetane: ylide pair forms C–C; C=O pi pair forms O–P",
              (y, (c, y), .35), ((c, o), (o, phosphorus), -.35))
    # Walk around the ring in one direction. Choose one illustrative face;
    # identical parities in this order put the two carbon substituents cis.
    for center, prev, nxt, ref, parity in ((c, o, y, left, 0), (y, c, phosphorus, right, int(label == "E"))):
        atom = path.state.GetAtomWithIdx(center)
        atom.SetChiralTag(Chem.ChiralType.CHI_TETRAHEDRAL_CW)
        if _parity(atom, prev, nxt, ref) != parity:
            atom.InvertChirality()
    path.step(f"Formal fragmentation: C–P gives {label} C=C and C–O gives P=O",
              ((y, phosphorus), (c, y), .35), ((c, o), (o, phosphorus), -.35))
    for i in (c, y):
        path.state.GetAtomWithIdx(i).SetChiralTag(Chem.ChiralType.CHI_UNSPECIFIED)
    bond = path.state.GetBondBetweenAtoms(c, y)
    bond.SetStereoAtoms(left, right)
    bond.SetStereo(Chem.BondStereo.STEREOE if label == "E" else Chem.BondStereo.STEREOZ)
    Chem.SetDoubleBondNeighborDirections(path.state)
    Chem.AssignStereochemistry(path.state, cleanIt=True, force=True)
    return path


def _precursors(m, aldehyde):
    """Require a unique primary substitution and no competing protic or unsaturated sites."""
    if aldehyde is None or any(len(Chem.GetMolFrags(g)) != 1 or g.GetStereoGroups()
                               or any(a.GetFormalCharge() or a.GetIsotope() or a.GetAtomMapNum()
                                      or a.GetNumRadicalElectrons() for a in g.GetAtoms())
                               for g in (m, aldehyde)):
        return
    hit = m.GetSubstructMatch(_PRIMARY)
    target = aldehyde.GetSubstructMatch(_ALDEHYDE)
    if not hit or not target:
        return
    x, y, right = hit
    activated = m.GetSubstructMatch(_ACTIVATED)
    if not activated and m.GetAtomWithIdx(right).GetDegree() == 4:
        return
    for g, allowed, doubles in ((m, {x, *activated}, int(bool(activated))), (aldehyde, {target[1]}, 1)):
        if (any(a.GetAtomicNum() != 6 and a.GetIdx() not in allowed for a in g.GetAtoms())
                or sum(b.GetBondType() != Chem.BondType.SINGLE for b in g.GetBonds()) != doubles):
            return
    c, o, left = target
    return {1: (0, y), 2: (0, x), 3: (1, c), 4: (1, o), 5: (0, right), 6: (1, left)}


def _staged_flow(m, aldehyde, sites, label):
    y, x, c, o, right, left = (i + slot * m.GetNumAtoms() for slot, i in
                              (sites[k] for k in range(1, 7)))
    mixture = Chem.CombineMols(m, aldehyde)
    phosphorus = mixture.GetNumAtoms()
    feed = Chem.MolFromSmiles(_FEED)
    li, base = feed.GetSubstructMatch(Chem.MolFromSmarts("[Li]-[CH2]"))
    path = _Replay(Chem.CombineMols(mixture, feed), [y])
    path.step("Phosphorus displaces the primary halide to form a phosphonium salt",
              (phosphorus, (phosphorus, y), .35), ((y, x), x, -.35))
    h = path.hydrogen(y)
    path.step("The butyl carbon takes an alpha H; the broken C–H pair stays on the ylide carbon",
              ((phosphorus + li, phosphorus + base), (phosphorus + base, h), .35), ((y, h), y, -.35))
    return _exchange(path, label, c, o, phosphorus, y, left, right)


def _staged(m, aldehyde, medium, temperature, notes):
    sites = _precursors(m, aldehyde)
    if not sites or medium not in _DRY or temperature is not None:
        return []
    stabilized = m.HasSubstructMatch(_ACTIVATED)
    notes.append("PPh3 reacts first. Assume full salt formation and one equivalent of dry n-BuLi, "
                 "consumed before aldehyde addition. Later reagents are shown in the ledger from the "
                 "start. Lithium salts, aggregation and competing base addition can affect selectivity.")
    reason = ("The adjacent carbonyl stabilizes the ylide by conjugation. Classical E tendency; "
              "Z remains possible." if stabilized else
              "An alkyl ylide forms. With lithium salt present no salt-free E/Z preference is assumed.")
    rows = []
    for label in ("E", "Z"):
        path = _staged_flow(m, aldehyde, sites, label)
        product, extras = _fragments(path, sites[1][1])
        changes = dict(ylide_transfer=label, net_inputs=_FEED, coproducts=extras)
        row = _row(product, "olefination", _NAME, reason, f"{label}; no ratio assigned.", changes)
        row.update(sites=sites.copy(), within=int(stabilized and label == "E"))
        rows.append(row)
    return rows


def _staged_endpoint(m, aldehyde, row):
    """Compare the ledger against the registry ylide and an independent net olefination."""
    from .planning import reaction_outcomes

    invalid = None, "", "Incorrect salt precursor, ylide exchange, geometry or coproducts."
    sites = _precursors(m, aldehyde)
    label = row.changes.get("ylide_transfer")
    if (not sites or row.sites != sites or label not in _EXCHANGE or row.template != _NAME
            or row.changes.get("net_inputs") != _FEED):
        return invalid
    groups = reaction_outcomes(m, "Wittig ylide formation")["outcomes"]
    if len(groups) != 1 or len(groups[0]) != 1:
        return invalid
    ylide = Chem.MolFromSmiles(groups[0][0])
    (alkene, oxide), = _EXCHANGE[label].RunReactants((aldehyde, ylide))
    Chem.SanitizeMol(alkene)
    Chem.SanitizeMol(oxide)
    halide = m.GetAtomWithIdx(sites[2][1]).GetSymbol()
    extras = (f"[{halide}-]", Chem.MolToSmiles(oxide), "[Li+]", "CCCC")
    if (row.products != (Chem.MolToSmiles(alkene),)
            or sorted(row.changes.get("coproducts", ())) != sorted(extras)):
        return invalid
    return alkene, "olefination", "Checked ylide formation, alkene geometry, oxide, butane and lithium halide."


def _predict(m, p, medium, temperature, notes):
    sites = _sites(m, p)
    if not sites or medium not in {"", "thf", "drythf", "ether", "dryether", "diethylether",
                                   "et2o", "tetrahydrofuran", "toluene", "benzene"}:
        notes.append("Require a supported aldehyde and Ph3P+–CH−R in a dry aprotic medium. "
                     "Aryl aldehydes require an ester-stabilized or benzylidene ylide.")
        return []
    stabilized = p.HasSubstructMatch(_ACYL)
    preferred = "E" if stabilized else "Z"
    reason = ("An adjacent carbonyl stabilizes the ylide by conjugation." if stabilized else
              "An alkyl substituent leaves the ylide unstabilized.")
    left = m.GetAtomWithIdx(sites[5][1])
    branched = (not left.GetIsAromatic() and left.GetDegree() > 2
                or (not stabilized and p.GetAtomWithIdx(sites[6][1]).GetDegree() > 2))
    if m.HasSubstructMatch(_ESTER):
        notes.append("Assume selective aldehyde olefination; ordinary esters are less electrophilic "
                     "by alkoxy resonance donation. No concurrent ester cleavage is modeled.")
    rank = temperature is None and not branched
    notes.append("Assume one equivalent of preformed ylide under classical dry, salt-free conditions. "
                 "Salts, base, sterics and temperature can alter selectivity. The formal "
                 "oxaphosphetane drawing illustrates one face per geometry; it establishes "
                 "neither kinetic details nor an absolute face preference.")
    if p.GetAtomWithIdx(sites[6][1]).GetIsAromatic():
        rank = False
        reason = ("Aryl conjugation gives a semi-stabilized ylide. Ring substitution, steric effects "
                  "and the medium can change the E/Z balance; both geometries are retained unranked.")
    else:
        reason += (f" Classical {preferred} tendency; both geometries are possible." if rank else
                   " No E/Z ranking for specified temperature or local branching.")
    rows = []
    for label in ("E", "Z"):
        product, extras = _fragments(_flow(m, p, sites, label), sites[1][1])
        if extras != (_OXIDE,):
            raise ValueError("Expected triphenylphosphine oxide.")
        changes = dict(ylide_transfer=label, net_inputs="", coproducts=extras,
                       formed_bonds=[(sites[1], sites[4]), (sites[2], sites[3])],
                       broken_bonds=[(sites[1], sites[2]), (sites[3], sites[4])])
        row = _row(product, "olefination", _NAME, reason,
                   f"{label}; preserve remote centers assuming no epimerization.", changes)
        row.update(sites=sites.copy(), within=int(rank and label == preferred))
        rows.append(row)
    return rows


def _endpoint(m, p, row):
    """Independent stereospecific net reaction, including the oxide."""
    invalid = None, "olefination", "Inconsistent ylide sites, geometry or oxide ledger."
    s = _sites(m, p)
    label = row.changes.get("ylide_transfer")
    if (not s or row.sites != s or row.template != _NAME or row.mechanism != "olefination"
            or label not in ("E", "Z") or row.changes.get("net_inputs") != ""
            or row.changes.get("formed_bonds") != [(s[1], s[4]), (s[2], s[3])]
            or row.changes.get("broken_bonds") != [(s[1], s[2]), (s[3], s[4])]):
        return invalid
    (alkene, oxide), = _EXCHANGE[label].RunReactants((m, p))
    Chem.SanitizeMol(alkene)
    Chem.SanitizeMol(oxide)
    if (row.products != (Chem.MolToSmiles(alkene),)
            or row.changes.get("coproducts") != (Chem.MolToSmiles(oxide),)):
        return invalid
    return alkene, "olefination", "Checked aldehyde oxygen transfer, C=C geometry and phosphine oxide."


def _path(m, p, row, key=_KEY):
    staged = key == _STAGED
    target, kind, note = (_staged_endpoint if staged else _endpoint)(m, p, row)
    if target is None or row.mechanism != kind:
        raise ValueError(note)
    path = (_staged_flow if staged else _flow)(m, p, row.sites, row.changes["ylide_transfer"])
    if not path.matches(row.products[0], row.changes["coproducts"]):
        raise ValueError("Oxaphosphetane fragmentation failed to reproduce alkene and oxide.")
    return path.steps
