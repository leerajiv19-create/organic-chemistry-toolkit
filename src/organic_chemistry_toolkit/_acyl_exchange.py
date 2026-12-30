"""Acyl substitutions. Keep the detached fragments in the electron ledger."""

from rdkit import Chem

from ._carbonyl_flow import _Replay
from ._exam_workups import _row


_SITE = Chem.MolFromSmarts("[#6]-[CX3](=[OX1])!@[Cl,$([OX2]-[CH3,CH2,CH;X4]),$([NX3;+0])]")
_AMINE = Chem.MolFromSmarts("[NX3;H1,H2;+0]-[#6]")
_ETHER = Chem.MolFromSmarts("[CX4]-[OX2;!r3]-[CX4]")
_BETA_AMINO_ESTER = Chem.MolFromSmarts("[NX3;H0;+0]([CX4])([CX4])CC-C(=O)O[CX4]")
_ALKYL_ESTER = Chem.MolFromSmarts("[#6]-[CX3](=[OX1])!@[OX2]-[CH3,CH2,CH;X4]")
_AMIDE_SITE = Chem.MolFromSmarts("[#6]-[CX3](=[OX1])!@[NX3;+0;!$(N(C=O)C=O)]")
_ACETATE = "acetate acylation"
_AMINOLYSIS = "ester aminolysis"
_OPEN = "amine, heat (lactone)"
_LACTONE = Chem.MolFromSmarts("[CX4]-[CX3;r5,r6](=[OX1])@[O;X2]@[CX4]")
_COMPETING = Chem.MolFromSmarts(
    "[$([CX3](=O)[Cl,Br,F,OH]),$([CH,CH2]=O),$([#6][CX3](=O)[#6]),"
    "$([NX3;H1,H2;!$(NC=O)]),$([O,N;r3]),$(OO),$([CX4][Cl,Br,I])]")
_CHLORIDE = "acid chloride hydrolysis"
_AMIDE = "amide hydrolysis"
_ESTER = "ester hydrolysis"
_FISCHER = {"methyl ester formation": "OC", "ethyl ester formation": "OCC"}
_PRIMARY = "primary alcohol/H+"
_FORMATION = "primary alkyl ester formation"
_OH = Chem.MolFromSmarts("[OH]-[CH2,CH3;X4]")
_ACID = "H2O/H+"
_HOT = "aqueous HCl, heat (amide)"
_PAIR = "acyl chloride + nucleophile"
_EXCESS = "Ac2O (excess)/pyridine"
_ACETYLATION = "exhaustive N/O acetylation"
_ANHYDRIDE = "CC(=O)OC(C)=O"
_INPUTS = {_CHLORIDE: "O.O", _ACETATE: "[O-]C(C)=O",
           **{name: alcohol + ".[OH3+]" for name, alcohol in _FISCHER.items()},
           _ESTER: "O.[OH3+]", _AMIDE: "O.[OH3+]"}


def _simple(m, allowed):
    return (len(Chem.GetMolFrags(m)) == 1
            and all(not a.GetFormalCharge() and not a.GetNumRadicalElectrons()
                    and (a.GetIdx() in allowed or a.GetAtomicNum() == 6) for a in m.GetAtoms())
            and all(b.GetBondType() in (Chem.BondType.SINGLE, Chem.BondType.AROMATIC)
                    or {b.GetBeginAtomIdx(), b.GetEndAtomIdx()} <= allowed
                    for b in m.GetBonds()))


def _ether_oxygens(m):
    return {o for _, o, _ in m.GetSubstructMatches(_ETHER)}


def _exchange_sites(m):
    """One ester, optionally with an ordinary amide or tertiary beta amine."""
    matches = m.GetSubstructMatches(_ALKYL_ESTER)
    amides = m.GetSubstructMatches(_AMIDE_SITE)
    if len(matches) != 1 or len(amides) > 1:
        return ()
    allowed = set(matches[0]) | set(amides[0] if amides else ()) | _ether_oxygens(m)
    allowed.update(hit[0] for hit in m.GetSubstructMatches(_BETA_AMINO_ESTER))
    return matches if _simple(m, allowed) else ()


def _ester_donor(partner):
    if Chem.MolToSmiles(partner) == "NN":
        return 0  # Equivalent ends of unsubstituted hydrazine.
    match = partner.GetSubstructMatch(_AMINE)
    if match and _simple(partner, {match[0]} | _ether_oxygens(partner)):
        return match[0]
    return None


def _substitute(p, attack, c, o, x, shuttle=None):
    p.step("Add the nucleophile and move the carbonyl π pair to oxygen",
           (attack, (attack, c), .35), ((c, o), o, -.35))
    if shuttle is not None:
        p.proton("Water removes a proton from the incoming oxygen", attack, shuttle)
        p.proton("Protonate the leaving group so it can depart neutral", shuttle, x)
    p.step("Restore C=O and release the leaving group",
           (o, (o, c), .35), ((c, x), x, -.35))


def _flow(m, name, sites, partner):
    c, o, x = sites
    n = m.GetNumAtoms()
    if name == _FORMATION:
        attack = n + partner.GetSubstructMatch(_OH)[0]
        donor = Chem.CombineMols(partner, Chem.MolFromSmiles("[OH3+]"))
    elif name in {"acylation by amine", "acylation by alcohol", "acylation by thiol"}:
        element = {"acylation by amine": 7, "acylation by alcohol": 8, "acylation by thiol": 16}[name]
        donors = [a for a in partner.GetAtoms() if a.GetAtomicNum() in (7, 8, 16) and a.GetTotalNumHs()]
        atom, = [a for a in donors if a.GetAtomicNum() == element]
        attack = n + atom.GetIdx()
        base = partner if element == 7 and len(donors) == 1 else Chem.MolFromSmiles("CCN(CC)CC")
        scavenger = n + partner.GetNumAtoms() + next(a.GetIdx() for a in base.GetAtoms()
                                                     if a.GetAtomicNum() == 7)
        donor = Chem.CombineMols(partner, base)
    elif name == _AMINOLYSIS:
        attack = n + _ester_donor(partner)
        donor = partner
    else:
        attack = n
        donor = Chem.MolFromSmiles(_INPUTS[name])
    acid = name in {_ESTER, _AMIDE, _FORMATION} or name in _FISCHER
    shuttle = n + donor.GetNumAtoms() - 1
    expose = [attack, shuttle] if acid else [attack]
    if name in _FISCHER or name == _FORMATION:
        expose.append(x)
    p = _Replay(Chem.CombineMols(m, donor), expose)
    if acid:
        p.proton("Protonate the carbonyl oxygen to make carbon more electrophilic", shuttle, o)
    _substitute(p, attack, c, o, x, shuttle if acid else None)
    if acid:
        p.proton("Return the carbonyl proton to water and regenerate hydronium", o, shuttle)
        if name == _AMIDE:
            p.proton("Acid traps the released amine as an ammonium ion", n + 1, x)
    elif name == _CHLORIDE:
        p.proton("Water removes a proton from the acid oxonium ion", attack, n + 1)
    elif name == _AMINOLYSIS:
        p.proton("The departing alkoxide accepts a proton from nitrogen", attack, x)
    elif name in {"acylation by amine", "acylation by alcohol", "acylation by thiol"}:
        p.proton("The amine base captures the excess proton", attack, scavenger)
    return p


def _fragments(path, carbon):
    indices = []
    fragments = Chem.GetMolFrags(path.state, asMols=True, fragsMolAtomMapping=indices)
    parts = [Chem.MolToSmiles(Chem.RemoveHs(f)) for f in fragments]
    product = parts.pop(next(i for i, atoms in enumerate(indices) if carbon in atoms))
    return product, tuple(parts)


def _fischer(m, name, sites):
    """Use the template only for site selection: the ester O comes from ROH."""
    acyl = tuple(sites[i][1] for i in (1, 2, 3))
    product, extras = _fragments(_flow(m, name, acyl, None), acyl[0])
    return (product,), dict(acyl_exchange=acyl, net_inputs=_INPUTS[name], coproducts=extras)


def _acetyl_sites(m):
    if len(Chem.GetMolFrags(m)) != 1 or any(
            a.GetFormalCharge() or a.GetNumRadicalElectrons() or a.GetAtomMapNum() for a in m.GetAtoms()):
        return ()
    sites = []
    for a in m.GetAtoms():
        if a.GetAtomicNum() == 6:
            continue
        if (a.GetAtomicNum() not in (7, 8) or not a.GetTotalNumHs() or not a.GetDegree()
                or a.IsInRingSize(3) or any(n.GetAtomicNum() != 6 or n.GetTotalNumHs() == 0
                    or n.GetHybridization() != Chem.HybridizationType.SP3 for n in a.GetNeighbors())):
            return ()
        sites.append(a.GetIdx())
    return tuple(sorted(sites, key=lambda i: m.GetAtomWithIdx(i).GetAtomicNum())) if len(sites) <= 4 else ()


def _acetyl_flow(m, sites):
    feed = ".".join([_ANHYDRIDE] * len(sites))
    p = _Replay(Chem.CombineMols(m, Chem.MolFromSmiles(feed)), list(sites))
    for i, attack in enumerate(sites):
        c = m.GetNumAtoms() + 7 * i + 1  # CC(=O)OC(C)=O, first acyl group
        _substitute(p, attack, c, c + 1, c + 2)
        p.proton("Acetate accepts the excess proton from the acylated site", attack, c + 2)
    return p, feed


def _predict(m, key, medium, temperature, partner, notes):
    if key == _EXCESS:
        sites = _acetyl_sites(m)
        if not sites or medium not in {"", "pyridine"} or temperature is not None and not 0 <= temperature <= 40:
            return []
        p, feed = _acetyl_flow(m, sites)
        product, extras = _fragments(p, sites[0])
        changes = dict(acetyl_sites=sites, net_inputs=feed, coproducts=extras)
        notes.append("Illustrative direct transfer, amine before alcohol. Acetic acid represents "
                     "the proton balance; pyridinium acetate and acylpyridinium routes are not resolved.")
        reason = ("Excess anhydride permits acetylation of each free amine and alcohol. "
                  "Amide resonance suppresses a second transfer to the same nitrogen.")
        row = _row(product, "nucleophilic acyl substitution", _ACETYLATION, reason,
                   "No substitution at the carbon bearing N or O.", changes)
        row["sites"] = {i: (0, site) for i, site in enumerate(sites, 1)}
        return [row]
    if key == _PRIMARY:
        acid = m.GetSubstructMatch(Chem.MolFromSmarts("[#6][CX3](=O)[OH]"))
        alcohol = partner.GetSubstructMatch(_OH)
        if (not acid or not alcohol or not _simple(m, set(acid)) or not _simple(partner, set(alcohol))
                or medium not in {"", "toluene", "benzene"} or temperature is not None and not 0 <= temperature <= 110
                or any(a.GetIsAromatic() for a in partner.GetAtoms())):
            return []
        sites = acid[1:]
        product, extras = _fragments(_flow(m, _FORMATION, sites, partner), sites[0])
        changes = dict(acyl_exchange=sites, net_inputs="[OH3+]", coproducts=extras)
        row = _row(product, "acid-catalyzed alcohol addition", _FORMATION,
                   "Excess primary alcohol and low water activity favor the ester. The alcohol supplies its alkoxy oxygen.",
                   "The original carbon–oxygen bond of the alcohol stays intact.", changes)
        row["sites"] = {i: (0, atom) for i, atom in enumerate(sites, 1)}
        row["sites"][4] = (1, alcohol[0])
        return [row]
    if key not in {_ACID, _HOT, _PAIR, _OPEN, "NaOAc"}:
        return None
    if key == _OPEN:
        matches = m.GetSubstructMatches(_LACTONE)
        if (len(matches) != 1 or len(m.GetSubstructMatches(Chem.MolFromSmarts("[CX3](=O)[OX2]"))) != 1
                or len(Chem.GetMolFrags(m)) != 1 or m.HasSubstructMatch(_COMPETING)
                or any(a.GetFormalCharge() or a.GetNumRadicalElectrons() or a.GetAtomicNum() not in (6, 7, 8, 9)
                       for a in m.GetAtoms())
                or any(b.GetBondType() == Chem.BondType.TRIPLE or
                       (b.GetBondType() == Chem.BondType.DOUBLE and b.GetEndAtom().GetAtomicNum() != 8
                        and b.GetBeginAtom().GetAtomicNum() != 8) for b in m.GetBonds())):
            return []
    elif key == _PAIR:
        # Only consider exchange after the more reactive acid chloride is
        # consumed. An ordinary amide can survive the subsequent ester step.
        matches = _exchange_sites(m)
        if not matches:
            return None
    else:
        matches = m.GetSubstructMatches(_SITE)
    if key not in {_OPEN, _PAIR} and (len(matches) != 1 or not _simple(m, set(matches[0]))):
        return None
    _, c, o, x, *_ = matches[0]
    element = m.GetAtomWithIdx(x).GetSymbol()
    if key == _HOT and (element != "N" or m.GetAtomWithIdx(x).GetTotalNumHs() != 2):
        return []
    if key in {_ACID, _HOT}:
        name = {"O": _ESTER, "N": _AMIDE, "Cl": _CHLORIDE}[element]
        if medium not in {"", "water", "h2o", "aqueous"}:
            notes.append("Hydrolysis requires aqueous acid.")
            return []
    elif key == "NaOAc" and element == "Cl":
        name = _ACETATE
    elif key == _PAIR and _ester_donor(partner) is not None:
        name = _AMINOLYSIS
    elif (key == _OPEN and element == "O" and partner.HasSubstructMatch(_AMINE)
          and _simple(partner, {partner.GetSubstructMatch(_AMINE)[0]})):
        name = _AMINOLYSIS
    else:
        return [] if key == _OPEN else None
    notes.clear()
    if key not in {_ACID, _HOT} and medium not in {"", "thf", "drythf", "ether", "dcm", "dmf", "toluene", "acetonitrile"}:
        notes.append("Assumes a nonprotic medium. Water or alcohol can compete for the acyl group.")
        return []
    reason = {
        _CHLORIDE: "Chloride is a good leaving group. Water can attack without prior acid activation.",
        _ACETATE: "Acetate attacks through oxygen. Chloride leaves to give an anhydride. Sodium is omitted.",
        _ESTER: "Excess water favors hydrolysis over re-esterification. Protonation lets alcohol leave.",
        _AMIDE: "Nitrogen donation reduces electrophilicity. Protonation permits neutral departure; acid traps the amine.",
        _AMINOLYSIS: "Amine nitrogen adds to the carbonyl. Collapse and proton transfer release an alcohol.",
    }[name]
    if key == _OPEN:
        reason = (f"Amine adds at lactone C[{c}]. Breaking the acyl–O[{x}] bond opens the ring; "
                  "the alkoxide stays tethered and receives a proton from nitrogen.")
        notes.append("Proton transfer is schematic. Another amine or solvent can shuttle the proton.")
    notes.append(reason)
    if key == _PAIR and m.HasSubstructMatch(_AMIDE_SITE):
        notes.append("Assumes ester substitution before cleavage of the less electrophilic amide.")
    if key == _PAIR and Chem.MolToSmiles(partner) == "NN":
        notes.append("Assumes excess hydrazine to limit further acylation; one equivalent enters the ledger.")
    if name == _AMIDE:
        notes.append("Assumes heating in aqueous acid. Hydronium is consumed overall.")
        if key == _HOT:
            notes.append("Chloride is a spectator omitted from both sides of the ledger.")
    if name == _AMINOLYSIS and partner.HasSubstructMatch(Chem.MolFromSmarts("c-N")):
        notes.append("Delocalization into the aromatic ring reduces nitrogen nucleophilicity.")
    if name in {_ESTER, _AMIDE, _AMINOLYSIS}:
        notes.append("Conditional endpoint assuming sufficient time and heating as needed. No conversion estimated.")
        if name in {_AMIDE, _AMINOLYSIS} and temperature is not None and temperature <= 25:
            notes.append("The specified temperature does not justify assuming forcing conditions.")
            return []
    sites = c, o, x
    p = _flow(m, name, sites, partner)
    product, extras = _fragments(p, c)
    if extras:
        notes.append("Also formed or regenerated in the ledger: " + ", ".join(extras))
    changes = dict(acyl_exchange=sites, coproducts=extras)
    if name != _AMINOLYSIS:
        changes["net_inputs"] = _INPUTS[name]
    row = _row(product, "nucleophilic acyl substitution", name, reason,
               "No configuration assigned to the transient tetrahedral center.", changes)
    row["sites"] = {i: (0, atom) for i, atom in enumerate(sites, 1)}
    return [row]


def _chloride_endpoint(inputs, row):
    """Check the net substitution and scavenger independently of search and replay."""
    invalid = None, "acyl substitution", "Check acyl chloride, donor site and protonated scavenger."
    if len(inputs) != 2:
        return invalid
    substrate, partner = inputs
    sites = substrate.GetSubstructMatches(Chem.MolFromSmarts("[#6]-[CX3](=[O;D1])-[Cl;D1]"))
    donors = partner.GetSubstructMatches(Chem.MolFromSmarts("[NX3,OX2,SX2;!H0;+0;!a]"))
    if len(sites) != 1 or not donors:
        return invalid
    _, c, _, leaving = sites[0]
    donor = row.sites.get(2, (None, None))[1]
    if (donor,) not in donors:
        return invalid
    if len(donors) > 1:
        if (sorted(partner.GetAtomWithIdx(i).GetAtomicNum() for i, in donors) != [7, 8]
                or any(b.GetBondType() != Chem.BondType.SINGLE for b in partner.GetBonds())
                or len(Chem.GetShortestPath(partner, donors[0][0], donors[1][0])) < 4):
            return invalid
    nitrogen = partner.GetAtomWithIdx(donor).GetAtomicNum() == 7
    base = Chem.Mol(partner) if nitrogen and len(donors) == 1 else Chem.MolFromSmiles("CCN(CC)CC")
    role = {"N": "amine", "O": "alcohol", "S": "thiol"}[partner.GetAtomWithIdx(donor).GetSymbol()]
    if (row.template != "acylation by " + role
            or row.sites != {1: (0, c), 2: (1, donor)}
            or row.changes.get("broken_bonds") != [(c, leaving)]
            or row.changes.get("formed_bonds") != [(c, (1, donor))]
            or row.changes.get("net_inputs") != Chem.MolToSmiles(base)):
        return invalid
    acceptor = next(a for a in base.GetAtoms() if a.GetAtomicNum() == 7)
    acceptor.SetNumExplicitHs(acceptor.GetTotalNumHs() + 1)
    acceptor.SetFormalCharge(1)
    Chem.SanitizeMol(base)
    if sorted(row.changes.get("coproducts", ())) != sorted(("[Cl-]", Chem.MolToSmiles(base))):
        return invalid
    # Replace the departing fragment using a single attachment at the donor.
    products = Chem.ReplaceSubstructs(substrate, Chem.MolFromSmarts("[Cl]"), partner,
                                     replacementConnectionPoint=donor)
    if len(products) != 1:
        return invalid
    product, = products
    atom = product.GetAtomWithIdx(substrate.GetNumAtoms() - 1 + donor)
    if atom.GetNumExplicitHs():
        atom.SetNumExplicitHs(atom.GetNumExplicitHs() - 1)
    Chem.SanitizeMol(product)
    return product, "acyl substitution", "Verified N/O/S substitution, chloride release and acid capture."


def _path(m, row, partner):
    if "acetyl_sites" in row.changes:
        sites = _acetyl_sites(m)
        if not sites or sites != row.changes["acetyl_sites"] or row.template != _ACETYLATION:
            raise ValueError("Expected one acetyl transfer at each free N/O site.")
        p, feed = _acetyl_flow(m, sites)
        if (feed != row.changes["net_inputs"] or len(row.products) != 1
                or not p.matches(row.products[0], row.changes["coproducts"])):
            raise ValueError("Check anhydride equivalents, product and acetate proton balance.")
        return p.steps
    if "acyl_exchange" in row.changes:
        sites = row.changes["acyl_exchange"]
    else:
        sites = m.GetSubstructMatch(Chem.MolFromSmarts("[CX3](=O)Cl"))
        if _chloride_endpoint((m, partner), row)[0] is None:
            raise ValueError("Check acyl chloride, capture site and protonated scavenger.")
    p = _flow(m, row.template, sites, partner)
    if not p.matches(row.products[0], row.changes["coproducts"]):
        raise ValueError("Acyl substitution ledger does not reproduce all fragments.")
    return p.steps
