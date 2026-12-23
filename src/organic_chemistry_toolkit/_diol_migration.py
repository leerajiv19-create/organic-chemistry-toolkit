"""Acid-catalysed pinacol shifts of simple vicinal diols."""

from rdkit import Chem

from ._carbonyl_flow import _Replay
from ._exam_workups import _row

_KEY = "pinacol rearrangement"
_DIOL = Chem.MolFromSmarts("[OH;D1]-[CX4]-[CX4]-[OH;D1]")
_ACID = "[OH3+]"
_EXTRAS = ("O", _ACID)


def _register(add):
    add(_KEY, "vicinal diol rearrangement",
        "Protonation enables water loss. A neighboring C–H or C–C bond migrates "
        "as the retained oxygen forms the carbonyl; deprotonation returns acid.",
        "Simple vicinal diols in acid. Compare ionization and migration separately. "
        "No prediction of constrained stereochemistry or yield.",
        "CC(O)(C)C(O)(C)C", _KEY)


def _site(m):
    site = m.GetSubstructMatch(_DIOL)
    if (not site or len(Chem.GetMolFrags(m)) != 1 or m.GetStereoGroups()
            or any(a.GetFormalCharge() or a.GetIsotope() or a.GetAtomMapNum()
                   or a.GetNumRadicalElectrons() or (a.GetAtomicNum() != 6 and a.GetIdx() not in site)
                   for a in m.GetAtoms())
            or any(b.GetBondType() not in (Chem.BondType.SINGLE, Chem.BondType.AROMATIC)
                   for b in m.GetBonds())):
        return None
    rings = m.GetRingInfo().AtomRings()
    for c in site[1:3]:
        atom = m.GetAtomWithIdx(c)
        if (atom.GetChiralTag() or any(a.GetChiralTag() for a in atom.GetNeighbors())
                or m.GetRingInfo().NumAtomRings(c) > 1):
            return None
        for ring in rings:
            if c in ring and (len(ring) > 7 or any(m.GetAtomWithIdx(i).GetIsAromatic()
                    or m.GetAtomWithIdx(i).GetChiralTag() or m.GetRingInfo().NumAtomRings(i) > 1
                    for i in ring)):
                return None
    return site


def _options(m, site):
    """Leaving O, acceptor, donor, retained O, migrating carbon (None for H)."""
    for o, c, d, ox in (site, site[::-1]):
        acceptor, donor = m.GetAtomWithIdx(c), m.GetAtomWithIdx(d)
        primary = acceptor.GetTotalNumHs() == 2
        shared = m.GetBondBetweenAtoms(c, d).IsInRing()
        if acceptor.IsInRingSize(3) or (shared and acceptor.IsInRingSize(4)):
            continue
        if donor.GetTotalNumHs() and (not primary or donor.GetTotalNumHs() == 2):
            yield (o, c, d, ox, None), "hydride"
        for a in donor.GetNeighbors():
            i = a.GetIdx()
            if i in (c, ox):
                continue
            if m.GetBondBetweenAtoms(d, i).IsInRing():
                if shared and donor.IsInRingSize(5):
                    continue  # Avoid contracting to a strained four-membered ring.
                kind = "ring contraction" if shared else "ring expansion"
            else:
                kind = "aryl" if a.GetIsAromatic() else "alkyl"
            # Avoid unsupported primary cations. Allow assisted water loss
            # for expansion of a small ring, including cyclopentylcarbinols.
            if primary and (kind != "ring expansion" or not any(
                    donor.IsInRingSize(n) for n in (3, 4, 5))):
                continue
            yield (o, c, d, ox, i), kind


def _flow(m, plan, kind):
    o, c, d, ox, group = plan
    acid = m.GetNumAtoms()
    expose = [acid, ox] + ([d] if group is None else [])
    p = _Replay(Chem.CombineMols(m, Chem.MolFromSmiles(_ACID)), expose)
    p.proton(f"Protonate O[{o}] to make water a leaving group", acid, o)
    moving = p.hydrogen(d) if group is None else group
    shift = ((d, moving), (c, moving), .35)
    carbonyl = (ox, (ox, d), -.35)
    loss = ((c, o), o, .35)
    if (m.GetAtomWithIdx(c).GetTotalNumHs() == 2 or m.GetAtomWithIdx(c).IsInRingSize(4)
            or kind == "ring expansion"):
        p.step(f"Assisted water loss: {kind} and C=O formation occur together",
               loss, shift, carbonyl)
    else:
        p.step(f"Water leaves; show the cation limit at C[{c}]", loss)
        p.step(f"1,2-shift ({kind}) to C[{c}] as O[{ox}] forms the protonated carbonyl",
               shift, carbonyl)
    p.proton("Water removes the oxonium proton and regenerates hydronium", ox, acid)
    return p


def _stability(m, c):
    atom = m.GetAtomWithIdx(c)
    return sum(a.GetIsAromatic() for a in atom.GetNeighbors()), 3 - atom.GetTotalNumHs()


def _preferred(m, options):
    """Prefer only a supported direction and a clear choice within that direction."""
    if any(m.GetAtomWithIdx(i).IsInRing() for i in options[0][0][1:3]):
        # Only prefer expansion when both ionization and strain relief point
        # the same way. Ring contraction depends strongly on alignment.
        return {p for p, kind in options if kind == "ring expansion"
                and any(m.GetAtomWithIdx(p[2]).IsInRingSize(n) for n in (3, 4, 5))
                and _stability(m, p[1])[0] and _stability(m, p[1])[1] == 3}
    strengths = {p[1]: _stability(m, p[1]) for p, _ in options}
    best = {c for c, (aryl, degree) in strengths.items()
            if not any(a >= aryl and n >= degree and (a, n) != (aryl, degree)
                       for a, n in strengths.values())}
    contenders = [(p, k) for p, k in options if p[1] in best]
    # Within the same migration origin, hydride or aryl generally shifts
    # more readily than methyl. Do not order H vs aryl or different alkyls.
    strong = {p[2] for p, k in contenders if k in {"hydride", "aryl"}}
    return {p for p, k in contenders if not (p[2] in strong and k == "alkyl"
            and m.GetAtomWithIdx(p[4]).GetTotalNumHs() == 3)}


def _sites(plan):
    return {n: (0, i) for n, i in enumerate(plan, 1) if i is not None}


def _predict(m, medium, temperature, notes):
    site = _site(m)
    if not site or medium not in {"", "water", "aqueous", "h2o"} or (
            temperature is not None and temperature < 0):
        notes.append("Use one simple vicinal diol in aqueous acid. Specified local stereo, "
                     "fused migration rings and additional functional groups are outside this model.")
        return []
    options = list(_options(m, site))
    if not options:
        notes.append("No supported direction for ionization or assisted migration.")
        return []
    notes.append("Assume non-nucleophilic acid. Compare substitution and benzylic stabilization "
                 "at water loss before comparing aptitude at a common donor. Hydride or aryl "
                 "can outcompete methyl. Cations are limiting structures; alignment, elimination "
                 "and solvent capture may affect the outcome.")
    if any(k.startswith("ring") for _, k in options):
        notes.append("Ring strain and migration alignment can compete with ionization. "
                     "Expansion of a small ring can assist water loss. No ring face is assigned.")
    preferred = _preferred(m, options)
    rows = {}
    for plan, kind in options:
        o, c, d, ox, group = plan
        path = _flow(m, plan, kind)
        product, = [s for s in Chem.MolToSmiles(Chem.RemoveHs(path.state)).split(".") if s not in _EXTRAS]
        aryl, degree = _stability(m, c)
        site_type = ("primary", "secondary", "tertiary")[degree - 1]
        if aryl:
            site_type += " benzylic"
        reason = (f"Water loss at {site_type} C[{c}]; {kind} from C[{d}] to C[{c}]. "
                  f"O[{ox}] stays on C[{d}] as the carbonyl oxygen.")
        changes = {"diol_migration": plan, "net_inputs": _ACID, "coproducts": _EXTRAS,
                   "broken_bonds": [(c, o)], "bond_order_changes": [(d, ox, 1, 2)]}
        if group is not None:
            changes["broken_bonds"].append((d, group))
            changes["formed_bonds"] = [(c, group)]
        row = _row(product, _KEY, _KEY, reason,
                   "No migration face assigned. Retain specified remote geometry.", changes)
        row["sites"] = _sites(plan)
        row["priority"] = int(plan in preferred)
        if product not in rows or row["priority"] > rows[product]["priority"]:
            rows[product] = row
    if sum(r["priority"] for r in rows.values()) != 1:
        for row in rows.values():
            row["priority"] = 0
    return list(rows.values())


def _endpoint(m, row):
    """Independent net bond edits without deriving the target from replay."""
    site = _site(m)
    plan = row.changes.get("diol_migration")
    if (not site or row.template != _KEY or plan not in [p for p, _ in _options(m, site)]
            or row.sites != _sites(plan)
            or row.changes.get("net_inputs") != _ACID or row.changes.get("coproducts") != _EXTRAS):
        return None, _KEY, "Invalid diol, migration site or acid/water inventory."
    o, c, d, ox, group = plan
    graph = Chem.RWMol(m)
    if group is not None:
        graph.RemoveBond(d, group)
        graph.AddBond(c, group, Chem.BondType.SINGLE)
    for i in (c, d, ox):
        graph.GetAtomWithIdx(i).SetNumExplicitHs(0)
        graph.GetAtomWithIdx(i).SetNoImplicit(False)
    graph.GetBondBetweenAtoms(d, ox).SetBondType(Chem.BondType.DOUBLE)
    graph.RemoveAtom(o)
    Chem.SanitizeMol(graph)
    Chem.AssignStereochemistry(graph, cleanIt=True, force=True)
    return graph, _KEY, "Checked water loss, migration to the adjacent carbon and retained carbonyl oxygen."


def _path(m, row):
    graph, mechanism, note = _endpoint(m, row)
    if graph is None or row.mechanism != mechanism or row.products != (Chem.MolToSmiles(graph),):
        raise ValueError("Invalid pinacol endpoint. " + note)
    plan = row.changes["diol_migration"]
    p = _flow(m, plan, dict(_options(m, _site(m)))[plan])
    if not p.matches(row.products[0], row.changes["coproducts"]):
        raise ValueError("Pinacol replay does not recover carbonyl, water and hydronium.")
    return p.steps
