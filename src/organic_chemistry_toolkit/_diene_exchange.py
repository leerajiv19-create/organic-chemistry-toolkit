"""Reversible methoxide-mediated proton exchange in isolated cyclopentadienes."""

from itertools import pairwise

from rdkit import Chem

from ._exam_workups import _row

_KEY = "NaOMe/MeOH then neutralize"
_KIND = "cyclopentadiene proton exchange"
_RING = Chem.MolFromSmarts("[CX4;!H0]1-C=C-C=C-1")
_INPUTS = "C[O-].[OH3+]"
_EXTRAS = ("CO", "O")
_LIMIT = ("One cyclopentadiene with a bis-allylic H and optional alkyl or ether-containing "
          "alkyl arms. No isotope exchange, competing reactions or product ratios modeled.")


def _register(add):
    add(_KEY, _KIND, "Reversible deprotonation forms an aromatic six-pi-electron "
        "cyclopentadienyl anion. Reprotonation can relocate the saturated ring carbon.",
        _LIMIT, "CC1C=CC=C1", _KEY)


def _site(m):
    if (m is None or len(Chem.GetMolFrags(m)) != 1 or m.GetRingInfo().NumRings() != 1
            or m.GetStereoGroups() or any(a.GetFormalCharge() or a.GetNumRadicalElectrons()
            or a.GetAtomMapNum() or a.GetIsotope() or a.GetAtomicNum() not in (6, 8)
            for a in m.GetAtoms())):
        return None
    ring = m.GetSubstructMatch(_RING)
    if not ring or any(not b.IsInRing() and b.GetBondType() != Chem.BondType.SINGLE
                       for b in m.GetBonds()):
        return None
    for atom in m.GetAtoms():
        if atom.GetAtomicNum() == 8 and (atom.GetDegree() != 2 or any(
                a.IsInRing() or a.GetAtomicNum() != 6 for a in atom.GetNeighbors())):
            return None
    return ring


def _resolve(m, stages):
    bases = {"naome", "na+ome-", "na+ ome-", "na+ -ome", "naoch3", "methoxide", "meo-", "ome-"}
    workups = {("neutralize",), ("neutralise",), ("neutralization",),
               ("neutralize to ph 7",), ("neutralise to ph 7",), ("ph 7",)}
    if (len(stages) == 2 and stages[1] in workups and len(stages[0]) == 2
            and "meoh" in stages[0] and bases.intersection(stages[0]) and _site(m)):
        return _KEY
    return None


def _routes(ring):
    # Each destination has exactly one even-length alternating path from the donor.
    yield ring[:1]
    for direction in (ring, ring[:1] + ring[:0:-1]):
        yield direction[:3]
        yield direction


def _flow(m, route):
    from ._carbonyl_flow import _Replay

    start, end = route[0], route[-1]
    base, acid = m.GetNumAtoms() + 1, m.GetNumAtoms() + 2
    path = _Replay(Chem.CombineMols(m, Chem.MolFromSmiles(_INPUTS)), [start, acid])
    h = path.hydrogen(start)
    path.proton("Methoxide removes the bis-allylic H to form the aromatic cyclopentadienyl anion",
                start, base)
    path.state.GetAtomWithIdx(start).SetChiralTag(Chem.ChiralType.CHI_UNSPECIFIED)
    # Keep a single localized contributor for integer-order electron bookkeeping.
    # The pi shifts below belong to capture, not to separate resonance steps.
    Chem.Kekulize(path.state, clearAromaticFlags=True)
    sources = [start, *zip(route[1::2], route[2::2])]
    sinks = [*zip(route[::2], route[1::2]), (end, h)]
    path.step(f"Methanol protonates C[{end}] and regenerates methoxide",
              *((source, sink, .35) for source, sink in zip(sources, sinks)),
              ((base, h), base, -.35))
    path.proton("Neutralize the regenerated methoxide at workup", acid, base)
    return path


def _predict(m, medium, temperature, notes):
    ring = _site(m)
    if not ring or medium not in {"", "meoh", "methanol", "ch3oh"}:
        notes.append("Require methoxide in methanol followed by neutralization. " + _LIMIT)
        return []
    notes.append("The two pi bonds and the C–H electron pair give one aromatic six-electron "
                 "conjugate base. Reprotonation at symmetry-equivalent sites is counted once. "
                 "Return to the starting constitution is listed separately from new isomers. "
                 "No site or face preference inferred.")
    notes.append("One reversible cycle uses the same H for illustration. Hydronium is reserved "
                 "for final neutralization; spectator ions and solvent proton scrambling omitted.")
    rows = {}
    for route in _routes(ring):
        path = _flow(m, route)
        smiles, = [s for s in Chem.MolToSmiles(Chem.RemoveHs(path.state)).split(".")
                   if s not in _EXTRAS]
        if smiles in rows:
            continue
        recovery = len(route) == 1
        changes = {"diene_exchange": route, "net_inputs": _INPUTS, "coproducts": _EXTRAS,
                   "recovered_constitution": recovery,
                   "bond_order_changes": [(i, j, 1 + k % 2, 2 - k % 2)
                                          for k, (i, j) in enumerate(pairwise(route))]}
        row = _row(smiles, _KIND, _KEY,
                   "Recovered starting constitution." if recovery else
                   f"New positional isomer from protonation at C[{route[-1]}].",
                   "Ring configuration is lost on deprotonation; any new face is unspecified. "
                   "Remote stereochemistry retained.", changes)
        row["sites"] = {1: (0, ring[0]), 2: (0, route[-1])}
        rows[smiles] = row
    return sorted(rows.values(), key=lambda r: r["changes"]["recovered_constitution"])


def _endpoint(m, row):
    """Construct the two double bonds opposite the reported saturated site independently."""
    invalid = None, _KIND, "Inconsistent ring site, diene, stereochemistry or workup ledger."
    ring = _site(m)
    edits = row.changes
    route = edits.get("diene_exchange")
    if (not ring or route not in _routes(ring) or row.template != _KEY or row.mechanism != _KIND
            or row.sites != {1: (0, ring[0]), 2: (0, route[-1])}
            or edits.get("net_inputs") != _INPUTS or edits.get("coproducts") != _EXTRAS
            or edits.get("recovered_constitution") is not (len(route) == 1)):
        return invalid
    k = ring.index(route[-1])
    order = ring[k:] + ring[:k]
    expected = Chem.Mol(m)
    for n, i in enumerate(order):
        atom = expected.GetAtomWithIdx(i)
        atom.SetChiralTag(Chem.ChiralType.CHI_UNSPECIFIED)
        atom.SetNumExplicitHs(0)
        atom.SetNoImplicit(False)
        j = order[(n + 1) % 5]
        bond = expected.GetBondBetweenAtoms(i, j)
        bond.SetBondType(Chem.BondType.DOUBLE if n in (1, 3) else Chem.BondType.SINGLE)
    Chem.SanitizeMol(expected)
    changes = [(i, j, int(m.GetBondBetweenAtoms(i, j).GetBondTypeAsDouble()),
                int(expected.GetBondBetweenAtoms(i, j).GetBondTypeAsDouble()))
               for i, j in pairwise(route)]
    if (edits.get("bond_order_changes") != changes
            or row.products != (Chem.MolToSmiles(expected),)):
        return invalid
    return expected, _KIND, "Checked diene positions, remote stereo and neutralization inventory."


def _path(m, row):
    target, _, note = _endpoint(m, row)
    if target is None:
        raise ValueError(note)
    path = _flow(m, row.changes["diene_exchange"])
    if not path.matches(row.products[0], _EXTRAS):
        raise ValueError("Exchange replay did not recover the diene, methanol and water.")
    return path.steps
