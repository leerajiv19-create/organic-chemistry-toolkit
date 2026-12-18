"""Competing allylic paths. Generate endpoints by moving electron pairs."""

from itertools import product

from rdkit import Chem

from ._base_paths import _simple
from ._carbonyl_flow import _Replay
from ._exam_workups import _row

_AMIDE = Chem.MolFromSmarts("[Br,I]-[CH,CH2]-[CH]=[CH]-[CH2]-C(=O)-[#6]")
_ALCOHOL = Chem.MolFromSmarts("[OH]-[CH]-[CH]=[CH]")
_SILVER = Chem.MolFromSmarts("[Br,I]-[CH,CH2]-[CH]=[CH,CH2]")
_DIRECT = "direct allylic amination"
_REMOTE = "shifted allylic amination"
_LOSS = "conjugated vinylogous elimination"
_BETA = "local allylic elimination"
_WATER = "allylic dehydration"
_HYDRIDE = "allylic dehydration with hydride shift"
_METHYL = "allylic dehydration with methyl shift"
_ION = "silver-assisted elimination"


def _register(add):
    add("AgNO3|silver nitrate", "allylic ionization",
        "Silver can remove halide as a poorly soluble salt. A base can remove a neighboring "
        "H from the resulting allylic ion to extend conjugation.",
        "Elimination branch only for acyclic allylic bromides and iodides. Solvent capture, "
        "ion pairing and subsequent thermal reactions are not predicted.",
        "C=CCC(Br)C=C", _ION)


def _neighbors(m, center, omit):
    return [a.GetIdx() for a in m.GetAtomWithIdx(center).GetNeighbors()
            if a.GetIdx() != omit and a.GetAtomicNum() == 6
            and a.GetHybridization() == Chem.HybridizationType.SP3]


def _routes(m, key, medium):
    if m.GetRingInfo().NumRings() or any(a.GetAtomMapNum() for a in m.GetAtoms()):
        return
    if key == "NaNH2":
        if medium not in {"", "nh3", "nh3(l)", "ammonia", "liquidnh3", "liquidammonia"}:
            return
        pattern = _AMIDE
    elif key == "HBr":
        if medium not in {"acoh", "hoac", "ch3cooh", "aceticacid"}:
            return
        pattern = _ALCOHOL
    else:
        if medium not in {"", "mecn", "acetonitrile"}:
            return
        pattern = _SILVER
    hits = m.GetSubstructMatches(pattern)
    if len(hits) != 1:
        return
    x, a, b, c, *tail = hits[0]
    elements = [m.GetAtomWithIdx(x).GetAtomicNum()] + ([8] if key == "NaNH2" else [])
    if not _simple(m, elements) or any(bond.GetBondTypeAsDouble() > 2 for bond in m.GetBonds()):
        return
    doubles = m.GetSubstructMatches(Chem.MolFromSmarts("C=C"))
    if len(doubles) != 1 and not (key == "AgNO3" and len(doubles) == 2
                                  and m.HasSubstructMatch(Chem.MolFromSmarts("C=C-CC-C=C"))):
        return
    sites = (x, a, b, c)
    if key == "NaNH2":
        yield _DIRECT, sites
        yield _REMOTE, sites
        yield _LOSS, (*sites, tail[0])
    if key != "HBr":
        for beta in _neighbors(m, a, b):
            if m.GetAtomWithIdx(beta).GetTotalNumHs() >= 2:
                yield _BETA if key == "NaNH2" else _ION, (*sites, beta)
        return
    # Each resonance contributor can lose a beta H, or accept a 1,2 shift
    # if the donor becomes a tertiary cation. Do not iterate migrations.
    for end in (a, c):
        for donor in _neighbors(m, end, b):
            hs = m.GetAtomWithIdx(donor).GetTotalNumHs()
            if hs:
                yield _WATER, (*sites, end, donor)
            if hs not in (0, 1):
                continue
            substituents = _neighbors(m, donor, end)
            migrating = [None] if hs else [
                i for i in substituents if m.GetAtomWithIdx(i).GetTotalNumHs() == 3]
            for group in migrating:
                for beta in [end, *substituents]:
                    if beta == group or beta == end and hs or not m.GetAtomWithIdx(beta).GetTotalNumHs():
                        continue
                    if hs:
                        yield _HYDRIDE, (*sites, end, donor, beta)
                    else:
                        yield _METHYL, (*sites, end, donor, beta, group)


def _flow(m, name, sites):
    x, a, b, c, *tail = sites
    n = m.GetNumAtoms()
    acid = name in {_WATER, _HYDRIDE, _METHYL}
    donor = "Br" if acid else "[O-][N+](=O)[O-]" if name == _ION else "[NH2-]"
    expose = [n] if acid else []
    if name in {_LOSS, _BETA, _ION}:
        expose.append(tail[0])
    if acid:
        end, adjacent, *shift = tail
        expose.append(shift[0] if shift else adjacent)
        if name == _HYDRIDE:
            expose.append(adjacent)
    path = _Replay(Chem.CombineMols(m, Chem.MolFromSmiles(donor)), expose or None)
    if name == _DIRECT:
        path.step("Backside attack at the halide-bearing carbon",
                  (n, (n, a), .35), ((a, x), x, -.35))
        # The incoming N is appended, not placed in the original ligand slot.
        atom = path.state.GetAtomWithIdx(a)
        old = [i.GetIdx() for i in m.GetAtomWithIdx(a).GetNeighbors()]
        atom.SetChiralTag(m.GetAtomWithIdx(a).GetChiralTag())
        if (len(old) - 1 - old.index(x)) % 2 == 0:
            atom.InvertChirality()
    elif name == _REMOTE:
        path.step("Attack the remote allylic end as the pi bond shifts",
                  (n, (n, c), .35), ((c, b), (b, a), -.35), ((a, x), x, .35))
    elif name in {_LOSS, _BETA, _ION}:
        beta, = tail
        h = path.hydrogen(beta)
        if name == _ION:
            path.step("Ionize the allylic halide; silver trapping is implicit", ((a, x), x, .35))
            path.step("Remove a beta H to extend conjugation", (n, (n, h), .35),
                      ((beta, h), (beta, a), -.35))
        elif name == _LOSS:
            path.step("Remove the carbonyl-adjacent H and relay the pi pair",
                      (n, (n, h), .35), ((beta, h), (beta, c), -.35),
                      ((c, b), (b, a), .35), ((a, x), x, -.35))
        else:
            path.step("Local beta elimination", (n, (n, h), .35),
                      ((beta, h), (beta, a), -.35), ((a, x), x, .35))
    else:
        path.proton("Protonate the alcohol with HBr", n, x)
        moves = [((a, x), x, .35)]
        if end == c:
            moves.append(((b, c), (a, b), -.35))
        path.step("Lose water; show one contributor of the allylic ion", *moves)
        path.state.GetAtomWithIdx(a).SetChiralTag(Chem.ChiralType.CHI_UNSPECIFIED)
        if shift:
            group = path.hydrogen(adjacent) if name == _HYDRIDE else shift[1]
            path.step("Migrate the adjacent C–H pair" if name == _HYDRIDE else "Migrate a methyl group",
                      ((adjacent, group), (end, group), .35))
            path.state.GetAtomWithIdx(adjacent).SetChiralTag(Chem.ChiralType.CHI_UNSPECIFIED)
            end, adjacent = adjacent, shift[0]
        h = path.hydrogen(adjacent)
        path.step("Water removes a beta H to form the diene", (x, (x, h), .35),
                  ((adjacent, h), (adjacent, end), -.35))
    return path


def _products(path, name):
    main = Chem.Mol(path.state)
    before = path.steps[0][1]
    if name in {_REMOTE, _LOSS} or any(
            b.GetBondType() == Chem.BondType.DOUBLE and
            main.GetBondBetweenAtoms(b.GetBeginAtomIdx(), b.GetEndAtomIdx()).GetBondType() != Chem.BondType.DOUBLE
            for b in before.GetBonds()):
        # The original double bond was consumed. Its slash marks cannot
        # define either new geometry or the configuration at the remote end.
        for bond in main.GetBonds():
            bond.SetBondDir(Chem.BondDir.NONE)
            bond.SetStereo(Chem.BondStereo.STEREONONE)
    Chem.AssignStereochemistry(main, cleanIt=True, force=True)
    # Enumerate only new alkene geometry, never undesignated tetrahedral sites.
    bonds = []
    for site in Chem.FindPotentialStereo(main):
        if site.type != Chem.StereoType.Bond_Double:
            continue
        bond = main.GetBondWithIdx(site.centeredOn)
        old = before.GetBondBetweenAtoms(bond.GetBeginAtomIdx(), bond.GetEndAtomIdx())
        if old and old.GetBondType() == Chem.BondType.SINGLE:
            bonds.append(bond)
    results = {}
    for choices in product((Chem.BondStereo.STEREOCIS, Chem.BondStereo.STEREOTRANS), repeat=len(bonds)):
        for bond, choice in zip(bonds, choices):
            refs = [next(n.GetIdx() for n in atom.GetNeighbors()
                         if n.GetIdx() != other.GetIdx() and n.GetAtomicNum() != 1)
                    for atom, other in ((bond.GetBeginAtom(), bond.GetEndAtom()),
                                        (bond.GetEndAtom(), bond.GetBeginAtom()))]
            bond.SetStereoAtoms(*refs)
            bond.SetStereo(choice)
        variant = Chem.Mol(main)
        Chem.SetDoubleBondNeighborDirections(variant)
        organic, = [part for part in Chem.GetMolFrags(Chem.RemoveHs(variant), asMols=True)
                    if any(a.GetAtomicNum() == 6 for a in part.GetAtoms())]
        results[Chem.MolToSmiles(organic)] = variant
    return results


_DETAIL = {
    _DIRECT: ("SN2", "Direct attack replaces the halide with NH2. Invert a specified center in space."),
    _REMOTE: ("SN2′", "Amide attacks the far end of the allylic system while the double bond moves."),
    _LOSS: ("1,4 elimination", "Loss of an alpha H beside the ketone can relay through the alkene to expel halide."),
    _BETA: ("E2", "An adjacent sp3 carbon also has a removable H. Compare local elimination."),
    _WATER: ("E1", "Water leaves after protonation. A neighboring proton can be lost directly."),
    _HYDRIDE: ("E1 with hydride shift", "A neighboring C–H pair migrates before proton loss."),
    _METHYL: ("E1 with methyl shift", "A methyl group migrates with its bonding pair before proton loss."),
    _ION: ("E1", "Halide loss followed by beta deprotonation extends the conjugated system."),
}


def _predict(m, key, medium, notes):
    rows = {}
    for name, sites in _routes(m, key, medium):
        path = _flow(m, name, sites)
        kind, reason = _DETAIL[name]
        if key == "HBr":
            reason += f" Show the allylic charge at C[{sites[4]}]."
        for smiles, state in sorted(_products(path, name).items()):
            changes = dict(allylic_path=name, broken_bonds=[], formed_bonds=[], bond_order_changes=[])
            for bond in m.GetBonds():
                i, j = bond.GetBeginAtomIdx(), bond.GetEndAtomIdx()
                new = state.GetBondBetweenAtoms(i, j)
                if new is None:
                    changes["broken_bonds"].append((i, j))
                elif new.GetBondType() != bond.GetBondType():
                    changes["bond_order_changes"].append(
                        (i, j, int(bond.GetBondTypeAsDouble()), int(new.GetBondTypeAsDouble())))
            for bond in state.GetBonds():
                i, j = bond.GetBeginAtomIdx(), bond.GetEndAtomIdx()
                if max(i, j) < m.GetNumAtoms() and not m.GetBondBetweenAtoms(i, j):
                    changes["formed_bonds"].append((i, j))
            if name in {_DIRECT, _REMOTE}:
                changes["formed_bonds"].append((sites[1 if name == _DIRECT else 3], "N"))
            row = _row(smiles, kind, name, reason,
                       "Compare formal geometries without assigning rates. New tetrahedral faces are unresolved.",
                       changes)
            row["sites"] = {i: (0, j) for i, j in enumerate(sites, 1)}
            rows.setdefault((name, smiles), row)
    if rows:
        notes.append({
            "NaNH2": "Compare direct and remote amination with elimination. Enolate formation can compete. "
                     "The relay shows net electron flow, not proof of a concerted reaction.",
            "HBr": "Dehydration can compete with bromide capture. The allylic resonance drawings are one ion. "
                   "Migration to a non-allylic cation is a formal alternative, not an assumed preference.",
            "AgNO3": "Nitrate represents a formal proton acceptor. Silver and AgX precipitation are implicit. "
                     "A Cope rearrangement or six-electron ring closure requires a separate thermal assessment.",
        }[key])
    return list(rows.values())


def _path(m, key, row):
    sites = tuple(row.sites[i][1] for i in range(1, len(row.sites)+1))
    medium = "acoh" if key == "HBr" else ""
    if (row.template, sites) not in _routes(m, key, medium) or row.mechanism != _DETAIL[row.template][0]:
        raise ValueError("The allylic pathway does not match the input sites.")
    path = _flow(m, row.template, sites)
    variants = _products(path, row.template)
    if len(row.products) != 1 or row.products[0] not in variants:
        raise ValueError("The selected endpoint is inconsistent with the allylic transfers.")
    title, before, moves, _ = path.steps[-1]
    path.steps[-1] = title, before, moves, variants[row.products[0]]
    return path.steps


def _thermal(m, rows):
    """Separate template probes, never implied by the silver salt."""
    from .planning import reaction_outcomes

    if not rows or not m.HasSubstructMatch(Chem.MolFromSmarts("C=C-CC-C=C")):
        return []
    comparisons = []
    for substrate, template, reason in [
        (Chem.MolToSmiles(m), "Cope rearrangement",
         "A [3,3] shift breaks the central single bond and joins the termini. The halogen stays attached."),
        *((row["products"][0], "thermal 6pi closure",
           "Disrotatory closure joins the termini without breaking the central carbon skeleton.")
          for row in rows)
    ]:
        outcomes = reaction_outcomes(substrate, template)["outcomes"]
        if outcomes:
            comparisons.append(dict(substrate=substrate, template=template, products=outcomes, reason=reason))
    return comparisons
