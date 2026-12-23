"""Enumerate both donor directions before testing ring size and dehydration."""

from rdkit import Chem

from ._annulation import _activated_pairs, _alkoxide, _spiro_pairs
from ._exam_workups import _row

_BOTH = "intramolecular aldol"
_ADD = _BOTH + " addition"
_DRY = _BOTH + " condensation"
_KEYS = (_BOTH, _ADD, _DRY)


def _register(add):
    for key, stages in ((_BOTH, (_ADD, _DRY)), (_ADD, (_ADD,)), (_DRY, (_DRY,))):
        add(key, "base-catalyzed ring formation",
            "An enolate attacks a second carbonyl in the same chain. Protonation gives a "
            "beta-hydroxy carbonyl. A remaining alpha H permits elimination to a conjugated product.",
            "Simple open-chain dialdehydes, keto aldehydes or diketones and selected activated "
            "Michael adducts, spiro keto aldehydes or monocyclic diketones giving fused rings. "
            "Formal base model; no catalyst-specific kinetics. "
            "Only five- and six-membered rings. Choose addition to stop before dehydration "
            "or condensation for the net loss of water. No facial or yield prediction.",
            "CC(=O)CCCC(C)=O", *stages)


def _fused(m, pairs):
    """Accept one shared edge or a transannular cut leaving two ordinary rings."""
    rings = m.GetRingInfo().AtomRings()
    if (len(rings) != 1 or not 5 <= len(rings[0]) <= 12
            or len(m.GetSubstructMatches(Chem.MolFromSmarts("[#6]C(=O)[#6]"))) != 2
            or any(a.GetAtomicNum() not in (6, 8) for a in m.GetAtoms())
            or sum(a.GetAtomicNum() == 8 for a in m.GetAtoms()) != 2
            or sum(b.GetBondType() != Chem.BondType.SINGLE for b in m.GetBonds()) != 2):
        return
    ring = set(rings[0])
    for (d, o), (b, x) in (pairs, pairs[::-1]):
        for atom in m.GetAtomWithIdx(d).GetNeighbors():
            if atom.GetAtomicNum() != 6 or not atom.GetTotalNumHs() or atom.GetIdx() == b:
                continue
            a = atom.GetIdx()
            path = Chem.GetShortestPath(m, a, b)
            shared = ring.intersection(path)
            if a in ring and b in ring:
                if not 5 <= len(ring) - len(path) + 2 <= 7:
                    continue
            elif len(shared) != 2 or len(ring) > 7:
                continue
            yield (a, d, o, b, x), len(path), atom.GetTotalNumHs()


def _sites(m):
    pairs = m.GetSubstructMatches(Chem.MolFromSmarts("[CX3]=O"))
    if (len(pairs) not in (2, 3, 4) or len(Chem.GetMolFrags(m)) != 1
            or any(a.GetFormalCharge() or a.GetNumRadicalElectrons() or a.GetAtomMapNum() or a.GetIsotope()
                   for a in m.GetAtoms())):
        return
    if len(pairs) >= 3:
        yield from _activated_pairs(m)
        return
    if m.GetRingInfo().NumRings():
        yield from _spiro_pairs(m)
        yield from _fused(m, pairs)
        return
    if (sum(b.GetBondType() != Chem.BondType.SINGLE for b in m.GetBonds()) != 2
            or any(a.GetAtomicNum() != 6 and a.GetIdx() not in {o for _, o in pairs} for a in m.GetAtoms())):
        return
    for (donor, ox), (acceptor, leaving) in (pairs, pairs[::-1]):
        for atom in m.GetAtomWithIdx(donor).GetNeighbors():
            if atom.GetAtomicNum() != 6 or not atom.GetTotalNumHs() or atom.GetIdx() == acceptor:
                continue
            alpha = atom.GetIdx()
            size = len(Chem.GetShortestPath(m, alpha, acceptor))
            yield (alpha, donor, ox, acceptor, leaving), size, atom.GetTotalNumHs()


def _predict(m, key, medium, notes):
    activated = len(m.GetSubstructMatches(Chem.MolFromSmarts("C=O"))) >= 3
    ester = activated and m.HasSubstructMatch(Chem.MolFromSmarts("C(=O)OC"))
    if ester:
        allowed = {"[O-]C": {"", "meoh", "methanol"}, "[O-]CC": {"", "etoh", "ethanol"}}
        if medium not in allowed.get(_alkoxide(m), set()):
            notes.append("Use methanol for a methyl ester or ethanol for an ethyl ester. "
                         "Aqueous hydroxide can also hydrolyze the ester.")
            return []
    elif medium not in {"", "water", "aqueous", "h2o"}:
        notes.append("This model assumes aqueous base.")
        return []
    rows = {}
    for sites, size, hydrogens in _sites(m):
        a, d, _, b, x = sites
        pair = f"C[{a}] attacking C[{b}]"
        if size not in (5, 6):
            notes.append(f"{pair}: a {size}-membered ring is outside the 5–6 member screen.")
            continue
        graph = Chem.RWMol(m)
        alpha = graph.GetAtomWithIdx(a)
        alpha.SetChiralTag(Chem.ChiralType.CHI_UNSPECIFIED)
        alpha.SetNoImplicit(False)
        alpha.SetNumExplicitHs(0)
        graph.AddBond(a, b, Chem.BondType.SINGLE)
        graph.GetBondBetweenAtoms(b, x).SetBondType(Chem.BondType.SINGLE)
        Chem.SanitizeMol(graph)
        aldol = Chem.MolToSmiles(graph)
        reason = (f"{pair} closes a {size}-membered ring. The carbonyl at C[{d}] remains; "
                  f"O[{x}] becomes the alcohol oxygen.")
        if activated:
            reason += (" The ester is retained; its carbonyl is not the aldol acceptor." if ester else
                       " The new ring shares one edge with the old ring, avoiding a bridge.")
        elif m.GetRingInfo().NumRings() and m.GetAtomWithIdx(b).GetTotalNumHs() == 0:
            reason += " The rings share an edge; no junction configuration is assigned."
        elif m.GetRingInfo().NumRings():
            reason += " The two rings share one carbon (a spiro junction), not a bond."
        if hydrogens == 1:
            notes.append(f"{pair}: no alpha H remains for conjugative dehydration.")
        for stage in (_ADD, _DRY):
            if key not in (_BOTH, stage):
                continue
            dry = stage == _DRY
            if dry:
                if hydrogens < 2:
                    continue
                graph.GetBondBetweenAtoms(a, b).SetBondType(Chem.BondType.DOUBLE)
                graph.RemoveAtom(x)
                Chem.SanitizeMol(graph)
                reason += " Removing another alpha H permits loss of hydroxide and conjugation."
            product = Chem.MolToSmiles(graph)
            changes = {"formed_bonds": [(a, b)], "ring_size": size, "aldol": aldol,
                       "broken_bonds": [(b, x)] if dry else [],
                       "bond_order_changes": [] if dry else [(b, x, 2, 1)]}
            row = _row(product, stage, stage, reason,
                       "Enolization erases the donor site's configuration. No facial preference assigned.",
                       changes)
            row["sites"] = {i: (0, site) for i, site in enumerate(sites, 1)}
            rows.setdefault(product, row)
    if rows:
        if activated:
            notes.append("Robinson annulation closure: a 1,5-diketone can form a six-membered ring. "
                         + ("Assume matching alkoxide in alcohol before hydrolysis. Other enolates can compete."
                            if ester else "The hydroxide path does not model amine catalysis or cis fusion."))
        if key == _BOTH:
            notes.append("Endpoint unspecified: compare addition with condensation where possible.")
        if key == _DRY and len(rows) == 1 and not activated and not m.GetRingInfo().NumRings():
            notes.append("Regioselective within the intramolecular model: only one distinct conjugated "
                         "product passes the five- or six-membered ring and remaining alpha-H checks.")
        notes.append("Addition is reversible. Heating can promote dehydration. Intermolecular "
                     "reaction and epimerization at other enolizable sites are not modeled.")
    return list(rows.values())


def _path(m, key, row):
    from ._carbonyl_flow import _Replay

    sites = tuple(row.sites[i][1] for i in range(1, 6))
    a, _, _, b, x = sites
    dry = row.template == _DRY
    if (row.template not in (_ADD, _DRY) or key not in (_BOTH, row.template)
            or row.mechanism != row.template or not any(
                s == sites and size in (5, 6) and size == row.changes["ring_size"] and h > int(dry)
                for s, size, h in _sites(m))):
        raise ValueError("Inconsistent aldol sites, ring size or alpha hydrogen count.")
    base = m.GetNumAtoms()
    reagent = _alkoxide(m)
    ion = Chem.CanonSmiles(reagent)
    solvent = Chem.CanonSmiles(reagent.replace("[O-]", "O")) if reagent != "[OH-]" else "O"
    state = Chem.CombineMols(m, Chem.MolFromSmiles(reagent))
    path = _Replay(state, [a])
    path.proton("Remove an alpha H (carbon-centered enolate contributor)", a, base)
    path.state.GetAtomWithIdx(a).SetChiralTag(Chem.ChiralType.CHI_UNSPECIFIED)
    path.step("Close the ring by attack on the second carbonyl",
              (a, (a, b), 0.35), ((b, x), x, -0.35))
    path.proton("Protonate the alkoxide and regenerate the base", base, x)
    if not path.matches(row.changes["aldol"], [ion]):
        raise ValueError("Unexpected cyclic aldol intermediate.")
    if dry:
        path.proton("Remove another alpha proton for E1cB", a, base)
        path.step("Expel hydroxide to form the conjugated double bond",
                  (a, (a, b), 0.35), ((b, x), x, -0.35))
    if len(row.products) != 1 or not path.matches(row.products[0], ["[OH-]", solvent] if dry else [ion]):
        raise ValueError("Unexpected aldol endpoint or water balance.")
    return path.steps
