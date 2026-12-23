"""Net Dieckmann condensation followed by hot acid hydrolysis and CO2 loss."""

import re

from rdkit import Chem

from ._exam_workups import _row

_KEY = "LDA (1 equiv) then H3O+, heat"
_KIND = "Dieckmann cyclization, hydrolysis and decarboxylation"
_LIMIT = ("Require a symmetric saturated acyclic dialkyl diester with equivalent alpha "
          "methylenes, a five- or six-membered closure, one equivalent of LDA in dry "
          "THF or ether, then hot aqueous acid.")
_ESTER = Chem.MolFromSmarts("[CH2;X4]-[CX3](=[OX1])-[OX2]-[CX4;!H0]")
_DOSE = r"(?:one|1(?:\.0+)?)\s*eq(?:uiv(?:alents?)?)?\.?"
_BASE = r"(?:lda|lithium diisopropylamide)"
_SOLVENTS = {"thf", "dry thf", "ether", "dry ether"}


def _register(add):
    add(_KEY, _KIND, "The ester enolate attacks the other ester and expels alkoxide. "
        "Hydrolyze the cyclic beta-keto ester, then lose CO2 and tautomerize to the ketone.",
        _LIMIT, "CCOC(=O)CCCCC(=O)OCC", _KEY)


def _site(m):
    if (m is None or len(Chem.GetMolFrags(m)) != 1 or m.GetStereoGroups()
            or any(a.IsInRing() or a.GetFormalCharge() or a.GetIsotope() or a.GetAtomMapNum()
                   or a.GetNumRadicalElectrons() for a in m.GetAtoms())
            or [a.GetAtomicNum() for a in m.GetAtoms() if a.GetAtomicNum() != 6] != [8]*4
            or sum(b.GetBondType() != Chem.BondType.SINGLE for b in m.GetBonds()) != 2):
        return None
    ends = m.GetSubstructMatches(_ESTER)
    if len(ends) != 2:
        return None
    left, right = ends
    chain = Chem.GetShortestPath(m, left[1], right[1])
    if len(chain) not in (6, 7) or (chain[1], chain[-2]) != (left[0], right[0]):
        return None
    # Enantiotopic ends of a meso diester are also equivalent in achiral media.
    def marked(i, mirror=False):
        copy = Chem.Mol(m)
        copy.GetAtomWithIdx(i).SetAtomMapNum(1)
        if mirror:
            for atom in copy.GetAtoms():
                atom.InvertChirality()
        return Chem.MolToSmiles(copy)

    label = marked(left[0])
    if label == marked(right[0]) or label == marked(right[0], mirror=True):
        return left + right
    return None


def _resolve(m, stages):
    if len(stages) != 2:
        return None
    first, workup = stages
    parts = [p for p in first if p not in _SOLVENTS]
    if len(first) - len(parts) > 1 or len(parts) > 2 or not re.fullmatch(
            rf"(?:{_DOSE} (?:of )?{_BASE}|{_BASE} (?:{_DOSE}|\({_DOSE}\)))", " ".join(parts)):
        return None
    # Keep aqueous and thermal evidence separate. Bare mineral acid need not be aqueous.
    acid = []
    heated = False
    for part in workup:
        match = re.fullmatch(r"hot (.+)|(.+?) (?:and )?(?:heat|reflux|δ)", part)
        if match or part in {"heat", "reflux"}:
            if heated:
                return None
            heated = True
            if not match:
                continue
            part = match[1] or match[2]
        acid.append(part)
    aqueous = {"h3o+", "h3o+ strong acid", "aqueous acid", "strong aqueous acid",
               "aqueous strong acid", "aqueous hcl", "aqueous h2so4", "hcl (aq)", "h2so4 (aq)"}
    if heated and ((len(acid) == 1 and acid[0] in aqueous)
                   or sorted(acid) in (["h+", "h2o"], ["h2o", "h3o+"], ["h2o", "hcl"],
                                       ["h2o", "h2so4"], ["h3o+", "strong acid"])):
        return _KEY if _site(m) else None
    return None


def _predict(m, medium, temperature, notes):
    site = _site(m)
    if (not site or medium not in {"", "thf", "drythf", "ether", "dryether", "diethylether"}
            or temperature is not None and not -100 <= temperature <= 0):
        notes.append(_LIMIT)
        return []
    alpha, donor, _, first, _, _, acceptor, _, second, _ = site
    graph = Chem.RWMol(m)
    broken = [(acceptor, second), (donor, first), (alpha, donor)]
    for a, b in broken:
        graph.RemoveBond(a, b)
    graph.AddBond(alpha, acceptor, Chem.BondType.SINGLE)
    graph.AddBond(donor, graph.AddAtom(Chem.Atom(8)), Chem.BondType.DOUBLE)
    for i in (first, second):
        graph.GetAtomWithIdx(i).SetNumExplicitHs(1)
    Chem.SanitizeMol(graph)
    fragments = Chem.GetMolFrags(graph, asMols=True)
    ketone, = [f for f in fragments if f.GetRingInfo().NumRings()]
    extras = tuple(sorted(Chem.MolToSmiles(f) for f in fragments if f is not ketone))
    changes = {"diester_closure": site, "net_inputs": "O", "coproducts": ("O=C=O",),
               "formed_bonds": [(alpha, acceptor)], "broken_bonds": broken}
    size = len(Chem.GetShortestPath(m, alpha, acceptor))
    row = _row(Chem.MolToSmiles(ketone), _KIND, _KEY,
               f"Enolization at either equivalent site favors the same {size}-membered intramolecular "
               "acyl substitution under dilute conditions. Beta-keto ester deprotonation "
               "drives closure; hot aqueous acid hydrolyzes the ester and promotes CO2 loss.",
               "Retain remote configurations; the donor alpha carbon returns to CH2.", changes)
    row["sites"] = {n: (0, i) for n, i in enumerate(site, 1)}
    row["products"] += tuple(s for s in extras if s != "O=C=O")
    notes.append("Assume dilute dry THF or ether, cold LDA addition, time for closure before "
                 "quench and prolonged heating in aqueous acid. Net organic balance consumes "
                 "one water and releases two alcohols and CO2; LDA neutralization and salts "
                 "are omitted. No elementary-step replay or intermolecular competition modeled.")
    return [row]


def _endpoint(m, row):
    """Rebuild the ketone from the isolated carbon tether and a fresh carbonyl."""
    invalid = None, _KIND, "Inconsistent Dieckmann sites, ketone, stereo or workup inventory."
    site = _site(m)
    if (not site or row.template != _KEY or row.mechanism != _KIND
            or row.sites != {n: (0, i) for n, i in enumerate(site, 1)}
            or row.changes.get("diester_closure") != site or row.changes.get("net_inputs") != "O"):
        return invalid
    a, c, o, alkoxy, _, b, d, p, leaving, _ = site
    if (row.changes.get("formed_bonds") != [(a, d)]
            or row.changes.get("broken_bonds") != [(d, leaving), (c, alkoxy), (a, c)]):
        return invalid
    graph = Chem.RWMol(m)
    carbon = graph.AddAtom(Chem.Atom(6))
    graph.AddBond(carbon, graph.AddAtom(Chem.Atom(8)), Chem.BondType.DOUBLE)
    for i in (a, b):
        graph.AddBond(carbon, i, Chem.BondType.SINGLE)
    for i in (alkoxy, leaving):
        graph.GetAtomWithIdx(i).SetNoImplicit(False)
    for i in sorted((c, o, d, p), reverse=True):
        graph.RemoveAtom(i)
    Chem.SanitizeMol(graph)
    fragments = Chem.GetMolFrags(graph, asMols=True)
    target, = [f for f in fragments if f.HasSubstructMatch(Chem.MolFromSmarts("C=O"))]
    alcohols = sorted(Chem.MolToSmiles(f) for f in fragments if f is not target)
    if (row.products != (Chem.MolToSmiles(target), *alcohols)
            or row.changes.get("coproducts") != ("O=C=O",)):
        return invalid
    return graph, _KIND, "Verified carbon tether, cyclic ketone, remote stereo, both alcohols and CO2."
