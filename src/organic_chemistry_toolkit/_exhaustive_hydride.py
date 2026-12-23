"""Constitutional endpoint for explicitly excess LiAlH4, then aqueous workup."""

from itertools import combinations

from rdkit import Chem

from ._exam_workups import _row

_KEY = "LiAlH4 (excess) then H2O"
_NAME = "exhaustive LiAlH4 reduction"
_MEDIA = {"", "ether", "et2o", "diethylether", "dryether", "dryet2o",
          "thf", "drythf", "tetrahydrofuran", "anhydrousthf", "anhydrousether"}
_PATTERNS = {
    "ester": "[CX3;!R](=[OX1])-[OX2H0]-[CX4]",
    "amide": "[CX3;!R](=[OX1])-[NX3;!R;!$(N~[!#6])]",
    "aldehyde": "[CX3H1](=[OX1])-[CX4]",
    "ketone": "[CX3;$(C(-[CX4])-[CX4])]=[OX1]",
    "nitrile": "[CX2]#[NX1]",
}
_QUERIES = {name: Chem.MolFromSmarts(pattern) for name, pattern in _PATTERNS.items()}


def _register(add):
    add(_KEY + "|excess LiAlH4 then H2O|excess LAH then H2O|LiAlH4 (excess)|LAH (excess)"
        "|excess LiAlH4|excess LAH|1) excess LiAlH4 2) H2O|excess LiAlH4 then aqueous workup",
        _NAME, "Excess hydride reduces isolated carbonyl and nitrile sites before aqueous workup.",
        "Dry ether or THF, sufficient time, then neutral workup. No order or face preference.",
        "CCOC(=O)CCC(=O)CCC#N", _NAME)


def _sites(m):
    """Require one saturated scaffold; each heteroatom belongs to exactly one site."""
    if (len(Chem.GetMolFrags(m)) != 1 or m.GetStereoGroups()
            or any(a.GetAtomicNum() not in (6, 7, 8) or a.GetFormalCharge() or a.GetIsotope()
                   or a.GetAtomMapNum() or a.GetNumRadicalElectrons() for a in m.GetAtoms())
            or any(len(r) not in (5, 6, 7) for r in m.GetRingInfo().AtomRings())
            or any(m.GetRingInfo().NumAtomRings(i) > 1 for i in range(m.GetNumAtoms()))):
        return ()
    sites = []
    covered = set()
    for kind, query in _QUERIES.items():
        for c, x, *rest in m.GetSubstructMatches(query):
            atoms = (c, x, rest[0]) if kind in {"ester", "amide"} else (c, x)
            if covered.intersection(atoms):
                return ()
            covered.update(atoms)
            sites.append((kind, *atoms))
    if (not sites or any(a.GetAtomicNum() != 6 and a.GetIdx() not in covered for a in m.GetAtoms())
            or sum(b.GetBondType() != Chem.BondType.SINGLE for b in m.GetBonds()) != len(sites)
            or any(len(Chem.GetShortestPath(m, a[1], b[1])) < 4 for a, b in combinations(sites, 2))
            or any(sum(n.GetAtomicNum() != 6 for n in a.GetNeighbors()) > 1
                   for a in m.GetAtoms() if a.GetHybridization() == Chem.HybridizationType.SP3)):
        return ()
    return tuple(sorted(sites, key=lambda s: s[1]))


def _inventory(m, sites):
    # Formal whole units only. Allow for N-H consumption and quench spare hydrides.
    transfers = sum(1 if s[0] in {"aldehyde", "ketone"} else 2 for s in sites)
    amides = [s[3] for s in sites if s[0] == "amide"]
    nh = sum(m.GetAtomWithIdx(i).GetTotalNumHs() for i in amides)
    units = (transfers + nh + 3) // 4
    inputs = ["[Li+].[AlH4-]"] * units + ["O"] * (4 * units - len(amides))
    extras = ("[Li+]", "[OH-]", "O[Al](O)O") * units + ("[H][H]",) * (4 * units - transfers)
    return ".".join(inputs), extras


def _mapping(sites):
    return {i: (0, atom) for i, atom in enumerate((a for s in sites for a in s[1:]), 1)}


def _products(m, sites):
    graph = Chem.RWMol(m)
    cuts = []
    centers = {s[1] for s in sites}
    for kind, c, x, *rest in sites:
        for i in (c, x, *rest):
            graph.GetAtomWithIdx(i).SetNoImplicit(False)
        if kind == "amide":
            cuts.append(graph.GetBondBetweenAtoms(c, x).GetIdx())
        else:
            graph.GetBondBetweenAtoms(c, x).SetBondType(Chem.BondType.SINGLE)
        if kind == "ester":
            cuts.append(graph.GetBondBetweenAtoms(c, rest[0]).GetIdx())
    if cuts:
        graph = Chem.FragmentOnBonds(graph, cuts, addDummies=False)
    indices = []
    parts = Chem.GetMolFrags(graph, asMols=True, fragsMolAtomMapping=indices)
    products = []
    for ids, part in zip(indices, parts):
        if len(ids) == 1:  # Detached amide oxygen contributes to the inorganic ledger.
            continue
        Chem.AssignStereochemistry(part, cleanIt=True, force=True)
        products.append((-len(centers.intersection(ids)), -len(ids), Chem.MolToSmiles(part)))
    return tuple(s for _, _, s in sorted(products))


def _predict(m, medium, temperature, notes):
    if medium not in _MEDIA or (temperature is not None and not 0 <= temperature <= 67):
        notes.append("Assume dry ether or THF at 0–67 °C, with water only after reduction.")
        return []
    sites = _sites(m)
    if not sites:
        notes.append("Require isolated aliphatic aldehydes, ketones, nitriles, acyclic amides "
                     "or alkyl esters without other functionality, strained or fused rings.")
        return []
    products = _products(m, sites)
    inputs, extras = _inventory(m, sites)
    changes = {"exhaustive_hydride": sites, "net_inputs": inputs, "coproducts": extras}
    reason = ("Excess hydride reduces aldehydes and ketones to alcohols, cleaves esters to "
              "alcohols and reduces amides and nitriles to amines. Sites: "
              + ", ".join(f"{s[0]} C[{s[1]}]" for s in sites) + ".")
    row = _row(products[0], _NAME, _NAME, reason,
               "Retain remote geometry. New alcohol centers are unassigned; no face ranking.", changes)
    row.update(products=products, sites=_mapping(sites))
    notes.append("Assume excess LiAlH4 in dry ether or THF, sufficient time and warming as needed, "
                 "then aqueous workup to neutral products. All organic fragments form together. "
                 "Net endpoint only; hydroxides and H2 are formal bookkeeping, not reagent dosage "
                 "or a prediction of inorganic speciation, reaction order or stereoisomer ratios.")
    return [row]


def _endpoint(m, row, key):
    """Rebuild directly from the original pi bonds without using predicted products."""
    sites = _sites(m)
    invalid = None, "", "Check excess hydride profile, complete site set and workup inventory."
    if (key != _KEY or not sites or row.template != _NAME or row.sites != _mapping(sites)
            or row.changes.get("exhaustive_hydride") != sites
            or (row.changes.get("net_inputs"), row.changes.get("coproducts")) != _inventory(m, sites)):
        return invalid
    graph = Chem.RWMol(m)
    remove = []
    for bond in m.GetBonds():
        if bond.GetBondType() == Chem.BondType.SINGLE:
            continue
        c, x = sorted((bond.GetBeginAtom(), bond.GetEndAtom()), key=lambda a: a.GetAtomicNum())
        i, j = c.GetIdx(), x.GetIdx()
        graph.GetAtomWithIdx(i).SetNoImplicit(False)
        graph.GetAtomWithIdx(j).SetNoImplicit(False)
        graph.GetBondBetweenAtoms(i, j).SetBondType(Chem.BondType.SINGLE)
        for neighbor in c.GetNeighbors():
            k = neighbor.GetIdx()
            if k != j and neighbor.GetAtomicNum() == 7:
                remove.append(j)
            elif k != j and neighbor.GetAtomicNum() == 8:
                graph.RemoveBond(i, k)
                graph.GetAtomWithIdx(k).SetNoImplicit(False)
    for i in sorted(remove, reverse=True):
        graph.RemoveAtom(i)
    Chem.SanitizeMol(graph)
    Chem.AssignStereochemistry(graph, cleanIt=True, force=True)
    return graph, _NAME, "Checked exhaustive net connectivity including liberated alcohols."
