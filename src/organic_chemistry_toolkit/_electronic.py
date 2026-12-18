"""Qualitative orbital interactions and bounded resonance analysis in input atom order."""

from collections import defaultdict

from rdkit import Chem

from .core import _safe_gasteiger


_motifs = [
    ("[CX3]=[O,S]", "acceptor", "polarized π* at the carbonyl or thiocarbonyl carbon"),
    ("[CX2]#N", "acceptor", "polarized nitrile π*"),
    ("[CX4][Cl,Br,I]", "acceptor", "C–X σ*; check backside access"),
    ("[CX4]OS(=O)(=O)[#6]", "acceptor", "C–O σ*; stabilized sulfonate leaving group"),
    ("[C]=[C]-[C](=[O,S])", "acceptor", "conjugated β site; compare direct carbonyl attack"),
    ("[C+;X3]", "acceptor", "vacant p orbital"),
    ("[B;X3;+0]", "acceptor", "empty boron p orbital; check existing conjugation"),
    ("[C;r3]1[O;r3]C1", "acceptor", "strained epoxide C–O σ*"),
    ("[#6]-[Li,Mg]", "donor", "polarized carbon–metal bond"),
    ("[C,N,O,S;-1]", "donor", "negative formal charge; check delocalization and proton transfer"),
    ("[N;X3;+0;!$(N[C,S,P]=[O,S,N]);!$(N~[N,O])]", "donor", "nitrogen lone pair"),
    ("[nH0;+0]", "donor", "lone pair outside aromatic π system"),
    ("[O,S;X2;+0;!$([O,S]C=O)]", "donor", "neutral heteroatom lone pair"),
    ("[C]=[C]", "donor", "alkene π bond; conjugated acceptors may reverse local polarity"),
    ("[N,O,S;+0]-[C](=[O,S])", "delocalized", "lone pair → carbonyl π*; weaker local donor"),
    ("[N,O,S;+0]-c", "delocalized", "lone pair can overlap with an aromatic π system"),
    ("[nH]", "delocalized", "lone pair contributes to aromaticity"),
    ("[CX3](=[O,S])-[N,O,S;+0]", "attenuated", "heteroatom donation reduces carbonyl electrophilicity"),
]
_queries = [(Chem.MolFromSmarts(s), role, reason) for s, role, reason in _motifs]


def _orbital_sites(m):
    records = {}
    for pattern, role, reason in _queries:
        for match in m.GetSubstructMatches(pattern, uniquify=False, maxMatches=512):
            i = match[0]
            records[i, reason] = {"atom": i, "role": role, "reason": reason}
    return list(records.values())


def _contributors(m):
    # Never use a canonical SMILES set: resonance-related terminal atoms
    # can be symmetry equivalent while the charge moved to a different index.
    supplier = Chem.ResonanceMolSupplier(m, Chem.ALLOW_CHARGE_SEPARATION, 17)
    forms = []
    for i, form in enumerate(supplier):
        if i == 16:
            break
        charges = {a.GetIdx(): a.GetFormalCharge() for a in form.GetAtoms() if a.GetFormalCharge()}
        penalty = sum(map(abs, charges.values()))
        for atom in form.GetAtoms():
            atom.SetAtomMapNum(atom.GetIdx() + 1)
        forms.append(dict(mapped=Chem.MolToSmiles(form), charges=charges, absolute_charge=penalty))
    if forms:
        best = min(row["absolute_charge"] for row in forms)
        for row in forms:
            row["assessment"] = ("more charge separation" if row["absolute_charge"] > best
                                 else "least charge separation in this set")
    return forms, len(supplier) > 16


def _electronic_map(m):
    if not 1 <= m.GetNumAtoms() <= 80 or any(a.GetNumRadicalElectrons() for a in m.GetAtoms()):
        raise ValueError("Use 1–80 atoms in closed-shell species.")
    forms, limited = _contributors(m)
    roles = defaultdict(list)
    for site in _orbital_sites(m):
        roles[site["atom"]].append(f"{site['role']}: {site['reason']}")
    distances = Chem.GetDistanceMatrix(m)
    pulls = [a for a in m.GetAtoms() if a.GetAtomicNum() in (7, 8, 9, 17, 35, 53)]
    partial = {}
    indices = []
    components = Chem.GetMolFrags(m, asMols=True, fragsMolAtomMapping=indices)
    for frag, component in zip(indices, components):
        # Unsupported elements in another component should not erase valid values.
        if not all(m.GetAtomWithIdx(i).GetAtomicNum() in (1, 6, 7, 8, 9, 15, 16, 17, 35, 53) for i in frag):
            continue
        try:
            q = _safe_gasteiger(component)
            partial.update({i: round(float(value), 4) for i, value in zip(frag, q)})
        except (ValueError, RuntimeError):
            continue
    rows = []
    for atom in m.GetAtoms():
        i = atom.GetIdx()
        near = sorted((int(distances[i, a.GetIdx()]), a.GetIdx()) for a in pulls
                      if 0 < distances[i, a.GetIdx()] <= 3)
        conjugated = sorted(b.GetOtherAtomIdx(i) for b in atom.GetBonds() if b.GetIsConjugated())
        if atom.GetAtomicNum() == 6 and (atom.GetFormalCharge() == 1 or any(
                b.GetBondType() == Chem.BondType.DOUBLE and b.GetOtherAtom(atom).GetAtomicNum() == 6
                for b in atom.GetBonds())):
            n = sum(a.GetTotalNumHs() for a in atom.GetNeighbors() if a.GetAtomicNum() == 6
                    and a.GetHybridization() == Chem.HybridizationType.SP3)
            if n:
                roles[i].append(f"{n} adjacent C–H σ bonds potentially available for hyperconjugation")
        rows.append(dict(atom=i, element=atom.GetSymbol(), formal=atom.GetFormalCharge(),
                         partial=partial.get(i), contributors=sorted({r["charges"].get(i, 0) for r in forms}),
                         conjugated=conjugated, induction=[f"{j}: {d} bond(s)" for d, j in near],
                         interactions="; ".join(roles[i])))
    return dict(atoms=rows, forms=forms, limited=limited,
                note="Partial charges are Gasteiger estimates on the input drawing. Induction lists nearby "
                     "electronegative atoms by bond distance. Neither establishes a reaction rate. "
                     "Contributor map numbers are atom index + 1. Charge separation alone is not a weight.")
