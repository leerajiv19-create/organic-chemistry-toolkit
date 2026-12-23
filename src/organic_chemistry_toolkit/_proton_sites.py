"""Single proton transfers before trapping or acidic workup."""

from itertools import pairwise

from rdkit import Chem
from rdkit.Chem import rdChemReactions

from ._exam_workups import _row

_PHENOL = "phenol deprotonation"
_ENOLATE = "LDA"
_GAMMA = "LDA (gamma)"
_KEYS = {_PHENOL, _ENOLATE, _GAMMA}
_CONJUGATED = Chem.MolFromSmarts("[CX4;!H0]-[CX3]=[CX3]-[CX3]=[OX1]")
_LABEL = {_PHENOL: _PHENOL, _ENOLATE: "enolate formation"}
# Put the accepting atom first; use net ions throughout, omitting counterions.
_INVENTORY = {_PHENOL: ("[OH-]", ("O",)),
              _ENOLATE: ("[N-](C(C)C)C(C)C", ("CC(C)NC(C)C",))}
_OH = Chem.MolFromSmarts("[OH;D1]-c")
_ALPHA = Chem.MolFromSmarts("[CX4;!H0]-[CX3;!$(C-[!#6])]=[OX1]")
_KETONE = Chem.MolFromSmarts("[#6]-[CX3](=[OX1])-[#6]")
_REACTIONS = {
    _PHENOL: rdChemReactions.ReactionFromSmarts("[OH:1]-[c:2]>>[OH0-:1]-[c:2]"),
    _ENOLATE: rdChemReactions.ReactionFromSmarts(
        "[CX4;!H0:1]-[CX3:2]=[O:3]>>[C:1]=[C:2]-[O-:3]"),
}


def _register(add):
    add(_PHENOL + "|NaOH (phenol)|KOH (phenol)|phenol + hydroxide", "acid-base",
        "Hydroxide removes the phenolic proton to give phenoxide and water.",
        "One phenol in aqueous base. Models proton transfer before further reactions.",
        "CC(=O)c1ccc(O)cc1", _PHENOL)
    add(_ENOLATE + "|lithium diisopropylamide|LiN(iPr)2", "acid-base",
        "Diisopropylamide removes an alpha hydrogen to give an enolate and diisopropylamine.",
        "One distinct saturated alpha site on a simple open-chain ketone in dry ether or THF. "
         "No electrophile or quench.", "C=CC(=O)C", _LABEL[_ENOLATE])
    add(_GAMMA + "|LDA, gamma deprotonation", "acid-base",
        "A gamma C–H bond supplies the pair that starts the conjugated dienolate.",
        "Explicit gamma site instruction only. Does not establish preference over alpha removal.",
        "CC=CC(=O)C", "gamma dienolate formation")


def _site(m, key):
    if (len(Chem.GetMolFrags(m)) != 1 or m.GetStereoGroups()
            or any(a.GetFormalCharge() or a.GetIsotope() or a.GetAtomMapNum()
                   or a.GetNumRadicalElectrons() for a in m.GetAtoms())):
        return None
    alpha = m.GetSubstructMatches(_ALPHA)
    if key == _PHENOL:
        phenols = m.GetSubstructMatches(_OH)
        # Ordinary aldehydes/ketones can enolize. Exclude doubly activated
        # carbons, carboxylic acids and hydrolyzable acyl derivatives.
        if (len(phenols) != 1 or len({i for i, _, _ in alpha}) != len(alpha)
                or any(a.GetAtomicNum() not in (6, 8) and not (
                    a.GetAtomicNum() in (9, 17, 35, 53) and a.GetNeighbors()[0].GetIsAromatic())
                       for a in m.GetAtoms())
                or m.HasSubstructMatch(Chem.MolFromSmarts("O-C=O"))
                or m.HasSubstructMatch(Chem.MolFromSmarts("O-O"))):
            return None
        return phenols[0]
    if (key != _ENOLATE or not alpha or not m.HasSubstructMatch(_KETONE)
            or [a.GetAtomicNum() for a in m.GetAtoms() if a.GetAtomicNum() != 6] != [8]
            or any(a.IsInRing() and not a.GetIsAromatic() for a in m.GetAtoms())):
        return None
    # Allow a single alkene conjugated to the ketone, not an alkyne or polyene.
    multiple = [b for b in m.GetBonds() if b.GetBondType() not in
                (Chem.BondType.SINGLE, Chem.BondType.AROMATIC)]
    if len(multiple) != 1 and not (
            len(multiple) == 2 and m.HasSubstructMatch(Chem.MolFromSmarts("O=C-C=C"))):
        return None
    ranks = Chem.CanonicalRankAtoms(m, breakTies=False)
    if len({ranks[i] for i, _, _ in alpha}) == 1:
        return alpha[0]
    return None


def _sites(site):
    return {i: (0, idx) for i, idx in enumerate(site, 1)}


def _gamma_flow(m, site):
    from ._carbonyl_flow import _Replay
    g, b, a, c, o = site
    base = m.GetNumAtoms()
    p = _Replay(Chem.CombineMols(m, Chem.MolFromSmiles(_INVENTORY[_ENOLATE][0])), [g])
    h = p.hydrogen(g)
    p.step("Remove gamma H and delocalize the pair through the enone",
           (base, (base, h), .35), ((g, h), (g, b), -.35),
           ((b, a), (a, c), .35), ((c, o), o, -.35))
    p.state.GetAtomWithIdx(g).SetChiralTag(Chem.ChiralType.CHI_UNSPECIFIED)
    p.state.GetBondBetweenAtoms(b, a).SetStereo(Chem.BondStereo.STEREONONE)
    for bond in p.state.GetBonds():
        bond.SetBondDir(Chem.BondDir.NONE)
    return p


def _predict(m, key, medium, temperature, notes):
    if key == _PHENOL:
        return _direct(m, key, medium, temperature, notes)
    direct = _direct(m, _ENOLATE, medium, temperature, notes)
    if not direct:
        return []
    rows = [] if key == _GAMMA else direct
    base, extras = _INVENTORY[_ENOLATE]
    seen = set()
    for site in m.GetSubstructMatches(_CONJUGATED):
        p = _gamma_flow(m, site)
        parts = Chem.MolToSmiles(Chem.RemoveHs(p.state)).split(".")
        parts.remove(extras[0])
        product, = parts
        if product in seen:
            continue
        seen.add(product)
        name = "gamma dienolate formation"
        row = _row(product, name, name,
                   f"Gamma C[{site[0]}] loses H. The resulting anion can delocalize through both pi bonds.",
                   "The original alkene is consumed; new double-bond geometries are not specified.",
                   {"proton_site": site[0], "gamma_site": site, "net_inputs": base, "coproducts": extras})
        row["sites"] = _sites(site)
        rows.append(row)
    if seen:
        notes.append("Alpha and gamma removal give distinct anions. Resonance drawings of either "
                     "anion are not separate products. No relative rate is inferred.")
    return rows


def _direct(m, key, medium, temperature, notes):
    site = _site(m, key)
    if not site:
        notes.append("Require one phenolic OH without stronger or doubly activated acids."
                     if key == _PHENOL else
                     "Require one simple acyclic ketone with one distinct saturated alpha C-H site.")
        return []
    donor = site[0]
    base, extras = _INVENTORY[key]
    changes = {"proton_site": donor, "net_inputs": base, "coproducts": extras,
               "broken_bonds": [(donor, "H")], "charge_change": -1}
    if key == _PHENOL:
        if medium not in {"", "water", "aqueous", "h2o"}:
            notes.append("This phenoxide endpoint assumes aqueous hydroxide.")
            return []
        reason = f"Hydroxide removes H from phenolic O[{donor}]; the O-H pair stays on oxygen."
        competitors = sorted(i for i, _, _ in m.GetSubstructMatches(_ALPHA))
        if competitors:
            reason += (f" The phenolic OH is more acidic than ordinary carbonyl alpha C-H "
                       f"at {competitors}; reversible enolization can still occur.")
        stereo = "Shows the initial proton transfer, before any epimerization."
        notes.append("Assume one equivalent of aqueous hydroxide. Water forms; omit the spectator cation.")
    else:
        if medium not in {"", "ether", "diethylether", "dryether", "thf", "drythf"} or (
                temperature is not None and temperature > 25):
            notes.append("Use cold, dry ether or THF without a protic workup.")
            return []
        _, carbon, oxygen = site
        changes["bond_order_changes"] = [(donor, carbon, 1, 2), (carbon, oxygen, 2, 1)]
        reason = (f"C[{donor}] represents the only distinct saturated alpha C-H site. "
                  f"The C-H pair forms a pi bond to C[{carbon}] and the carbonyl pi pair moves to O[{oxygen}].")
        if m.HasSubstructMatch(Chem.MolFromSmarts("O=C-C=C")):
            reason += " This is the direct alpha pathway."
        stereo = "The alpha carbon becomes planar. New enolate E/Z geometry is unassigned."
        notes.append("Assume one equivalent of LDA in dry ether or THF before quench. "
                     "Diisopropylamine forms; omit spectator Li+ and aggregation.")
    reason += " Carbon- and oxygen-centered resonance contributors describe one anion, not separate products."
    (product,), = _REACTIONS[key].RunReactants((m,), maxProducts=1)
    if key == _ENOLATE:
        # A bracketed [C@H] would otherwise retain its explicit H at sp2 carbon.
        alpha = product.GetAtomWithIdx(0)
        alpha.SetNumExplicitHs(0)
        alpha.SetNoImplicit(False)
        alpha.SetChiralTag(Chem.ChiralType.CHI_UNSPECIFIED)
    Chem.SanitizeMol(product)
    Chem.AssignStereochemistry(product, cleanIt=True, force=True)
    label = _LABEL[key]
    row = _row(Chem.MolToSmiles(product), label, label, reason, stereo, changes)
    row["sites"] = _sites(site)
    return [row]


def _endpoint(m, row, key):
    """Reconstruct the oxygen-centered contributor without reaction SMARTS."""
    site = _site(m, key)
    invalid = None, "", "Incorrect proton source, base, or conjugate acid."
    if "gamma_site" in row.changes:
        chain = row.changes["gamma_site"]
        if (key not in {_ENOLATE, _GAMMA} or not _site(m, _ENOLATE)
                or chain not in m.GetSubstructMatches(_CONJUGATED) or row.sites != _sites(chain)
                or row.changes.get("proton_site") != chain[0] or row.template != "gamma dienolate formation"
                or (row.changes.get("net_inputs"), row.changes.get("coproducts")) != _INVENTORY[_ENOLATE]):
            return invalid
        graph = Chem.RWMol(m)
        for i, (u, v) in enumerate(pairwise(chain)):
            bond = graph.GetBondBetweenAtoms(u, v)
            bond.SetStereo(Chem.BondStereo.STEREONONE)
            bond.SetBondType(Chem.BondType.SINGLE if i % 2 else Chem.BondType.DOUBLE)
        for bond in graph.GetBonds():
            bond.SetBondDir(Chem.BondDir.NONE)
        graph.ReplaceAtom(chain[0], Chem.Atom(6))
        graph.GetAtomWithIdx(chain[-1]).SetFormalCharge(-1)
        Chem.SanitizeMol(graph)
        return graph, "gamma dienolate formation", "Verified gamma proton loss and conjugated bond orders."
    if (not site or row.sites != _sites(site) or row.template != _LABEL[key]
            or row.mechanism != _LABEL[key] or row.changes.get("proton_site") != site[0]
            or row.changes.get("charge_change") != -1
            or row.changes.get("broken_bonds") != [(site[0], "H")]
            or (row.changes.get("net_inputs"), row.changes.get("coproducts")) != _INVENTORY[key]):
        return invalid
    graph = Chem.RWMol(m)
    donor = graph.GetAtomWithIdx(site[0])
    donor.SetNumExplicitHs(donor.GetTotalNumHs() - 1)
    donor.SetNoImplicit(True)
    donor.SetChiralTag(Chem.ChiralType.CHI_UNSPECIFIED)
    oxygen = site[0]
    if key == _ENOLATE:
        alpha, carbon, oxygen = site
        if row.changes.get("bond_order_changes") != [(alpha, carbon, 1, 2), (carbon, oxygen, 2, 1)]:
            return invalid
        graph.GetBondBetweenAtoms(alpha, carbon).SetBondType(Chem.BondType.DOUBLE)
        graph.GetBondBetweenAtoms(carbon, oxygen).SetBondType(Chem.BondType.SINGLE)
    graph.GetAtomWithIdx(oxygen).SetFormalCharge(-1)
    Chem.SanitizeMol(graph)
    Chem.AssignStereochemistry(graph, cleanIt=True, force=True)
    return graph, _LABEL[key], "Checked proton donor, charge, bond orders and conjugate acid."


def _path(m, row, key):
    from ._carbonyl_flow import _Replay

    graph, _, detail = _endpoint(m, row, key)
    if graph is None or row.products != (Chem.MolToSmiles(graph),):
        raise ValueError("Invalid proton transfer endpoint: " + detail)
    if "gamma_site" in row.changes:
        path = _gamma_flow(m, row.changes["gamma_site"])
        if not path.matches(row.products[0], _INVENTORY[_ENOLATE][1]):
            raise ValueError("Incorrect gamma deprotonation inventory.")
        return path.steps
    reagent, extras = _INVENTORY[key]
    donor = row.changes["proton_site"]
    base = m.GetNumAtoms()
    path = _Replay(Chem.CombineMols(m, Chem.MolFromSmiles(reagent)), [donor])
    if key == _PHENOL:
        path.proton(f"Hydroxide removes the proton from phenolic O[{donor}]", donor, base)
    else:
        carbon, oxygen = row.sites[2][1], row.sites[3][1]
        h = path.hydrogen(donor)
        path.step(f"Diisopropylamide removes H from C[{donor}] as the enolate forms",
                  (base, (base, h), .35), ((donor, h), (donor, carbon), -.35),
                  ((carbon, oxygen), oxygen, .35))
    if not path.matches(row.products[0], extras):
        raise ValueError("Proton transfer failed to reproduce the anion and conjugate acid.")
    return path.steps
