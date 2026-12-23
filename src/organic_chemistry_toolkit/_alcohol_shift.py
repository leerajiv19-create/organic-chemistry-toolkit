"""Secondary alcohol ionization beside one tertiary hydride donor."""

from rdkit import Chem

from ._exam_workups import _row
from ._tertiary_capture import _geometry

_SITE = Chem.MolFromSmarts("[CH;D3](-[OH;D1])(-[CH2,CH3])-[CH;D3]")
_FACES = {"cw": Chem.ChiralType.CHI_TETRAHEDRAL_CW, "ccw": Chem.ChiralType.CHI_TETRAHEDRAL_CCW}
_CAPTURE = "alcohol to chloride"
_HALIDES = {"HCl": ("Cl", "chloride", _CAPTURE), "HBr": ("Br", "bromide", "secondary alcohol bromination")}
_LOSS = "alcohol dehydration"
_CAT = "H2SO4 (catalytic dehydration)"


def _register(add):
    add(_CAT, "E1 dehydration", "Compare direct elimination with a neighboring hydride shift.",
        "Assume water removal and equilibration under catalytic sulfuric acid. "
        "One acyclic secondary alcohol beside a single tertiary hydride donor.",
        "CCC(O)C(C)C", _LOSS)


def _site(m):
    rings = m.GetRingInfo().AtomRings()
    if (len(rings) > 1 or len(Chem.GetMolFrags(m)) != 1 or m.GetStereoGroups()
            or any(a.GetFormalCharge() or a.GetNumRadicalElectrons() or a.GetIsotope()
                   or a.GetAtomMapNum() for a in m.GetAtoms())
            or any(b.GetBondType() != Chem.BondType.SINGLE for b in m.GetBonds())):
        return None
    match = m.GetSubstructMatch(_SITE)
    if not match:
        return None
    c, o, _, donor = match
    # A single cyclohexyl donor avoids the small-ring expansion competition.
    if rings and (len(rings[0]) != 6 or donor not in rings[0] or c in rings[0]):
        return None
    if any(a.GetIdx() not in (c, o, donor) and (a.GetAtomicNum() != 6
           or a.GetDegree() > (3 if a.IsInRing() else 2))
           for a in m.GetAtoms()):
        return None
    return c, o, donor


def _betas(m, center):
    return [a.GetIdx() for a in m.GetAtomWithIdx(center).GetNeighbors() if a.GetAtomicNum() == 6]


def _mechanism(shift, beta):
    return ("SN1" if beta is None else "E1") + (" with hydride shift" if shift else "")


def _extras(beta, symbol):
    return ["O"] if beta is None else ["[OH3+]", f"[{symbol}-]"]


def _flow(m, site, shift, beta, key):
    from ._carbonyl_flow import _Replay

    c, o, donor = site
    catalytic = key == _CAT
    symbol, ion, _ = _HALIDES.get(key, _HALIDES["HCl"])
    acid = m.GetNumAtoms()
    expose = [acid]
    if shift:
        expose.append(donor)
    if beta is not None:
        expose.append(beta)
    path = _Replay(Chem.CombineMols(m, Chem.MolFromSmiles("[OH3+]" if catalytic else "[H]" + symbol)), expose)
    path.proton("Hydronium protonates the alcohol" if catalytic else
                f"Alcohol oxygen takes H from {key}; {ion} is released", acid, o)
    path.step(f"Water leaves, giving the secondary cation at C[{c}]", ((c, o), o, .35))
    path.state.GetAtomWithIdx(c).SetChiralTag(Chem.ChiralType.CHI_UNSPECIFIED)
    center = c
    if shift:
        h = path.hydrogen(donor)
        path.step(f"1,2-hydride shift: the C[{donor}]–H pair moves to C[{c}], leaving a tertiary cation",
                  ((donor, h), (c, h), .35))
        path.state.GetAtomWithIdx(donor).SetChiralTag(Chem.ChiralType.CHI_UNSPECIFIED)
        center = donor
    if beta is None:
        path.step(f"{ion.capitalize()} traps the planar cation at C[{center}]", (acid, (acid, center), .35))
    else:
        h = path.hydrogen(beta)
        path.step(f"Water removes a beta H from C[{beta}]; the bonding pair forms the alkene",
                  (o, (o, h), .35), ((beta, h), (beta, center), -.35))
        path.state.GetAtomWithIdx(beta).SetChiralTag(Chem.ChiralType.CHI_UNSPECIFIED)
    return path


def _modes(graph, center, beta):
    # Perceive symmetry after migration. Two identical arms can make either
    # chloride approach or either alkene orientation the same product.
    if beta is None:
        if any(s.type == Chem.StereoType.Atom_Tetrahedral and s.centeredOn == center
               for s in Chem.FindPotentialStereo(graph)):
            return tuple(_FACES)
    else:
        bond = graph.GetBondBetweenAtoms(center, beta)
        if any(s.type == Chem.StereoType.Bond_Double and s.centeredOn == bond.GetIdx()
               for s in Chem.FindPotentialStereo(graph)):
            return ("cis", "trans")
    return ("fixed",)


def _orient(graph, m, center, beta, mode):
    if beta is not None:
        _geometry(graph, m, center, beta, mode)
    elif mode in _FACES:
        graph.GetAtomWithIdx(center).SetChiralTag(_FACES[mode])


def _predict(m, key, medium, temperature, notes):
    catalytic = key == _CAT
    if not catalytic and (key not in _HALIDES or medium not in {"", "water", "h2o", "aqueous"}):
        return None
    site = _site(m)
    if catalytic and (not site or medium or m.GetRingInfo().NumRings() or temperature is not None):
        return []
    if site is None:
        return None
    c, o, donor = site
    symbol, ion, capture = _HALIDES.get(key, _HALIDES["HCl"])
    notes.append("A 1,2-hydride shift converts the secondary cation to a tertiary one. " +
                 ("Assume continuous water removal. Hydronium represents the acid shuttle. "
                  "Compare E1 before and after migration; no E/Z preference assigned." if catalytic else
                  f"Compare {ion} capture and E1 before and after migration; no face or ratio assigned."))
    if medium:
        notes.append("Water can also trap the cations. Aqueous return and hydration are not modeled.")
    if temperature is not None and temperature >= 60:
        notes.append("Heating may increase elimination; the product distribution is unresolved.")
    rows = {}
    for shift, center in ((True, donor), (False, c)):
        reason = (f"Hydride migration from C[{donor}] to C[{c}] gives a tertiary cation."
                  if shift else f"The secondary cation at C[{c}] can react before migration.")
        betas = _betas(m, center)
        for beta in betas if catalytic else [None, *betas]:
            path = _flow(m, site, shift, beta, key)
            mechanism = _mechanism(shift, beta)
            graph = Chem.RemoveHs(path.state)
            modes = _modes(graph, center, beta)
            for mode in modes:
                product = Chem.Mol(graph)
                _orient(product, m, center, beta, mode)
                extras = ["O", "[OH3+]"] if catalytic else _extras(beta, symbol)
                smiles, = [s for s in Chem.MolToSmiles(product).split(".") if s not in extras]
                changes = {"alcohol_shift": shift, "orientation": mode,
                           "net_inputs": "[OH3+]" if catalytic else "[H]" + symbol,
                           "coproducts": extras, "broken_bonds": [(c, o)]}
                sites = {1: (0, c), 2: (0, o), 3: (0, donor)}
                if beta is None:
                    changes["formed_bonds"] = [(center, symbol)]
                    stereo = (f"Both faces give the same {ion} because two carbon arms are equivalent."
                              if len(modes) == 1 else f"Both {ion} attack faces are possible.")
                    if not shift:
                        stereo += " The neighboring carbon retains its spatial arrangement."
                    detail = f" {ion.capitalize()} attacks C[{center}]."
                else:
                    sites[4] = (0, beta)
                    changes["bond_order_changes"] = [(center, beta, 1, 2)]
                    stereo = "Compare both alkene geometries." if len(modes) == 2 else "No E/Z pair."
                    detail = f" Water removes a beta H from C[{beta}]."
                row = _row(smiles, mechanism, capture if beta is None else _LOSS,
                           reason + detail, stereo, changes)
                row["sites"] = sites
                if catalytic:
                    # Count carbon substituents on the resulting alkene, not
                    # the degree of the carbocation that led to it.
                    row["priority"] = len(_betas(m, center)) + len(_betas(m, beta)) - 2
                    row["selectivity"] += f" Alkene carbon substituents: {row['priority']}."
                rows.setdefault((mechanism, smiles), row)
    if catalytic:
        notes.append("Under the stated dehydration assumption, favor the more substituted alkene. "
                     "Direct and rearranged paths may converge on the same product.")
        best = max(r["priority"] for r in rows.values())
        for row in rows.values():
            if row["priority"] < best:
                row["site_disadvantage"] = "Less substituted alkene under equilibrating conditions."
    return list(rows.values())


def _endpoint(row, m, key):
    """Check the net edit independently of the transfers and candidate SMILES."""
    site = _site(m)
    shift = row.changes.get("alcohol_shift")
    mode = row.changes.get("orientation")
    invalid = None, "", "Inconsistent secondary alcohol, donor, capture site or inventory."
    catalytic = key == _CAT
    if (key not in {*_HALIDES, _CAT} or site is None or not isinstance(shift, bool)
            or catalytic and (row.template != _LOSS or m.GetRingInfo().NumRings())):
        return invalid
    c, o, donor = site
    symbol, _, capture = _HALIDES.get(key, _HALIDES["HCl"])
    center = donor if shift else c
    sites = {1: (0, c), 2: (0, o), 3: (0, donor)}
    beta = None
    if row.template == _LOSS:
        beta = next((b for b in _betas(m, center) if row.sites.get(4) == (0, b)), None)
        if beta is None:
            return invalid
        sites[4] = (0, beta)
    elif row.template != capture or row.changes.get("formed_bonds") != [(center, symbol)]:
        return invalid
    if (row.sites != sites or row.changes.get("net_inputs") != ("[OH3+]" if catalytic else "[H]" + symbol)
            or row.changes.get("coproducts") != (["O", "[OH3+]"] if catalytic else _extras(beta, symbol))):
        return invalid

    graph = Chem.RWMol(m)
    graph.RemoveBond(c, o)
    # Keep O's index until the end, so carbon indices match the substrate.
    # Let valence restore the correct H counts at all changed sites.
    for i in {c, center, beta} - {None}:
        atom = graph.GetAtomWithIdx(i)
        atom.SetChiralTag(Chem.ChiralType.CHI_UNSPECIFIED)
        atom.SetNoImplicit(False)
        atom.SetNumExplicitHs(0)
    if beta is None:
        graph.ReplaceAtom(o, Chem.Atom(symbol))
        graph.AddBond(center, o, Chem.BondType.SINGLE)
    else:
        graph.GetBondBetweenAtoms(center, beta).SetBondType(Chem.BondType.DOUBLE)
        graph.GetAtomWithIdx(o).SetNoImplicit(False)
        graph.GetAtomWithIdx(o).SetNumExplicitHs(0)
    Chem.SanitizeMol(graph)
    if mode not in _modes(graph, center, beta):
        return invalid
    _orient(graph, m, center, beta, mode)
    if beta is not None:
        graph.RemoveAtom(o)
    expected = Chem.MolFromSmiles(Chem.MolToSmiles(graph))
    return expected, _mechanism(shift, beta), "Net C–O loss; the original carbon skeleton is preserved."


def _path(m, key, row):
    expected, mechanism, note = _endpoint(row, m, key)
    if expected is None or mechanism != row.mechanism or row.products != (Chem.MolToSmiles(expected),):
        raise ValueError("Invalid alcohol ionization endpoint. " + note)
    site = _site(m)
    shift = row.changes["alcohol_shift"]
    beta = row.sites[4][1] if 4 in row.sites else None
    path = _flow(m, site, shift, beta, key)
    _orient(path.state, m, site[2] if shift else site[0], beta, row.changes["orientation"])
    if not path.matches(row.products[0], row.changes["coproducts"]):
        raise ValueError("Alcohol ionization failed to recover the product and coproduct inventory.")
    return path.steps
