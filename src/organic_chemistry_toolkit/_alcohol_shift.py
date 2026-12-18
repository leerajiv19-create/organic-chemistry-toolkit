"""HCl ionization of secondary alcohols beside one tertiary hydride donor."""

from rdkit import Chem

from ._exam_workups import _row
from ._tertiary_capture import _geometry

_SITE = Chem.MolFromSmarts("[CH;D3](-[OH;D1])(-[CH2,CH3])-[CH;D3]")
_FACES = {"cw": Chem.ChiralType.CHI_TETRAHEDRAL_CW, "ccw": Chem.ChiralType.CHI_TETRAHEDRAL_CCW}
_CAPTURE = "alcohol to chloride"
_LOSS = "alcohol dehydration"


def _site(m):
    if (m.GetRingInfo().NumRings() or len(Chem.GetMolFrags(m)) != 1 or m.GetStereoGroups()
            or any(a.GetFormalCharge() or a.GetNumRadicalElectrons() or a.GetIsotope()
                   or a.GetAtomMapNum() for a in m.GetAtoms())
            or any(b.GetBondType() != Chem.BondType.SINGLE for b in m.GetBonds())):
        return None
    match = m.GetSubstructMatch(_SITE)
    if not match:
        return None
    c, o, _, donor = match
    if any(a.GetIdx() not in (c, o, donor) and (a.GetAtomicNum() != 6 or a.GetDegree() > 2)
           for a in m.GetAtoms()):
        return None
    return c, o, donor


def _betas(m, center):
    return [a.GetIdx() for a in m.GetAtomWithIdx(center).GetNeighbors() if a.GetAtomicNum() == 6]


def _mechanism(shift, beta):
    return ("SN1" if beta is None else "E1") + (" with hydride shift" if shift else "")


def _extras(beta):
    return ["O"] if beta is None else ["[OH3+]", "[Cl-]"]


def _flow(m, site, shift, beta):
    from ._carbonyl_flow import _Replay

    c, o, donor = site
    cl = m.GetNumAtoms()
    expose = [cl]
    if shift:
        expose.append(donor)
    if beta is not None:
        expose.append(beta)
    path = _Replay(Chem.CombineMols(m, Chem.MolFromSmiles("[H]Cl")), expose)
    path.proton("Alcohol oxygen takes H from HCl; chloride is released", cl, o)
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
        path.step(f"Chloride traps the planar cation at C[{center}]", (cl, (cl, center), .35))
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
    if key != "HCl" or medium not in {"", "water", "h2o", "aqueous"}:
        return None
    site = _site(m)
    if site is None:
        return None
    c, o, donor = site
    notes.append("A 1,2-hydride shift converts the secondary cation to a tertiary one. "
                 "Compare chloride capture and E1 before and after migration; no face or ratio assigned.")
    if medium:
        notes.append("Water can also trap the cations. Aqueous return and hydration are not modeled.")
    if temperature is not None and temperature >= 60:
        notes.append("Heating may increase elimination; the product distribution is unresolved.")
    rows = {}
    for shift, center in ((True, donor), (False, c)):
        reason = (f"Hydride migration from C[{donor}] to C[{c}] gives a tertiary cation."
                  if shift else f"The secondary cation at C[{c}] can react before migration.")
        for beta in (None, *_betas(m, center)):
            path = _flow(m, site, shift, beta)
            mechanism = _mechanism(shift, beta)
            graph = Chem.RemoveHs(path.state)
            modes = _modes(graph, center, beta)
            for mode in modes:
                product = Chem.Mol(graph)
                _orient(product, m, center, beta, mode)
                smiles, = [s for s in Chem.MolToSmiles(product).split(".") if s not in _extras(beta)]
                changes = {"alcohol_shift": shift, "orientation": mode, "net_inputs": "[H]Cl",
                           "coproducts": _extras(beta), "broken_bonds": [(c, o)]}
                sites = {1: (0, c), 2: (0, o), 3: (0, donor)}
                if beta is None:
                    changes["formed_bonds"] = [(center, "Cl")]
                    stereo = ("Both faces give the same chloride because two carbon arms are equivalent."
                              if len(modes) == 1 else "Both chloride attack faces are possible.")
                    if not shift:
                        stereo += " The neighboring carbon retains its spatial arrangement."
                    detail = f" Chloride attacks C[{center}]."
                else:
                    sites[4] = (0, beta)
                    changes["bond_order_changes"] = [(center, beta, 1, 2)]
                    stereo = "Compare both alkene geometries." if len(modes) == 2 else "No E/Z pair."
                    detail = f" Water removes a beta H from C[{beta}]."
                row = _row(smiles, mechanism, _CAPTURE if beta is None else _LOSS,
                           reason + detail, stereo, changes)
                row["sites"] = sites
                rows.setdefault((mechanism, smiles), row)
    return list(rows.values())


def _endpoint(row, m, key):
    """Check the net edit independently of the transfers and candidate SMILES."""
    site = _site(m)
    shift = row.changes.get("alcohol_shift")
    mode = row.changes.get("orientation")
    invalid = None, "", "Inconsistent secondary alcohol, donor, capture site or inventory."
    if key != "HCl" or site is None or not isinstance(shift, bool):
        return invalid
    c, o, donor = site
    center = donor if shift else c
    sites = {1: (0, c), 2: (0, o), 3: (0, donor)}
    beta = None
    if row.template == _LOSS:
        beta = next((b for b in _betas(m, center) if row.sites.get(4) == (0, b)), None)
        if beta is None:
            return invalid
        sites[4] = (0, beta)
    elif row.template != _CAPTURE:
        return invalid
    if (row.sites != sites or row.changes.get("net_inputs") != "[H]Cl"
            or row.changes.get("coproducts") != _extras(beta)):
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
        graph.ReplaceAtom(o, Chem.Atom(17))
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
        raise ValueError("Invalid HCl alcohol endpoint. " + note)
    site = _site(m)
    shift = row.changes["alcohol_shift"]
    beta = row.sites[4][1] if 4 in row.sites else None
    path = _flow(m, site, shift, beta)
    _orient(path.state, m, site[2] if shift else site[0], beta, row.changes["orientation"])
    if not path.matches(row.products[0], row.changes["coproducts"]):
        raise ValueError("HCl solvolysis failed to recover the product and coproduct inventory.")
    return path.steps
