"""Formal carbon nucleophile endpoints before protonation or further trapping."""

from rdkit import Chem

from ._carbonyl_flow import _Replay
from ._exam_workups import _row

_CO2 = "CO2"
_YLIDE = "NaH (sulfonium)"
_KEYS = {_CO2, _YLIDE}
_NAMES = {_CO2: "Grignard carboxylation before workup", _YLIDE: "sulfur ylide formation"}
_KINDS = {_CO2: "nucleophilic addition", _YLIDE: "acid-base"}
_RMgX = Chem.MolFromSmarts("[CX4,c]-[Mg;D2;H0]-[Cl,Br,I;D1;H0]")
_SALT = Chem.MolFromSmarts("[S+;D3;H0;!R](-[CX4])(-[CX4])-[CX4]")
_DRY = {"", "ether", "diethylether", "dryether", "thf", "drythf", "et2o"}


def _register(add):
    add("CO2|carbon dioxide|dry ice", _KINDS[_CO2],
        "The C–Mg bond attacks CO2. A pi pair moves to oxygen to give a carboxylate.",
        "Hydrocarbon alkyl or aryl Grignard in dry ether or THF. Use CO2/H3O+ for the acid.",
        "CC[Mg]Br", _NAMES[_CO2])
    add("NaH (sulfonium)|sodium hydride (sulfonium)", _KINDS[_YLIDE],
        "Hydride removes an alpha proton. The C–H pair remains on carbon next to positive sulfur.",
        "Simple trialkylsulfonium iodide, one equivalent of NaH in dry solvent, no electrophile.",
        "C[S+](C)C.[I-]", _NAMES[_YLIDE])


def _sites(m, key):
    if m.GetStereoGroups() or any(a.GetIsotope() or a.GetAtomMapNum() or a.GetNumRadicalElectrons()
                                  for a in m.GetAtoms()):
        return
    other = sorted((a.GetAtomicNum(), a.GetFormalCharge()) for a in m.GetAtoms()
                   if a.GetAtomicNum() != 6 or a.GetFormalCharge())
    if key == _CO2:
        site = m.GetSubstructMatch(_RMgX)
        if (site and len(other) == 2 and len(Chem.GetMolFrags(m)) == 1
                and not any(q for _, q in other)
                and all(b.GetBondType() in (Chem.BondType.SINGLE, Chem.BondType.AROMATIC)
                        for b in m.GetBonds())
                and not m.GetAtomWithIdx(site[0]).GetChiralTag()):
            yield site
    elif key == _YLIDE:
        salt = m.GetSubstructMatch(_SALT)
        if (not salt or other not in ([(16, 1)], [(16, 1), (53, -1)])
                or len(Chem.GetMolFrags(m)) != len(other)
                or any(m.GetAtomWithIdx(i).GetChiralTag() and m.GetAtomWithIdx(i).GetTotalNumHs()
                       for i in salt[1:])
                or any(b.GetBondType() != Chem.BondType.SINGLE for b in m.GetBonds())
                or any(a.GetAtomicNum() == 53 and (a.GetDegree() or a.GetTotalNumHs())
                       for a in m.GetAtoms())):
            return
        for carbon in salt[1:]:
            if m.GetAtomWithIdx(carbon).GetTotalNumHs():
                yield carbon, salt[0]


def _changes(m, key, site):
    c, center = site[:2]
    edits = {"ionic_carbon": site}
    if key == _CO2:
        x = m.GetAtomWithIdx(site[2]).GetSymbol()
        edits.update(net_inputs="O=C=O", coproducts=(Chem.CanonSmiles(f"[Mg+][{x}]"),),
                     broken_bonds=[(c, center)], formed_bonds=[(c, "CO2")])
    else:
        iodide = "" if len(Chem.GetMolFrags(m)) == 2 else ".[I-]"
        edits.update(net_inputs="[Na+].[H-]" + iodide, coproducts=("[Na+]", "[I-]", "[H][H]"),
                     broken_bonds=[(c, "H")], charge_change=-1)
    return edits


def _flow(m, key, edits):
    params = Chem.SmilesParserParams()
    params.removeHs = False
    reagents = Chem.MolFromSmiles(edits["net_inputs"], params)
    c, center = edits["ionic_carbon"][:2]
    first = m.GetNumAtoms()
    path = _Replay(Chem.CombineMols(m, reagents), None if key == _CO2 else [c])
    if key == _CO2:
        path.step("C–Mg attacks CO2 carbon; the pi pair moves to oxygen",
                  ((c, center), (c, first + 1), .35), ((first + 1, first), first, -.35))
    else:
        path.proton(f"Hydride removes H from C[{c}], releasing H2 and leaving the ylide", c, first + 1)
    return path


def _predict(m, key, medium, temperature, notes):
    if medium not in _DRY or temperature is not None and temperature > 25:
        return []
    rows = []
    seen = set()
    for site in _sites(m, key):
        edits = _changes(m, key, site)
        path = _flow(m, key, edits)
        fragments = Chem.MolToSmiles(Chem.RemoveHs(path.state)).split(".")
        for extra in edits["coproducts"]:
            fragments.remove(extra)
        product, = fragments
        if product in seen:
            continue
        seen.add(product)
        reason = (f"C[{site[0]}] bonds to the carbon of CO2; the product remains a carboxylate."
                  if key == _CO2 else f"Deprotonation at C[{site[0]}] gives adjacent C− and S+.")
        row = _row(product, _KINDS[key], _NAMES[key], reason,
                   "No new configuration assigned.", edits)
        row["sites"] = {i: (0, j) for i, j in enumerate(site, 1)}
        rows.append(row)
    if rows and key == _CO2:
        notes.append("Dry ether or THF; no protonation. MgX+ is a formal counterion in the ledger. "
                     "Coordination and aggregation are omitted. Use CO2/H3O+ for the acid.")
    elif rows:
        if len(Chem.GetMolFrags(m)) == 1:
            notes.append("Assume iodide as the omitted sulfonium counterion.")
        notes.append("One equivalent of NaH in dry solvent. Na+, iodide and H2 are in the ledger. "
                     "Distinct alpha sites are unranked; elimination and subsequent trapping are omitted.")
    return rows


def _endpoint(m, row, key):
    site = row.changes.get("ionic_carbon")
    kind = _KINDS[key]
    if (site not in list(_sites(m, key)) or row.template != _NAMES[key]
            or row.sites != {i: (0, j) for i, j in enumerate(site, 1)}
            or any(row.changes.get(k) != v for k, v in _changes(m, key, site).items())):
        return None, kind, "Incorrect carbon site, edits or ion inventory."
    graph = Chem.RWMol(m)
    if key == _CO2:
        _, mg, x = site
        graph.ReplaceAtom(mg, Chem.Atom(6))
        graph.RemoveAtom(x)
        carbon = mg - int(x < mg)
        graph.AddBond(carbon, graph.AddAtom(Chem.Atom(8)), Chem.BondType.DOUBLE)
        oxygen = Chem.Atom(8)
        oxygen.SetFormalCharge(-1)
        graph.AddBond(carbon, graph.AddAtom(oxygen), Chem.BondType.SINGLE)
    else:
        atom = graph.GetAtomWithIdx(site[0])
        atom.SetNumExplicitHs(atom.GetTotalNumHs() - 1)
        atom.SetNoImplicit(True)
        atom.SetFormalCharge(-1)
        for a in m.GetAtoms():
            if a.GetAtomicNum() == 53:
                graph.RemoveAtom(a.GetIdx())
    Chem.SanitizeMol(graph)
    Chem.AssignStereochemistry(graph, cleanIt=True, force=True)
    return graph, kind, "Checked the carbon site, pre-workup charge and ion inventory."


def _path(m, row, key):
    graph, kind, note = _endpoint(m, row, key)
    if graph is None:
        raise ValueError(note)
    if row.mechanism != kind or row.products != (Chem.MolToSmiles(graph),):
        raise ValueError("Incorrect ionic endpoint or mechanism.")
    path = _flow(m, key, row.changes)
    if not path.matches(row.products[0], row.changes["coproducts"]):
        raise ValueError("Ionic carbon ledger mismatch.")
    return path.steps
