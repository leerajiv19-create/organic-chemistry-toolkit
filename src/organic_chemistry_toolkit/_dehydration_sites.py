"""Site competition in two isolated sulfuric acid dehydration families."""

from rdkit import Chem

from ._alcohol_shift import _modes, _orient
from ._exam_workups import _row

_KEY = "H2SO4 (site-selective dehydration)"
_SMALL = Chem.MolFromSmarts("[OH;D1]-[CH;!R](-[C;!R])-[CH;r4]")
_DIENE = Chem.MolFromSmarts("[OH;D1]-[C;R;H0](-[C;!R])-[CH2;R]-[CH;R]=[CH;R]")
_ACID = "[OH3+]"


def _register(add):
    add(_KEY, "E1 dehydration", "Compare beta sites after ionization and, for cyclobutylcarbinols, "
        "after a strain-relieving 1,2-carbon shift.",
        "Assume dehydrating H2SO4. Secondary cyclobutylcarbinols or tertiary homoallylic "
        "5–7 membered cycloalkenols with a straight alkyl arm and no other substituents.",
        "CC(O)C1CCC1", _KEY)


def _site(m):
    rings = m.GetRingInfo().AtomRings()
    if (len(rings) != 1 or len(Chem.GetMolFrags(m)) != 1 or m.GetStereoGroups()
            or any(a.GetFormalCharge() or a.GetNumRadicalElectrons() or a.GetIsotope()
                   or a.GetAtomMapNum() for a in m.GetAtoms())):
        return None
    size = len(rings[0])
    if size not in (4, 5, 6, 7):
        return None
    small = size == 4
    site = m.GetSubstructMatch(_SMALL if small else _DIENE)
    if not site or sum(b.GetBondType() != Chem.BondType.SINGLE for b in m.GetBonds()) != int(not small):
        return None
    o, c, _, adjacent = site[:4]
    donor = adjacent if small else None
    if any(a.GetIdx() != o and (a.GetAtomicNum() != 6 or
           (a.GetIdx() not in (c, donor) and a.GetDegree() > 2)) for a in m.GetAtoms()):
        return None
    return c, o, donor


def _resolve(m, stages):
    return _KEY if stages == (("h2so4",),) and _site(m) else None


def _neighbors(m, i):
    return [a.GetIdx() for a in m.GetAtomWithIdx(i).GetNeighbors()
            if a.GetAtomicNum() == 6 and a.GetTotalNumHs()]


def _flow(m, c, o, center, beta, migrating):
    from ._carbonyl_flow import _Replay

    acid = m.GetNumAtoms()
    path = _Replay(Chem.CombineMols(m, Chem.MolFromSmiles(_ACID)), [acid, beta])
    path.proton("Protonate the alcohol to make water a leaving group", acid, o)
    if m.GetAtomWithIdx(c).GetTotalNumHs() == 2:
        h = path.hydrogen(beta)
        path.step("Water removes an anti beta H as the alkene forms and water leaves; avoid a primary cation",
                  (acid, (acid, h), .35), ((beta, h), (beta, c), -.35), ((c, o), o, .35))
        path.state.GetAtomWithIdx(beta).SetChiralTag(Chem.ChiralType.CHI_UNSPECIFIED)
        return path
    path.step(f"Water leaves; draw the formal cation at C[{c}]", ((c, o), o, .35))
    path.state.GetAtomWithIdx(c).SetChiralTag(Chem.ChiralType.CHI_UNSPECIFIED)
    if migrating is not None:
        path.step(f"The ring C–C bond migrates to C[{c}], expanding the ring and leaving C[{center}]+",
                  ((center, migrating), (c, migrating), .35))
    h = path.hydrogen(beta)
    path.step(f"Water takes a beta H from C[{beta}]; the C–H pair forms the pi bond and acid returns",
              (acid, (acid, h), .35), ((beta, h), (beta, center), -.35))
    path.state.GetAtomWithIdx(beta).SetChiralTag(Chem.ChiralType.CHI_UNSPECIFIED)
    return path


def _predict(m, medium, temperature, notes, *, heated=None):
    site = _site(m)
    if not site or medium not in {"", "h2so4"}:
        notes.append("Require an isolated supported alcohol and dehydrating sulfuric acid.")
        return []
    c, o, donor = site
    conditions = (f"Dehydration under {heated}. " if heated else "Assume dehydrating sulfuric acid; " +
                  ("no heat specified. " if temperature is None else f"temperature {temperature} °C. "))
    notes.append(conditions +
                 "Hydronium represents the acid shuttle. Compare elimination products only; "
                 "capture, further shifts and alkene isomerization are not modeled.")
    routes = [(c, b, None) for b in _neighbors(m, c)]
    if donor is not None:
        # The two unsubstituted ring arms are equivalent before migration.
        migrating, other = [i for i in _neighbors(m, donor) if i != c]
        routes.extend((donor, b, migrating) for b in (c, other))
        notes.append("The formal cation drawing does not require a long-lived free intermediate. "
                     "Ring expansion relieves cyclobutane strain; prefer the more substituted cyclopentene.")
    else:
        notes.append("Prefer the conjugated 1,3-diene over isolated double bonds.")
    rows = {}
    for center, beta, migrating in routes:
        if migrating is not None:
            preferred = beta == c
            reason = "Expansion relieves ring strain; " + ("trisubstituted" if preferred else
                                                            "disubstituted") + " cyclopentene."
        elif donor is not None:
            preferred = False
            reason = "Direct elimination retains the strained four-membered ring."
        else:
            preferred = any(m.GetAtomWithIdx(i).GetHybridization() == Chem.HybridizationType.SP2
                            for i in _neighbors(m, beta))
            reason = ("Conjugation stabilizes this 1,3-diene." if preferred else
                      "Direct elimination gives isolated double bonds.")
        path = _flow(m, c, o, center, beta, migrating)
        graph = Chem.RemoveHs(path.state)
        # The less substituted expanded alkene retains a new tetrahedral site.
        stereo_site = (c, None) if migrating is not None and beta != c else (center, beta)
        modes = _modes(graph, *stereo_site)
        for mode in modes:
            product = Chem.Mol(graph)
            _orient(product, m, *stereo_site, mode)
            smiles, = [s for s in Chem.MolToSmiles(product).split(".") if s not in ("O", _ACID)]
            sites = (c, o, center, beta, migrating)
            changes = {"dehydration_sites": sites, "orientation": mode, "net_inputs": _ACID,
                       "coproducts": ("O", _ACID), "broken_bonds": [(c, o)],
                       "formed_bonds": [], "bond_order_changes": [(center, beta, 1, 2)]}
            if migrating is not None:
                changes["broken_bonds"].append((center, migrating))
                changes["formed_bonds"].append((c, migrating))
            row = _row(smiles, "E1 with ring expansion" if migrating is not None else "E1", _KEY,
                       f"Remove H at C[{beta}]. {reason}",
                       "Both configurations retained without ranking." if len(modes) > 1 else
                       "No independent stereochemical choice.", changes)
            row["sites"] = {i: (0, j) for i, j in enumerate(sites, 1) if j is not None}
            row["priority"] = int(preferred)
            if not preferred:
                row["site_disadvantage"] = reason
            rows.setdefault(smiles, row)
    return list(rows.values())


def _endpoint(m, row):
    """Reconstruct the expected net graph directly, without the electron transfers."""
    invalid = None, "", "Inconsistent dehydration site, orientation or inventory."
    site = _site(m)
    changes = row.changes
    sites = changes.get("dehydration_sites")
    direct = row.template == "alcohol dehydration"
    if direct:
        alcohol = m.GetSubstructMatch(Chem.MolFromSmarts("[CX4]-[OH]"))
        if (site or not alcohol or (m.GetRingInfo().NumRings() and changes.get("orientation") != "unspecified")
                or any(b.GetBondType() != Chem.BondType.SINGLE for b in m.GetBonds())
                or sum(a.GetAtomicNum() != 6 for a in m.GetAtoms()) != 1):
            return invalid
        site = (*alcohol, None)
    if (not site or not isinstance(sites, tuple) or len(sites) != 5 or sites[:2] != site[:2]
            or row.template not in {_KEY, "alcohol dehydration"} or changes.get("net_inputs") != _ACID
            or changes.get("coproducts") != ("O", _ACID)
            or row.sites != {i: (0, j) for i, j in enumerate(sites, 1) if j is not None}):
        return invalid
    c, o, center, beta, migrating = sites
    graph = Chem.RWMol(m)
    broken, formed = [(c, o)], []
    mechanism = "concerted dehydration" if m.GetAtomWithIdx(c).GetTotalNumHs() == 2 else "E1"
    if migrating is not None:
        if (center != site[2] or center is None or migrating == c
                or migrating not in _neighbors(m, center)):
            return invalid
        graph.RemoveBond(center, migrating)
        graph.AddBond(c, migrating, Chem.BondType.SINGLE)
        broken.append((center, migrating))
        formed.append((c, migrating))
        mechanism = "E1 with ring expansion"
    elif center != c:
        return invalid
    if (beta == migrating or beta not in _neighbors(m, center) or row.mechanism != mechanism
            or changes.get("broken_bonds") != broken or changes.get("formed_bonds") != formed
            or changes.get("bond_order_changes") != [(center, beta, 1, 2)]):
        return invalid
    graph.RemoveBond(c, o)
    graph.GetBondBetweenAtoms(center, beta).SetBondType(Chem.BondType.DOUBLE)
    for i in {c, center, beta}:
        atom = graph.GetAtomWithIdx(i)
        atom.SetChiralTag(Chem.ChiralType.CHI_UNSPECIFIED)
        atom.SetNumExplicitHs(0)
        atom.SetNoImplicit(False)
    Chem.SanitizeMol(graph)
    stereo_site = (c, None) if c not in (center, beta) else (center, beta)
    mode = changes.get("orientation")
    if not direct or mode != "unspecified":
        if mode not in _modes(graph, *stereo_site):
            return invalid
        _orient(graph, m, *stereo_site, mode)
    graph.RemoveAtom(o)
    return Chem.MolFromSmiles(Chem.MolToSmiles(graph)), mechanism, "Checked net water loss and carbon connectivity."


def _path(m, row):
    target, _, note = _endpoint(m, row)
    if target is None or row.products != (Chem.MolToSmiles(target),):
        raise ValueError("Invalid dehydration endpoint. " + note)
    c, o, center, beta, migrating = row.changes["dehydration_sites"]
    path = _flow(m, c, o, center, beta, migrating)
    stereo_site = (c, None) if c not in (center, beta) else (center, beta)
    if row.changes["orientation"] != "unspecified":
        _orient(path.state, m, *stereo_site, row.changes["orientation"])
    if not path.matches(row.products[0], row.changes["coproducts"]):
        raise ValueError("Dehydration replay did not recover product, water and acid.")
    return path.steps
