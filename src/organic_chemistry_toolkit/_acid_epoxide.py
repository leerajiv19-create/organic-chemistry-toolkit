"""Direct opening of alkyl epoxides and simple fused rings."""

from rdkit import Chem

from ._carbon_substitution import _compatible, _invert
from ._carbonyl_flow import _Replay
from ._exam_stereo import _TAGS, _parity
from ._exam_workups import _row


def _terminal(m, key, medium, notes):
    """Return None outside simple terminal rings so existing chemistry can run."""
    ring = m.GetSubstructMatch(Chem.MolFromSmarts("[CH2]1[CX4][OX2]1"))
    if (not ring or m.GetRingInfo().NumRings() != 1 or m.GetStereoGroups()
            or len(Chem.GetMolFrags(m)) != 1
            or any(a.GetFormalCharge() or a.GetNumRadicalElectrons()
                   or (a.GetAtomicNum() != 6 and a.GetIdx() != ring[2]) for a in m.GetAtoms())
            or any(b.GetBondType() != Chem.BondType.SINGLE for b in m.GetBonds())):
        return None
    terminal, other, oxygen = ring
    aqueous = medium in {"water", "aqueous", "h2o"}
    if key == "NaOEt":
        if medium not in {"", "ethanol", "etoh", "ch3ch2oh", "c2h5oh", "thf", "ether"}:
            notes[:] = ["Use ethoxide in ethanol or dry ether; water or another alcohol can change the donor."]
            return []
        donors = ["OCC"]
        reason = "Ethoxide attacks the accessible terminal CH2 from behind before aqueous workup."
    else:
        if medium and not aqueous and (key == "H2O/H+" or medium not in {"dcm", "ch2cl2", "ether"}):
            notes[:] = ["Use aqueous acid or specify HX without a competing alcohol solvent."]
            return []
        donors = ["O"] if key == "H2O/H+" else [key[1:]]
        if aqueous and key != "H2O/H+":
            donors.append("O")
        reason = ("Protonation activates the ring. Compare backside attack at either carbon; "
                  "steric access and developing positive charge can favor different sites.")
    notes[:] = [reason, "Direct opening only. No site ratio or rearrangement is inferred."]
    if len(donors) > 1:
        notes.append("Water and halide compete. Hydronium represents aqueous acid; spectator ions are omitted.")
    rows = {}
    for donor in donors:
        for attack, retained in ((terminal, other), (other, terminal)):
            if donor == "OCC" and attack != terminal:
                continue
            graph = Chem.RWMol(m)
            graph.RemoveBond(attack, oxygen)
            graph.GetAtomWithIdx(oxygen).SetNumExplicitHs(1)
            graph.InsertMol(Chem.MolFromSmiles(donor))
            graph.AddBond(attack, m.GetNumAtoms(), Chem.BondType.SINGLE)
            _invert(m, graph, attack, oxygen)
            Chem.SanitizeMol(graph)
            Chem.AssignStereochemistry(graph, cleanIt=True, force=True)
            product = Chem.MolToSmiles(graph)
            site = attack, retained, oxygen
            changes = dict(terminal_opening=site, incoming=donor, net_inputs=donor, coproducts=())
            if donor == "OCC":
                changes.update(net_inputs="[O-]CC.O", coproducts=("[OH-]",))
            elif donor != "O" and aqueous:
                changes.update(net_inputs=f"[OH3+].[{donor}-]", coproducts=("O",))
            kind = "epoxide opening" if donor == "OCC" else "acidic epoxide opening"
            name = {"O": "epoxide hydrolysis", "OCC": "terminal epoxide ethoxide opening",
                    "Cl": "epoxide chloride opening", "Br": "epoxide bromide opening"}[donor]
            row = _row(product, kind, name, reason, "Invert the attacked site; retain the other C–O bond.",
                       changes)
            row["sites"] = {n: (0, i) for n, i in enumerate(site, 1)}
            if product in rows:
                notes.append("Both sites give the same drawn product. One representative path is shown.")
            rows.setdefault(product, row)
    return list(rows.values())


def _terminal_path(m, key, row):
    attack, retained, oxygen = site = row.changes["terminal_opening"]
    donor = row.changes["incoming"]
    if (site not in m.GetSubstructMatches(Chem.MolFromSmarts("C1CO1"), uniquify=False)
            or row.sites != {n: (0, i) for n, i in enumerate(site, 1)}
            or min(m.GetAtomWithIdx(i).GetDegree() for i in site[:2]) != 2
            or donor not in {"HCl": ("Cl", "O"), "HBr": ("Br", "O"),
                             "H2O/H+": ("O",), "NaOEt": ("OCC",)}[key]):
        raise ValueError("Inconsistent terminal epoxide site or donor.")
    first = m.GetNumAtoms()
    if donor == "OCC":
        if m.GetAtomWithIdx(attack).GetTotalNumHs() != 2:
            raise ValueError("Ethoxide requires terminal attack.")
        reagents, incoming, shuttle, extras = "[O-]CC.O", first, first + 3, ["[OH-]"]
    elif donor == "O":
        reagents, incoming, shuttle, extras = "O.[OH3+]", first, first + 1, ["[OH3+]"]
    elif row.changes["net_inputs"].startswith("[OH3+]"):
        reagents, incoming, shuttle, extras = f"[OH3+].[{donor}-]", first + 1, first, ["O"]
    else:
        reagents, incoming, shuttle, extras = donor, first, first, []
    path = _Replay(Chem.CombineMols(m, Chem.MolFromSmiles(reagents)), [shuttle, incoming]
                   if donor == "O" else [shuttle])
    if donor != "OCC":
        path.proton("Protonate the epoxide oxygen", shuttle, oxygen)
    label = {"O": "Water", "OCC": "Ethoxide", "Br": "Bromide", "Cl": "Chloride"}[donor]
    path.step(f"{label} attacks C[{attack}] from behind as the C–O bond breaks",
              (incoming, (incoming, attack), .35), ((attack, oxygen), oxygen, -.35))
    _invert(m, path.state, attack, oxygen)
    if donor == "O":
        path.proton("Water deprotonates the oxonium ion and regenerates hydronium", incoming, shuttle)
    elif donor == "OCC":
        path.proton("Water protonates the alkoxide at workup", shuttle, oxygen)
    if not path.matches(row.products[0], extras):
        raise ValueError("Opening did not reproduce the proposed product and workup species.")
    return path.steps


def _fused(m, site):
    """Use the same ring-frame parity as Grignard opening, allowing alkyl in place of H."""
    a, b, oxygen = site
    if (m.GetRingInfo().NumRings() != 2 or m.GetStereoGroups()
            or any(atom.GetAtomicNum() == 1 for atom in m.GetAtoms())
            or not _compatible(m, (oxygen,))
            or any(bond.GetBondType() != Chem.BondType.SINGLE for bond in m.GetBonds())):
        return False
    ring = next((r for r in m.GetRingInfo().AtomRings() if len(r) in (5, 6) and a in r and b in r), None)
    if not ring:
        return False
    sides = set()
    for index in (a, b):
        atom = m.GetAtomWithIdx(index)
        if atom.GetChiralTag() == Chem.ChiralType.CHI_UNSPECIFIED:
            continue
        if atom.GetChiralTag() not in (Chem.ChiralType.CHI_TETRAHEDRAL_CW,
                                       Chem.ChiralType.CHI_TETRAHEDRAL_CCW):
            return False
        i = ring.index(index)
        sides.add(_parity(atom, ring[i-1], oxygen, ring[(i+1) % len(ring)]))
    return len(sides) <= 1


def _monocyclic(m, site, *, allow_terminal=False):
    """Terminal hydrolysis uses its own path; alcoholysis shares the solvent shuttle."""
    return (m.GetRingInfo().NumRings() == 1 and not m.GetStereoGroups()
            and _compatible(m, (site[2],))
            and all(a.GetAtomicNum() != 1 for a in m.GetAtoms())
            and all(b.GetBondType() == Chem.BondType.SINGLE for b in m.GetBonds())
            and (allow_terminal or all(m.GetAtomWithIdx(i).GetDegree() >= 3 for i in site[:2])))


def _meso_source(m, site, face):
    """Two equivalent labelings of one unsubstituted cis cycloalkene oxide."""
    a, b, oxygen = site
    if (face not in (0, 1) or not _fused(m, site)
            or any(atom.GetIsotope() or atom.GetChiralTag()
                   or atom.GetDegree() != (3 if atom.GetIdx() in (a, b) else 2)
                   for atom in m.GetAtoms())):
        raise ValueError("Expected an unsubstituted meso epoxide.")
    source = Chem.Mol(m)
    for i, j, side in ((a, b, face), (b, a, face ^ 1)):
        atom = source.GetAtomWithIdx(i)
        ref = next(n.GetIdx() for n in atom.GetNeighbors() if n.GetIdx() not in (j, oxygen))
        atom.SetChiralTag(_TAGS[0])
        if _parity(atom, j, oxygen, ref) != side:
            atom.InvertChirality()
    return source


def _hydrolysis(m, sites, medium, products):
    """Annotate existing template paths only; never pick a site or an unknown face."""
    if medium not in {"", "water", "aqueous", "h2o"}:
        return {}
    for site in m.GetSubstructMatches(Chem.MolFromSmarts("C1CO1"), uniquify=False):
        if sites != {n: (0, i) for n, i in enumerate(site, 1)}:
            continue
        if not (_monocyclic(m, site) or _fused(m, site)):
            return {}
        changes = dict(acid_epoxide=site, opening_replay=True, net_inputs="O", coproducts=())
        if all(m.GetAtomWithIdx(i).GetChiralTag() in _TAGS for i in site[:2]):
            return changes
        # The template can use the same site IDs for both trans diols. Select
        # the corresponding cis labeling, without assigning an asymmetric input.
        attack, _, oxygen = site
        for face in (0, 1):
            try:
                source = _meso_source(m, site, face)
            except ValueError:
                return {}
            graph = Chem.RWMol(source)
            graph.RemoveBond(attack, oxygen)
            graph.AddBond(attack, graph.AddAtom(Chem.Atom(8)), Chem.BondType.SINGLE)
            _invert(source, graph, attack, oxygen)
            Chem.SanitizeMol(graph)
            if products == (Chem.MolToSmiles(graph),):
                return dict(changes, meso_face=face)
    return {}


def _predict(m, ring, key, medium, notes):
    methyl = key == "MeOH/H+"
    alcohol = "CO" if methyl else "CCO"
    media = {"methanol", "meoh", "ch3oh"} if methyl else {"ethanol", "etoh", "ch3ch2oh", "c2h5oh"}
    notes[:] = ["Assume catalytic acid in excess alcohol. Direct opening only; no arrow replay."]
    if medium and medium not in media:
        notes.append("Use the indicated alcohol as solvent. Water or another alcohol can compete.")
        return []
    fused = _fused(m, ring)
    replay = fused or _monocyclic(m, ring, allow_terminal=True)
    if not fused and (len(Chem.GetMolFrags(m)) != 1 or m.GetRingInfo().NumRings() != 1
            or sum(a.GetAtomicNum() == 8 for a in m.GetAtoms()) != 1
            or any(a.GetAtomicNum() not in (6, 8) or a.GetFormalCharge() or a.GetNumRadicalElectrons()
                   for a in m.GetAtoms())
            or any(b.GetBondType() != Chem.BondType.SINGLE for b in m.GetBonds())):
        notes.append("Require a saturated alkyl epoxide, optionally cis-fused to one five- or six-carbon ring.")
        return []
    a, b, oxygen = ring
    tertiary = {i for i in (a, b) if m.GetAtomWithIdx(i).GetDegree() == 4}
    reason = ("Protonation polarizes the epoxide. Greater developing positive charge at the tertiary "
              "carbon favors alcohol attack there, but attack at the other carbon can compete."
              if len(tertiary) == 1 else
              "Without a unique tertiary site, no preference between attack sites is assigned.")
    if replay:
        notes[:] = ["Assume catalytic acid in excess alcohol. Direct anti opening only; "
                    "protonated solvent represents the acid shuttle."
                    + (" No overall major product assigned." if fused else "")]
        if any(m.GetAtomWithIdx(i).GetDegree() >= 3 and not m.GetAtomWithIdx(i).GetChiralTag()
               for i in (a, b)):
            notes.append("Anti opening is expected; unspecified input configurations remain unspecified.")
        if fused and len(tertiary) == 1:
            reason = ("Within direct opening only, developing positive charge favors tertiary attack. "
                      "Steric and ring constraints can favor the secondary site.")
    rows = {}
    for attack, retained in ((a, b), (b, a)):
        graph = Chem.RWMol(Chem.CombineMols(m, Chem.MolFromSmiles(alcohol)))
        graph.RemoveBond(attack, oxygen)
        graph.GetAtomWithIdx(oxygen).SetNumExplicitHs(1)
        graph.AddBond(attack, graph.GetNumAtoms() - 1, Chem.BondType.SINGLE)
        _invert(m, graph, attack, oxygen)
        Chem.SanitizeMol(graph)
        product = Chem.MolToSmiles(graph)
        site = attack, retained, oxygen
        row = _row(product, "acidic epoxide opening",
                   "epoxide methanol opening" if methyl else "epoxide ethanol opening", reason,
                   "Backside attack inverts the attacked center. The other C–O bond retains its "
                   "spatial arrangement. Deprotonation regenerates acid.",
                   {"acid_epoxide": site, "net_inputs": alcohol, "coproducts": ()})
        row["sites"] = {n: (0, i) for n, i in enumerate(site, 1)}
        if replay:
            row["changes"]["opening_replay"] = True
        if fused:
            row["changes"]["fused_epoxide"] = True
            if len(tertiary) == 1:
                row["changes"]["preferred_direct_opening"] = attack in tertiary
        else:
            row["within"] = int(attack in tertiary)
        rows.setdefault(product, row)
    return list(rows.values())


def _path(m, key, row):
    site = row.changes["acid_epoxide"]
    alkyl = {"MeOH/H+": "C", "EtOH/H+": "CC", "H2O/H+": ""}.get(key)
    if (alkyl is None or row.changes.get("net_inputs") != alkyl + "O"
            or row.changes.get("coproducts") != () or len(row.products) != 1
            or site not in m.GetSubstructMatches(Chem.MolFromSmarts("C1CO1"), uniquify=False)
            or row.sites != {n: (0, i) for n, i in enumerate(site, 1)}
            or not (_fused(m, site) or _monocyclic(m, site, allow_terminal=bool(alkyl)))):
        raise ValueError("Inconsistent epoxide attack site or solvent.")
    if not alkyl:
        if "meso_face" in row.changes:
            m = _meso_source(m, site, row.changes["meso_face"])
        elif not all(m.GetAtomWithIdx(i).GetChiralTag() in _TAGS for i in site[:2]):
            raise ValueError("Hydrolysis requires a defined epoxide face.")
    attack, _, oxygen = site
    protonated = "[OH2+]" + alkyl if alkyl else "[OH3+]"
    donor = Chem.MolFromSmiles(f"O{alkyl}.{protonated}")
    incoming = m.GetNumAtoms()
    acid = incoming + 1 + len(alkyl)
    path = _Replay(Chem.CombineMols(m, donor), [acid, incoming])
    prefix = "Assume cis meso fusion. " if "meso_face" in row.changes else ""
    path.proton(prefix + "Protonated solvent activates the epoxide oxygen", acid, oxygen)
    label = "alcohol" if alkyl else "water"
    path.step(f"Backside {label} attack opens the epoxide",
              (incoming, (incoming, attack), .35), ((attack, oxygen), oxygen, -.35))
    _invert(m, path.state, attack, oxygen)
    path.proton("Solvent removes the oxonium proton and regenerates acid", incoming, acid)
    if not path.matches(row.products[0], [Chem.CanonSmiles(protonated)]):
        raise ValueError("Opening did not reproduce the anti product and protonated solvent.")
    return path.steps
