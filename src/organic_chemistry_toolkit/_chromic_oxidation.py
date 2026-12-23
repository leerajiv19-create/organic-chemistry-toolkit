"""Conditional complete oxidation endpoints; no chromium mechanism or rate model."""

from rdkit import Chem

from ._exam_workups import _row

_KEY = "H2CrO4 (excess)"
_KETONE = "complete secondary alcohol oxidation"
_ACID = "complete benzylic oxidation"
_OH = Chem.MolFromSmarts("[CH;X4;$(C(-C)-C)]-[OH;D1]")
_BENZYL = Chem.MolFromSmarts("[c]-[C;X4;!H0]")


def _register(add):
    add(_KEY, "complete chromic acid oxidation",
        "With sufficient oxidant, convert each secondary alcohol to a ketone, or under "
        "hot conditions convert each alkyl side chain bearing benzylic H to COOH.",
        "Separated secondary alcohols on a saturated skeleton or simple alkylbenzenes. "
        "Net endpoints only; partial conversion and site order are not predicted.",
        "CC(O)CCC(O)C", _KETONE, _ACID)


def _scope(m):
    if (len(Chem.GetMolFrags(m)) != 1 or m.GetStereoGroups()
            or any(a.GetFormalCharge() or a.GetIsotope() or a.GetAtomMapNum()
                   or a.GetNumRadicalElectrons() or a.GetAtomicNum() not in (6, 8)
                   for a in m.GetAtoms())
            or any(b.GetBondType() not in (Chem.BondType.SINGLE, Chem.BondType.AROMATIC)
                   for b in m.GetBonds())):
        return None
    oxygens = sum(a.GetAtomicNum() == 8 for a in m.GetAtoms())
    if oxygens:
        pairs = m.GetSubstructMatches(_OH)
        if (oxygens < 2 or len(pairs) != oxygens or any(a.GetIsAromatic() for a in m.GetAtoms())
                or any(len(ring) < 5 for ring in m.GetRingInfo().AtomRings())
                or m.HasSubstructMatch(Chem.MolFromSmarts("OC-CO"))):
            return None
        # Acidic enolization could erase a specified alpha configuration.
        if any(n.GetChiralTag() and n.GetTotalNumHs()
               for c, _ in pairs for n in m.GetAtomWithIdx(c).GetNeighbors()):
            return None
        return _KETONE
    if (m.GetRingInfo().NumRings() == 1 and m.HasSubstructMatch(Chem.MolFromSmarts("c1ccccc1"))
            and m.HasSubstructMatch(_BENZYL)):
        return _ACID
    return None


def _ledger(kind, centers, lost):
    # For Ar-CnH(2n+1), mineralization gives Ar-COOH + (n-1) CO2 + n H2O.
    waters = len(centers) + lost
    equivalents = waters if kind == _KETONE else 3 * waters
    return {"chromic_oxidation": centers, "net_inputs": ".".join(["[O]"] * equivalents),
            "coproducts": ("O",) * waters + ("O=C=O",) * lost}


def _predict(m, medium, temperature, notes):
    kind = _scope(m)
    if not kind:
        notes.append("Require separated secondary alcohols only on a saturated skeleton "
                     "without assigned enolizable alpha centers, or an alkylbenzene with benzylic H.")
        return []
    media = {"", "water", "h2o", "aqueous"}
    if kind == _KETONE:
        media.update({"acetone", "acetone/h2o"})
    if medium not in media or (temperature is not None and
                               (temperature <= 25 if kind == _ACID else temperature < 0)):
        notes.append("Assume aqueous chromic acid and heat for side-chain oxidation; "
                     "the supplied conditions conflict with this profile.")
        return []
    graph = Chem.RWMol(m)
    if kind == _KETONE:
        pairs = m.GetSubstructMatches(_OH)
        centers = tuple(sorted(c for c, _ in pairs))
        for c, o in pairs:
            graph.GetAtomWithIdx(o).SetNumExplicitHs(0)
            graph.GetBondBetweenAtoms(c, o).SetBondType(Chem.BondType.DOUBLE)
        reason = "All separated secondary alcohols reach ketones, shown in the keto form."
    else:
        centers = tuple(sorted(c for _, c in m.GetSubstructMatches(_BENZYL)))
        for c in centers:
            for n in m.GetAtomWithIdx(c).GetNeighbors():
                if not n.GetIsAromatic():
                    graph.RemoveBond(c, n.GetIdx())
            for order in (Chem.BondType.SINGLE, Chem.BondType.DOUBLE):
                graph.AddBond(c, graph.AddAtom(Chem.Atom(8)), order)
        notes.append("Assume hot aqueous acid and prolonged oxidation. Distal carbons are "
                     "counted as CO2 for formal complete oxidation, not measured coproducts.")
        reason = "Each alkyl side chain with benzylic H reaches COOH; sites without benzylic H remain."
    for c in centers:
        atom = graph.GetAtomWithIdx(c)
        atom.SetNumExplicitHs(0)
        atom.SetChiralTag(Chem.ChiralType.CHI_UNSPECIFIED)
    product = next(p for p in Chem.GetMolFrags(graph, asMols=True, sanitizeFrags=False)
                   if kind == _KETONE or any(a.GetIsAromatic() for a in p.GetAtoms()))
    Chem.SanitizeMol(product)
    Chem.AssignStereochemistry(product, cleanIt=True, force=True)
    lost = (m.GetNumAtoms() - sum(a.GetAtomicNum() == 6 for a in product.GetAtoms())
            if kind == _ACID else 0)
    notes.append("Assume sufficient oxidant for complete conversion. [O] denotes a formal "
                 "oxidation equivalent, not atomic oxygen. No site order or partial products ranked.")
    row = _row(Chem.MolToSmiles(product), kind, kind, reason,
               "Carbonyl sites lose tetrahedral configuration; remote geometry retained.",
               _ledger(kind, centers, lost))
    row["sites"] = {i: (0, c) for i, c in enumerate(centers, 1)}
    return [row]


def _endpoint(m, row):
    """Rebuild by functional group replacement or capping the cut aromatic scaffold."""
    kind = _scope(m)
    if not kind or row.template != kind:
        return None, kind, "Substrate outside this complete oxidation profile."
    if kind == _KETONE:
        oxygens = [a for a in m.GetAtoms() if a.GetAtomicNum() == 8]
        centers = sorted(a.GetNeighbors()[0].GetIdx() for a in oxygens)
        # Keep C-C bonds in place: replacing the carbinol carbon would reorder
        # the ligands of an adjacent, non-enolizable quaternary stereocenter.
        result = Chem.RWMol(m)
        for c in centers:
            result.ReplaceAtom(c, Chem.Atom(6))
            result.AddBond(c, result.AddAtom(Chem.Atom(8)), Chem.BondType.DOUBLE)
        for oxygen in reversed(oxygens):
            result.RemoveAtom(oxygen.GetIdx())
        lost = 0
    else:
        cuts = {a.GetIdx(): b.GetIdx() for a in m.GetAtoms() if not a.GetIsAromatic()
                and a.GetTotalNumHs() for b in a.GetBonds() if b.GetOtherAtom(a).GetIsAromatic()}
        centers = sorted(cuts)
        pieces = Chem.FragmentOnBonds(m, list(cuts.values()))
        ring = next(p for p in Chem.GetMolFrags(pieces, asMols=True)
                    if any(a.GetIsAromatic() for a in p.GetAtoms()))
        lost = m.GetNumAtoms() - ring.GetNumAtoms()
        result, = Chem.ReplaceSubstructs(ring, Chem.MolFromSmarts("[#0]"),
                                         Chem.MolFromSmiles("C(=O)O"), replaceAll=True)
    if (row.sites != {i: (0, c) for i, c in enumerate(centers, 1)}
            or any(row.changes.get(k) != v for k, v in _ledger(kind, tuple(centers), lost).items())):
        return None, kind, "Incorrect complete oxidation sites or formal net inventory."
    Chem.SanitizeMol(result)
    Chem.AssignStereochemistry(result, cleanIt=True, force=True)
    return result, kind, "Checked all eligible sites and the complete oxidation endpoint."
