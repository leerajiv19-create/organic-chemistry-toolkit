"""Follow a newly generated alkoxide before assuming protonation at workup."""

from rdkit import Chem

from ._base_paths import _product, _simple
from ._exam_workups import _row

_CLOSE = "hydroxide alkoxide closure"
_CASCADE = "epoxide opening then ether closure"
_BENZYL = "benzylic alcohol bromination"
_PRIMARY = Chem.MolFromSmarts("[CH2;!R]([Cl,Br,I])-[#6]")
_EPOXIDE = Chem.MolFromSmarts("[CH2;r3]1[O;r3][CH;r3]1")
_DONOR = Chem.MolFromSmarts("[CH3,CH2]-[Li;D1]")


def _alkoxide(m, key, partner, medium):
    """Return the charged intermediate, original oxygen and opening sites."""
    if key == "NaOH":
        alcohols = m.GetSubstructMatches(Chem.MolFromSmarts("[OH]-[CX4]"))
        if medium not in {"", "water", "aqueous", "h2o"} or len(alcohols) != 1 or m.GetRingInfo().NumRings():
            return None
        oxygen = alcohols[0][0]
        graph = Chem.RWMol(m)
        opening = {}
    else:
        if (medium not in {"", "thf", "drythf", "ether", "dryether", "diethylether"}
                or m.GetRingInfo().NumRings() != 1 or not m.HasSubstructMatch(_EPOXIDE)
                or partner is None or not _simple(partner, [3]) or partner.GetRingInfo().NumRings()
                or not partner.HasSubstructMatch(_DONOR)
                or any(a.GetAtomMapNum() or a.GetDegree() > 2 for a in partner.GetAtoms())
                or any(b.GetBondType() != Chem.BondType.SINGLE for b in partner.GetBonds())):
            return None
        attack, oxygen, retained = m.GetSubstructMatch(_EPOXIDE)
        donor, li = partner.GetSubstructMatch(_DONOR)
        offset = m.GetNumAtoms()
        graph = Chem.RWMol(Chem.CombineMols(m, partner))
        graph.RemoveBond(attack, oxygen)
        graph.AddBond(attack, donor + offset, Chem.BondType.SINGLE)
        graph.RemoveAtom(li + offset)
        opening = {2: (0, attack), 3: (0, retained), 4: (1, donor), 7: (1, li)}
    atom = graph.GetAtomWithIdx(oxygen)
    atom.SetNumExplicitHs(0)
    atom.SetNoImplicit(True)
    atom.SetFormalCharge(-1)
    Chem.SanitizeMol(graph)
    return graph, oxygen, opening


def _closures(m, key, partner, medium, notes):
    sites = m.GetSubstructMatches(_PRIMARY)
    halogens = [a.GetAtomicNum() for a in m.GetAtoms() if a.GetAtomicNum() in (17, 35, 53)]
    if (not sites or len(halogens) != len(sites) or len(sites) > (1 if key == "RLi" else 2)
            or not _simple(m, [8, *halogens]) or any(a.GetAtomMapNum() for a in m.GetAtoms())
            or any(b.GetBondType() != Chem.BondType.SINGLE for b in m.GetBonds())):
        return []
    if key == "RLi" and halogens != [17]:
        notes.append("Halogen–lithium exchange can compete; the opening–closure model requires a chloride.")
        return []
    state = _alkoxide(m, key, partner, medium)
    if state is None:
        return []
    alkoxide, oxygen, opening = state
    rows = []
    for carbon, leaving, adjacent in sites:
        size = len(Chem.GetShortestPath(alkoxide, oxygen, carbon))
        if m.GetAtomWithIdx(adjacent).GetDegree() == 4 and size != 3:
            continue  # neopentyl crowding, except vicinal halohydrin closure
        if size not in ((5, 6) if opening else (3, 4, 5, 6)):
            continue
        product = Chem.RWMol(alkoxide)
        product.GetAtomWithIdx(oxygen).SetFormalCharge(0)
        product.AddBond(oxygen, carbon, Chem.BondType.SINGLE)
        product.RemoveAtom(leaving)
        smiles = _product(product)
        if any(r["products"] == (smiles,) for r in rows):
            continue
        symbol = m.GetAtomWithIdx(leaving).GetSymbol()
        reason = (f"O[{oxygen}] can displace {symbol} at primary C[{carbon}] to make a "
                  f"{size}-membered ether. ")
        reason += {3: "Backside closure forms a strained epoxide; hydroxide may reopen it.",
                   4: "Oxetane strain makes closure less straightforward than a five-membered closure."
                   }.get(size, "The tether permits closure without severe small-ring strain.")
        changes = dict(alkoxide=Chem.MolToSmiles(alkoxide), ring_size=size,
                       formed_bonds=[(oxygen, carbon)], broken_bonds=[(carbon, leaving)])
        if opening:
            changes["broken_bonds"].extend([(opening[2][1], oxygen), (opening[4], opening[7])])
            changes["formed_bonds"].append((opening[2][1], opening[4]))
        else:
            changes["broken_bonds"].append((oxygen, "H"))
        row = _row(smiles, "intramolecular SN2", _CASCADE if opening else _CLOSE,
                   reason, "Backside attack at CH2; no new absolute configuration assigned.", changes)
        row["sites"] = {1: (0, oxygen), 5: (0, carbon), 6: (0, leaving), **opening}
        rows.append(row)
    if rows:
        notes.append("Alkoxide before closure (counterion omitted): " + rows[0]["changes"]["alkoxide"])
        notes.append("Assumes dry conditions and attack at the less substituted epoxide carbon. "
                     "Closure competes with quenching and other organolithium chemistry." if opening else
                     "Hydroxide can reversibly deprotonate the alcohol. External attack may compete, "
                     "as can elimination where an accessible beta H exists.")
        if len(rows) == 2 and len(set(halogens)) == 2:
            # Compare leaving groups only if replacing both with Cl makes the
            # attack sites symmetry-equivalent. Never break a stereochemical tie.
            probe = Chem.RWMol(m)
            for _, x, _ in sites:
                probe.ReplaceAtom(x, Chem.Atom(17))
            Chem.SanitizeMol(probe)
            ranks = Chem.CanonicalRankAtoms(probe, breakTies=False)
            if (ranks[sites[0][0]] == ranks[sites[1][0]]
                    and all(a.GetChiralTag() == Chem.ChiralType.CHI_UNSPECIFIED for a in m.GetAtoms())):
                best = max(rows, key=lambda r: m.GetAtomWithIdx(r["sites"][6][1]).GetAtomicNum())
                best["changes"]["preferred_closure"] = True
                rows.sort(key=lambda r: r is not best)
                leaving = m.GetAtomWithIdx(best["sites"][6][1]).GetSymbol()
                notes.append(f"Within ring closure only: the arms match apart from the halogens. "
                             f"Loss of {leaving} is preferred by leaving-group ability (I > Br > Cl). "
                             "This does not rank closure over external attack.")
    return rows


def _benzyl(m, medium, temperature):
    """Primary benzyl alcohol, optionally alkyl or methoxy substituted."""
    matches = m.GetSubstructMatches(Chem.MolFromSmarts("c-[CH2]-[OH]"))
    if (len(matches) != 1 or medium not in {"", "aqueous", "h2o", "water", "acoh"}
            or (temperature is not None and not 0 <= temperature <= 30)
            or m.GetRingInfo().NumRings() != 1 or not m.HasSubstructMatch(Chem.MolFromSmarts("c1ccccc1"))
            or any(a.GetAtomMapNum() for a in m.GetAtoms())
            or any(not b.GetIsAromatic() and b.GetBondType() != Chem.BondType.SINGLE for b in m.GetBonds())):
        return None
    methoxy = m.GetSubstructMatches(Chem.MolFromSmarts("c-O-[CH3]"))
    if len(methoxy) > 1 or not _simple(m, [8] * (1 + len(methoxy))):
        return None
    _, carbon, oxygen = matches[0]
    graph = Chem.RWMol(m)
    graph.ReplaceAtom(oxygen, Chem.Atom(35))
    reason = ("Protonation turns OH into a water leaving group. Bromide can attack the primary "
              "benzylic carbon directly; resonance also permits ionization. The product alone "
              "cannot distinguish these paths.")
    if methoxy:
        reason += " Assumes brief, mild exposure; forcing HBr can also cleave the methyl ether."
    row = _row(_product(graph), "benzylic substitution", _BENZYL, reason,
               "The reacting methylene is not stereogenic.",
               {"broken_bonds": [(carbon, oxygen)], "formed_bonds": [(carbon, "Br")]})
    row["sites"] = {1: (0, carbon), 2: (0, oxygen)}
    return row


def _replay(m, key, row, partner):
    """Require both the intermediate and the complete final fragment inventory."""
    from ._carbonyl_flow import _Replay

    offset = m.GetNumAtoms()
    sites = {i: index + slot * offset for i, (slot, index) in row.sites.items()}
    if key == "HBr":
        carbon, oxygen = sites[1], sites[2]
        path = _Replay(Chem.CombineMols(m, Chem.MolFromSmiles("Br")), [offset])
        path.proton("Protonate the alcohol to make water a leaving group", offset, oxygen)
        path.step("Illustrative direct bromide attack as water departs",
                  (offset, (offset, carbon), 0.35), ((carbon, oxygen), oxygen, -0.35))
        extras = ["O"]
    else:
        oxygen, carbon, leaving = sites[1], sites[5], sites[6]
        if ((carbon, leaving) not in {(c, x) for c, x, _ in m.GetSubstructMatches(_PRIMARY)}
                or row.mechanism != "intramolecular SN2"):
            raise ValueError("Expected a primary halide for internal displacement.")
        formed, broken = [(oxygen, carbon)], [(carbon, leaving)]
        if key == "RLi":
            attack, donor, li = sites[2], sites[4], sites[7]
            if ((attack, oxygen, sites[3]) not in m.GetSubstructMatches(_EPOXIDE)
                    or (donor-offset, li-offset) not in partner.GetSubstructMatches(_DONOR)):
                raise ValueError("Epoxide or organolithium sites do not match.")
            formed.append((attack, row.sites[4]))
            broken.extend([(attack, oxygen), (row.sites[4], row.sites[7])])
            path = _Replay(Chem.CombineMols(m, partner), None)
            path.step(f"Open the epoxide at C[{attack}]; retain the alkoxide",
                      ((donor, li), (donor, attack), 0.35), ((attack, oxygen), oxygen, -0.35))
            extras = ["[Li+]"]
        else:
            broken.append((oxygen, "H"))
            path = _Replay(Chem.CombineMols(m, Chem.MolFromSmiles("[OH-]")), [oxygen])
            path.proton("Reversible alcohol deprotonation by hydroxide", oxygen, offset)
            extras = ["O"]
        if not path.matches(row.changes["alkoxide"], extras):
            raise ValueError("The alkoxide or counterion does not match the proposed intermediate.")
        if (len(Chem.GetShortestPath(path.state, oxygen, carbon)) != row.changes["ring_size"]
                or formed != row.changes["formed_bonds"] or broken != row.changes["broken_bonds"]):
            raise ValueError("Ring size or bond changes disagree with the replay.")
        symbol = m.GetAtomWithIdx(leaving).GetSymbol()
        path.step(f"Alkoxide attacks C[{carbon}] from behind and displaces {symbol}",
                  (oxygen, (oxygen, carbon), 0.35), ((carbon, leaving), leaving, -0.35))
        extras.append(f"[{symbol}-]")
    if len(row.products) != 1 or not path.matches(row.products[0], extras):
        raise ValueError("Substitution replay did not recover the product and byproducts.")
    return path.steps
