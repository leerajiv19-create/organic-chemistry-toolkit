"""Intramolecular Friedel-Crafts acylation on isolated benzene rings."""

from rdkit import Chem

from ._acyl_exchange import _fragments
from ._carbonyl_flow import _Replay
from ._exam_workups import _row

_KEY = "AlCl3"
_KIND = "electrophilic aromatic substitution"
_NAME = "intramolecular Friedel-Crafts acylation"
_REAGENT = Chem.MolFromSmiles("[Al](Cl)(Cl)Cl")
_AL = Chem.MolToSmiles(_REAGENT)
_ACID = Chem.MolFromSmarts("[CX4]-[CX3](=[OX1])-[Cl]")
_NITRO = Chem.MolFromSmarts("c-[N+](=O)[O-]")
_ETHER = Chem.MolFromSmarts("c-[OX2]-[CX4]")
_ARYL_HALIDE = Chem.MolFromSmarts("c-[F,Cl,Br;D1;+0]")


def _register(add):
    add(_KEY + "|aluminum trichloride|aluminium trichloride", _KIND,
        "AlCl3 activates a tethered acid chloride. Ortho attack and loss of HCl "
        "give a fused ketone after workup.",
        "Dry conditions; five- or six-membered closure onto an isolated benzene ring "
        "through saturated carbon or an aryl ether. Assume sufficient Lewis acid.",
        "O=C(Cl)CCc1ccccc1", _NAME)


def _sites(m, notes):
    acids = m.GetSubstructMatches(_ACID)
    rings = m.GetRingInfo().AtomRings()
    if (len(acids) != 1 or len(Chem.GetMolFrags(m)) != 1 or m.GetStereoGroups()
            or not 1 <= len(rings) <= 2 or len(set().union(*rings)) != 6 * len(rings)
            or any(len(r) != 6 or not all(m.GetAtomWithIdx(i).GetIsAromatic()
                                          and m.GetAtomWithIdx(i).GetAtomicNum() == 6
                                          for i in r) for r in rings)):
        return
    _, acyl, oxygen, chloride = acids[0]
    nitro = m.GetSubstructMatches(_NITRO)
    ethers = m.GetSubstructMatches(_ETHER)
    halides = m.GetSubstructMatches(_ARYL_HALIDE)
    allowed = {oxygen, chloride, *(i for _, i, _ in ethers), *(x for _, x in halides)}
    for _, n, o, anion in nitro:
        allowed.update((n, o, anion))
    for a in m.GetAtoms():
        if (a.GetNumRadicalElectrons() or a.GetAtomMapNum()
                or (a.GetIdx() == chloride and a.GetIsotope())):
            return
        if a.GetIdx() not in allowed and (a.GetAtomicNum() != 6 or a.GetFormalCharge()
                or not (a.GetIsAromatic() or a.GetIdx() == acyl
                        or a.GetHybridization() == Chem.HybridizationType.SP3)):
            return
    for ring in rings:
        arm = min((Chem.GetShortestPath(m, acyl, i) for i in ring), key=len)
        if len(arm) not in (4, 5) or any(m.GetAtomWithIdx(i).IsInRing() for i in arm[1:-1]):
            continue
        if any(m.GetAtomWithIdx(i).GetAtomicNum() != 6 for i in arm[1:-2]):
            continue
        if any(i in ring for i, *_ in nitro):
            notes.append("Nitro strongly deactivates its entire ring toward acylation, "
                         "even at meta sites. Exclude that ring from ordinary Friedel-Crafts attack.")
            continue
        ipso = arm[-1]
        count = sum(i in ring for i, _ in halides)
        if count:
            notes.append("Aryl halogens deactivate the ring. Check conversion and ether cleavage.")
            if count > 2 or (count > 1 and not any(i == ipso for i, *_ in ethers)):
                continue
        for site in m.GetAtomWithIdx(ipso).GetNeighbors():
            attack = site.GetIdx()
            if attack not in ring or site.GetTotalNumHs() != 1:
                continue
            outer = next(a for a in site.GetNeighbors() if a.GetIdx() != ipso)
            bulky = any(a.GetIdx() not in ring and a.GetDegree() == 4
                        and a.GetAtomicNum() == 6
                        and all(n.GetAtomicNum() == 6 for n in a.GetNeighbors())
                        for a in outer.GetNeighbors())
            yield (acyl, oxygen, chloride, ipso, attack), ring, len(arm) + 1, bulky


def _flow(m, site):
    acyl, _, chloride, _, attack = site
    al = m.GetNumAtoms()
    path = _Replay(Chem.CombineMols(m, _REAGENT), [attack])
    path.step("Formal activation: an acyl chloride Cl lone pair coordinates AlCl3",
              (chloride, (chloride, al), .35))
    path.step("The C–Cl pair goes to Cl, giving acylium (R–C+=O) and AlCl4−",
              ((acyl, chloride), chloride, -.35))
    # Keep the same acylium snapshot on both steps. Localize just the attacking
    # benzene ring, so spectator bond orders never enter the electron audit.
    localized = Chem.Mol(path.state)
    Chem.Kekulize(localized, clearAromaticFlags=True)
    ring = next(r for r in m.GetRingInfo().AtomRings() if attack in r)
    for i, j in zip(ring, ring[1:] + ring[:1]):
        path.state.GetAtomWithIdx(i).SetIsAromatic(False)
        bond = path.state.GetBondBetweenAtoms(i, j)
        bond.SetIsAromatic(False)
        bond.SetBondType(localized.GetBondBetweenAtoms(i, j).GetBondType())
    adjacent, = (b.GetOtherAtomIdx(attack) for b in path.state.GetAtomWithIdx(attack).GetBonds()
                 if b.GetBondType() == Chem.BondType.DOUBLE)
    path.step("A ring pi pair closes onto acylium; one sigma complex contributor shown",
              ((attack, adjacent), (attack, acyl), .35))
    h = path.hydrogen(attack)
    path.step("AlCl4− takes H as HCl; the C–H pair restores aromaticity. Formal AlCl3 return",
              ((al, chloride), (chloride, h), .35), ((attack, h), (attack, adjacent), -.35))
    return path


def _predict(m, medium, temperature, notes):
    if medium not in {"", "dcm", "ch2cl2", "dichloromethane", "dce", "12dichloroethane", "cs2"}:
        notes.append("Assume a dry non-nucleophilic solvent; water or alcohol consumes the acid chloride.")
        return []
    options = list(_sites(m, notes))
    if not options:
        notes.append("Need one tethered acid chloride and an accessible ortho C–H for "
                     "five- or six-membered fusion on a supported ring.")
        return []
    notes.append("Assume dry activation and sufficient AlCl3. The formal ledger returns AlCl3 "
                 "and forms HCl. Free ketone assumes subsequent workup; ketone binding, "
                 "ether cleavage, aluminum hydrolysis and temperature-dependent rates are not modeled.")
    # Compare only the two flanks of one tether, with one additional tert-alkyl
    # group. Both sites enjoy the same donor effects (ortho versus para to alkyl).
    ring = options[0][1]
    compare = (len(options) == 2 and options[1][1] == ring
               and sum(m.GetAtomWithIdx(i).GetDegree() == 3 for i in ring) == 2
               and sum(bulky for *_, bulky in options) == 1)
    if compare:
        notes.append("Both sites are alkyl-directed. Prefer attack para to the bulky tert-alkyl "
                     "group over the crowded ortho site between two substituents.")
    rows = {}
    for site, _, size, bulky in options:
        acyl, _, chloride, ipso, attack = site
        product, extras = _fragments(_flow(m, site), acyl)
        if sorted(extras) != sorted(("Cl", _AL)):
            raise ValueError("Expected hydrogen chloride and formal AlCl3 return.")
        reason = f"{size}-membered fusion at an ortho C–H."
        if any(i == ipso for i, *_ in m.GetSubstructMatches(_ETHER)):
            reason += " Ether lone-pair donation stabilizes the sigma complex by resonance."
        if bulky:
            reason += " Adjacent tert-alkyl substitution crowds this approach."
        changes = {"tethered_acylation": site, "net_inputs": _AL, "coproducts": ("Cl", _AL),
                   "formed_bonds": [(acyl, attack)], "broken_bonds": [(acyl, chloride)]}
        row = _row(product, _KIND, _NAME, reason,
                   "Preserve specified centers assuming no epimerization; no new configuration assigned.",
                   changes)
        row["sites"] = {i: (0, j) for i, j in enumerate(site, 1)}
        row["within"] = int(compare and not bulky)
        if compare and bulky:
            row["site_disadvantage"] = reason
        rows.setdefault(product, row)
    if len(rows) > 1 and not compare:
        notes.append("Competing closures retained without a supported preference.")
    return list(rows.values())


def _endpoint(m, row):
    """Check the fused product by direct substitution independently of arrow replay."""
    invalid = None, _KIND, "Inconsistent tether, closure, stereochemistry or AlCl3/HCl inventory."
    site = row.changes.get("tethered_acylation")
    if (row.mechanism != _KIND or row.template != _NAME or len(row.products) != 1
            or site not in [option[0] for option in _sites(m, [])]
            or row.sites != {i: (0, j) for i, j in enumerate(site, 1)}
            or row.changes.get("net_inputs") != _AL
            or row.changes.get("coproducts") != ("Cl", _AL)):
        return invalid
    acyl, _, chloride, _, attack = site
    if (row.changes.get("formed_bonds") != [(acyl, attack)]
            or row.changes.get("broken_bonds") != [(acyl, chloride)]):
        return invalid
    target = Chem.RWMol(m)
    target.GetAtomWithIdx(attack).SetNumExplicitHs(0)
    target.AddBond(acyl, attack, Chem.BondType.SINGLE)
    target.RemoveAtom(chloride)
    Chem.SanitizeMol(target)
    if Chem.MolToSmiles(target) != row.products[0]:
        return invalid
    return target.GetMol(), _KIND, "Checked acyl–aryl closure, chloride loss and retained stereochemistry."


def _path(m, row):
    target, _, note = _endpoint(m, row)
    if target is None:
        raise ValueError(note)
    path = _flow(m, row.changes["tethered_acylation"])
    if not path.matches(row.products[0], row.changes["coproducts"]):
        raise ValueError("Acylation replay failed to recover ketone, HCl and AlCl3.")
    return path.steps
