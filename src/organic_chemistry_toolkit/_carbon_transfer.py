"""Dry carbon transfer to terminal oxiranes and primary or vinyl halides."""

import re

from rdkit import Chem
from rdkit.Chem import rdChemReactions

from ._carbon_substitution import _DRY
from ._carbonyl_flow import _Replay
from ._exam_workups import _row

_KEY = "alkyl metal then aqueous workup"
_PREPARE = "2 RLi, CuI"
_OPEN = "terminal oxirane carbon transfer"
_COUPLE = "primary halide cuprate transfer"
_VINYL = "cyclic vinyl halide cuprate transfer"
_ACYCLIC = "acyclic vinyl halide cuprate transfer"
_VINYL_SITE = Chem.MolFromSmarts("[C]([Br,I])=[C]")
_ALKYL = {"methyl": "C", "ethyl": "CC", "propyl": "CCC", "butyl": "CCCC"}
_RINGS = {"butane": 4, "pentane": 5, "hexane": 6, "heptane": 7, "octane": 8}
_HALO = {"bromo": "Br", "iodo": "I"}


def _register(add, partners):
    add(_PREPARE, "transmetalation", "Combine two copies of the drawn alkyllithium with copper(I) iodide.",
        "Dry ether; formal lithium dialkylcuprate and LiI. Aggregation and coordination omitted.",
        "CCC[Li]", _PREPARE)
    add(_KEY, "carbon transfer", "Transfer a methyl or primary alkyl group under dry conditions.",
        "Use RLi, RMgX or symmetric R2Cu− for a terminal epoxide; only cuprate for primary or simple vinyl Br/I.",
        "CC1(C)CO1", _OPEN, _COUPLE, _VINYL, _ACYCLIC)
    partners[_KEY] = "CC[Li]"


def _lithium(m):
    if (len(Chem.GetMolFrags(m)) != 1 or m.GetStereoGroups()
            or [a.GetAtomicNum() for a in m.GetAtoms() if a.GetAtomicNum() != 6] != [3]
            or any(a.GetFormalCharge() or a.GetIsotope() or a.GetAtomMapNum()
                   or a.GetNumRadicalElectrons() for a in m.GetAtoms())
            or any(b.GetBondType() not in (Chem.BondType.SINGLE, Chem.BondType.AROMATIC)
                   for b in m.GetBonds())):
        return
    if any(a.GetIsAromatic() for a in m.GetAtoms()) and (
            m.GetRingInfo().NumRings() != 1 or not m.HasSubstructMatch(Chem.MolFromSmarts("c1ccccc1"))):
        return
    return m.GetSubstructMatch(Chem.MolFromSmarts("[CH3,CH2]-[Li;D1]"))


def _preparation(m, tokens):
    from ._reagent_interpreter import _DONORS

    match = re.fullmatch(r"(?:2|two)(?: eq(?:uiv(?:alents?)?)?\.?)? (\S+) cui", " ".join(tokens))
    if not match or not _lithium(m):
        return
    donor = _DONORS.get(match[1])
    if donor and donor[0] == "RLi" and Chem.MolToSmiles(m) == Chem.CanonSmiles(donor[1]):
        return _PREPARE


def _prepare(m, medium, temperature, notes):
    hit = _lithium(m)
    if not hit or medium not in _DRY or temperature is not None:
        return []
    c, li = hit
    atom = Chem.Atom(29)
    atom.SetFormalCharge(-1)
    g = Chem.RWMol(Chem.CombineMols(m, m))
    g.ReplaceAtom(li, atom)
    g.AddBond(li, c + m.GetNumAtoms(), Chem.BondType.SINGLE)
    g.RemoveAtom(li + m.GetNumAtoms())
    Chem.SanitizeMol(g)
    salt = Chem.CanonSmiles("[Li+]." + Chem.MolToSmiles(g))
    changes = dict(cuprate_preparation=True, net_inputs=Chem.MolToSmiles(m) + ".[Cu+].[I-]",
                   coproducts=("[Li+]", "[I-]"))
    row = _row(salt, "transmetalation", _PREPARE,
               "Two equivalents allow both alkyl groups to transfer to Cu(I) under dry conditions.",
               "Remote configurations are copied from the same alkyllithium.", changes)
    row["sites"] = {1: (0, c), 2: (0, li)}
    notes.append("The coefficient counts the drawing twice, not two additional equivalents. "
                 "One Li+ accompanies the cuprate; LiI is recorded separately.")
    return [row]


def _prepared_endpoint(m, row):
    invalid = None, "transmetalation", "Check the two alkyllithium copies, CuI and salt inventory."
    hit = _lithium(m)
    if (not hit or row.template != _PREPARE or row.sites != {1: (0, hit[0]), 2: (0, hit[1])}
            or row.changes.get("net_inputs") != Chem.MolToSmiles(m) + ".[Cu+].[I-]"
            or row.changes.get("coproducts") != ("[Li+]", "[I-]")):
        return invalid
    rx = rdChemReactions.ReactionFromSmarts("[C:1][Li].[C:2][Li]>>[C:1][Cu-][C:2]")
    ((anion,),) = rx.RunReactants((m, m))
    Chem.SanitizeMol(anion)
    return Chem.CombineMols(anion, Chem.MolFromSmiles("[Li+]")), "transmetalation", "Both alkyl groups checked."


def _electrophile(name):
    """Parse only complete names; assign the descriptor on the intact epoxide."""
    if name.endswith("ene") and any(prefix in name for prefix in _HALO):
        from ._exam_names import _from_name
        try:
            smiles = _from_name("1-" + name if name in {"bromoethene", "iodoethene"} else name)[0]
        except ValueError:
            return
        graph = Chem.MolFromSmiles(smiles)
        if (sum(a.GetAtomicNum() != 6 for a in graph.GetAtoms()) == 1 and _vinyl_site(graph)):
            return smiles
        return
    halo = re.fullmatch(r"\((bromo|iodo)methyl\)cyclo([a-z]+)", name)
    if halo and halo[2] in _RINGS:
        return _HALO[halo[1]] + "CC1" + "C" * (_RINGS[halo[2]] - 1) + "1"
    if name in {"oxirane", "ethylene oxide"}:
        return "C1CO1"
    stereo = re.fullmatch(r"\((?:2)?([rs])\)-(.+)", name)
    body = stereo[2] if stereo else name
    same = re.fullmatch(r"2,2-di([a-z]+)oxirane", body)
    groups = re.fullmatch(r"2-([a-z]+)(?:-2-([a-z]+))?oxirane", body)
    if not same and not groups:
        return None
    a, b = (same[1], same[1]) if same else groups.groups()
    if a not in _ALKYL or (b and b not in _ALKYL) or (stereo and a == b):
        return None
    branch = f"({_ALKYL[b]})" if b else ""
    for tag in ("@", "@@") if stereo else ("",):
        center = f"[C{tag}{'' if b else 'H'}]" if tag else "C"
        mol = Chem.MolFromSmiles(_ALKYL[a] + center + "1" + branch + "CO1")
        if not stereo or Chem.FindMolChiralCenters(mol, useLegacyImplementation=False) == [
                (len(_ALKYL[a]), stereo[1].upper())]:
            return Chem.MolToSmiles(mol)


def _vinyl_site(m):
    """Accept exactly one alkene, without an unresolved geometry choice."""
    halide = m.GetSubstructMatch(_VINYL_SITE)
    if not halide or sum(b.GetBondType() != Chem.BondType.SINGLE for b in m.GetBonds()) != 1:
        return
    rings = m.GetRingInfo().AtomRings()
    if rings:
        if (len(rings) != 1 or not 5 <= len(rings[0]) <= 7
                or len(rings[0]) != m.GetNumAtoms() - 1):
            return
    elif m.GetStereoGroups() or any(s.type == Chem.StereoType.Bond_Double
                                   for s in Chem.FindPotentialStereo(m)):
        return
    return halide


def _sites(m, p):
    if p is None or len(Chem.GetMolFrags(m)) != 1 or any(
            a.GetIsotope() or a.GetNumRadicalElectrons() or a.GetAtomMapNum()
            for g in (m, p) for a in g.GetAtoms()) or any(
            b.GetBondType() not in (Chem.BondType.SINGLE, Chem.BondType.AROMATIC) for b in p.GetBonds()):
        return
    hetero = [a for a in m.GetAtoms() if a.GetAtomicNum() != 6]
    if len(hetero) != 1 or any(a.GetFormalCharge() for a in m.GetAtoms()):
        return
    opening = m.GetSubstructMatch(Chem.MolFromSmarts("[CH2]1[O;X2][CX4]1"))
    halide = m.GetSubstructMatch(Chem.MolFromSmarts("[CH2]([Br,I])-[C;!D4]"))
    if any(b.GetBondType() != Chem.BondType.SINGLE for b in m.GetBonds()):
        halide = _vinyl_site(m)
    if not (opening or halide):
        return
    arms = p.GetSubstructMatches(Chem.MolFromSmarts("[CH3,CH2]-[Li+0&D1,Mg+0&D2,Cu-&D2]"))
    if not arms or any(a.GetFormalCharge() for a in p.GetAtoms() if a.GetAtomicNum() == 6):
        return
    donor, metal = arms[0]
    atom = p.GetAtomWithIdx(metal)
    symbol = atom.GetSymbol()
    if any(a.GetIsAromatic() for a in p.GetAtoms()):
        # A remote phenyl group does not participate in the polar transfer.
        # Exclude aryl metals, cuprates and multi-ring donors here.
        if (not opening or symbol not in {"Mg", "Li"} or p.GetRingInfo().NumRings() != 1
                or not p.HasSubstructMatch(Chem.MolFromSmarts("c1ccccc1"))):
            return
    if halide and symbol != "Cu":
        return
    if symbol == "Cu":
        from .planning import _symmetric_dialkylcuprate
        parts = Chem.GetMolFrags(p, asMols=True)
        if len(parts) == 2 and "[Li+]" in map(Chem.MolToSmiles, parts):
            parts = [g for g in parts if Chem.MolToSmiles(g) != "[Li+]"]
        if (len(parts) != 1 or len(arms) != 2 or not _symmetric_dialkylcuprate(parts[0])
                or atom.GetFormalCharge() != -1 or atom.IsInRing()):
            return
    elif (len(Chem.GetMolFrags(p)) != 1 or any(a.GetFormalCharge() for a in p.GetAtoms())
          or (symbol == "Mg" and not p.HasSubstructMatch(Chem.MolFromSmarts("C[Mg][Cl,Br,I]")))
          or sum(a.GetAtomicNum() != 6 for a in p.GetAtoms()) != (2 if symbol == "Mg" else 1)):
        return
    return {1: (0, (opening or halide)[0]), 2: (0, hetero[0].GetIdx()),
            3: (1, donor), 4: (1, metal)}


def _ledger(m, p, sites):
    donor, metal = (sites[i][1] for i in (3, 4))
    rest = Chem.RWMol(p)
    rest.RemoveBond(donor, metal)
    atom = rest.GetAtomWithIdx(metal)
    atom.SetFormalCharge(atom.GetFormalCharge() + 1)
    parts = Chem.GetMolFrags(rest, asMols=True)
    extras = [Chem.MolToSmiles(g) for g in parts if any(a.GetAtomicNum() != 6 for a in g.GetAtoms())]
    leaving = m.GetAtomWithIdx(sites[2][1]).GetSymbol()
    if leaving == "O":
        return "[OH3+]", (*extras, "O")
    return "", (*extras, f"[{leaving}-]")


def _path(m, p, row):
    if (not row.sites or row.sites != _sites(m, p) or row.mechanism != "carbon transfer"
            or _endpoint(m, p, row)[0] is None or len(row.products) != 1):
        raise ValueError("Invalid carbon transfer sites.")
    a, x, d, metal = (row.sites[i][1] for i in range(1, 5))
    d, metal = d + m.GetNumAtoms(), metal + m.GetNumAtoms()
    state = Chem.CombineMols(m, p)
    acid = state.GetNumAtoms()
    feed, extras = _ledger(m, p, row.sites)
    if feed:
        state = Chem.CombineMols(state, Chem.MolFromSmiles(feed))
    path = _Replay(state, [acid] if feed else None)
    path.step("Open the epoxide at CH2" if feed else
              "Net vinyl coupling; copper redox steps are not shown" if row.template in {_VINYL, _ACYCLIC} else
              "Formal cuprate coupling at the primary carbon",
              ((d, metal), (d, a), .35), ((a, x), x, -.35))
    if feed:
        path.proton("Workup: protonate the alkoxide", acid, x)
    if not path.matches(row.products[0], extras):
        raise ValueError("Carbon transfer does not reproduce the product and metal residue.")
    return path.steps


def _predict(m, p, medium, temperature, notes):
    sites = _sites(m, p)
    if not sites or medium not in _DRY or temperature is not None:
        return []
    a, x, d, metal = (sites[i][1] for i in range(1, 5))
    graph = Chem.RWMol(Chem.CombineMols(m, p))
    n = m.GetNumAtoms()
    graph.RemoveBond(a, x)
    if graph.GetAtomWithIdx(x).GetAtomicNum() == 8:
        graph.GetAtomWithIdx(x).SetNumExplicitHs(1)
        graph.GetAtomWithIdx(x).SetNoImplicit(True)
    graph.RemoveBond(n+d, n+metal)
    graph.AddBond(a, n+d, Chem.BondType.SINGLE)
    ids = []
    parts = Chem.GetMolFrags(graph, asMols=True, fragsMolAtomMapping=ids, sanitizeFrags=False)
    product = parts[next(i for i, indices in enumerate(ids) if a in indices)]
    Chem.SanitizeMol(product)
    feed, extras = _ledger(m, p, sites)
    name = _OPEN if feed else _COUPLE
    reason = ("Strain relief favors backside opening at the accessible CH2 before protonation." if feed else
              "A primary halide supports coupling with one alkyl group from the symmetric cuprate.")
    stereo = "The attacked CH2 is achiral. Other centers retain their spatial configuration."
    if m.HasSubstructMatch(_VINYL_SITE):
        name = _VINYL if m.GetRingInfo().NumRings() else _ACYCLIC
        reason = ("The vinyl halide couples with one alkyl group from the symmetric cuprate. "
                  "The net bond changes do not imply backside displacement at sp² carbon.")
        stereo = ("The ring constrains the retained alkene geometry." if name == _VINYL else
                  "One alkene carbon has identical substituents, so E/Z does not apply.")
    notes.append("Assume dry transfer followed by a brief quench. Metal residues are formal bookkeeping; "
                 "coordination, copper redox steps and subsequent salt reactions are omitted.")
    row = _row(Chem.MolToSmiles(product), "carbon transfer", name, reason, stereo,
               dict(net_inputs=feed, coproducts=extras, carbon_transfer=True))
    row["sites"] = sites
    return [row]


def _endpoint(m, p, row):
    sites = _sites(m, p)
    invalid = None, "carbon transfer", "Incorrect electrophile, donor or workup."
    if not sites or sites != row.sites or _ledger(m, p, sites) != (
            row.changes.get("net_inputs"), row.changes.get("coproducts")):
        return invalid
    opened = m.GetAtomWithIdx(sites[2][1]).GetAtomicNum() == 8
    vinyl = m.HasSubstructMatch(_VINYL_SITE)
    expected = _OPEN if opened else _COUPLE
    if vinyl:
        expected = _VINYL if m.GetRingInfo().NumRings() else _ACYCLIC
    if row.template != expected:
        return invalid
    left, right = ("[CH2:1]1[O:2][C:3]1", "[CH2:1][C:3][OH:2]") if opened else (
        "[CH2:1][Br,I]", "[CH2:1]")
    if vinyl:
        left, right = "[C:1]([Br,I])=[C:2]", "[C:1]=[C:2]"
    rx = rdChemReactions.ReactionFromSmarts(left + ".[C:4][Li,Mg,Cu]>>[C:4]" + right)
    products = rx.RunReactants((m, p))
    if not products:
        return invalid
    product = products[0][0]
    Chem.SanitizeMol(product)
    return product, "carbon transfer", "Checked carbon attachment and retained configuration."
