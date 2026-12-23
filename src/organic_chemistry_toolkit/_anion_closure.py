"""Thermal six-electron closure of an open, terminally charged pentadienyl anion."""

from itertools import product

from rdkit import Chem

from ._exam_stereo import _TAGS
from ._exam_workups import _row
from ._thermal_roles import _same_side, _strip

_KEY = "thermal pentadienyl anion closure"
_KIND = "disrotatory electrocyclic closure"
_SOURCE = Chem.MolFromSmarts("[C-;!H0]-C=C-C=[C;!H0]")
_RING = Chem.MolFromSmarts("[CX4;!H0]1-[C-]-C=C-[CX4;!H0]-1")


def _register(add):
    add(_KEY, _KIND, "The terminal lone pair closes the ring as two pi pairs shift, "
        "giving an allylic anion. Thermal six-electron closure is disrotatory.",
        "Heat; isolated acyclic pentadienyl anion with CH2 or CHR ends and cis chain arms. "
        "A single bond at the charged end does not specify its orientation.",
        r"C[CH-]/C=C\C=C", _KEY)


def _site(m):
    if (len(Chem.GetMolFrags(m)) != 1 or m.GetRingInfo().NumRings() or m.GetStereoGroups()
            or any(a.GetAtomicNum() not in (6, 9) or a.GetNumRadicalElectrons()
                   or a.GetAtomMapNum() for a in m.GetAtoms())
            or sum(bool(a.GetFormalCharge()) for a in m.GetAtoms()) != 1
            or sum(b.GetBondType() != Chem.BondType.SINGLE for b in m.GetBonds()) != 2):
        return None
    site = m.GetSubstructMatch(_SOURCE)
    if not site:
        return None
    a, b, c, d, _ = site
    # CIP may rank a branch (e.g. CF3) above the actual closing arm.
    if _same_side(m, b, c, a, d) is False:
        return None
    if any(n.GetAtomicNum() != 6 for i in site for n in m.GetAtomWithIdx(i).GetNeighbors()):
        return None
    return site


def _resolve(m, stages):
    if stages == (("heat",),) and _site(m):
        return _KEY
    return None


def _flow(m, site):
    from ._carbonyl_flow import _Replay

    a, b, c, d, e = site
    path = _Replay(m, None)
    path.step("Thermal disrotatory closure: form the terminal bond and shift both pi pairs",
              (a, (a, e), .35), ((e, d), (d, c), .35), ((c, b), b, .35))
    return path


def _variants(graph, site):
    # For each disrotatory sense the two unencoded orientations at the
    # single-bonded end allow opposite faces there. Vary only the new CHR sites.
    base = _strip(graph, site)
    ends = [i for i in (site[0], site[-1]) if base.GetAtomWithIdx(i).GetTotalNumHs() == 1]
    for tags in product(_TAGS, repeat=len(ends)):
        variant = Chem.Mol(base)
        for i, tag in zip(ends, tags):
            variant.GetAtomWithIdx(i).SetChiralTag(tag)
        Chem.AssignStereochemistry(variant, cleanIt=True, force=True)
        yield variant


def _resonance_key(graph, site):
    """Equivalent ends can make the cis pair a single meso product."""
    _, b, c, d, _ = site
    other = Chem.Mol(graph)
    other.GetAtomWithIdx(b).SetFormalCharge(0)
    other.GetAtomWithIdx(d).SetFormalCharge(-1)
    other.GetBondBetweenAtoms(b, c).SetBondType(Chem.BondType.DOUBLE)
    other.GetBondBetweenAtoms(c, d).SetBondType(Chem.BondType.SINGLE)
    Chem.SanitizeMol(other)
    return min(Chem.MolToSmiles(graph), Chem.MolToSmiles(other))


def _predict(m, medium, temperature, notes):
    site = _site(m)
    if (not site or medium not in {"", "ether", "thf", "toluene"}
            or temperature is not None and temperature <= 25):
        notes.append("Require heat and an isolated pentadienyl anion with CH2 or CHR ends. "
                     "Trans internal chain arms cannot close directly.")
        return []
    a, b, c, d, e = site
    if _same_side(m, b, c, a, d) is None:
        notes.append("Internal geometry unspecified: closure assumes cis chain arms.")
    notes.append("Assume accessible overlap. One allylic resonance contributor is shown; "
                 "no protonation, counterion effects or conformer preference modeled.")
    rows = {}
    for graph in sorted(_variants(_flow(m, site).state, site), key=Chem.MolToSmiles):
        changes = {"anion_closure": site, "net_inputs": "", "coproducts": (),
                   "formed_bonds": [(a, e)],
                   "bond_order_changes": [(b, c, 2, 1), (c, d, 1, 2), (d, e, 2, 1)]}
        row = _row(Chem.MolToSmiles(graph), _KIND, _KEY,
                   "Both rotation senses considered without ranking.",
                   "6 electrons, disrotatory. The terminal anion orientation is unspecified; "
                   "with two CHR ends both cis and trans alternatives are retained.", changes)
        row["sites"] = {i: (0, j) for i, j in enumerate(site, 1)}
        rows.setdefault(_resonance_key(graph, site), row)
    return list(rows.values())


def _endpoint(m, row):
    """Open the reported ring independently and recover the charged source."""
    invalid = None, _KIND, "Inconsistent pentadienyl site, charge, inventory or stereochemistry."
    site = _site(m)
    if (not site or row.template != _KEY or row.mechanism != _KIND or len(row.products) != 1
            or row.sites != {i: (0, j) for i, j in enumerate(site, 1)}
            or row.changes.get("anion_closure") != site or row.changes.get("net_inputs") != ""
            or row.changes.get("coproducts") != ()):
        return invalid
    a, b, c, d, e = site
    if (row.changes.get("formed_bonds") != [(a, e)] or row.changes.get("bond_order_changes") !=
            [(b, c, 2, 1), (c, d, 1, 2), (d, e, 2, 1)]):
        return invalid
    target = Chem.MolFromSmiles(row.products[0])
    if (target is None or target.GetNumAtoms() != m.GetNumAtoms()
            or target.GetRingInfo().NumRings() != 1 or Chem.GetFormalCharge(target) != -1
            or any(a.GetNumRadicalElectrons() for a in target.GetAtoms())):
        return invalid
    for ring in target.GetSubstructMatches(_RING, uniquify=False):
        u, v, w, x, y = ring
        if any(target.GetAtomWithIdx(i).GetTotalNumHs() == 1
               and target.GetAtomWithIdx(i).GetChiralTag() not in _TAGS for i in (u, y)):
            continue
        source = _strip(target, ring)
        source.RemoveBond(u, y)
        source.GetAtomWithIdx(u).SetFormalCharge(-1)
        source.GetAtomWithIdx(v).SetFormalCharge(0)
        source.GetBondBetweenAtoms(v, w).SetBondType(Chem.BondType.DOUBLE)
        source.GetBondBetweenAtoms(w, x).SetBondType(Chem.BondType.SINGLE)
        source.GetBondBetweenAtoms(x, y).SetBondType(Chem.BondType.DOUBLE)
        if (not Chem.SanitizeMol(source, catchErrors=True)
                and Chem.MolToSmiles(source) == Chem.MolToSmiles(_strip(m, site))):
            return target, _KIND, "Recovered the open anion and remote stereo; terminal faces unranked."
    return invalid


def _path(m, row):
    target, _, note = _endpoint(m, row)
    if target is None:
        raise ValueError(note)
    site = row.changes["anion_closure"]
    path = _flow(m, site)
    for graph in _variants(path.state, site):
        if Chem.MolToSmiles(graph) == Chem.MolToSmiles(target):
            return [(*path.steps[0][:3], graph)]
    raise ValueError("Anion closure replay did not reproduce the selected stereoisomer.")
