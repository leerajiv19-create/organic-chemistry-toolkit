"""Direct substitution with spectator leaving groups and solvent proton shuttles."""

from rdkit import Chem

from ._carbon_substitution import _invert
from ._carbonyl_flow import _Replay
from ._exam_workups import _row
from ._reactivity import _remote_spectators
from ._site_reasoning import _displacement_site

_HOT = {"MeOH/heat": ("ClC1CCCCO1", "methanol"),
        "H2O/heat": ("CCC(Br)C", "water"),
        "NaI/acetone/heat": ("CCCl", "iodide")}
_DONOR = {"MeOH/heat": "OC", "H2O/heat": "O", "NaI/acetone/heat": "[I-]",
          "NaCN": "[C-]#N", "MeOH": "OC", "EtOH": "OCC"}
_HALIDE = Chem.MolFromSmarts("[CX4;!H0]-[Cl,Br,I]")
_TRIFLATE = Chem.MolFromSmarts("[CX4;H0]OS(=O)(=O)C(F)(F)F")
_ETHER = Chem.MolFromSmarts("[CH;r5,r6]([Cl,Br,I])@[O;X2;R]")
_VINYL = Chem.MolFromSmarts("C=C-[F,Cl,Br]")


def _register(add):
    for key, (example, donor) in _HOT.items():
        add(key, "heated substitution", f"Compare accessible saturated sites for capture by {donor}.",
            "Direct substitution branch only. Heat can promote elimination; no overall preference.",
            example, "direct solvent substitution")


def _site(m, key):
    if (key not in _DONOR or len(Chem.GetMolFrags(m)) != 1 or m.GetStereoGroups()
            or any(a.GetFormalCharge() or a.GetNumRadicalElectrons() or a.GetAtomMapNum()
                   or a.GetIsotope() for a in m.GetAtoms())):
        return
    sites = m.GetSubstructMatches(_HALIDE)
    if len(sites) != 1:
        return
    c, x = sites[0]
    center = m.GetAtomWithIdx(c)
    other = {a.GetIdx() for a in m.GetAtoms() if a.GetAtomicNum() != 6 and a.GetIdx() != x}
    saturated = all(b.GetBondType() == Chem.BondType.SINGLE for b in m.GetBonds())
    neighbors = [a for a in center.GetNeighbors() if a.GetAtomicNum() == 6]
    if key == "MeOH/heat":
        for i, j, oxygen in m.GetSubstructMatches(_ETHER):
            if (i, j) == (c, x) and saturated and other == {oxygen} and m.GetRingInfo().NumRings() == 1:
                return c, x, oxygen, "SN1"
    elif len(neighbors) != center.GetDegree() - 1 or center.IsInRing():
        return
    elif key == "H2O/heat":
        # Direct secondary solvolysis only. Do not ionize vinyl halides.
        vinyl = m.GetSubstructMatches(_VINYL)
        if (len(neighbors) == 2 and all(a.GetHybridization() == Chem.HybridizationType.SP3
                                        and a.GetDegree() <= 2 for a in neighbors)
                and ((saturated and not other) or (len(vinyl) == 1 and other == {vinyl[0][2]}
                     and sum(b.GetBondType() != Chem.BondType.SINGLE for b in m.GetBonds()) == 1))):
            return c, x, None, "SN1"
    elif key == "NaCN":
        # A tertiary sulfonate cannot undergo ordinary backside displacement.
        triflate = m.GetSubstructMatches(_TRIFLATE)
        if (len(triflate) == 1 and other == set(triflate[0][1:]) - {triflate[0][5]}
                and all(b.GetBondType() == Chem.BondType.SINGLE or 16 in
                        (b.GetBeginAtom().GetAtomicNum(), b.GetEndAtom().GetAtomicNum()) for b in m.GetBonds())
                and all(a.GetDegree() <= 2 for a in neighbors)):
            return c, x, None, "SN2"
    elif key == "NaI/acetone/heat":
        degree, _, crowded, _ = _displacement_site(center)
        aryl_bromides = {i for _, i in m.GetSubstructMatches(Chem.MolFromSmarts("c-Br"))}
        if (degree <= 1 and not crowded and m.GetAtomWithIdx(x).GetAtomicNum() != 53
                and ((saturated and all(m.GetAtomWithIdx(i).GetAtomicNum() == 9 for i in other))
                     or (all(b.GetIsAromatic() or b.GetBondType() == Chem.BondType.SINGLE for b in m.GetBonds())
                         and _remote_spectators(m, c, aryl_bromides | {x})))):
            return c, x, None, "SN2"
    elif saturated and len(neighbors) <= 1:
        if not other and m.GetAtomWithIdx(x).GetAtomicNum() == 53 and all(a.GetDegree() <= 2 for a in neighbors):
            return c, x, None, "SN2"


def _ledger(m, key, x):
    donor = _DONOR[key]
    anion = f"[{m.GetAtomWithIdx(x).GetSymbol()}-]"
    if donor.startswith("O"):
        return donor + "." + donor, (anion, Chem.CanonSmiles("[OH3+]" if donor == "O" else "[OH2+]" + donor[1:]))
    return donor, (anion,)


def _flow(m, key, site, tag):
    c, x, oxygen, kind = site
    n = m.GetNumAtoms()
    feed, _ = _ledger(m, key, x)
    solvent = _DONOR[key].startswith("O")
    p = _Replay(Chem.CombineMols(m, Chem.MolFromSmiles(feed)), [n] if solvent else None)
    attack = (n, (n, c), .35)
    depart = ((c, x), x, -.35)
    if kind == "SN2":
        p.step("Backside attack displaces halide in one step", attack, depart)
        _invert(m, p.state, c, x)
    else:
        if oxygen is not None:
            p.step("Ring oxygen stabilizes departure as an oxocarbenium ion", depart, (oxygen, (oxygen, c), .35))
            p.step("Alcohol attacks and the pi pair returns to ring oxygen", attack, ((oxygen, c), oxygen, -.35))
        else:
            p.step("Halide leaves a planar secondary cation", depart)
            p.step("Water traps the cation before any migration", attack)
        p.steps[0][-1].GetAtomWithIdx(c).SetChiralTag(Chem.ChiralType.CHI_UNSPECIFIED)
        p.state.GetAtomWithIdx(c).SetChiralTag(Chem.ChiralType.values[tag])
    if solvent:
        base = n + Chem.MolFromSmiles(_DONOR[key]).GetNumAtoms()
        p.proton("A second solvent molecule accepts H from the oxonium ion", n, base)
    return p


def _predict(m, key, medium, temperature, faces, notes):
    site = _site(m, key)
    if not site:
        return [] if key in _HOT else None
    allowed = {"NaCN": {"dmf", "dmso"}, "NaI/acetone/heat": {"", "acetone"},
               "MeOH": {"", "meoh", "methanol"}, "EtOH": {"", "etoh", "ethanol"},
               "H2O/heat": {"", "water", "h2o"}, "MeOH/heat": {"", "meoh", "methanol"}}
    if medium not in allowed[key] or temperature is not None:
        notes.append("The solvent or temperature is outside this substitution model.")
        return []
    c, x, oxygen, kind = site
    feed, extras = _ledger(m, key, x)
    if key == "NaCN":
        reason = ("Carbon-end attack at the accessible halide. Tertiary triflate cannot undergo SN2; "
                  "its ionization or elimination can compete. Assume one substitution.")
    elif key in {"MeOH", "EtOH"}:
        reason = ("Assuming conversion in excess alcohol, an unhindered primary or methyl iodide favors "
                  "SN2 over ionization or elimination by the weak base. Reaction can be slow.")
    elif key == "NaI/acetone/heat":
        reason = ("Iodide displaces primary chloride or bromide in acetone. C–F is a poor leaving bond. "
                  "Beta branching can slow attack.")
    elif oxygen is not None:
        reason = "Ring oxygen stabilizes ionization. Both faces can react; no anomer ratio assigned."
    else:
        reason = ("Direct water capture after secondary ionization. Vinyl halides resist ordinary substitution. "
                  "Concerted displacement, migration and elimination are unresolved.")
    notes.append(reason)
    rows = {}
    split = kind == "SN1" and faces and (oxygen is not None or m.GetAtomWithIdx(c).GetChiralTag())
    if kind == "SN1" and not split:
        notes.append("Unspecified configuration represents either face of the planar cation.")
    for tag in (1, 2) if split else (0,):
        path = _flow(m, key, site, tag)
        parts = Chem.MolToSmiles(Chem.RemoveHs(path.state)).split(".")
        for extra in extras:
            parts.remove(extra)
        product, = parts
        changes = {"solvent_substitution": (site, tag), "net_inputs": feed, "coproducts": extras}
        row = _row(product, kind, "direct solvent substitution", reason,
                   "Backside inversion." if kind == "SN2" else "No face preference.", changes)
        row["sites"] = {1: (0, c), 2: (0, x)}
        rows.setdefault(product, row)
    return list(rows.values())


def _endpoint(m, row, key):
    invalid = None, "", "Incorrect displacement site, stereochemistry or inventory."
    site = _site(m, key)
    event = row.changes.get("solvent_substitution")
    if not site or not isinstance(event, tuple) or len(event) != 2 or event[0] != site:
        return invalid
    c, x, _, kind = site
    tag = event[1]
    if (tag not in ((0,) if kind == "SN2" else (0, 1, 2)) or row.sites != {1: (0, c), 2: (0, x)}
            or (row.changes.get("net_inputs"), row.changes.get("coproducts")) != _ledger(m, key, x)):
        return invalid
    # Independently replace X in place, preserving the original neighbor order.
    g = Chem.RWMol(m)
    donor = Chem.MolFromSmiles(_DONOR[key])
    g.ReplaceAtom(x, Chem.Atom(donor.GetAtomWithIdx(0).GetAtomicNum()))
    last = x
    for a in list(donor.GetAtoms())[1:]:
        i = g.AddAtom(Chem.Atom(a.GetAtomicNum()))
        g.AddBond(last, i, Chem.BondType.TRIPLE if key == "NaCN" else Chem.BondType.SINGLE)
        last = i
    center = g.GetAtomWithIdx(c)
    if kind == "SN2":
        center.InvertChirality()
    else:
        center.SetChiralTag(Chem.ChiralType.values[tag])
        if (center.GetDegree() - 1 - [a.GetIdx() for a in center.GetNeighbors()].index(x)) % 2:
            center.InvertChirality()
    Chem.SanitizeMol(g)
    Chem.AssignStereochemistry(g, cleanIt=True, force=True)
    if row.products != (Chem.MolToSmiles(g),):
        return invalid
    return g, kind, "Checked direct substitution with spectator bonds retained."


def _path(m, row, key):
    graph, kind, note = _endpoint(m, row, key)
    if graph is None or kind != row.mechanism:
        raise ValueError(note)
    p = _flow(m, key, *row.changes["solvent_substitution"])
    if not p.matches(row.products[0], row.changes["coproducts"]):
        raise ValueError("Displacement replay disagrees with endpoint.")
    return p.steps
