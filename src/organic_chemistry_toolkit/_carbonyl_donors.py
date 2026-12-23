"""Carbon attack on one saturated carbonyl; proton transfer only with a source."""

from rdkit import Chem
from rdkit.Chem import rdChemReactions

from ._carbon_substitution import _DRY
from ._carbonyl_flow import _Replay
from ._exam_workups import _row

_ACETYLIDE = "acetylide then aqueous workup"
_HCN = "HCN"
_ENOLATE = "malonate anion addition"
_NAMES = {_ACETYLIDE: "acetylide carbonyl addition", _HCN: "cyanohydrin formation",
          _ENOLATE: "malonate C-addition"}
_KEYS = frozenset(_NAMES)
_INVENTORY = {_ACETYLIDE: ("[OH3+]", ("O",)), _HCN: ("[C-]#N.C#N", ("[C-]#N",)),
              _ENOLATE: ("", ())}
_MALONATE = Chem.MolFromSmarts("[CH-;D2]([CX3](=O)O[CX4])[CX3](=O)O[CX4]")
_CO = Chem.MolFromSmarts("[CX3]=[OX1]")
_CC = Chem.MolFromSmarts("[C-;D1]#[C;+0]")
_FACES = (Chem.ChiralType.CHI_TETRAHEDRAL_CW, Chem.ChiralType.CHI_TETRAHEDRAL_CCW)


def _register(add, partners):
    add(_ENOLATE, "carbon nucleophile addition",
        "The carbon between two ester groups adds to the aldehyde; the pi pair moves to oxygen.",
        "Immediate alkoxide only. Use a symmetric dialkyl malonate C-anion and a saturated aldehyde. "
        "No proton source or dehydration is implied.", "CCCC=O", _NAMES[_ENOLATE])
    partners[_ENOLATE] = "COC(=O)[CH-]C(=O)OC"
    add(_ACETYLIDE + "|acetylide then H3O+", "carbon nucleophile addition",
        "The negatively charged alkyne carbon attacks C=O before aqueous protonation.",
        "Draw the acetylide anion without counterion. Assume dry addition to one saturated "
        "aldehyde or ketone, then a brief aqueous quench.", "CC=O", _NAMES[_ACETYLIDE])
    partners[_ACETYLIDE] = "[C-]#Cc1ccccc1"
    add(_HCN + "|HCN, catalytic cyanide|hydrogen cyanide", "carbon nucleophile addition",
        "Cyanide attacks through carbon; HCN protonates the alkoxide and restores cyanide.",
        "Assume trace cyanide and one saturated aldehyde or ketone. Reversible addition; "
        "no equilibrium composition predicted.", "CC(C)=O", _NAMES[_HCN])


def _metal_faces(m, partner, candidate):
    """Translate product-order parity to substrate neighbors followed by incoming carbon."""
    sites = candidate["sites"]
    c, d = sites[1][1], sites[3][1]
    if partner.GetAtomWithIdx(d).GetChiralTag() or m.GetAtomWithIdx(c).IsInRing():
        return []
    origins = candidate["_origins"][0]
    product = Chem.MolFromSmiles(candidate["products"][0])
    idx = origins.index((0, c))
    if not any(s.centeredOn == idx and s.type == Chem.StereoType.Atom_Tetrahedral
               and s.specified == Chem.StereoSpecified.Unspecified for s in Chem.FindPotentialStereo(product)):
        return []
    center = product.GetAtomWithIdx(idx)
    order = [(0, a.GetIdx()) for a in m.GetAtomWithIdx(c).GetNeighbors()] + [(1, d)]
    actual = [origins[a.GetIdx()] for a in center.GetNeighbors()]
    if set(order) != set(actual):
        return []
    perm = [order.index(a) for a in actual]
    odd = sum(x > y for i, x in enumerate(perm) for y in perm[i+1:]) % 2
    rows = {}
    for tag in _FACES:
        center.SetChiralTag(tag)
        if odd:
            center.InvertChirality()
        Chem.AssignStereochemistry(product, cleanIt=True, force=True)
        text = Chem.MolToSmiles(product)
        rows[text] = dict(candidate, products=(text,), changes=dict(candidate["changes"], donor_face=int(tag)),
                          stereo=f"Attack at planar C[{c}] from either face; no face preference assigned.")
    return list(rows.values()) if len(rows) == 2 else []


def _sites(m, p, key):
    if key not in _KEYS or (p is None) != (key == _HCN):
        return
    for mol in (m,) if p is None else (m, p):
        if len(Chem.GetMolFrags(mol)) != 1 or mol.GetStereoGroups() or any(
                a.GetIsotope() or a.GetAtomMapNum() or a.GetNumRadicalElectrons()
                for a in mol.GetAtoms()):
            return
    co = m.GetSubstructMatch(_CO)
    if (not co or any(a.GetFormalCharge() or (a.GetIdx() != co[1] and a.GetAtomicNum() != 6)
                      for a in m.GetAtoms())
            or any(b.GetBondType() != Chem.BondType.SINGLE and
                   {b.GetBeginAtomIdx(), b.GetEndAtomIdx()} != set(co) for b in m.GetBonds())):
        return
    sites = {1: (0, co[0]), 2: (0, co[1])}
    if key == _ENOLATE:
        match = p.GetSubstructMatch(_MALONATE)
        if (not match or not m.GetAtomWithIdx(co[0]).GetTotalNumHs() or p.GetRingInfo().NumRings()
                or any(a.GetAtomicNum() not in (6, 8) or a.GetFormalCharge() != -int(a.GetIdx() == match[0])
                       for a in p.GetAtoms())
                or sum(a.GetAtomicNum() == 8 for a in p.GetAtoms()) != 4
                or sum(b.GetBondType() != Chem.BondType.SINGLE for b in p.GetBonds()) != 2):
            return
        ranks = Chem.CanonicalRankAtoms(p, breakTies=False)
        if ranks[match[1]] != ranks[match[5]]:
            return
        sites[3] = (1, match[0])
    elif p is not None:
        cc = p.GetSubstructMatch(_CC)
        if (not cc or any(a.GetAtomicNum() != 6 or (a.GetFormalCharge() and a.GetIdx() != cc[0])
                          for a in p.GetAtoms())
                or any(b.GetBondType() not in (Chem.BondType.SINGLE, Chem.BondType.AROMATIC)
                       and {b.GetBeginAtomIdx(), b.GetEndAtomIdx()} != set(cc) for b in p.GetBonds())):
            return
        sites[3] = (1, cc[0])
    return sites


def _predict(m, p, key, medium, temperature, notes, faces):
    sites = _sites(m, p, key)
    media = _DRY if key != _HCN else {"", "water", "h2o", "aqueous"}
    if not sites or medium not in media or temperature is not None:
        return []
    c, o = sites[1][1], sites[2][1]
    if key == _HCN:
        p = Chem.MolFromSmiles("[C-]#N")
        d = m.GetNumAtoms()
        reason = "Cyanide carbon adds to the electrophilic carbonyl carbon to give a cyanohydrin after protonation."
        notes.append("Assume trace cyanide catalysis. HCN returns cyanide on proton transfer; "
                     "this forward path does not establish equilibrium conversion.")
    elif key == _ENOLATE:
        d = m.GetNumAtoms() + sites[3][1]
        reason = (f"Resonance distributes charge over the two ester groups. In the C-addition branch, "
                  f"input 2 C[{sites[3][1]}] attacks input 1 C[{c}], leaving O[{o}] negative.")
        notes.append("Immediate adduct of the drawn anion only. No ranking against proton exchange, "
                     "O-attack, reversal or later condensation.")
    else:
        d = m.GetNumAtoms() + sites[3][1]
        reason = "The acetylide attacks the single carbonyl to form a propargylic alcohol after quench."
        notes.append("Assume dry addition before aqueous quench; counterion and coordination omitted. "
                     "Enolization and competing proton transfers are not ranked.")
    product = Chem.RWMol(Chem.CombineMols(m, p))
    product.GetBondBetweenAtoms(c, o).SetBondType(Chem.BondType.SINGLE)
    if key == _ENOLATE:
        product.GetAtomWithIdx(o).SetFormalCharge(-1)
    else:
        product.GetAtomWithIdx(o).SetNumExplicitHs(1)
    product.GetAtomWithIdx(d).SetFormalCharge(0)
    product.AddBond(c, d, Chem.BondType.SINGLE)
    Chem.SanitizeMol(product)
    if product.GetAtomWithIdx(c).IsInRing():
        prior = {s.centeredOn for s in Chem.FindPotentialStereo(m)}
        if any(s.centeredOn < m.GetNumAtoms() and s.centeredOn not in prior | {c}
               for s in Chem.FindPotentialStereo(product)):
            notes.append("Addition creates a relative ring pair; a single face tag cannot specify it.")
            return []
    feed, extras = _INVENTORY[key]
    rows = {}
    for tag in _FACES if faces else (Chem.ChiralType.CHI_UNSPECIFIED,):
        product.GetAtomWithIdx(c).SetChiralTag(tag)
        Chem.AssignStereochemistry(product, cleanIt=True, force=True)
        smiles = Chem.MolToSmiles(product)
        face = int(product.GetAtomWithIdx(c).GetChiralTag())
        changes = dict(net_inputs=feed, coproducts=extras, carbonyl_donor=key, donor_face=face)
        row = _row(smiles, _NAMES[key], _NAMES[key], reason,
                   "Planar carbonyl; no face preference assigned. Retain remote configuration.", changes)
        row["sites"] = sites.copy()
        rows[smiles] = row
    return list(rows.values())


def _preference(m, p, key, rows, medium, temperature):
    if (key != _ACETYLIDE or medium not in _DRY or temperature is not None or not rows
            or not _sites(m, p, key) or any(r["changes"].get("carbonyl_donor") != key for r in rows)):
        return
    if len(rows) == 2:
        from ._endpoint_preference import _mirror_pair
        if not _mirror_pair(rows) or any(Chem.FindPotentialStereo(g) for g in (m, p)):
            return
    elif len(rows) != 1 or rows[0]["changes"].get("donor_face"):
        return
    c = m.GetAtomWithIdx(rows[0]["sites"][1][1])
    arms = [a for a in c.GetNeighbors() if a.GetAtomicNum() == 6]
    if (all(a.GetDegree() <= 2 for a in arms)
            or (any(a.GetTotalNumHs() == 3 for a in arms) and all(a.GetDegree() <= 3 for a in arms))):
        return ("An accessible carbonyl and a small, linear attacking end favor addition before quench. "
                "Assume dry kinetic addition without substantial enolization. In an achiral system "
                "both mirror-related products are favored together when distinct.")


def _endpoint(m, p, row, key):
    """Build a separate SMARTS adduct and translate the face into its neighbor order."""
    sites = _sites(m, p, key)
    invalid = None, _NAMES.get(key), "Check carbonyl, anionic donor, face and proton inventory."
    face = row.changes.get("donor_face")
    if (not sites or row.sites != sites or row.template != _NAMES[key] or row.mechanism != _NAMES[key]
            or row.changes.get("carbonyl_donor") != key or face not in (0, *_FACES)
            or (row.changes.get("net_inputs"), row.changes.get("coproducts")) != _INVENTORY[key]):
        return invalid
    donor = p if p is not None else Chem.MolFromSmiles("[C-]#N")
    rx = rdChemReactions.ReactionFromSmarts(
        "[C:1]=[O:2].[CH-:3]>>[C:1]([O-:2])[CH+0:3]" if key == _ENOLATE else
        "[C:1]=[O:2].[C-:3]#[#6,#7:4]>>[C:1]([OH:2])[C+0:3]#[*:4]")
    ((target,),) = rx.RunReactants((m, donor))
    Chem.SanitizeMol(target)
    if face:
        c = sites[1][1]
        center = target.GetAtomWithIdx(0)
        order = [a.GetIdx() for a in m.GetAtomWithIdx(c).GetNeighbors()] + [-1]
        perm = [order.index(-1 if a.GetIntProp("react_idx") else a.GetIntProp("react_atom_idx"))
                for a in center.GetNeighbors()]
        center.SetChiralTag(Chem.ChiralType.values[face])
        if sum(x > y for i, x in enumerate(perm) for y in perm[i+1:]) % 2:
            center.InvertChirality()
        Chem.AssignStereochemistry(target, cleanIt=True, force=True)
        if not center.GetChiralTag():
            return invalid
    return target, _NAMES[key], "Checked carbon attachment, oxygen charge and selected configuration."


def _path(m, p, row, key):
    target, _, note = _endpoint(m, p, row, key)
    if target is None or (Chem.MolToSmiles(target),) != row.products:
        raise ValueError("Invalid carbonyl donor endpoint. " + note)
    c, o = row.sites[1][1], row.sites[2][1]
    feed, extras = _INVENTORY[key]
    state = m if p is None else Chem.CombineMols(m, p)
    d = m.GetNumAtoms() + (0 if p is None else row.sites[3][1])
    acid = state.GetNumAtoms() + (2 if p is None else 0)
    path = _Replay(Chem.CombineMols(state, Chem.MolFromSmiles(feed)), [acid]) if feed else _Replay(state, None)
    path.step("Anionic carbon attacks carbonyl carbon; the pi pair moves to oxygen",
              (d, (d, c), .35), ((c, o), o, -.35))
    path.state.GetAtomWithIdx(c).SetChiralTag(Chem.ChiralType.values[row.changes["donor_face"]])
    if feed:
        path.proton("HCN protonates the alkoxide, regenerating cyanide" if p is None else
                    "Separate aqueous quench: protonate the alkoxide", acid, o)
    if not path.matches(row.products[0], extras):
        raise ValueError("Carbonyl donor replay failed to recover the adduct and proton donor residue.")
    return path.steps
