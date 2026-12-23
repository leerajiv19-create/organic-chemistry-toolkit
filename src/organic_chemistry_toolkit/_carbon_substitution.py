"""Ordered carbon substitutions: acetylide alkylation and Grignard epoxide opening."""

from rdkit import Chem

from ._carbonyl_flow import _Replay
from ._exam_workups import _row
from ._site_reasoning import _GRIGNARD

_ALKYNE = "NaNH2 then alkyl halide"
# The named synthesis template takes RMgX first; this profile takes the epoxide first.
_EPOXIDE = "RMgX then aqueous workup (epoxide)"
_KEYS = {_ALKYNE, _EPOXIDE}
_NAMES = {_ALKYNE: "acetylide alkylation", _EPOXIDE: "Grignard epoxide opening"}
_KINDS = {_ALKYNE: "SN2", _EPOXIDE: "epoxide opening"}
_INPUTS = {_ALKYNE: "[Na+].[NH2-]", _EPOXIDE: "O"}
_DRY = {"", "ether", "dryether", "diethylether", "drydiethylether", "thf", "drythf"}
_TERMINAL = Chem.MolFromSmarts("[CH]#[C]")
_RING = Chem.MolFromSmarts("[CH2]1[OX2][CX4]1")
_FUSED = Chem.MolFromSmarts("[CH;R2]1[OX2][CH;R2]1")
_TBS = Chem.MolFromSmarts("[CX4]-[OX2]-[SiX4]([CH3])([CH3])[C]([CH3])([CH3])[CH3]")
_HALIDE = Chem.MolFromSmarts("[CH3,CH2;X4]-[Cl,Br,I;D1]")


def _register(add, partners):
    add(_ALKYNE, "acetylide alkylation",
        "Amide removes the terminal alkyne proton before the acetylide attacks an alkyl halide.",
        "One alkylation with methyl or accessible primary chloride, bromide or iodide. "
        "No protic quench before substitution or repeated alkylation of ethyne.",
        "CC#C", _NAMES[_ALKYNE])
    add(_EPOXIDE, "epoxide opening",
        "A Grignard carbon opens the epoxide from behind. "
        "Protonate the alkoxide only during the subsequent mild aqueous workup.",
        "One terminal epoxide or specified cyclopentene/cyclohexene oxide and RMgX in dry ether or THF. "
        "No acidic activation of the epoxide or competing electrophiles.",
        "C[C@H]1CO1", _NAMES[_EPOXIDE])
    partners.update({_ALKYNE: "CCBr", _EPOXIDE: "C[Mg]Br"})


def _compatible(m, exceptions=()):
    return (len(Chem.GetMolFrags(m)) == 1 and all(
        not (a.GetFormalCharge() or a.GetNumRadicalElectrons() or a.GetAtomMapNum())
        and (a.GetAtomicNum() in (1, 6) or a.GetIdx() in exceptions) for a in m.GetAtoms()))


def _ambiguous_transfer(partner, carbon):
    """Allow a simple allyl group only when exchanging the termini is unobservable."""
    donor = partner.GetAtomWithIdx(carbon)
    if donor.GetHybridization() != Chem.HybridizationType.SP3:
        return False
    for middle in donor.GetNeighbors():
        for bond in middle.GetBonds():
            if bond.GetBondType() not in (Chem.BondType.DOUBLE, Chem.BondType.TRIPLE):
                continue
            end = bond.GetOtherAtom(middle)
            if (bond.GetBondType() != Chem.BondType.DOUBLE or donor.GetIsotope() != end.GetIsotope()
                    or donor.GetTotalNumHs() != 2 or end.GetTotalNumHs() != 2):
                return True
    return False


def _cyclic_sites(m):
    """Both secondary sites of a cis epoxide fused to a saturated five- or six-ring."""
    from ._exam_stereo import _parity

    hit = m.GetSubstructMatch(_FUSED)
    if not hit or m.GetRingInfo().NumRings() != 2 or m.GetStereoGroups():
        return
    a, oxygen, b = hit
    if (not _compatible(m, (oxygen,)) or any(bond.GetBondType() != Chem.BondType.SINGLE
                                             for bond in m.GetBonds())):
        return
    ring = next((r for r in m.GetRingInfo().AtomRings() if len(r) in (5, 6) and a in r and b in r), None)
    if not ring:
        return
    sides = []
    for index in (a, b):
        atom = m.GetAtomWithIdx(index)
        if not atom.GetChiralTag() or atom.GetDegree() != 3:
            return
        i = ring.index(index)
        sides.append(_parity(atom, ring[i-1], oxygen, ring[(i+1) % len(ring)]))
    if sides[0] == sides[1]:
        yield a, oxygen
        yield b, oxygen


def _sites(m, partner, key):
    """Local indices: substrate carbon and neighbor, partner carbon and leaving atom."""
    if partner is None or key not in _KEYS:
        return
    if key == _ALKYNE:
        ends = m.GetSubstructMatches(_TERMINAL, uniquify=False)
        hit = partner.GetSubstructMatch(_HALIDE)
        if (not hit or not _compatible(m) or not _compatible(partner, hit[1:])
                or len({frozenset(pair) for pair in ends}) != 1
                or partner.HasSubstructMatch(Chem.MolFromSmarts("[Cl,Br,I]CC([#6])([#6])[#6]"))
                or _ambiguous_transfer(partner, hit[0])
                or partner.HasSubstructMatch(_TERMINAL)):
            return
        for a, b in ends:
            yield a, b, *hit
    else:
        hit = partner.GetSubstructMatch(_GRIGNARD)
        if (not hit or not _compatible(partner, hit[1:]) or partner.GetAtomWithIdx(hit[0]).GetChiralTag()
                or any(g.HasSubstructMatch(_TERMINAL) for g in (m, partner))
                or _ambiguous_transfer(partner, hit[0])):
            return
        protected = m.GetSubstructMatch(_TBS)
        for a, o in _cyclic_sites(m):
            yield a, o, hit[0], hit[1]
        for a, o, b in m.GetSubstructMatches(_RING, uniquify=False):
            if _compatible(m, (o,)) or (
                    protected and _compatible(m, (o, *protected[1:3]))
                    and len(Chem.GetShortestPath(m, b, protected[0])) >= 3):
                yield a, o, hit[0], hit[1]


def _inventory(m, partner, key, site):
    """Independent small-fragment formulas, including transferred D/T or labeled salt."""
    a, _, _, x = site
    if key == _ALKYNE:
        halide = partner.GetAtomWithIdx(x)
        label = halide.GetIsotope() or ""
        h = next((i.GetIsotope() for i in m.GetAtomWithIdx(a).GetNeighbors()
                  if i.GetAtomicNum() == 1), 0)
        return "[Na+]", f"[{h}H]N" if h else "N", f"[{label}{halide.GetSymbol()}-]"
    mg = partner.GetAtomWithIdx(x)
    halide = next(i for i in mg.GetNeighbors() if i.GetAtomicNum() in (17, 35, 53))
    salt = Chem.RWMol()
    salt.AddAtom(mg)
    salt.AddAtom(halide)
    salt.GetAtomWithIdx(0).SetFormalCharge(1)
    salt.AddBond(0, 1, Chem.BondType.SINGLE)
    Chem.SanitizeMol(salt)
    return Chem.MolToSmiles(salt), "[OH-]"


def _invert(before, after, center, leaving):
    """The new ligand was appended last; include the permutation before inversion."""
    atom = before.GetAtomWithIdx(center)
    order = [i.GetIdx() for i in atom.GetNeighbors()]
    if atom.GetChiralTag() and (len(order) - order.index(leaving)) % 2:
        after.GetAtomWithIdx(center).InvertChirality()


def _vinyl_geometry(partner, graph, donor, mg, offset, incoming):
    """Replace a vinyl magnesium reference with its new carbon without changing face."""
    for bond in partner.GetAtomWithIdx(donor).GetBonds():
        if bond.GetBondType() != Chem.BondType.DOUBLE or not bond.GetStereoAtoms():
            continue
        alkene = graph.GetBondBetweenAtoms(offset + bond.GetBeginAtomIdx(), offset + bond.GetEndAtomIdx())
        alkene.SetStereoAtoms(*(incoming if i == mg else offset + i for i in bond.GetStereoAtoms()))
        alkene.SetStereo(bond.GetStereo())
        Chem.SetDoubleBondNeighborDirections(graph)


def _flow(m, partner, key, site):
    a, b, c, x = site
    offset = m.GetNumAtoms()
    mixture = Chem.CombineMols(m, partner)
    reagent = mixture.GetNumAtoms()
    mixture = Chem.CombineMols(mixture, Chem.MolFromSmiles(_INPUTS[key]))
    donor, leaving = offset + c, offset + x
    if key == _ALKYNE:
        p = _Replay(mixture, [a])
        p.proton("Amide removes the terminal alkyne proton to form acetylide and ammonia",
                 a, reagent + 1)
        p.step("Add the alkyl halide: acetylide attacks from behind as halide leaves",
               (a, (a, donor), .35), ((donor, leaving), leaving, -.35))
        _invert(mixture, p.state, donor, leaving)
    else:
        p = _Replay(mixture, [reagent])
        p.step("Dry Grignard attack opens the epoxide from behind to form alkoxide",
               ((donor, leaving), (donor, a), .35), ((a, b), b, -.35))
        _invert(mixture, p.state, a, b)
        _vinyl_geometry(partner, p.state, c, x, offset, a)
        p.proton("Separate aqueous workup: protonate the alkoxide", reagent, b)
    return p


def _mapping(site):
    return {i: (int(i > 2), atom) for i, atom in enumerate(site, 1)}


def _predict(m, partner, key, medium, temperature, notes):
    alkyne = key == _ALKYNE
    allowed = _DRY | {"ammonia", "nh3", "liquidammonia", "liquidnh3"} if alkyne else _DRY
    sites = list(_sites(m, partner, key))
    if not sites or medium not in allowed:
        notes.append("Require one terminal alkyne, sodium amide, then an accessible methyl or primary "
                     "chloride, bromide or iodide. Exclude neopentyl and ambiguous allylic/propargylic halides."
                     if alkyne else "Require a terminal or supported cis-fused epoxide and RMgX in dry ether or THF. "
                     "Exclude protic groups, other electrophiles and ambiguous carbon donors.")
        return []
    cyclic = not alkyne and m.HasSubstructMatch(_FUSED)
    if alkyne:
        notes.append("One equivalent each. The alkyl halide is reserved until after deprotonation. "
                     "Elimination can compete on branched primary substrates; no rate inferred.")
        selectivity = "Acetylide displaces halide at the methyl or primary carbon."
    else:
        if m.HasSubstructMatch(_TBS):
            notes.append("Assume the remote TBS group survives dry addition and brief mild workup. "
                         "Fluoride deprotection requires a separate step.")
        notes.append("Water is reserved for mild workup after dry C–C bond formation. "
                     "MgX+ and hydroxide are formal bookkeeping, not a solution speciation model.")
        selectivity = ("Backside opening places the incoming carbon and OH on opposite ring faces. "
                       "Both sites are secondary; no conformer-based preference assigned." if cyclic else
                       "Backside attack at terminal CH2; the other epoxide carbon retains its C–O bond.")
    rows = {}
    for site in sites:
        p = _flow(m, partner, key, site)
        organic, = [g for g in Chem.GetMolFrags(Chem.RemoveHs(p.state), asMols=True)
                    if any(atom.GetAtomicNum() == 6 for atom in g.GetAtoms())]
        product = Chem.MolToSmiles(organic)
        extras = _inventory(m, partner, key, site)
        if not p.matches(product, extras):
            raise ValueError("Carbon substitution did not recover the complete workup inventory.")
        row = _row(product, _KINDS[key], _NAMES[key], selectivity,
                   "Backside displacement inverts the attacked carbon if stereogenic. "
                   "Other spatial arrangements are retained; CIP labels can change.",
                   {"carbon_substitution": site, "net_inputs": _INPUTS[key], "coproducts": extras})
        row["sites"] = _mapping(site)
        if cyclic:
            row["changes"]["cyclic_epoxide"] = True
        rows.setdefault((product, extras), row)
    if len(rows) > 1 and not cyclic:
        notes.append("Isotopically distinct termini: no preference assigned.")
    return list(rows.values())


def _endpoint(m, partner, row, key):
    """Direct net graph independent of the explicit-hydrogen replay."""
    invalid = None, _KINDS.get(key, ""), "Invalid carbon substitution sites or reagent inventory."
    site = row.changes.get("carbon_substitution")
    if (site not in list(_sites(m, partner, key)) or row.sites != _mapping(site)
            or row.template != _NAMES[key] or row.changes.get("net_inputs") != _INPUTS[key]
            or row.changes.get("coproducts") != _inventory(m, partner, key, site)):
        return invalid
    a, b, c, x = site
    offset = m.GetNumAtoms()
    before = Chem.CombineMols(m, partner)
    graph = Chem.RWMol(before)
    graph.RemoveBond(offset + c, offset + x)
    graph.AddBond(a, offset + c, Chem.BondType.SINGLE)
    if key == _ALKYNE:
        _invert(before, graph, offset + c, offset + x)
        graph.GetAtomWithIdx(a).SetNumExplicitHs(0)
        remove = [offset + x, *(i.GetIdx() for i in m.GetAtomWithIdx(a).GetNeighbors()
                                if i.GetAtomicNum() == 1)]
    else:
        graph.RemoveBond(a, b)
        _invert(before, graph, a, b)
        graph.GetAtomWithIdx(b).SetNumExplicitHs(1)
        _vinyl_geometry(partner, graph, c, x, offset, a)
        remove = [offset + x, *(offset + i.GetIdx() for i in partner.GetAtomWithIdx(x).GetNeighbors()
                                if i.GetIdx() != c)]
    for i in sorted(remove, reverse=True):
        graph.RemoveAtom(i)
    Chem.SanitizeMol(graph)
    Chem.AssignStereochemistry(graph, cleanIt=True, force=True)
    return graph, _KINDS[key], "Checked both carbon skeletons, substitution site and workup inventory."


def _path(m, partner, row, key):
    expected, kind, note = _endpoint(m, partner, row, key)
    if expected is None or row.mechanism != kind or row.products != (Chem.MolToSmiles(expected),):
        raise ValueError("Inconsistent carbon substitution endpoint. " + note)
    p = _flow(m, partner, key, row.changes["carbon_substitution"])
    if not p.matches(row.products[0], row.changes["coproducts"]):
        raise ValueError("Carbon substitution replay did not match the product and coproducts.")
    return p.steps
