"""Bounded polar graph search. Atom indices refer to the H-expanded input."""

from collections import deque

from rdkit import Chem

from ._independent_review import _electron_check
from .electron_flow import _transfer
from ._exam_stereo import _parity, _TAGS


def _start(smiles):
    if (not isinstance(smiles, str) or not smiles or len(smiles) > 2048
            or any(c.isspace() for c in smiles)):
        raise ValueError("Supply one dot-separated SMILES (at most 2048 characters).")
    params = Chem.SmilesParserParams()
    params.removeHs = params.parseName = params.allowCXSMILES = False
    mol = Chem.MolFromSmiles(smiles, params)
    if mol is None or not mol.GetNumAtoms():
        raise ValueError("Invalid input SMILES.")
    mol = Chem.AddHs(mol)
    if mol.GetNumAtoms() > 160:
        raise ValueError("Discovery supports up to 160 atoms including H.")
    maps = [a.GetAtomMapNum() for a in mol.GetAtoms() if a.GetAtomMapNum()]
    if len(set(maps)) != len(maps):
        raise ValueError("Atom maps must be unique.")
    if any(not a.GetAtomicNum() or a.GetNumRadicalElectrons() for a in mol.GetAtoms()):
        raise ValueError("Supply closed-shell species without wildcard atoms.")
    return mol


def _display(mol):
    params = Chem.RemoveHsParameters()
    params.removeMapped = False
    params.showWarnings = False
    return Chem.MolToSmiles(Chem.RemoveHs(mol, params))


def _indexed(mol):
    copy = Chem.Mol(mol)
    for a in copy.GetAtoms():
        a.SetAtomMapNum(a.GetIdx() + 1)
    return Chem.MolToSmiles(copy)


def _carbons(atom):
    return [a for a in atom.GetNeighbors() if a.GetAtomicNum() == 6]


def _hydrogens(atom):
    # One representative for equivalent unlabelled H, all isotope/map classes.
    seen = set()
    for h in atom.GetNeighbors():
        key = h.GetIsotope(), h.GetAtomMapNum()
        if h.GetAtomicNum() == 1 and key not in seen:
            seen.add(key)
            yield h.GetIdx()


def _acyl(atom):
    return any(b.GetBondType() == Chem.BondType.DOUBLE
               and b.GetOtherAtom(atom).GetAtomicNum() == 8 for b in atom.GetBonds())


def _base(atom):
    """Coarse conjugate-acid classes; zero excludes the site altogether."""
    z, q = atom.GetAtomicNum(), atom.GetFormalCharge()
    if atom.GetIsAromatic() or q not in (-1, 0):
        return 0
    if q == -1:
        if z == 7 and atom.GetDegree() == 1:
            middle = atom.GetNeighbors()[0]
            if (middle.GetAtomicNum() == 7 and middle.GetFormalCharge() == 1
                    and middle.GetDegree() == 2 and all(a.GetAtomicNum() == 7 and a.GetFormalCharge() == -1
                                                       for a in middle.GetNeighbors())):
                return 3  # free azide; neither nitro oxygen nor covalently bound azide
        if any(a.GetFormalCharge() > 0 for a in atom.GetNeighbors()):
            return 0  # Internal charge separation, e.g. nitro oxygen.
        if z == 8 and any(_acyl(c) for c in _carbons(atom)):
            return 3
        if z == 6 and any(b.GetBondType() == Chem.BondType.TRIPLE for b in atom.GetBonds()):
            return 5 if any(a.GetAtomicNum() == 7 for a in atom.GetNeighbors()) else 7
        return {6: 8, 7: 8, 8: 6, 16: 5, 9: 2, 17: 1, 35: 1, 53: 1}.get(z, 0)
    if z == 7 and not any(_acyl(c) for c in _carbons(atom)) and atom.GetDegree() == 3:
        return 5
    if z in (8, 16) and atom.GetDegree() in (1, 2):
        return 2
    return 0


def _acids(mol):
    for atom in mol.GetAtoms():
        z, q, i = atom.GetAtomicNum(), atom.GetFormalCharge(), atom.GetIdx()
        if z == 1 and q == 1 and not atom.GetDegree():
            yield i, None, 0
            continue
        if atom.GetIsAromatic() or q < 0:
            continue
        if z in (17, 35, 53) and not q:
            level = 1
        elif z in (8, 16) and q == 1:
            level = 1
        elif z == 7 and q == 1:
            # An N-protonated amide can lose H to another amine after
            # tetrahedral collapse. Ordinary ammonium exchange stays excluded.
            level = 1 if any(_acyl(c) for c in _carbons(atom)) else 5
        elif z in (8, 16) and not q:
            level = 3 if any(_acyl(c) for c in _carbons(atom)) else (5 if z == 16 else 6)
        elif z == 6 and not q and any(b.GetBondType() == Chem.BondType.TRIPLE
                                      and b.GetOtherAtom(atom).GetAtomicNum() == 6
                                      for b in atom.GetBonds()):
            level = 7
        else:
            continue
        for h in _hydrogens(atom):
            yield h, i, level


def _saturated(atom):
    return (atom.GetAtomicNum() == 6 and atom.GetDegree() == 4
            and not atom.GetFormalCharge() and not atom.GetIsAromatic())


def _resonance_neighbor(c):
    return any(
        a.GetIsAromatic() or any(b.GetOtherAtom(a).GetIdx() != c.GetIdx()
                                 and b.GetBondType() == Chem.BondType.DOUBLE
                                 and b.GetOtherAtom(a).GetAtomicNum() == 6
                                 for b in a.GetBonds()) for a in _carbons(c))


def _stable_site(c):
    return len(_carbons(c)) >= 2 or _resonance_neighbor(c)


def _shifts(c):
    i = c.GetIdx()
    if _resonance_neighbor(c):
        return
    for donor in _carbons(c):
        if not _saturated(donor):
            continue
        j = donor.GetIdx()
        if donor.IsInRing() or c.IsInRing():
            rings = c.GetOwningMol().GetRingInfo().AtomRings()
            # Allow donation from a ring CH to an external cation. The
            # migrating group filter below still forbids moving ring bonds.
            if len(rings) != 1 or len(rings[0]) not in (5, 6) or j not in rings[0]:
                continue
        conjugated = _resonance_neighbor(donor)
        for group in donor.GetNeighbors():
            k = group.GetIdx()
            if k == i or group.GetChiralTag() != Chem.ChiralType.CHI_UNSPECIFIED:
                continue
            if group.GetAtomicNum() == 1:
                kind = "hydride shift"
            elif _saturated(group) and not group.IsInRing():
                kind = "alkyl shift"
            else:
                continue
            degree = len(_carbons(donor)) - int(kind == "alkyl shift")
            if degree > len(_carbons(c)) or (conjugated and degree >= len(_carbons(c))):
                yield kind, [((j, k), (i, k))]


def _chair_allowed(mol, alpha, beta, x, h):
    from .chmc42 import _ring_face

    for ring in mol.GetRingInfo().AtomRings():
        if len(ring) != 6 or alpha not in ring or beta not in ring or x in ring:
            continue
        if not all(_saturated(mol.GetAtomWithIdx(i)) and mol.GetRingInfo().NumAtomRings(i) == 1
                   for i in ring):
            continue
        face = _ring_face(mol, ring, alpha, x)
        if face is None:
            continue
        hydrogens = [a for a in mol.GetAtomWithIdx(beta).GetNeighbors() if a.GetAtomicNum() == 1]
        if len(hydrogens) == 2 and not any(a.GetIsotope() or a.GetAtomMapNum() for a in hydrogens):
            return True
        return _ring_face(mol, ring, beta, h) == -face
    return False


def _anti_geometry(mol, out, moves):
    (_, h), (beta, alpha) = moves[1]
    leaving = moves[2][1]
    bond = out.GetBondBetweenAtoms(beta, alpha)
    if bond.IsInRing():
        if not _chair_allowed(mol, alpha, beta, leaving, h):
            raise ValueError("No supported trans-diaxial pair.")
        return
    refs, signs = [], []
    for i in (bond.GetBeginAtomIdx(), bond.GetEndAtomIdx()):
        atom = mol.GetAtomWithIdx(i)
        if atom.GetChiralTag() not in _TAGS:
            return
        other = bond.GetOtherAtomIdx(i)
        ref = next(a.GetIdx() for a in out.GetAtomWithIdx(i).GetNeighbors() if a.GetIdx() != other)
        refs.append(ref)
        signs.append(_parity(atom, other, h if i == beta else leaving, ref))
    bond.SetStereoAtoms(*refs)
    bond.SetStereo(Chem.BondStereo.STEREOCIS if signs[0] == signs[1] else Chem.BondStereo.STEREOTRANS)


_sulfonate = Chem.MolFromSmarts("[CX4]-[O;X2;+0]-[S](=O)(=O)-[#6]")


def _moves(mol):
    from ._acyl_discovery import _acyl_moves
    from ._tethered import _tethered_moves
    yield from _tethered_moves(mol)
    yield from _acyl_moves(mol)
    frag = {i: f for f, ids in enumerate(Chem.GetMolFrags(mol)) for i in ids}
    bases = [(a.GetIdx(), s) for a in mol.GetAtoms() if (s := _base(a))]
    acids = list(_acids(mol))
    sulfonates = {(a, o) for a, o, *_ in mol.GetSubstructMatches(_sulfonate)}
    for h, owner, level in acids:
        release = [] if owner is None else [((owner, h), owner)]
        for n, strength in bases:
            # Water can protonate a newly formed alkoxide. Keep exchange
            # explicit: the mixture must actually contain a water molecule.
            water = (level == 6 and strength == 6
                     and all(a.GetAtomicNum() == 1 for a in mol.GetAtomWithIdx(owner).GetNeighbors()))
            if frag[n] != frag[h] and (strength > level or water):
                yield "proton transfer", [(n, (n, h)), *release]

    for c in mol.GetAtoms():
        if c.GetAtomicNum() != 6 or c.GetIsAromatic():
            continue
        i = c.GetIdx()
        donors = [(n, s) for n, s in bases if frag[n] != frag[i]]
        cation = c.GetFormalCharge() == 1 and c.GetDegree() == 3
        if cation:
            yield from _shifts(c)
            for n, _ in donors:
                yield "cation capture", [(n, (n, i))]
        elif c.GetFormalCharge():
            continue
        for bond in c.GetBonds():
            if bond.GetBondType() != Chem.BondType.DOUBLE:
                continue
            other = bond.GetOtherAtom(c)
            j = other.GetIdx()
            if (other.GetAtomicNum() == 8 and other.GetFormalCharge() in (0, 1)
                    and c.GetDegree() == 3 and not cation
                    and all(a.GetIdx() == j or a.GetAtomicNum() in (1, 6, 17, 35)
                            for a in c.GetNeighbors())):
                for n, s in donors:
                    acyl = any(a.GetAtomicNum() in (17, 35) for a in c.GetNeighbors())
                    donor = mol.GetAtomWithIdx(n)
                    protic = donor.GetAtomicNum() in (8, 16) and next(_hydrogens(donor), None) is not None
                    if s >= 5 or (other.GetFormalCharge() and s >= 2) or (acyl and protic):
                        yield "carbonyl addition", [(n, (n, i)), ((i, j), j)]
            if (other.GetAtomicNum() == 6 and other.GetDegree() == c.GetDegree() == 3
                    and not other.GetFormalCharge() and not cation
                    and (_stable_site(other) or len(_carbons(c)) == len(_carbons(other)) == 1)):
                for h, owner, level in acids:
                    if level <= 1 and frag[h] != frag[i]:
                        release = [] if owner is None else [((owner, h), owner)]
                        yield "alkene protonation", [((i, j), (i, h)), *release]

        if not (_saturated(c) or cation):
            continue
        # The tetrahedral adduct can expel a halide as its carbonyl reforms.
        oxyanions = [a.GetIdx() for a in c.GetNeighbors()
                     if a.GetAtomicNum() == 8 and a.GetFormalCharge() == -1]
        if not cation and oxyanions:
            for a in c.GetNeighbors():
                if a.GetAtomicNum() in (17, 35, 53) and not a.GetFormalCharge():
                    for o in oxyanions:
                        yield "carbonyl reformation", [(o, (o, i)), ((i, a.GetIdx()), a.GetIdx())]
            continue
        if not cation and c.IsInRingSize(3) and len(_carbons(c)) < 3:
            for oxygen in c.GetNeighbors():
                x = oxygen.GetIdx()
                if (oxygen.GetAtomicNum() == 8 and not oxygen.GetFormalCharge()
                        and oxygen.GetDegree() == 2 and mol.GetBondBetweenAtoms(i, x).IsInRingSize(3)
                        and all(_saturated(a) for a in oxygen.GetNeighbors())):
                    for n, strength in donors:
                        if strength >= 5 and mol.GetAtomWithIdx(n).GetFormalCharge() == -1:
                            yield "epoxide opening", [(n, (n, i)), ((i, x), x)]
        leaving = [a.GetIdx() for a in c.GetNeighbors()
                   if (i, a.GetIdx()) in sulfonates
                   or (a.GetAtomicNum() in (17, 35, 53) and not a.GetFormalCharge())
                   or (a.GetAtomicNum() == 8 and a.GetFormalCharge() == 1
                       and sum(n.GetAtomicNum() == 1 for n in a.GetNeighbors()) == 2)]
        for x in ([None] if cation else leaving):
            loss = [] if cation else [((i, x), x)]
            # Exclude bridgeheads and small rings; a tertiary center in an
            # isolated six-membered ring can flatten after loss of water.
            cyclic_water = (not cation and c.IsInRingSize(6) and len(_carbons(c)) == 3
                            and mol.GetAtomWithIdx(x).GetAtomicNum() == 8
                            and mol.GetAtomWithIdx(x).GetFormalCharge() == 1
                            and mol.GetRingInfo().NumAtomRings(i) == 1)
            if not cation and _stable_site(c) and (not c.IsInRing() or cyclic_water):
                yield "ionization", loss
            from ._site_reasoning import _displacement_site
            degree, _, crowded, tight = _displacement_site(c)
            for n, s in donors:
                donor = mol.GetAtomWithIdx(n)
                bulky = donor.GetAtomicNum() == 8 and any(len(_carbons(a)) == 3 for a in _carbons(donor))
                if (not cation and degree < 3 and (s >= 5 or s in (1, 3))
                        and not (bulky and degree >= 2) and not crowded and not tight):
                    yield "substitution", [(n, (n, i)), *loss]
                if (cation and c.IsInRing()) or s < (2 if cation else 6):
                    continue
                for beta in _carbons(c):
                    if not _saturated(beta) or beta.IsInRing() != c.IsInRing():
                        continue
                    j = beta.GetIdx()
                    for h in _hydrogens(beta):
                        if c.IsInRing() and not _chair_allowed(mol, i, j, x, h):
                            continue
                        yield ("E1" if cation else "E2"), [
                            (n, (n, h)), ((j, h), (j, i)), *loss]


def _apply(mol, kind, moves):
    out = _transfer(mol, moves)
    touched = {i for move in moves for point in move
               for i in (point if isinstance(point, tuple) else (point,))}
    for i in touched:
        atom = out.GetAtomWithIdx(i)
        if atom.GetTotalNumHs():
            raise ValueError("Unexpected implicit hydrogen.")
        if kind in ("substitution", "epoxide opening", "intramolecular substitution") and i == moves[0][1][1]:
            # Incoming ligand is appended. Correct for its permutation from
            # the old ligand's slot before applying spatial inversion.
            neighbors = [a.GetIdx() for a in mol.GetAtomWithIdx(i).GetNeighbors()]
            slot = neighbors.index(moves[1][1])
            if (len(neighbors) - slot) % 2:
                atom.InvertChirality()
        else:
            atom.SetChiralTag(Chem.ChiralType.CHI_UNSPECIFIED)
    for bond in out.GetBonds():
        if bond.GetBondType() != Chem.BondType.DOUBLE:
            bond.SetStereo(Chem.BondStereo.STEREONONE)
        if bond.GetBondDir() in (Chem.BondDir.ENDUPRIGHT, Chem.BondDir.ENDDOWNRIGHT):
            bond.SetBondDir(Chem.BondDir.NONE)
    if kind == "E2":
        _anti_geometry(mol, out, moves)
    Chem.SetDoubleBondNeighborDirections(out)
    Chem.AssignStereochemistry(out, cleanIt=True, force=True)
    if _electron_check(mol, [(a, b, "") for a, b in moves], out) != "pass":
        raise ValueError("Electron ledger mismatch.")
    return out


def _step(mol, kind, moves):
    out = _apply(mol, kind, moves)
    transfers = [{"source": list(a) if isinstance(a, tuple) else a,
                  "target": list(b) if isinstance(b, tuple) else b, "electrons": 2}
                 for a, b in moves]
    return out, {"kind": kind, "before": _display(mol), "after": _display(out),
                 "indexed_before": _indexed(mol), "indexed_after": _indexed(out),
                 "transfers": transfers}


def _read_moves(step, size):
    def point(p):
        if type(p) is int and 0 <= p < size:
            return p
        if (isinstance(p, list) and len(p) == 2 and p[0] != p[1]
                and all(type(i) is int and 0 <= i < size for i in p)):
            return tuple(p)
        raise ValueError("Invalid arrow endpoint.")

    transfers = step["transfers"]
    if not 1 <= len(transfers) <= 3 or any(t["electrons"] != 2 for t in transfers):
        raise ValueError("Expected one to three pair transfers.")
    return [(point(t["source"]), point(t["target"])) for t in transfers]


def _audit_step(step):
    """Check a standalone pair ledger from indexed snapshots, without graph edits."""
    def ordered(text):
        mol = _start(text)
        ids = {a.GetAtomMapNum(): a.GetIdx() for a in mol.GetAtoms()}
        return Chem.RenumberAtoms(mol, [ids[i + 1] for i in range(mol.GetNumAtoms())])

    try:
        before, after = ordered(step["indexed_before"]), ordered(step["indexed_after"])
        moves = _read_moves(step, before.GetNumAtoms())
        return _electron_check(before, [(a, b, "") for a, b in moves], after) == "pass"
    except (KeyError, TypeError, ValueError, RuntimeError):
        return False


def _replay(smiles, steps):
    """Replay a JSON history without searching. Return final SMILES or raise ValueError."""
    mol = _start(smiles)
    for step in steps:
        try:
            moves = _read_moves(step, mol.GetNumAtoms())
            mol, expected = _step(mol, step["kind"], moves)
            from ._path_review import _exam_step
            _exam_step(expected)
        except (KeyError, TypeError, IndexError, RuntimeError) as error:
            raise ValueError("Invalid step.") from error
        if step != expected:
            raise ValueError("Replay disagrees with recorded step.")
    return _display(mol)


def _discover(smiles, max_steps=2, max_states=60):
    """One shortest history per distinct whole-mixture state, including intermediates."""
    if type(max_steps) is not int or not 1 <= max_steps <= 6:
        raise ValueError("max_steps must be an integer from 1 to 6.")
    if type(max_states) is not int or not 1 <= max_states <= 500:
        raise ValueError("max_states must be an integer from 1 to 500.")
    start = _start(smiles)
    seen = {_display(start)}
    queue = deque([(start, [])])
    paths = []
    attempts = 0
    stop = None
    while queue and not stop:
        mol, steps = queue.popleft()
        for kind, moves in _moves(mol):
            if attempts >= 20 * max_states or len(seen) >= max_states:
                stop = "max_states" if len(seen) >= max_states else "attempt limit"
                break
            attempts += 1
            try:
                out, step = _step(mol, kind, moves)
            except ValueError:
                continue
            product = step["after"]
            if product in seen:
                continue
            seen.add(product)
            history = [*steps, step]
            paths.append({"smiles": product, "steps": history})
            if len(history) < max_steps:
                queue.append((out, history))
    return {"input": smiles, "initial": _display(start), "paths": paths,
            "max_steps": max_steps, "max_states": max_states, "states": len(seen),
            "attempts": attempts, "truncated": bool(stop), "stop_reason": stop,
            "limits": ["Unranked polar hypotheses; intermediates included.",
                       "No new face prediction. Anti E2 geometry requires assigned centers. "
                       "Chair alignment assumes ring flipping; verify access in Approach.",
                       "Only one shortest path per mixture within the search depth."]}
