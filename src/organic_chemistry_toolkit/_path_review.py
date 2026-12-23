"""Independent checks on complete mixtures and optional local example-based ranking."""

from collections import Counter

from rdkit import Chem, DataStructs
from rdkit.Chem import rdFingerprintGenerator

from ._discovery import _discover, _replay, _start
from ._reaction_view import _parse


def _ledger(text):
    params = Chem.SmilesParserParams()
    params.removeHs = False
    mol = Chem.MolFromSmiles(text, params)
    if mol is None:
        raise ValueError("Invalid indexed structure.")
    atoms = {a.GetAtomMapNum()-1: a for a in mol.GetAtoms()}
    if set(atoms) != set(range(mol.GetNumAtoms())):
        raise ValueError("Each atom needs a unique consecutive index.")
    identity = {i: (a.GetAtomicNum(), a.GetIsotope()) for i, a in atoms.items()}
    bonds = Counter()
    for b in mol.GetBonds():
        key = tuple(sorted(a.GetAtomMapNum()-1 for a in (b.GetBeginAtom(), b.GetEndAtom())))
        bonds[key] = b.GetBondTypeAsDouble()
    return identity, bonds, {i: a.GetFormalCharge() for i, a in atoms.items()}, atoms


def _orientation(atom, replace=None):
    # Compare relative spatial parity in the same ligand slots, irrespective of CIP.
    tag = atom.GetChiralTag()
    if tag not in (Chem.ChiralType.CHI_TETRAHEDRAL_CW, Chem.ChiralType.CHI_TETRAHEDRAL_CCW):
        return None
    seq = [a.GetAtomMapNum()-1 for a in atom.GetNeighbors()]
    if replace:
        seq = [replace.get(i, i) for i in seq]
    inversions = sum(x > y for j, y in enumerate(seq) for x in seq[:j])
    return (inversions + int(tag == Chem.ChiralType.CHI_TETRAHEDRAL_CW)) % 2


def _exam_step(step):
    ids, bonds, charge, atoms = _ledger(step["indexed_before"])
    new_ids, final, new_charge, after = _ledger(step["indexed_after"])
    if ids != new_ids or sum(charge.values()) != sum(new_charge.values()):
        raise ValueError("Atom, isotope or charge imbalance.")
    changes = Counter()
    for arrow in step["transfers"]:
        if arrow["electrons"] != 2:
            raise ValueError("Expected electron pairs.")
        for end, sign in (("source", -1), ("target", 1)):
            p = arrow[end]
            # A bond allocates one electron to each end; a lone pair allocates both locally.
            if isinstance(p, list):
                changes[tuple(sorted(p))] += sign
                for i in p:
                    charge[i] -= sign
            else:
                charge[p] -= 2*sign
    bonds.update(changes)
    if charge != new_charge or any(bonds[k] != final[k] for k in bonds.keys() | final.keys()):
        raise ValueError("Arrows disagree with formal charges or bond changes.")
    # Read the net edit independently of arrow order. Count order changes on
    # existing multiple bonds separately from bond formation and cleavage.
    fragments = Counter()
    for (i, j), delta in changes.items():
        if not delta:
            continue
        z = {ids[i][0], ids[j][0]}
        if delta > 0:
            edit = "pi+" if final[i, j] > 1 else "H+" if 1 in z else "join"
        else:
            edit = "pi-" if final[i, j] else "H-" if 1 in z else "break"
        fragments[edit] += 1
    if tuple(sorted(fragments.elements())) not in _signatures.get(step["kind"], ()):
        raise ValueError("Mechanism label disagrees with bond edits.")
    if step["kind"] in ("carbonyl addition", "carbonyl reformation"):
        from ._acyl_discovery import _review_acyl
        _review_acyl(atoms, step["kind"], *step["transfers"])
    inversion = "not tested"
    if step["kind"] == "proton transfer" and not any(
            type(t["source"]) is int and isinstance(t["target"], list)
            and t["source"] in t["target"] and any(ids[i][0] == 1 for i in t["target"])
            for t in step["transfers"]):
        raise ValueError("Proton transfer requires an accepting lone pair, not a migrating bond.")
    if step["kind"] in ("hydride shift", "alkyl shift"):
        # Migration moves a bond pair to the adjacent cation, whereas
        # substitution and proton transfer use a separate donor pair.
        if len(step["transfers"]) != 1:
            raise ValueError("A 1,2 shift requires a single migrating bond pair.")
        arrow, = step["transfers"]
        source, target = set(arrow["source"]), set(arrow["target"])
        if len(source & target) != 1:
            raise ValueError("A shift must transfer the same migrating atom.")
        group, = source & target
        donor, = source - target
        acceptor, = target - source
        if (ids[group][0] != (1 if step["kind"] == "hydride shift" else 6)
                or ids[donor][0] != 6 or ids[acceptor][0] != 6
                or atoms[acceptor].GetFormalCharge() != 1 or atoms[donor].GetFormalCharge()
                or new_charge[donor] != 1 or new_charge[acceptor]
                or final[tuple(sorted((donor, acceptor)))] != 1):
            raise ValueError("A 1,2 shift needs a neutral donor adjacent to the carbon cation.")
    if step["kind"] in ("substitution", "epoxide opening", "intramolecular substitution"):
        first, second = step["transfers"]
        donor, center = first["target"]
        departing = second["target"]
        atom = atoms[center]
        leaving = atoms[departing]
        bond = atom.GetOwningMol().GetBondBetweenAtoms(atom.GetIdx(), leaving.GetIdx())
        opens_epoxide = (atom.GetAtomicNum() == 6 and leaving.GetAtomicNum() == 8 and bond is not None
                         and bond.IsInRingSize(3) and leaving.GetDegree() == 2
                         and all(n.GetAtomicNum() == 6 for n in leaving.GetNeighbors()))
        if opens_epoxide != (step["kind"] == "epoxide opening"):
            raise ValueError("Mechanism label disagrees with epoxide topology.")
        if step["kind"] == "intramolecular substitution":
            from ._tethered import _review_closure
            _review_closure(atoms, after, first, second)
        elif step["kind"] == "substitution":
            product = after[center].GetOwningMol()
            join = product.GetBondBetweenAtoms(after[center].GetIdx(), after[donor].GetIdx())
            if join is None or join.IsInRing():
                raise ValueError("Expected an intermolecular substitution.")
        old = _orientation(atoms[center])
        if old is not None:
            if _orientation(after[center], {donor: departing}) != 1-old:
                raise ValueError("No spatial inversion at the substitution center.")
            inversion = "inverted"
    return dict(inversion=inversion, carbon_edits=[
        [i, j, n] for (i, j), n in changes.items() if n and ids[i][0] == ids[j][0] == 6])


_signatures = {
    "proton transfer": [("H+", "H-"), ("H+",)],
    "hydride shift": [("H+", "H-")],
    "alkyl shift": [("break", "join")],
    "ionization": [("break",)],
    "cation capture": [("join",)],
    "substitution": [("break", "join")],
    "intramolecular substitution": [("break", "join")],
    "epoxide opening": [("break", "join")],
    "carbonyl reformation": [("break", "pi+")],
    "carbonyl addition": [("join", "pi-")],
    "alkene protonation": [("H+", "H-", "pi-"), ("H+", "pi-")],
    "E1": [("H+", "H-", "pi+")],
    "E2": [("H+", "H-", "break", "pi+")],
}


def _centers(step):
    return sorted({i for t in step["transfers"] for p in (t["source"], t["target"])
                   for i in (p if isinstance(p, list) else [p])})


_fingerprints = rdFingerprintGenerator.GetMorganGenerator(radius=2, includeChirality=True)


def _key(m, stereo=True):
    m = Chem.Mol(m)
    for a in m.GetAtoms():
        a.SetAtomMapNum(0)
    if not stereo:
        Chem.RemoveStereochemistry(m)
    return Chem.MolToSmiles(Chem.RemoveHs(m))


def _training(text, query):
    """Learn only from labeled examples; do not execute arbitrary serialized models."""
    target = _fingerprints.GetFingerprint(query)
    samples = []
    if len(text) > 12000 or len(text.splitlines()) > 100:
        raise ValueError("Use up to 100 training rows, 12000 characters total.")
    for row in text.splitlines():
        if not row.strip():
            continue
        fields = row.split("|")
        if len(fields) != 3 or fields[2].strip() not in ("+", "-"):
            raise ValueError("Training rows: mixture SMILES | first move | + or -")
        raw, kind, label = map(str.strip, fields)
        m = _start(raw)
        if _key(m, False) == _key(query, False):
            raise ValueError("Leave the query connectivity out of training.")
        similarity = DataStructs.TanimotoSimilarity(target, _fingerprints.GetFingerprint(m))
        analogues = _discover(raw, 1, 60)
        local = []
        for analogue in analogues["paths"]:
            step = analogue["steps"][0]
            if step["kind"] == kind:
                _exam_step(step)
                local.append(_fingerprints.GetFingerprint(m, fromAtoms=_centers(step)))
        if len(local) != 1 or analogues["truncated"]:
            raise ValueError(f"Use an analogue with exactly one checked {kind} move.")
        samples.append((kind, similarity, local[0], 1 if label == "+" else -1))
    return samples


def _review_search(smiles, depth, states, examples="", expected=""):
    data = _discover(smiles, depth, states)
    query = _start(smiles)
    samples = _training(examples, query) if examples.strip() else []
    key = _parse(expected, "expected component") if expected.strip() else None
    if key is not None and len(Chem.GetMolFrags(key)) != 1:
        raise ValueError("Compare one expected component at a time.")
    accepted, rejected = [], []
    for path in data["paths"]:
        steps = path["steps"]
        try:
            checks = [_exam_step(s) for s in steps]
            if _replay(smiles, steps) != path["smiles"]:
                raise ValueError("Endpoint replay failed.")
        except (ValueError, KeyError, IndexError, TypeError) as exc:
            rejected.append(dict(smiles=path["smiles"], reason=str(exc)))
            continue
        path["checks"] = checks
        first = steps[0]
        path["centers"] = _centers(first)
        path["moves"] = " → ".join(s["kind"] for s in steps)
        if samples:
            local = _fingerprints.GetFingerprint(query, fromAtoms=path["centers"])
            neighbors = sorted(((sim * DataStructs.TanimotoSimilarity(local, ref), y)
                                for kind, sim, ref, y in samples if kind == first["kind"] and sim),
                               key=lambda x: -x[0])
            nearest = neighbors[:5]
            nearest.extend(x for x in neighbors[5:] if x[0] == neighbors[4][0])
            path["neighbors"] = len(nearest)
            path["vote"] = round(sum(s*y for s, y in nearest)/max(1, len(nearest)), 4)
        if key is not None:
            components = Chem.GetMolFrags(_parse(path["smiles"], "endpoint"), asMols=True)
            path["key"] = ("exact" if any(_key(m) == _key(key) for m in components)
                           else "connectivity only" if any(_key(m, False) == _key(key, False) for m in components)
                           else "absent")
        accepted.append(path)
    if samples:
        accepted.sort(key=lambda p: -p["vote"])
    data.update(paths=accepted, rejected=rejected, training_rows=len(samples), expected=expected)
    return data
