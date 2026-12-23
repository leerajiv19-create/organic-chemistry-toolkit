"""CPU-only, product-side bond priorities. No proposal is accepted by this model."""
from functools import lru_cache
from importlib.resources import files
from io import BytesIO

import numpy as np
from rdkit import Chem


@lru_cache(maxsize=1)
def _weights():
    payload = files(__package__).joinpath("bond_ranker.npz").read_bytes()
    with np.load(BytesIO(payload), allow_pickle=False) as archive:
        return dict(archive)


def _encode(mol, weights):
    # Preserve the frozen Phase 1 atom feature order. No mapping numbers,
    # stock information or labels from the reference synthesis are inputs.
    features = []
    for atom in mol.GetAtoms():
        cip = atom.GetProp("_CIPCode") if atom.HasProp("_CIPCode") else ""
        features.append([
            *(atom.GetAtomicNum() == z for z in (5, 6, 7, 8, 9, 14, 15, 16, 17, 35, 53)),
            *(atom.GetDegree() == d for d in range(5)),
            *(atom.GetTotalNumHs() == h for h in range(4)),
            *(atom.GetFormalCharge() == c for c in (-1, 0, 1)),
            atom.GetIsAromatic(), atom.IsInRing(), atom.IsInRingSize(3), cip == "R", cip == "S",
            *(sum(e.GetBondTypeAsDouble() == n for e in atom.GetBonds()) for n in (2, 3)),
        ])
    x = np.asarray(features, np.float32)
    adj = Chem.GetAdjacencyMatrix(mol, useBO=True).astype(np.float32)
    h = _relu(x, weights, "start")
    for i in range(4):
        context = np.broadcast_to(h.mean(axis=0), h.shape)
        h += _relu(np.concatenate((h, adj @ h / 2, context), axis=1), weights, f"layers.{i}")
    atoms = np.concatenate((h, x), axis=1)
    pairs, kinds = [], []
    for e in mol.GetBonds():
        pairs.append(sorted((e.GetBeginAtomIdx(), e.GetEndAtomIdx())))
        kinds.append([e.GetBondTypeAsDouble() == n for n in (1, 2, 3, 1.5)] +
                     [e.IsInRing(), e.GetIsConjugated(), e.IsInRingSize(5), e.IsInRingSize(6)])
    return atoms, np.asarray(pairs, dtype=np.int64).reshape(-1, 2), np.asarray(kinds, np.float32).reshape(-1, 8)


def _linear(x, weights, name):
    return np.einsum("ij,kj->ik", x, weights[name+".weight"]) + weights[name+".bias"]


def _relu(x, weights, name):
    return np.maximum(_linear(x, weights, name), 0)


def _forward(weights, atoms, pairs, kinds):
    h = _relu(atoms, weights, "node")
    a, b = h[pairs[:, 0]], h[pairs[:, 1]]
    z = np.concatenate((a+b, abs(a-b), kinds), axis=-1)
    for layer in ("mix", "hidden"):
        z = _relu(z, weights, layer)
    return _linear(z, weights, "end").ravel()


@lru_cache(maxsize=512)
def _scores(product):
    mol = Chem.MolFromSmiles(product)
    if not mol.GetNumBonds() or mol.GetNumAtoms() > 72:
        return {}
    for atom in mol.GetAtoms():
        atom.SetAtomMapNum(0)
    Chem.AssignStereochemistry(mol, cleanIt=True, force=True)
    weights = _weights()
    atoms, pairs, types = _encode(mol, weights)
    return dict(zip(map(tuple, pairs), map(float, _forward(weights, atoms, pairs, types))))


def _bonus(step):
    """Bound the influence of the strongest mapped edit, including order changes."""
    pairs = step.get("product_bond_edits")
    if not pairs or step["check"] != "exact_match":
        return 0.
    scores = _scores(step["forward_product"])
    if not scores:
        return 0.
    best = max((scores[p] for p in pairs if p in scores), default=0.)
    return max(-1., min(1., best / 3))
