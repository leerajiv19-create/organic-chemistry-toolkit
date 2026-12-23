"""Offline queue hints. No training dependencies, chemical decisions or model pickles."""

from collections import Counter
from functools import lru_cache
from importlib.resources import files
import json

from rdkit import Chem, DataStructs
from rdkit.Chem import rdFingerprintGenerator


_MORGAN = rdFingerprintGenerator.GetMorganGenerator(radius=2, includeChirality=True)
_FEATURES = ("similarity", "shared", "lost", "gained", "carbons", "oxygen", "nitrogen",
             "halogens", "heavy", "unsaturation")


@lru_cache(maxsize=4096)
def _describe(smiles):
    mol = Chem.MolFromSmiles(smiles)
    counts = Counter(a.GetAtomicNum() for a in mol.GetAtoms())
    fp = _MORGAN.GetSparseCountFingerprint(mol)
    return fp, fp.GetTotalVal(), (counts[6], counts[8], counts[7],
                                  sum(counts[z] for z in (9, 17, 35, 53)),
                                  mol.GetNumHeavyAtoms(),
                                  sum(b.GetBondTypeAsDouble() - 1 for b in mol.GetBonds()))


def _features(start, end):
    a, na, left = _describe(start)
    b, nb, right = _describe(end)
    similarity = DataStructs.TanimotoSimilarity(a, b)
    shared = round(similarity * (na + nb) / (1 + similarity))
    return (similarity, shared, na - shared, nb - shared,
            *(y - x for x, y in zip(left, right)))


@lru_cache(maxsize=1)
def _model():
    data = json.loads(files(__package__).joinpath("route_ranker.json").read_bytes())
    if data["features"] != list(_FEATURES) or data["version"] != 1:
        raise ValueError("Incompatible route ranker. Use search='guided'.")
    return data


def _predict(model, row):
    score = model["base"]
    for tree in model["trees"]:
        node = tree
        while isinstance(node, list):
            column, threshold, left, right = node
            node = left if row[column] <= threshold else right
        score += node
    return score


def _stock_hint(stock):
    """Score a leaf against its closest fingerprint, never treating it as supplied."""
    feeds = sorted(stock)
    fingerprints = [_describe(s)[0] for s in feeds]
    model = _model()

    @lru_cache(None)
    def hint(leaf):
        sims = DataStructs.BulkTanimotoSimilarity(_describe(leaf)[0], fingerprints)
        best = max(sims)
        if not best:
            return 0
        estimate = _predict(model, _features(feeds[sims.index(best)], leaf))
        return max(-1.5, min(1.5, estimate - model["base"]))

    return hint
