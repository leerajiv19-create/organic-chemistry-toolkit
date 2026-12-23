"""Fit a small CPU-only model from synthetic paths; no external data access."""
from collections import Counter
from hashlib import sha256
import json
from pathlib import Path
import sys

from rdkit import Chem, rdBase
from rdkit.Chem.rdMolDescriptors import CalcNumRings
import sklearn
from sklearn.ensemble import GradientBoostingRegressor

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))
import organic_chemistry_toolkit as octk
from organic_chemistry_toolkit._route_ranker import _FEATURES, _features, _predict


# Each edge is admitted only when the named template actually produces
# the intended structure. These are model witnesses, not experimental data.
EDGES = (
    ("CO", "PCC primary alcohol oxidation", "C=O"),
    ("CO", "Jones primary alcohol oxidation", "C(=O)O"),
    ("CO", "alcohol to chloride", "CCl"),
    ("CO", "PBr3 alcohol substitution", "CBr"),
    ("CCl", "halide to alcohol", "CO"),
    ("CBr", "halide to alcohol", "CO"),
    ("CCl", "halide to nitrile", "CC#N"),
    ("CBr", "halide to nitrile", "CC#N"),
    ("CC#N", "nitrile hydrolysis", "CC(=O)O"),
    ("CC#N", "LiAlH4 nitrile reduction", "CCN"),
    ("CC#N", "DIBAL-H nitrile reduction", "CC=O"),
    ("C=O", "NaBH4 aldehyde reduction", "CO"),
    ("C=O", "aldehyde to carboxylic acid", "C(=O)O"),
    ("C(=O)O", "carboxylic acid reduction", "CO"),
    ("C(=O)O", "acid chloride formation", "C(=O)Cl"),
    ("C(=O)O", "esterification", "C(=O)OC", "CO"),
    ("C(=O)O", "esterification", "C(=O)OCC", "CCO"),
    ("C(=O)OC", "ester hydrolysis", "C(=O)O"),
    ("C(=O)OCC", "LiAlH4 ester reduction", "CO"),
    ("C=C", "alkene hydrogenation", "CC"),
    ("C=C", "terminal alkene hydroboration", "CCO"),
    ("C=C", "alkene hydration", "C(O)C"),
    ("C=C", "anti-Markovnikov HBr addition", "CCBr"),
    ("C(O)C", "PCC secondary alcohol oxidation", "C(=O)C"),
    ("C(=O)C", "NaBH4 ketone reduction", "C(O)C"),
    ("C#C", "alkyne partial hydrogenation", "C=C"),
    ("C#C", "terminal alkyne hydration", "C(=O)C"),
    ("C#C", "terminal alkyne hydroboration", "CC=O"),
    ("CCO", "PCC primary alcohol oxidation", "CC=O"),
    ("CC=O", "NaBH4 aldehyde reduction", "CCO"),
    ("CC=O", "aldehyde to carboxylic acid", "CC(=O)O"),
    ("CC(=O)O", "carboxylic acid reduction", "CCO"),
    ("CCO", "PBr3 alcohol substitution", "CCBr"),
    ("CCBr", "halide to alcohol", "CCO"),
)


STEMS = ("C", "CC", "CCC", "CCCC", "CCCCC", "CC(C)", "CCC(C)", "CC(C)C",
         "CC(C)CC", "COCC", "CCOCC", "FCC", "FC(F)CC", "C[C@H](F)C", "C[C@@H](F)C")
RING_STEMS = ("C1CC1", "C1CCC1", "C1CCCC1", "C1CCCCC1", "C1CCCCCC1",
              "C1CC1C", "C1CCC1C", "C1CCCC1C", "C1CCCCC1C",
              "O1CCC1", "O1CCCC1", "O1CCCCC1", "C1COCC1", "C1COCCC1",
              "CC1CCC1", "CC1CCCC1", "CC1CCCCC1", "FC1CCCC1", "FC1CCCCC1",
              "C1CC2CCC1C2", "C1CCC2CCCCC2C1")


def examples(rings=False, *, stems=None):
    graph = {}
    if stems is None:
        stems = STEMS + (RING_STEMS if rings else ())
    for stem in stems:
        for source, reaction, product, *partner in EDGES:
            start, end = map(Chem.CanonSmiles, (stem + source, stem + product))
            report = octk.reaction_outcomes(start, reaction, *partner)
            if not (report["blocked"] or report["hit_match_cap"] or report["invalid_outcomes"]):
                if any(end in group for group in report["outcomes"]):
                    graph.setdefault(start, set()).add(end)
    # Distance is the fewest observed steps along this synthetic graph.
    # Unobserved pairs carry no label. Co-reactants are assumed available.
    for start in sorted(graph):
        seen = layer = {start}
        for depth in range(1, 6):
            layer = {end for s in layer for end in graph.get(s, ())} - seen
            seen = seen | layer
            for end in sorted(layer):
                yield start, end, depth


def train(path, rings=False):
    rows = list(examples(rings))
    molecules = [Chem.MolFromSmiles(s) for s in {s for a, b, _ in rows for s in (a, b)}]
    assert not any(a.GetIsAromatic() for m in molecules for a in m.GetAtoms())
    assert any(CalcNumRings(m) for m in molecules) == rings
    x = [_features(a, b) for a, b, _ in rows]
    y = [n for _, _, n in rows]
    reg = GradientBoostingRegressor(random_state=41, n_estimators=40, max_depth=3,
                                    learning_rate=.1, min_samples_leaf=12).fit(x, y)

    def export(tree, i=0):
        if tree.children_left[i] == -1:
            return float(tree.value[i, 0, 0] * reg.learning_rate)
        return [int(tree.feature[i]), float(tree.threshold[i]), export(tree, tree.children_left[i]),
                export(tree, tree.children_right[i])]

    data = dict(version=1, features=_FEATURES, base=float(reg.init_.constant_[0, 0]),
                trees=[export(est.tree_) for est, in reg.estimators_],
                training=dict(rdkit=rdBase.rdkitVersion, sklearn=sklearn.__version__,
                              rows_sha256=sha256(json.dumps(rows).encode()).hexdigest(),
                              distances=Counter(y)))
    # Check the portable evaluator against sklearn before writing any weights.
    assert max(abs(_predict(data, row) - val) for row, val in zip(x, reg.predict(x))) < 1e-10
    raw = json.dumps(data, separators=(",", ":"), sort_keys=True).encode()
    with path.open("xb") as out:
        out.write(raw)
    print(len(rows), data["training"], len(raw), sha256(raw).hexdigest())


if __name__ == "__main__":
    train(Path(sys.argv[1]), rings="--rings" in sys.argv[2:])
