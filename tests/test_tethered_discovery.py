"""Complete mixtures, independent review and stereo for tethered displacement."""

import json

import pytest
from rdkit import Chem

from organic_chemistry_toolkit import _discovery as d
from organic_chemistry_toolkit._path_review import _exam_step, _review_search


_KIND = "intramolecular substitution"


def _closures(start, depth=1):
    result = _review_search(start, depth, 60)
    assert not result["truncated"] and not result["rejected"]
    paths = {}
    for path in result["paths"]:
        if path["steps"][-1]["kind"] != _KIND:
            continue
        steps = json.loads(json.dumps(path["steps"]))
        assert all(d._audit_step(s) for s in steps)
        assert d._replay(start, steps) == path["smiles"]
        paths[path["smiles"]] = path
    return paths


@pytest.mark.parametrize("start, expected", [
    ("[Na+].[O-]CCBr", "[Na+].O1CC1.[Br-]"),
    ("[S-]CCCCCl", "S1CCCC1.[Cl-]"),
    ("[O-]CCCCCI", "O1CCCCC1.[I-]"),
    ("[O-]CCCCOS(=O)(=O)C", "O1CCCC1.[O-]S(=O)(=O)C"),
    ("NCCCCBr", "[NH2+]1CCCC1.[Br-]"),
    ("[NH-]CCCCBr", "N1CCCC1.[Br-]"),
    ("CN(C)CCCCBr", "C[N+]1(C)CCCC1.[Br-]"),
    ("[O-]CCC[13CH:8](Br)C", "O1CCC[13CH:8]1C.[Br-]"),
])
def test_closure_without_implied_workup(start, expected):
    paths = _closures(start)
    assert set(paths) == {Chem.CanonSmiles(expected)}
    assert next(iter(paths.values()))["checks"][0]["inversion"] == "not tested"


@pytest.mark.parametrize("start, expected", [
    ("[O-]CCC[C@H](Br)C", "O1CCC[C@@H]1C"),
    ("C[C@@H](Br)CCC[O-]", "O1CCC[C@@H]1C"),
    ("Br[C@H](C)CCC[O-]", "O1CCC[C@@H]1C"),
    ("[O-]CCC[C@@H](Br)C", "O1CCC[C@H]1C"),
    ("[O-]C[C@H](Br)[C@@H](F)C", "O1C[C@@H]1[C@@H](F)C"),
])
def test_inverts_only_attacked_carbon(start, expected):
    paths = _closures(start)
    assert set(paths) == {Chem.CanonSmiles(expected + ".[Br-]")}
    path, = paths.values()
    assert path["checks"][0]["inversion"] == "inverted"


def test_activation_requires_actual_base():
    assert not _closures("SCCCCBr", 2)
    paths = _closures("SCCCCBr.[OH-]", 2)
    path = paths[Chem.CanonSmiles("S1CCCC1.O.[Br-]")]
    assert [s["kind"] for s in path["steps"]] == ["proton transfer", _KIND]


def test_competing_tethers_remain_distinct():
    paths = _closures("[O-]CC(Br)CCCl")
    assert set(paths) == {Chem.CanonSmiles(s) for s in ("O1CC1CCCl.[Br-]", "O1CC(Br)CC1.[Cl-]")}


@pytest.mark.parametrize("start", [
    "OCCCCBr", "CC(=O)NCCCCBr", "[NH3+]CCCCBr", "CS(=O)(=O)NCCCCBr",
    "[O-]C(=O)CCCBr", "O=[N+]([O-])CCCCBr", "[O-]CCCCF", "[O-]CCCCO",
    "[O-]CBr", "[O-]CCCBr", "[O-]CCCCCCBr", "[O-]CCC=CBr", "[O-]C=CCCBr",
    "[O-]CCCC(Br)(C)C", "[O-]CCC(C)(C)CBr", "[O-]C1C(Br)CCCC1",
    "[O-]CCS(=O)(=O)OC", "C[O-].CCCCBr", "[S-]C.CCCI",
])
def test_no_unsupported_closure(start):
    assert all(kind != _KIND for kind, _ in d._moves(d._start(start)))


def test_independent_review_rejects_relabelled_interfragment_edit():
    step = next(p["steps"][0] for p in d._discover("C[O-].CCCCBr", 1)["paths"]
                if p["steps"][0]["kind"] == "substitution")
    with pytest.raises(ValueError):
        _exam_step(dict(step, kind=_KIND))
    path, = _closures("[S-]CCCCBr").values()
    with pytest.raises(ValueError):
        _exam_step(dict(path["steps"][0], kind="substitution"))


def test_independent_review_rejects_retention_even_with_balanced_arrows():
    path, = _closures("[O-]CCC[C@H](Br)C").values()
    step, = path["steps"]
    after = d._start(step["indexed_after"])
    center = step["transfers"][0]["target"][1]
    next(a for a in after.GetAtoms() if a.GetAtomMapNum() == center + 1).InvertChirality()
    wrong = dict(step, indexed_after=Chem.MolToSmiles(after))
    assert d._audit_step(wrong)
    with pytest.raises(ValueError, match="spatial inversion"):
        _exam_step(wrong)
