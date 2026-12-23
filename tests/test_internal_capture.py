from types import SimpleNamespace

import pytest
from rdkit import Chem

import organic_chemistry_toolkit as kit
from organic_chemistry_toolkit import _internal_capture as capture


@pytest.mark.parametrize("start,label,products", [
    ("OCCC[C@H]1CO1", "H+", ("OC[C@H]1CCCO1", "O[C@H]1CCCOC1")),
    ("OCCC[C@@H]1CO1", "H+", ("OC[C@@H]1CCCO1", "O[C@@H]1CCCOC1")),
    ("OCCCC1CO1", "H+", ("OCC1CCCO1", "OC1CCCOC1")),
    ("C[C@@H](N)CCCCl", "BuLi, THF", ("C[C@@H]1CCCN1",)),
    ("C[C@H](N)CCCCBr", "n-BuLi in THF", ("C[C@H]1CCCCN1",)),
])
def test_backside_and_remote_configuration(start, label, products):
    m = Chem.MolFromSmiles(start)
    for s in [start, *Chem.MolToRandomSmilesVect(m, 4, randomSeed=85)]:
        r = kit.predict_reaction(s, label, enumerate_faces=True)
        assert set(r["candidates"].products) == {(Chem.CanonSmiles(p),) for p in products}
        if label == "H+":
            assert r["favored_groups"] == [(Chem.CanonSmiles(products[0]),)]
        assert all(a["net_balance"] == a["mechanism"] == "pass" for a in r["audit"]["independent"])
        steps = kit.generate_mechanism(s, label, show=False)["steps"]
        assert steps.path.nunique() == len(products)
        assert steps.verified.all() and set(steps.independent_electrons) == {"pass"}


def test_wrong_site_and_face():
    m = Chem.MolFromSmiles("OCCC[C@H]1CO1")
    key = capture._ETHER
    row = SimpleNamespace(**capture._predict(m, key, "", None, [])[0])
    row.products = ("OC[C@@H]1CCCO1",)
    with pytest.raises(ValueError):
        capture._path(m, row, key)
    row.changes["formed_bonds"] = [(0, 5)]
    assert capture._endpoint(m, row, key)[0] is None


@pytest.mark.parametrize("s,key,medium", [
    ("NCCCCl", capture._AMINE, ""), ("NCCCCBr", capture._AMINE, "water"),
    ("NCCCC(C)Cl", capture._AMINE, ""), ("OCCCC1CO1", capture._ETHER, "water"),
    ("OCC1CO1", capture._ETHER, ""), ("OCC(O)CC1CO1", capture._ETHER, ""),
])
def test_reject_unsupported_closures(s, key, medium):
    assert kit.predict_reaction(s, key, solvent=medium)["candidates"].empty
