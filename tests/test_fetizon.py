"""Site choice, lactol trapping and preservation of remote geometry."""

import pytest
from rdkit import Chem

from organic_chemistry_toolkit import predict_reaction
from organic_chemistry_toolkit._independent_review import _verify


def _predict(start):
    report = predict_reaction(start, "Ag2CO3/Celite", solvent="benzene", temperature=80)
    assert not report["excluded"] and len(report["candidates"])
    for audit in report["audit"]["independent"]:
        assert audit["status"] != "fail"
        assert all(audit[field] == "pass" for field in ("atoms", "charge", "mechanism", "skeleton"))
    return report


@pytest.mark.parametrize("n", [4, 5, 6])
def test_symmetric_diols_have_one_endpoint(n):
    r = _predict("O" + "C"*n + "O")
    row, = r["candidates"].itertuples()
    assert row.products == ("O=C1" + "C"*(n-1) + "O1",)
    assert row.formula == (f"C{n}H{2*n-2}O2",)
    assert len(row.changes["steps"]) == 3


def test_allylic_end_preferred_but_alternative_retained():
    start = "OCCC(=C)CO"
    r = _predict(start)
    assert r["favored_groups"] == [("C=C1CCOC1=O",)]
    first, second = r["candidates"].itertuples()
    assert second.products == ("C=C1COC(=O)C1",)
    assert [s["product"] for s in first.changes["steps"]] == [
        "C=C(C=O)CCO", "C=C1CCOC1O", "C=C1CCOC1=O"]
    first.changes["steps"][1] = second.changes["steps"][1]
    assert _verify(r, [Chem.MolFromSmiles(start)])[0]["status"] == "fail"


def test_mixed_diol_closure_competes_with_ketone():
    r = _predict("C[C@H](O)CCCO")
    assert set(r["candidates"].products) == {("CC(=O)CCCO",), ("C[C@H]1CCC(=O)O1",)}
    assert not r["favored_groups"]


def test_short_diol_avoids_four_membered_lactone():
    r = _predict("CC(O)CCO")
    assert set(r["candidates"].products) == {("CC(=O)CCO",), ("CC(O)CC=O",)}
    assert r["favored_groups"] == [("CC(=O)CCO",)]


@pytest.mark.parametrize("start,expected", [
    ("OC1CCCCC1O", "O=C1CCCCC1O"), ("OC/C=C/C", "C/C=C/C=O"),
    ("[OH][CH2]CCC[OH]", "O=C1CCCO1"), ("C[C@@H](O)CC", "CCC(C)=O"),
])
def test_geometry_and_symmetry(start, expected):
    assert _predict(start)["candidates"].products.tolist() == [(expected,)]


@pytest.mark.parametrize("start,medium", [
    ("CC(C)(O)C", ""), ("OCC(O)CO", ""), ("OCCCCCCCO", ""),
    ("OC/C=C/CO", ""), ("OCCCCO", "water"), ("CC(O)O", ""),
])
def test_unsupported_conditions_and_topologies(start, medium):
    assert predict_reaction(start, "Fétizon", solvent=medium)["candidates"].empty
