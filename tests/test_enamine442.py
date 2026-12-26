"""Exact enamine endpoints and six-step acid shuttle controls."""

import pytest
from rdkit import Chem

from organic_chemistry_toolkit._carbonyl_flow import _carbonyl_path
from organic_chemistry_toolkit.electron_flow import generate_mechanism
from organic_chemistry_toolkit.prediction import predict_reaction


KEY = "secondary amine/H+"


@pytest.mark.parametrize("start,amine,expected", [
    ("CC=O", "CNC", {"C=CN(C)C"}),
    ("O=CC", "N1CCCCC1", {"C=CN1CCCCC1"}),
    ("CC(C)=O", "CCNCC", {"C=C(C)N(CC)CC"}),
    ("O=C(C)C", "CNC", {"C=C(C)N(C)C"}),
    ("CC(C)C=O", "N1CCCC1", {"CC(C)=CN1CCCC1"}),
    ("O=CC(C)C", "C1CCNC1", {"CC(C)=CN1CCCC1"}),
    ("CC(CC)C=O", "CNC", {"CC/C(C)=C/N(C)C", r"CC/C(C)=C\N(C)C"}),
    ("O=CC(C)CC", "CNC", {"CC/C(C)=C/N(C)C", r"CC/C(C)=C\N(C)C"}),
    ("CC[C@H](C)C=O", "CNC", {"CC/C(C)=C/N(C)C", r"CC/C(C)=C\N(C)C"}),
    ("CC[C@@H](C)C=O", "CNC", {"CC/C(C)=C/N(C)C", r"CC/C(C)=C\N(C)C"}),
    ("CC[C@H](C)CC=O", "CNC", {"CC[C@H](C)/C=C/N(C)C", r"CC[C@H](C)/C=C\N(C)C"}),
    ("CC[C@@H](C)CC=O", "CNC", {"CC[C@@H](C)/C=C/N(C)C", r"CC[C@@H](C)/C=C\N(C)C"}),
])
def test_enamine_replay(start, amine, expected):
    checks = predict_reaction(start, KEY, second=amine)["audit"]["independent"]
    assert len(checks) == len(expected)
    assert all(c["net_balance"] == c["mechanism"] == "pass" for c in checks)
    result = generate_mechanism(start, KEY, second=amine, show=False)
    assert {p for p, in result["candidates"].products} == expected
    steps = result["steps"]
    assert steps.groupby("path").size().tolist() == [6] * len(expected)
    assert steps.independent_electrons.eq("pass").all()
    assert steps.charge.eq(1).all() and steps.electrons.nunique() == 1
    for number, path in steps.groupby("path"):
        product, = result["candidates"].iloc[number - 1].products
        assert path.after.tolist()[:-1] == path.before.tolist()[1:]
        assert sorted(Chem.CanonSmiles(path.after.iloc[-1]).split(".")) == sorted(
            [product, "O", "[OH3+]"])


def _rows(start):
    return predict_reaction(start, KEY, second="CNC")["candidates"].itertuples()


@pytest.mark.parametrize("tag", ["@", "@@"])
def test_alpha_configuration_consumed_only_at_deprotonation(tag):
    m = Chem.MolFromSmiles(f"CC[C{tag}H](C)C=O")
    rows = list(_rows(m))
    assert len(rows) == 2
    for row in rows:
        steps = _carbonyl_path(m, KEY, row, Chem.MolFromSmiles("CNC"))
        _, iminium, moves, final = steps[-1]
        assert iminium.GetAtomWithIdx(2).GetChiralTag() == m.GetAtomWithIdx(2).GetChiralTag()
        assert final.GetAtomWithIdx(2).GetChiralTag() == Chem.ChiralType.CHI_UNSPECIFIED
        acid, (_, h), _ = moves[0]
        assert iminium.GetBondBetweenAtoms(2, h) and final.GetBondBetweenAtoms(acid, h)
        assert final.GetAtomWithIdx(acid).GetFormalCharge() == 1
        assert final.GetAtomWithIdx(5).GetTotalNumHs(includeNeighbors=True) == 2


@pytest.mark.parametrize("start,amine", [
    ("CC(C)(C)C=O", "CNC"), ("CCC(C)=O", "CNC"), ("O=C1CCCCC1", "CNC"),
    ("C=CCC=O", "CNC"), ("O=CCC=O", "CNC"), ("CC=O.O", "CNC"),
    ("[13CH3]C=O", "CNC"), ("CC=O", "C[NH2+]C"), ("CC=O", "CN"),
    ("CC=O", "CN(C)C"), ("CC=O", "CNC=O"), ("CC=O", "CNC.O"),
])
def test_incompatible_reactants(start, amine):
    with pytest.raises(ValueError):
        _carbonyl_path(Chem.MolFromSmiles(start), KEY, next(_rows("CC=O")), Chem.MolFromSmiles(amine))


def test_reject_wrong_site_connectivity_or_remote_configuration():
    m, partner = Chem.MolFromSmiles("CC(C)=O"), Chem.MolFromSmiles("CNC")
    row, = _rows("CC(C)=O")
    with pytest.raises(ValueError, match="sites"):
        _carbonyl_path(m, KEY, row._replace(sites={**row.sites, 1: (0, 1)}), partner)
    with pytest.raises(ValueError, match="stereoisomer"):
        _carbonyl_path(m, KEY, row._replace(products=("C=CCN(C)C",)), partner)
    mirror = next(_rows("CC[C@@H](C)CC=O"))
    with pytest.raises(ValueError, match="stereoisomer"):
        _carbonyl_path(Chem.MolFromSmiles("CC[C@H](C)CC=O"), KEY, mirror, partner)
