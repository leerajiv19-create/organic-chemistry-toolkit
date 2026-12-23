"""Direct profile checks independent of the shared reaction dispatcher."""

from types import SimpleNamespace

import pytest
from rdkit import Chem

from organic_chemistry_toolkit import _aryne as aryne
from organic_chemistry_toolkit import generate_mechanism, predict_reaction


def _rows(m, medium="nh3(l)", temperature=-33):
    return [SimpleNamespace(**r) for r in aryne._predict(m, aryne._KEY, medium, temperature, [])]


@pytest.mark.parametrize("substrate,count,products", [
    ("Clc1ccccc1", 4, {"Nc1ccccc1"}),
    ("Cc1ccccc1Br", 2, {"Cc1ccccc1N", "Cc1cccc(N)c1"}),
    ("Cc1cccc(Cl)c1", 4, {"Cc1ccccc1N", "Cc1cccc(N)c1", "Cc1ccc(N)cc1"}),
    ("COc1ccc(F)cc1", 4, {"COc1ccc(N)cc1", "COc1cccc(N)c1"}),
    ("I[13c]1ccccc1", 4, {"N[13c]1ccccc1", "Nc1cccc[13cH]1"}),
    ("CC[C@H](C)c1ccccc1Cl", 2, {"CC[C@H](C)c1ccccc1N", "CC[C@H](C)c1cccc(N)c1"}),
])
def test_distinct_routes_and_complete_product_set(substrate, count, products):
    report = predict_reaction(substrate, "NaNH2, NH3")
    assert not report["favored_groups"]
    assert all(a["mechanism"] == a["net_balance"] == "pass" for a in report["audit"]["independent"])
    frames = generate_mechanism(substrate, "sodium amide in liquid ammonia", show=False)["steps"]
    assert len(frames) == 3 * count and set(frames.independent_electrons) == {"pass"}
    m = Chem.MolFromSmiles(substrate)
    rows = _rows(m)
    assert len(rows) == len({r.changes["aryne"] for r in rows}) == count
    assert {r.products for r in rows} == {(Chem.CanonSmiles(s),) for s in products}
    for r in rows:
        assert r.priority == r.within == 0
        steps = aryne._path(m, r, aryne._KEY)
        assert len(steps) == 3
        ipso, x, ortho, attack = r.changes["aryne"]
        benzyne = steps[0][-1]
        assert benzyne.GetBondBetweenAtoms(ipso, ortho).GetBondType() == Chem.BondType.TRIPLE
        assert benzyne.GetAtomWithIdx(x).GetFormalCharge() == -1
        other = ortho if attack == ipso else ipso
        assert steps[1][-1].GetAtomWithIdx(other).GetFormalCharge() == -1
        assert steps[2][-1].GetAtomWithIdx(other).GetFormalCharge() == 0


@pytest.mark.parametrize("substrate", [
    "Cc1cccc(C)c1Cl", "O=[N+]([O-])c1ccc(F)cc1", "N#Cc1ccccc1Cl",
    "CC(=O)c1ccc(Cl)cc1", "Clc1ccccn1", "Clc1ccc(Br)cc1", "ClCc1ccccc1",
    "Clc1cccc2ccccc12", "Clc1ccccc1.O", "ClC1=CCCCC1",
])
def test_outside_scope(substrate):
    assert not _rows(Chem.MolFromSmiles(substrate))


def test_conditions_and_false_claims():
    assert predict_reaction("CCC#C", "NaNH2/NH3")["reagent"] == "NaNH2"
    with pytest.raises(ValueError, match="Conflicting solvent"):
        predict_reaction("Clc1ccccc1", "NaNH2, NH3", solvent="water")
    m = Chem.MolFromSmiles("Cc1ccccc1Br")
    assert not _rows(m, "water")
    assert not _rows(m, "nh3", 100)
    a, b = _rows(m, "", None)
    a.products = b.products
    with pytest.raises(ValueError, match="product"):
        aryne._path(m, a, aryne._KEY)
    b.changes["coproducts"] = ("Br", "[NH2-]")
    assert aryne._endpoint(m, b, aryne._KEY)[0] is None
    a.changes["aryne"] = (6, 7, 1, 1)  # Methyl-bearing ortho carbon has no H.
    a.sites = {i: (0, j) for i, j in enumerate(a.changes["aryne"], 1)}
    a.changes["formed_bonds"] = [(1, "NH2")]
    assert aryne._endpoint(m, a, aryne._KEY)[0] is None
