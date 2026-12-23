"""Direct substrate, ranking, inventory and electron tests for tethered acylation."""

from types import SimpleNamespace

import pytest
from rdkit import Chem

from organic_chemistry_toolkit import _tethered_acylation as fc
from organic_chemistry_toolkit import generate_mechanism, predict_reaction
from organic_chemistry_toolkit._independent_review import _electron_check, _inventory

_SOURCE = "O=C(Cl)C(COc1cc(C(C)(C)C)ccc1)Cc1ccc([N+](=O)[O-])cc1"
_OPEN = "O=C1C(Cc2ccc([N+](=O)[O-])cc2)COc2cc(C(C)(C)C)ccc21"
_CROWDED = "O=C1C(Cc2ccc([N+](=O)[O-])cc2)COc2cccc(C(C)(C)C)c21"


def test_acylation_ranking_ledger_and_replay():
    report = predict_reaction(_SOURCE, "aluminium trichloride")
    assert report["favored_groups"] == [(Chem.CanonSmiles(_OPEN),)]
    assert report["minor_groups"] == [(Chem.CanonSmiles(_CROWDED),)]
    assert not report["excluded"]
    assert all(r["mechanism"] == r["net_balance"] == "pass" for r in report["audit"]["independent"])
    assert generate_mechanism(_SOURCE, "AlCl3", show=False)["steps"].independent_electrons.tolist() == ["pass"] * 8


def _check(m):
    notes = []
    rows = [SimpleNamespace(**r) for r in fc._predict(m, "", None, notes)]
    for row in rows:
        product = Chem.MolFromSmiles(row.products[0])
        assert fc._endpoint(m, row)[0] is not None
        extra = [Chem.MolFromSmiles(s) for s in row.changes["coproducts"]]
        assert _inventory([m, Chem.MolFromSmiles(row.changes["net_inputs"])]) == (
            _inventory([product, *extra]))
        steps = fc._path(m, row)
        assert [_electron_check(*s[1:]) for s in steps] == ["pass"] * 4
        acyl, _, chloride, _, attack = row.changes["tethered_acylation"]
        assert steps[0][-1].GetAtomWithIdx(chloride).GetFormalCharge() == 1
        assert steps[1][-1].GetAtomWithIdx(acyl).GetFormalCharge() == 1
        assert not steps[2][-1].GetAtomWithIdx(attack).GetIsAromatic()
        assert steps[3][-1].GetAtomWithIdx(attack).GetIsAromatic()
        assert steps[3][-1].GetBondBetweenAtoms(chloride, m.GetNumAtoms() + 4)
    return {r.products[0]: r.within for r in rows}, " ".join(notes)


def test_deactivation_and_sterics_survive_reindexing():
    m = Chem.MolFromSmiles(_SOURCE)
    for mol in (m, Chem.RenumberAtoms(m, list(reversed(range(m.GetNumAtoms()))))):
        scores, notes = _check(mol)
        assert scores == {Chem.CanonSmiles(_OPEN): 1, Chem.CanonSmiles(_CROWDED): 0}
        assert "Nitro" in notes and "crowded" in notes and "workup" in notes


@pytest.mark.parametrize("source,count", [
    (_SOURCE.replace("[N+](=O)[O-]", "C"), 3),
    (_SOURCE.replace("C(C)(C)C", "C"), 2),
    ("O=C(Cl)C(Cc1ccccc1)CCc1ccccc1", 2),
])
def test_no_extrapolation_to_competing_rings_or_weak_sterics(source, count):
    scores, notes = _check(Chem.MolFromSmiles(source))
    assert len(scores) == count and set(scores.values()) == {0}
    assert "without a supported preference" in notes


@pytest.mark.parametrize("source,target", [
    ("O=C(Cl)CCc1ccccc1", "O=C1CCc2ccccc21"),
    ("O=C(Cl)CCCc1ccccc1", "O=C1CCCc2ccccc21"),
    ("O=C(Cl)COc1ccccc1", "O=C1COc2ccccc21"),
    ("O=C(Cl)[C@H](C)Cc1ccccc1", "O=C1[C@H](C)Cc2ccccc21"),
    ("O=C(Cl)[C@@H](C)Cc1ccccc1", "O=C1[C@@H](C)Cc2ccccc21"),
    ("O=C(Cl)C(C)Cc1ccccc1", "O=C1C(C)Cc2ccccc21"),
    ("O=[13C](Cl)CCc1ccc([C@H](C)CC)cc1", "O=[13C]1CCc2ccc([C@H](C)CC)cc21"),
])
def test_exact_fused_endpoints(source, target):
    scores, _ = _check(Chem.MolFromSmiles(source))
    assert set(scores) == {Chem.CanonSmiles(target)}


@pytest.mark.parametrize("source", [
    "O=C(Cl)Cc1ccccc1", "O=C(Cl)CCCCc1ccccc1", "O=C(Cl)CCc1c(C)cccc1C",
    "O=C(Cl)CCc1cccc([N+](=O)[O-])c1", "O=C(Cl)CCc1ccccn1",
    "O=C(Cl)CCc1ccc(N)cc1", "O=C(Cl)CCc1ccc(C#N)cc1", "O=C(Cl)CCc1ccc(C(=O)Cl)cc1",
    "O=C(Cl)CCc1ccc2ccccc2c1", "CC(=O)Cl.c1ccccc1", "CCl", "O=C(O)CCc1ccccc1",
])
def test_outside_scope(source):
    assert fc._predict(Chem.MolFromSmiles(source), "dcm", None, []) == []


def test_water_wrong_regioisomer_and_missing_hcl():
    m = Chem.MolFromSmiles(_SOURCE)
    assert not fc._predict(m, "water", None, [])
    first, other = fc._predict(m, "ch2cl2", None, [])
    row = SimpleNamespace(**first)
    row.products = other["products"]
    assert fc._endpoint(m, row)[0] is None
    row.products = first["products"]
    row.changes["coproducts"] = (row.changes["net_inputs"],)
    with pytest.raises(ValueError):
        fc._path(m, row)
