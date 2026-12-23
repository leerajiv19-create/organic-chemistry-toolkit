from types import SimpleNamespace

import pytest
from rdkit import Chem

from organic_chemistry_toolkit import _dehydration_sites as dehydration
from organic_chemistry_toolkit import generate_mechanism, predict_reaction

_ACID = (("h2so4",),)


@pytest.mark.parametrize("acid", ["H2SO4/heat", "H3PO4/heat"])
@pytest.mark.parametrize("tag", ["@", "@@"])
def test_open_chain_geometry_and_remote_center(acid, tag):
    source = f"CC(O)CC[C{tag}H](C)CC"
    expected = {(Chem.CanonSmiles(prefix + f"C[C{tag}H](C)CC"),)
                for prefix in ("C=CC", "C/C=C/", "C/C=C\\")}
    flow = generate_mechanism(source, acid, enumerate_faces=True, show=False)
    assert set(flow["candidates"].products) == expected
    assert flow["steps"].independent_electrons.tolist() == ["pass"] * 9
    assert not predict_reaction(source, acid, enumerate_faces=True)["favored_groups"]
    row = next(r for r in flow["candidates"].itertuples() if "/" in r.products[0])
    opposite = "cis" if row.changes["orientation"] == "trans" else "trans"
    with pytest.raises(ValueError, match="Invalid dehydration endpoint"):
        dehydration._path(Chem.MolFromSmiles(source), row._replace(changes=dict(row.changes, orientation=opposite)))


@pytest.mark.parametrize("start,steps,top", [
    ("CCO", 2, None), ("CC(O)CC", 6, None), ("OC1CCCCC1", 3, None),
    ("CC(O)C1CCC1", 18, "CC1=CCCC1"), ("CC1(O)CC=CCC1", 9, "CC1=CC=CCC1"),
])
def test_heated_acid_replays(start, steps, top):
    for acid in ("H3PO4/heat", "sulfuric acid, heat"):
        report = predict_reaction(start, acid)
        assert report["favored_groups"] == ([(top,)] if top else [])
        assert not any("no heat specified" in n for n in report["notes"])
        assert all(a["net_balance"] == a["mechanism"] == "pass" for a in report["audit"]["independent"])
        flow = generate_mechanism(start, acid, show=False)["steps"]
        assert flow.independent_electrons.tolist() == ["pass"] * steps
        if start == "CCO":
            assert not any("[CH2+]" in s for s in flow.after)
        if top:
            assert set(report["minor_groups"]) == set(report["candidates"].products) - {(top,)}


@pytest.mark.parametrize("source,preferred,alternatives", [
    ("CC(O)C1CCC1", "CC1=CCCC1",
     ["C=CC1CCC1", "CC=C1CCC1", "C[C@H]1C=CCC1", "C[C@@H]1C=CCC1"]),
    ("CC1(O)CC=CCC1", "CC1=CC=CCC1", ["C=C1CC=CCC1", "CC1=CCC=CC1"]),
    ("CC[C@H](O)C1CCC1", "CCC1=CCCC1",
     [r"C/C=C\C1CCC1", "C/C=C/C1CCC1", "CCC=C1CCC1", "CC[C@H]1C=CCC1", "CC[C@@H]1C=CCC1"]),
    ("CCC1(O)CC=CCC1", "CCC1=CC=CCC1", [r"C/C=C1\CC=CCC1", "C/C=C1/CC=CCC1", "CCC1=CCC=CC1"]),
    ("CC1(O)CC=CC1", "CC1=CC=CC1", ["C=C1CC=CC1"]),
    ("CC1(O)CC=CCCC1", "CC1=CC=CCCC1", ["C=C1CC=CCCC1", "CC1=CCCC=CC1"]),
])
def test_competition_and_replay(source, preferred, alternatives):
    mol = Chem.MolFromSmiles(source)
    for m in (mol, Chem.RenumberAtoms(mol, list(reversed(range(mol.GetNumAtoms()))))):
        assert dehydration._resolve(m, _ACID) == dehydration._KEY
        notes = []
        rows = [SimpleNamespace(**r) for r in dehydration._predict(m, "", None, notes)]
        assert any("no heat specified" in note for note in notes)
        assert [r.products for r in rows if r.priority] == [(Chem.CanonSmiles(preferred),)]
        assert sorted(r.products for r in rows if not r.priority) == sorted(
            (Chem.CanonSmiles(s),) for s in alternatives)
        for row in rows:
            expected, mechanism, _ = dehydration._endpoint(m, row)
            assert mechanism == row.mechanism
            assert (Chem.MolToSmiles(expected),) == row.products
            steps = dehydration._path(m, row)
            assert len(steps) == (4 if "expansion" in mechanism else 3)
            assert sorted(Chem.MolToSmiles(Chem.RemoveHs(steps[-1][-1])).split(".")) == sorted(
                [*row.products, "O", "[OH3+]"])


@pytest.mark.parametrize("source", [
    "CC(O)C1CCCC1", "OCC1CCC1", "CC(O)C1CC(C)C1", "CC(C)(O)C1CCC1",
    "CC1(O)C=CCCC1", "OC1CC=CCC1", "CC1(O)CCC=CCC1", "CC1(O)CC=CCC1.O",
    "CC1(O)CC=CC(O)C1", "CC1(O)CC=CC=C1", "C[13CH](O)C1CCC1",
])
def test_decline_outside_scope(source):
    m = Chem.MolFromSmiles(source)
    assert dehydration._resolve(m, _ACID) is None
    assert not dehydration._predict(m, "", None, [])


def test_conditions_and_tampered_endpoint():
    m = Chem.MolFromSmiles("CC(O)C1CCC1")
    for stages in ((("h+",),), (("h2o", "h2so4"),), (("h2so4",), ("h2o",))):
        assert dehydration._resolve(m, stages) is None
    assert not dehydration._predict(m, "water", None, [])
    row = next(SimpleNamespace(**r) for r in dehydration._predict(m, "", None, []) if r["priority"])
    row.products = ("CC=C1CCC1",)
    with pytest.raises(ValueError):
        dehydration._path(m, row)
    row.products = ("CC1=CCCC1",)
    for field, value in (("formed_bonds", []), ("coproducts", ("O",)), ("net_inputs", "O"),
                         ("bond_order_changes", [(0, 1, 1, 2)])):
        bad = SimpleNamespace(**{**vars(row), "changes": {**row.changes, field: value}})
        assert dehydration._endpoint(m, bad)[0] is None
        with pytest.raises(ValueError):
            dehydration._path(m, bad)
