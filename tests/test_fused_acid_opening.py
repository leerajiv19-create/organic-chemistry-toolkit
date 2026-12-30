"""Public dispatch, independent endpoint and mapped alcoholysis checks."""

import pytest
from rdkit import Chem

from organic_chemistry_toolkit import _acid_epoxide, _independent_review
from organic_chemistry_toolkit.electron_flow import _check_path, generate_mechanism
from organic_chemistry_toolkit.prediction import predict_reaction


@pytest.mark.parametrize("size", [5, 6])
@pytest.mark.parametrize("tag", ["@", "@@"])
@pytest.mark.parametrize("key,alkyl", [("MeOH/H+", "C"), ("EtOH/H+", "CC")])
def test_tertiary_secondary_competition(size, tag, key, alkyl):
    middle = "C" * (size - 2)
    substrate = f"C[C{tag}]12{middle}[C{tag}H]1O2"
    tertiary = f"{alkyl}O[C{tag}]1(C){middle}[C{tag}H]1O"
    secondary = f"{alkyl}O[C{tag}H]1{middle}[C{tag}]1(C)O"
    m = Chem.MolFromSmiles(substrate)
    reverse = Chem.RenumberAtoms(m, list(reversed(range(m.GetNumAtoms()))))
    for text in (substrate, Chem.MolToSmiles(reverse, canonical=False)):
        report = predict_reaction(text, key)
        assert not report["favored_groups"] and not report["minor_groups"]
        assert {r.products[0]: r.changes["preferred_direct_opening"]
                for r in report["candidates"].itertuples()} == {tertiary: True, secondary: False}
        for evidence in _independent_review._verify(report, [Chem.MolFromSmiles(text)]):
            assert evidence["net_balance"] == evidence["mechanism"] == evidence["stereo"] == "pass"
        steps = generate_mechanism(text, key, show=False)["steps"]
        assert steps.groupby("path").size().tolist() == [3, 3]
        assert set(steps.independent_electrons) == {"pass"}
        assert set(steps.charge) == {1}
        for _, group in steps.groupby("path"):
            assert group.mapped_before.tolist()[1:] == group.mapped_after.tolist()[:-1]


def test_symmetric_and_remote_centers():
    report = predict_reaction("C1CC[C@H]2O[C@H]2C1", "MeOH/H+")
    assert set(report["candidates"].products) == {
        ("CO[C@H]1CCCC[C@@H]1O",), ("CO[C@@H]1CCCC[C@H]1O",)}
    assert not report["favored_groups"]
    report = predict_reaction("C[C@]12C[C@H](C)CC[C@H]1O2", "EtOH/H+")
    assert set(report["candidates"].products) == {
        ("CCO[C@]1(C)C[C@H](C)CC[C@H]1O",), ("CCO[C@H]1CC[C@@H](C)C[C@]1(C)O",)}


@pytest.mark.parametrize("text,count,tags", [
    ("C1CCC2OC2C1", 1, 0), ("CC12CCCC1O2", 2, 0), ("CC12CCC[C@H]1O2", 2, 1)])
def test_no_invented_configuration(text, count, tags):
    report = predict_reaction(text, "EtOH/H+", enumerate_faces=True)
    assert len(report["candidates"]) == count
    assert not report["favored_groups"]
    for (product,) in report["candidates"].products:
        assert sum(bool(a.GetChiralTag()) for a in Chem.MolFromSmiles(product).GetAtoms()) == tags


@pytest.mark.parametrize("text,medium", [
    ("C[C@]12CCCC[C@@H]1O2", ""), ("CC12CCC1O2", ""), ("CC12CCCCCC1O2", ""),
    ("CC12CC=CC1O2", ""), ("CC12CCOC1O2", ""), ("CC12CCCC1O2.C", ""),
    ("CC12CCCC1O2", "water"), ("CC12CCCC1O2", "ethanol"), ("C1CCC1C2CO2", "")])
def test_out_of_scope(text, medium):
    report = predict_reaction(text, "MeOH/H+", solvent=medium)
    assert report["candidates"].empty


def test_wrong_site_and_corrupt_charge():
    text = "C[C@]12CCCC[C@H]1O2"
    m = Chem.MolFromSmiles(text)
    report = predict_reaction(text, "MeOH/H+")
    row = next(report["candidates"].itertuples())
    bad = row._replace(sites={**row.sites, 1: row.sites[2]})
    assert _independent_review._expect(bad, [m], "MeOH/H+")[0] is None
    with pytest.raises(ValueError, match="site"):
        _acid_epoxide._path(m, "MeOH/H+", bad)
    steps = _acid_epoxide._path(m, "MeOH/H+", row)
    steps[-1][-1].GetAtomWithIdx(0).SetFormalCharge(1)
    with pytest.raises(ValueError, match="ledger"):
        _check_path(steps, row.products, 2)
    wrong = Chem.MolFromSmiles(row.products[0])
    next(a for a in wrong.GetAtoms() if a.GetChiralTag()).InvertChirality()
    report["candidates"].at[row.Index, "products"] = (Chem.MolToSmiles(wrong),)
    evidence = _independent_review._verify(report, [m])[0]
    assert evidence["mechanism"] == "pass" and evidence["stereo"] == "fail"


def test_terminal_alcoholysis_preserves_both_ranked_paths():
    report = predict_reaction("CC1(C)CO1", "MeOH/H+")
    assert report["favored_groups"] == [("COC(C)(C)CO",)]
    assert len(report["candidates"]) == 2
    steps = generate_mechanism("CC1(C)CO1", "MeOH/H+", show=False)["steps"]
    assert steps.groupby("path").size().tolist() == [3, 3]
    assert steps.independent_electrons.eq("pass").all()
