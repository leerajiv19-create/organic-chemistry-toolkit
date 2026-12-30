"""Mapped opening of existing hydrolysis and alcoholysis candidates."""

import pytest
from rdkit import Chem

from organic_chemistry_toolkit import _acid_epoxide, generate_mechanism, predict_reaction


def _check(source, key, expected):
    report = predict_reaction(source, key)
    assert not report["favored_groups"] and not report["minor_groups"]
    assert set(report["candidates"].products) == {(Chem.CanonSmiles(p),) for p in expected}
    for check in report["audit"]["independent"]:
        assert check["net_balance"] == check["mechanism"] == check["stereo"] == "pass"
    steps = generate_mechanism(source, key, show=False)["steps"]
    assert steps.groupby("path").size().tolist() == [3, 3]
    assert set(steps.independent_electrons) == {"pass"}
    incoming = Chem.MolFromSmiles(source).GetNumAtoms()
    for path, group in steps.groupby("path"):
        row = report["candidates"].iloc[path - 1]
        attack, retained, oxygen = row.changes["acid_epoxide"]
        assert group.mapped_before.tolist()[1:] == group.mapped_after.tolist()[:-1]
        assert group.iloc[1].transfers == [(incoming, (incoming, attack)), ((attack, oxygen), oxygen)]
        product = Chem.MolFromSmiles(group.iloc[-1].mapped_after)
        ids = {a.GetAtomMapNum() - 1: a.GetIdx() for a in product.GetAtoms()}
        assert product.GetBondBetweenAtoms(ids[attack], ids[incoming])
        assert product.GetBondBetweenAtoms(ids[retained], ids[oxygen])
        assert not product.GetBondBetweenAtoms(ids[attack], ids[oxygen])
        assert row.products[0] in {Chem.CanonSmiles(s) for s in group.iloc[-1].after.split(".")}


@pytest.mark.parametrize("key,donor", [("H2O/H+", "O"), ("MeOH/H+", "OC"), ("EtOH/H+", "OCC")])
@pytest.mark.parametrize("tag,opposite", [("@", "@@"), ("@@", "@")])
def test_internal_both_attacks_with_remote_center(key, donor, tag, opposite):
    # Ring closure and replacement branch occupy the same ligand position.
    head = f"C[C{tag}H](CC)C"
    source = f"{head}[C{tag}H]1[C{opposite}H](O1)CC"
    expected = (f"{head}[C{opposite}H]({donor})[C{opposite}H](O)CC",
                f"{head}[C{tag}H](O)[C{tag}H]({donor})CC")
    mol = Chem.MolFromSmiles(source)
    reverse = Chem.RenumberAtoms(mol, list(reversed(range(mol.GetNumAtoms()))))
    for text in (source, Chem.MolToSmiles(reverse, canonical=False)):
        _check(text, key, expected)


@pytest.mark.parametrize("middle", ["CCC", "CCCC"])
def test_fused_hydrolysis_both_trans_diols(middle):
    expected = (f"O[C@H]1{middle}[C@@H]1O", f"O[C@@H]1{middle}[C@H]1O")
    for source in (f"C12{middle}C1O2", f"[C@H]12{middle}[C@H]1O2"):
        _check(source, "H2O/H+", expected)


def test_fused_remote_and_wrong_face():
    source = "C[C@]12C[C@H](C)CC[C@H]1O2"
    _check(source, "H2O/H+", ("C[C@@]1(O)C[C@H](C)CC[C@H]1O",
                               "C[C@]1(O)C[C@H](C)CC[C@@H]1O"))
    row = next(predict_reaction(source, "H2O/H+")["candidates"].itertuples())
    mol = Chem.MolFromSmiles(source)
    with pytest.raises(ValueError, match="site"):
        _acid_epoxide._path(mol, "H2O/H+", row._replace(sites={**row.sites, 1: row.sites[2]}))
    wrong = Chem.CanonSmiles("C[C@]1(O)C[C@H](C)CC[C@H]1O")
    with pytest.raises(ValueError, match="anti product"):
        _acid_epoxide._path(mol, "H2O/H+", row._replace(products=(wrong,)))


@pytest.mark.parametrize("source", ["CC1OC1CC", "CC12CCCC1O2", "C[C@]12CCCC[C@@H]1O2"])
def test_no_assumed_asymmetric_face_or_trans_fusion(source):
    report = generate_mechanism(source, "H2O/H+", show=False)
    assert not report["candidates"].empty and report["steps"].empty
