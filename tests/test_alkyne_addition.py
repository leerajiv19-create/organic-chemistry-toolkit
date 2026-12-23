"""Single-addition endpoints and complete alkyne electron ledgers."""

import pytest
from rdkit import Chem

import organic_chemistry_toolkit as kit
from organic_chemistry_toolkit._alkyne_addition import _path


@pytest.mark.parametrize("start,key,expected", [
    ("C#CCCCC", "Cl2", r"Cl/C=C(Cl)\CCCC"),
    ("CCCCC#CCCCC", "Br2", "CCCC/C(Br)=C(Br)/CCCC"),
    ("CC[C@H](C)C#C", "Br2", r"CC[C@H](C)/C(Br)=C\Br"),
])
def test_single_equivalent_anti_addition(start, key, expected):
    report = kit.predict_reaction(start, key)
    product = Chem.CanonSmiles(expected)
    assert report["candidates"].products.tolist() == [(product,)]
    double, = [b for b in Chem.MolFromSmiles(product).GetBonds() if b.GetBondTypeAsDouble() == 2]
    assert double.GetStereo() == Chem.BondStereo.STEREOE
    check, = report["audit"]["independent"]
    assert check["net_balance"] == check["stereo"] == check["mechanism"] == "pass"
    steps = kit.generate_mechanism(start, key, show=False)["steps"]
    assert set(steps.independent_electrons) == {"pass"}
    bridge, final = steps.after
    assert sorted(a.GetFormalCharge() for a in Chem.MolFromSmiles(bridge).GetAtoms()
                  if a.GetFormalCharge()) == [-1, 1]
    assert final == product


def test_symmetric_internal_alkyne_has_one_ketone_via_enol():
    report = kit.predict_reaction("CCCCC#CCCCC", "BH3", "THF")
    ketone = Chem.CanonSmiles("CCCCC(=O)CCCCC")
    assert report["candidates"].products.tolist() == [(ketone,)]
    check, = report["audit"]["independent"]
    assert check["net_balance"] == check["skeleton"] == check["mechanism"] == "pass"
    replay = kit.generate_mechanism("CCCCC#CCCCC", "BH3", show=False)
    assert "trialkylborane" not in " ".join(replay["notes"])
    steps = replay["steps"]
    assert set(steps.independent_electrons) == {"pass"}
    assert steps.charge.nunique() == 1
    assert any(Chem.MolFromSmiles(s).HasSubstructMatch(Chem.MolFromSmarts("C=C[OH]"))
               for s in steps.after)
    assert sorted(Chem.CanonSmiles(steps.iloc[-1].after).split(".")) == sorted([ketone, "BO", "[OH-]"])


def test_both_ketones_unranked_with_remote_stereo():
    start = "CC#CC[C@H](C)CC"
    report = kit.predict_reaction(start, "BH3")
    expected = {Chem.CanonSmiles(s) for s in ("CC(=O)CC[C@H](C)CC", "CCC(=O)C[C@H](C)CC")}
    assert {s for s, in report["candidates"].products} == expected
    assert not report["favored_groups"] and not report["minor_groups"]
    steps = kit.generate_mechanism(start, "BH3", show=False)["steps"]
    assert steps.path.nunique() == 2 and set(steps.independent_electrons) == {"pass"}


@pytest.mark.parametrize("start,key,medium", [
    ("CCC#C", "BH3", ""), ("CC#CC", "BH3", "water"), ("CCC#C", "Br2", "water"),
    ("CC#CC", "Cl2", "MeOH"), ("C#CC#C", "Br2", ""), ("CC#CCO", "BH3", ""),
    ("C1CCCCCC#CC1", "Cl2", ""), ("[13CH3]C#CC", "BH3", ""),
])
def test_outside_simple_monoalkyne_scope(start, key, medium):
    assert kit.predict_reaction(start, key, medium)["candidates"].empty


@pytest.mark.parametrize("tail", ["CCCC", "C1CCCC1", "C[C@H](C)CC"])
def test_terminal_borane_requires_workup_and_keeps_two_orientations(tail):
    start = "C#C" + tail
    reagent = "BH3, THF then H2O2, NaOH"
    result = kit.predict_reaction(start, reagent)
    assert not result["favored_groups"]
    assert {p for p, in result["candidates"].products} == {
        Chem.CanonSmiles(head + tail) for head in ("O=CC", "CC(=O)")}
    assert all(v["net_balance"] == v["mechanism"] == "pass" for v in result["audit"]["independent"])
    assert kit.generate_mechanism(start, reagent, show=False)["steps"].independent_electrons.tolist() == ["pass"] * 12


def test_replay_rejects_wrong_geometry_and_missing_workup_residue():
    for start, key in (("C#C", "Cl2"), ("CC#CC", "BH3")):
        row, = kit.predict_reaction(start, key)["candidates"].itertuples()
        bad = (row._replace(products=(r"Cl/C=C\Cl",)) if key == "Cl2" else
               row._replace(changes=dict(row.changes, coproducts=[])))
        with pytest.raises(ValueError, match="alkyne endpoint"):
            _path(Chem.MolFromSmiles(start), key, bad)
