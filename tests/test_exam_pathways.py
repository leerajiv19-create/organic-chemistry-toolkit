"""Stereo, scope and competing pathways for exam reaction profiles."""
import pytest
from rdkit import Chem

from organic_chemistry_toolkit import generate_mechanism, predict_reaction


@pytest.mark.parametrize("substrate,reagent,medium,expected", [
    ("BrCC(C)(C)CCCBr", "NaCN", "DMF", "BrCC(C)(C)CCCC#N"),
    ("BrCCCC(C)(C)CBr", "NaCN", "DMSO", "BrCC(C)(C)CCCC#N"),
    ("CC[C@H](Br)C", "dimethylamine", "", "CC[C@@H]([NH+](C)C)C"),
    ("CC[C@@H](I)C", "dimethylamine", "", "CC[C@H]([NH+](C)C)C"),
    ("C=CC1CCCCC1", "HCl", "CH2Cl2", "CCC1(Cl)CCCCC1"),
    ("C1CCC(C=C)CC1", "HBr", "CHCl3", "CCC1(Br)CCCCC1"),
])
def test_selected_path_replays(substrate, reagent, medium, expected):
    report = predict_reaction(substrate, reagent, medium)
    assert not report["excluded"]
    assert report["favored"] == (Chem.CanonSmiles(expected),)
    replay = generate_mechanism(substrate, reagent, medium, show=False)
    assert replay["steps"].path.nunique() == len(report["candidates"])


def test_locked_junction():
    s = "[C@H]12CCCC[C@]1(Br)[C@H](C)CCC2"
    for substrate in (s, Chem.CanonSmiles(s)):
        report = predict_reaction(substrate, "NaOMe", "MeOH")
        assert report["favored"] == (Chem.CanonSmiles("C[C@@H]1CCCC2CCCCC1=2"),)
        assert len(report["candidates"]) == 2
        assert generate_mechanism(substrate, "NaOMe", "MeOH", show=False)["steps"].path.nunique() == 2
    epimer = s.replace("(Br)[C@H]", "(Br)[C@@H]")
    assert len(predict_reaction(epimer, "NaOMe")["candidates"]) == 3
    for junction in ("C", "[C@@H]"):
        assert predict_reaction(s.replace("[C@H]12", junction + "12"), "NaOMe")["candidates"].empty


@pytest.mark.parametrize("s,r,v", [
    ("BrCCCCBr", "NaCN", "DMF"), ("BrCC(C)(C)CCCBr", "NaCN", "EtOH"),
    ("CC(C)(C)Br", "dimethylamine", ""), ("CC(C)(C)CBr", "dimethylamine", ""),
    ("Oc1ccc(Br)cc1", "Mg then water", "ether"), ("CCBr", "Mg then water", "ether"),
    ("Ic1ccccc1", "Mg then water", "water"), ("Brc1ccc(Br)cc1", "Mg then water", "ether"),
])
def test_outside_scope(s, r, v):
    assert predict_reaction(s, r, v)["candidates"].empty


def test_ordered_protonation_and_unspecified_medium():
    result = predict_reaction("CCc1ccc(I)cc1", "Mg then water", "ether")
    row, = result["candidates"].itertuples()
    assert row.products == ("CCc1ccccc1",)
    assert "Mg" in row.changes["steps"][0]["product"]
    assert not predict_reaction("C=CC1CCCCC1", "HCl")["favored_groups"]


def test_radical_propagation_preserves_first_face():
    s = "CC1=CCCCC1"
    report = predict_reaction(s, "HBr/ROOR")
    assert not report["favored_groups"]
    flow = generate_mechanism(s, "HBr/ROOR", show=False)["steps"]
    assert len(flow) == 8
    observed = set()
    for _, pair in flow.groupby("path"):
        assert pair.iloc[0].after == pair.iloc[1].before
        observed.update(Chem.CanonSmiles(x) for x in pair.iloc[1].after.split(".") if x != "[Br]")
    assert len(observed) == 4
    assert observed == {p[0] for p in report["candidates"].products}


@pytest.mark.parametrize("center,expected", [("@@", "F/C(C)=C/c1ccccc1"), ("@", "F/C(C)=C\\c1ccccc1")])
def test_elimination_replays_one_geometry(center, expected):
    s = f"C[C@@H](F)[C{center}H](Br)c1ccccc1"
    row, = predict_reaction(s, "KOtBu")["candidates"].itertuples()
    assert not row.geometry_options and "not assigned" not in row.selectivity
    assert row.products == (Chem.CanonSmiles(expected),)
    step, = generate_mechanism(s, "KOtBu", show=False)["steps"].itertuples()
    assert row.products[0] in step.after.split(".")
