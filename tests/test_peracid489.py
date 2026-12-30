"""Check oxygen transfer, stereochemical scope and separate oxidant portions."""
from collections import Counter

import pytest
from rdkit import Chem

import organic_chemistry_toolkit as octk
from organic_chemistry_toolkit import _peracid489 as rules


def test_distal_oxygen_and_remote_stereo():
    feed = "C[C@H](F)CSC"
    donor = "CC(=O)[17O][18OH]"
    result = octk.reaction_outcomes(feed, rules._FIRST, donor, enumerate_faces=True, explain=True)
    assert set(result["product_outcomes"]) == {
        tuple(sorted(map(Chem.CanonSmiles, ("CC(=O)[17OH]", f"C[C@H](F)C[S{tag}](C)=[18O]"))))
        for tag in ("@", "@@")}
    assert not result["major_outcomes"]
    for row in result["ranked_outcomes"]:
        assert Counter(ref for group in row["why"]["changes"]["product_origins"] for ref in group) == Counter(
            (i, j) for i, s in enumerate((feed, donor)) for j in range(Chem.MolFromSmiles(s).GetNumAtoms()))


def test_second_transfer_removes_ordinary_sulfur_configuration():
    for tag in ("@", "@@"):
        report = octk.reaction_outcomes(f"C[S{tag}](=O)CC", rules._SECOND, "CC(=O)OO", enumerate_faces=True)
        assert report["outcomes"] == [("CC(=O)O", "CCS(C)(=O)=O")]


def test_label_on_proximal_oxygen_cannot_supply_labelled_sulfoxide():
    def plan(donor):
        return octk.plan_retrosynthesis(
            "CCS(C)=[18O]", ["CCSC", donor], final_reaction=rules._FIRST,
            stock_only=True, carbon_stock=True, first_match=True, max_steps=1,
            max_nodes=30, forward_depth=0, show=False)

    assert plan("CC(=O)O[18OH]")["found"]
    assert not plan("CC(=O)[18O]O")["found"]


def test_two_oxidations_account_for_two_acid_coproducts():
    result = octk.plan_retrosynthesis(
        "CCS(C)(=O)=O", ["CCSC", "CC(=O)OO", "CC(=O)OO"], final_reaction=rules._SECOND,
        stock_only=True, carbon_stock=True, first_match=True, max_steps=2, max_nodes=30,
        forward_depth=0, show=False)
    steps = result["steps"]
    assert tuple(steps.reaction) == rules._STEPS
    assert all(s.inputs[1] == "CC(=O)OO" and s.coproducts == ("CC(=O)O",) for s in steps.itertuples())
    assert {ref[1] for ref in steps.iloc[-1].route_origins.values()} == {"CCSC"}


@pytest.mark.parametrize("feed", [
    "CC(=O)SC", "CSC=C", "CSCCN", "CSCCSC", "CSCC=O", "CSCC(C)=O",
    "CSCCOO", "CS", "c1ccsc1", "CSCC#C", "CSCC1CO1", "CS(=O)(=O)C",
])
def test_non_sulfides_and_competing_sites(feed):
    assert not octk.reaction_outcomes(feed, rules._FIRST, "CC(=O)OO")["outcomes"]


@pytest.mark.parametrize("donor", ["CC(=O)O", "OO", "CC(=O)OOC", "OOC(=O)CCC(=O)OO"])
def test_require_one_free_peracid(donor):
    assert not octk.reaction_outcomes("CCSC", rules._FIRST, donor)["outcomes"]
