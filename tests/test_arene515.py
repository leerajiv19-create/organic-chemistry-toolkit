import pytest
from rdkit import Chem
import organic_chemistry_toolkit as octk
from organic_chemistry_toolkit import _arene515 as a


@pytest.mark.parametrize("rule,x", tuple(zip(a._CAPTURE, ("Cl", "F"))))
@pytest.mark.parametrize("azine", ["c1ccncc1", "c1ncccn1"])
def test_competing_sites(rule, x, azine):
    feed = "[15NH2]c1ccc([18OH])cc1"
    partner = x + azine
    groups = octk.reaction_outcomes(partner, rule, feed)
    goals = {Chem.CanonSmiles("[18OH]c1ccc([15NH]" + azine.replace("1", "2") + ")cc1"),
             Chem.CanonSmiles("[15NH2]c1ccc([18O]" + azine.replace("1", "2") + ")cc1")}
    assert not groups["major_outcomes"]
    assert set(groups["outcomes"]) == {tuple(sorted((x, goal))) for goal in goals}
    for goal in goals:
        assert any(row["forward_reaction"] == rule and row["forward_status"] == "exact_match"
                   and set(row["precursors"]) == set(map(Chem.CanonSmiles, (feed, partner)))
                   for row in octk.retrosynthesis(goal, return_details=True))


@pytest.mark.parametrize("partner,feed", [
    ("Clc1ccccc1", "Nc1ccc(O)cc1"), ("Clc1cccnc1", "Nc1ccc(O)cc1"),
    ("Clc1ccncc1", "NCCO"), ("Clc1ccncc1", "Nc1ccc(N)cc1"),
    ("Clc1ccncc1", "Oc1ccc(O)cc1"), ("Clc1ccncc1", "Nc1cc(O)ccc1CCBr"),
])
def test_wrong_site_or_competitor(partner, feed):
    assert not octk.reaction_outcomes(partner, a._CAPTURE[0], feed)["outcomes"]


@pytest.mark.parametrize("feed,count", [
    ("c1ccc(-c2ccccc2)cc1", 3), ("Cc1ccc(-c2ccccc2)cc1", 5),
    ("c1ccc(Oc2ccncc2)cc1", 3), ("c1ccc(Oc2ncccn2)cc1", 3),
])
def test_benzene_sites(feed, count):
    result = octk.reaction_outcomes(feed, a._SULFONYL, "O=[34S](=O)([18OH])Cl")
    assert len(result["outcomes"]) == count and not result["major_outcomes"]
    for products in result["outcomes"]:
        assert "[18OH2]" in products and len(products) == 2
        goal, = [s for s in products if "34S" in s]
        assert any(row["forward_reaction"] == a._SULFONYL and row["forward_status"] == "exact_match"
                   and set(row["precursors"]) == set(map(Chem.CanonSmiles, (feed, "O=[34S](=O)(O)Cl")))
                   for row in octk.retrosynthesis(goal, return_details=True))


@pytest.mark.parametrize("feed", ["c1ccccc1", "c1ccc2ccccc2c1", "Nc1ccc(-c2ccccc2)cc1",
                                  "Oc1ccc(-c2ccccc2)cc1", "C=Cc1ccc(-c2ccccc2)cc1"])
def test_sulfonyl_scope(feed):
    assert not octk.reaction_outcomes(feed, a._SULFONYL, "O=S(=O)(O)Cl")["outcomes"]


@pytest.mark.parametrize("arm", ["S(=O)(=O)Cl", "C(=O)Cl", "S(=O)(=O)Br"])
def test_no_aryl_coupling_through_exposed_electrophile(arm):
    assert not octk.reaction_outcomes("Brc1ccc(" + arm + ")cc1", "aryl halide amination", "CNC")["outcomes"]


def test_install_sulfonyl_halide_last():
    result = octk.plan_retrosynthesis("O=S(=O)(Cl)c1ccc(-c2ccc(N(C)C)cc2)cc1",
        ["Brc1ccc(-c2ccccc2)cc1", "CNC", "O=S(=O)(O)Cl"], max_steps=2,
        max_nodes=30, forward_depth=1, stock_only=True, strict_stereo=True,
        carbon_stock=True, review_competition=True, first_match=True, show=False)
    first, last = result["steps"].itertuples()
    assert first.reaction in {"aryl halide amination", "aryl bromide coupling with a secondary dialkylamine"}
    assert last.reaction == a._SULFONYL and first.product in last.inputs
