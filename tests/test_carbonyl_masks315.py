"""Keep the second carbonyl masked through the C–C bond forming step."""

import pytest
from rdkit import Chem

import organic_chemistry_toolkit as octk
from organic_chemistry_toolkit.route_planner import _step


def _plan(feed, goal="CCC(O)(C)CCC(C)=O", partner="CCBr", **kwargs):
    limits = dict(max_steps=3, forward_depth=1, max_nodes=30, stock_only=True,
                  first_match=True, carbon_stock=True, show=False)
    return octk.plan_retrosynthesis(goal, [feed, partner], **(limits | kwargs))


@pytest.mark.parametrize("search", ["guided", "hybrid"])
@pytest.mark.parametrize("arm,diol", [("CC", "OCCO"), ("CCC", "OCCCO"),
                                      ("[C@H](C)C", "O[C@H](C)CO")])
def test_masked_ketone_meets_prepared_grignard(arm, diol, search):
    feed = f"CC(=O)CCC1(C)O{arm}O1"
    result = _plan(feed, search=search)
    steps = result["steps"]
    assert steps.reaction.tolist()[:2] in (["Grignard formation", "Grignard addition"],
                                          ["organolithium formation", "organolithium addition"])
    assert Chem.CanonSmiles(feed) in steps.iloc[1].inputs
    assert steps.iloc[2].coproducts == (Chem.CanonSmiles(diol),)
    assert steps.iloc[2]["product"] == Chem.CanonSmiles("CCC(O)(C)CCC(C)=O")


@pytest.mark.parametrize("options", [dict(max_steps=2), dict(protection=False),
                                    dict(exclude=["Grignard formation", "organolithium formation"]),
                                    dict(exclude=["Grignard addition", "organolithium addition"])])
def test_no_free_donor_or_release(options):
    assert not _plan("CC(=O)CCC1(C)OCCO1", **options)["found"]


def test_remote_configuration_and_label_are_required():
    feed = "CC(=O)C[C@H](C)[13C]1(C)OCCO1"
    goal = "CCC(O)(C)C[C@H](C)[13C](C)=O"
    result = _plan(feed, goal, exclude=["organolithium formation"])
    assert result["steps"].reaction.tolist()[1] == "Grignard addition"
    for other in (feed.replace("@", "@@"), feed.replace("[13C]", "C")):
        assert not _plan(other, goal)["found"]


@pytest.mark.parametrize("rx,metal", [("Grignard addition", "CC[Mg]Br"),
                                     ("organolithium addition", "CC[Li]")])
def test_no_unqualified_monoaddition_to_two_like_sites(rx, metal):
    for feed in ("CC(=O)CCC(C)=O", "CCC(=O)CCC(C)=O", "O=CCCC=O"):
        groups = octk.reaction_outcomes(feed, rx, metal)["outcomes"]
        assert groups
        for product, in groups:
            assert not _step((feed, metal), rx, product, "test")


def test_mild_release_distinguishes_aromatic_methylene_from_second_alkyl_mask():
    rx = "vicinal diol-releasing cyclic acetal or ketal deprotection"
    feed = "CC1(OCCO1)Cc1ccc2c(c1)OCO2"
    goal = Chem.CanonSmiles("CC(=O)Cc1ccc2c(c1)OCO2")
    step = _step((feed,), rx, goal, "test")
    assert step and step["coproducts"] == ("OCCO",)
    assert any("methylenedioxy" in note for note in step["cautions"])
    assert octk.reaction_outcomes("CC1(OCCO1)CC2OCCO2", rx)["blocked"]
