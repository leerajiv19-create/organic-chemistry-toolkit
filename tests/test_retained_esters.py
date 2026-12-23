"""Only exact, replayed ester precursors can connect inventory to a goal."""

import pytest
from rdkit import Chem

import organic_chemistry_toolkit as octk
from organic_chemistry_toolkit._retained_esters import _ester_handles, _precursors
from organic_chemistry_toolkit.route_planner import _step


def _plan(goal, stock, **kwargs):
    options = dict(max_steps=2, max_nodes=30, stock_only=True, carbon_stock=True,
                   first_match=True, review_competition=True, show=False)
    return octk.plan_retrosynthesis(goal, stock, **(options | kwargs))


@pytest.mark.parametrize("feed", ["C[C@H](OC(=O)CC)CC", "CC[13C](=O)[18O][13CH3]"])
def test_retained_alkoxy_stereo_and_isotopes(feed):
    handles = _ester_handles([feed])
    goal, = octk.reaction_outcomes(feed, "DIBAL-H ester reduction")["outcomes"][0]
    assert list(_precursors(Chem.MolFromSmiles(goal), handles, ())) == [
        ("DIBAL-H ester reduction", Chem.CanonSmiles(feed))]


def test_no_detached_alcohol_from_lactone_or_wrong_functional_group():
    assert not _ester_handles(["O=C1OCCC1", "CCOC(N)=O", "CCO", "CC(=O)OC(C)=O"])


@pytest.mark.parametrize("ending,target", [
    ("DIBAL-H ester reduction", "O=Cc1ccc(-c2ccccc2)cc1"),
    ("ester hydrolysis", "O=C(O)c1ccc(-c2ccccc2)cc1"),
])
@pytest.mark.parametrize("search", ["guided", "hybrid"])
def test_carry_ester_through_coupling(ending, target, search):
    feeds = ["[13CH3]OC(=O)c1ccc(Br)cc1", "OB(O)c1ccccc1"]
    via = "[13CH3]OC(=O)c1ccc(-c2ccccc2)cc1"
    args = dict(final_reaction=ending, search=search, via=via)
    result = _plan(target, feeds, **args)
    assert result["steps"].reaction.tolist() == ["Suzuki coupling", ending]
    assert result["steps"].iloc[-1].inputs == (Chem.CanonSmiles(via),)
    assert not result["routes"].outside_stock.any()
    assert not _plan(target, feeds, **args, max_steps=1)["found"]
    assert not _plan(target, feeds, **args, exclude=[ending])["found"]
    assert not _plan(target, [feeds[0], "CCO"], **args)["found"]


def test_ester_on_an_unrelated_feed_is_not_stock():
    assert not _plan("CCCC=O", ["CCOC(C)=O", "CCCCO"],
                     final_reaction="DIBAL-H ester reduction")["found"]


@pytest.mark.parametrize("feed,rx,product", [
    ("CC(=O)CCC(C)=O", "NaBH4 ketone reduction", "CC(=O)CCC(C)O"),
    ("O=CCCC=O", "NaBH4 aldehyde reduction", "O=CCCCO"),
    ("O=C(O)CCS(=O)(=O)Cl", "carboxylic acid reduction", "OCCCS(=O)(=O)Cl"),
    ("CCOC(=O)CC(=O)N", "DIBAL-H ester reduction", "NC(=O)CC=O"),
    ("COC(=O)c1ccc(O)cc1", "DIBAL-H ester reduction", "O=Cc1ccc(O)cc1"),
    ("NCCC(=O)OC", "DIBAL-H ester reduction", "NCCC=O"),
    ("CNCCC(=O)OC", "DIBAL-H ester reduction", "CNCCC=O"),
    ("NCCC#N", "DIBAL-H nitrile reduction", "NCCC=O"),
    ("CNCCC#N", "DIBAL-H nitrile reduction", "CNCCC=O"),
    ("COC(=O)CCC#N", "DIBAL-H nitrile reduction", "COC(=O)CCC=O"),
    ("Brc1ccc(Br)cc1", "Grignard formation", "[Br][Mg][c]1ccc(Br)cc1"),
    ("Brc1ccc(Cl)cc1", "Grignard formation", "[Cl][Mg][c]1ccc(Br)cc1"),
])
def test_single_event_does_not_justify_selective_route(feed, rx, product):
    target = Chem.CanonSmiles(product)
    assert any(target in group for group in octk.reaction_outcomes(feed, rx)["outcomes"])
    assert _step((feed,), rx, target, "test") is None


@pytest.mark.parametrize("feed,rx,target", [
    ("Brc1ccc(Cl)cc1", "Grignard formation", "Clc1cc[c]([Mg][Br])cc1"),
    ("CC(=O)CC(=O)OC", "NaBH4 ketone reduction", "COC(=O)CC(C)O"),
    ("O=C(O)CCC(=O)O", "LiAlH4 diacid reduction", "OCCCCO"),
    ("COC(=O)c1ccc(OC)cc1", "DIBAL-H ester reduction", "COc1ccc(C=O)cc1"),
    ("CN(C)CCC#N", "DIBAL-H nitrile reduction", "CN(C)CCC=O"),
    ("CN(C)CCC(=O)OC", "DIBAL-H ester reduction", "CN(C)CCC=O"),
    ("N[C@H](C)[13C]#N", "LiAlH4 nitrile reduction", "N[C@H](C)[13CH2]N"),
])
def test_compatible_groups_or_joint_extent(feed, rx, target):
    assert _step((Chem.CanonSmiles(feed),), rx, Chem.CanonSmiles(target), "test")["check"] == "exact_match"
