"""Matched ester alcoholysis, competing groups and exact reverse meetings."""

import pytest
from rdkit import Chem

import organic_chemistry_toolkit as octk
from organic_chemistry_toolkit.route_planner import _step


_ME = "methanolic acetate deprotection"
_ET = "ethanolic acetate deprotection"


@pytest.mark.parametrize("alkyl,medium,wrong", [("C", _ME, _ET), ("CC", _ET, _ME)])
def test_matched_solvent_keeps_carbinol_stereo_and_atom_identity(alkyl, medium, wrong):
    feed = alkyl + "OC(=O)c1ccc([C@H](C)[18O][13C](C)=O)cc1"
    target = Chem.CanonSmiles(alkyl + "OC(=O)c1ccc([C@H](C)[18OH])cc1")
    acetate = Chem.CanonSmiles(alkyl + "O[13C](C)=O")
    assert octk.reaction_outcomes(feed, medium)["outcomes"] == [tuple(sorted((target, acetate)))]
    assert not octk.reaction_outcomes(feed, wrong)["outcomes"]
    assert _step((feed,), "ester hydrolysis", target, "test") is None
    assert _step((feed,), "acetyl alcohol deprotection", target, "test") is None


@pytest.mark.parametrize("feed", [
    "[13CH3]OC(=O)c1ccc(COC(C)=O)cc1",
    "C[18O]C(=O)c1ccc(COC(C)=O)cc1",
    "COC(=O)c1c(COC(C)=O)cc(COC(C)=O)cc1",
    "COC(=O)c1c(CBr)cc(COC(C)=O)cc1",
    "COC(=O)c1c(C(=O)OCC)cc(COC(C)=O)cc1",
    "O=C1OCCC1COC(C)=O", "COC(=O)CCCOC(C)=O",
    "COC(=O)c1ccccc1COC(C)=O",
    "COC(=O)C(C)CCCCOC(C)=O", "COC(=O)CCCOC(=O)CC",
    "COC(=O)c1ccc(COC(C)=O)cc1.C",
])
def test_no_assumed_exchange_or_selectivity(feed):
    assert not octk.reaction_outcomes(feed, _ME)["outcomes"]


def _plan(goal, stock, **options):
    settings = dict(max_steps=3, max_nodes=30, forward_depth=1, carbon_stock=True,
                    stock_only=True, first_match=True, show=False)
    return octk.plan_retrosynthesis(goal, stock, **(settings | options))


@pytest.mark.parametrize("search", ["guided", "hybrid"])
def test_match_prepared_alcohol_to_actual_halide_before_reduction(search):
    feeds = ["CCOC(=O)c1ccc(COC(C)=O)cc1", "CCI"]
    goal = "CCOCc1ccc(CO)cc1"
    options = dict(search=search, final_reaction="LiAlH4 ester reduction")
    result = _plan(goal, feeds, **options)
    assert result["steps"].reaction.tolist() == [_ET, "Williamson ether synthesis",
                                                 "LiAlH4 ester reduction"]
    assert result["steps"].iloc[-1].coproducts == ("CCO",)
    assert {v[1] for v in result["steps"].iloc[-1].route_origins.values()} == set(map(Chem.CanonSmiles, feeds))
    for limits in (dict(max_steps=2), dict(max_nodes=1), dict(forward_depth=0),
                   dict(protection=False), dict(exclude=[_ET])):
        assert not _plan(goal, feeds, **options, **limits)["found"]
    assert not _plan(goal, [feeds[0], "CI"], **options)["found"]


def test_coupling_before_complete_reduction_requires_the_right_stock_partner():
    goal = "OCc1ccc(-c2ccccc2)cc1"
    feed = "[13CH3]OC(=O)c1ccc(Br)cc1"
    options = dict(max_steps=2, final_reaction="LiAlH4 ester reduction")
    result = _plan(goal, [feed, "OB(O)c1ccccc1"], **options)
    assert result["steps"].reaction.tolist() == ["Suzuki coupling", "LiAlH4 ester reduction"]
    assert result["steps"].iloc[-1].coproducts == ("[13CH3]O",)
    assert not _plan(goal, [feed, "OB(O)c1ccccc1F"], **options)["found"]


def test_attack_site_controls_crowding_not_a_remote_halide():
    inputs = ("CCO", "BrCC(C)(C)CCBr")
    name = "Williamson ether synthesis"
    assert _step(inputs, name, "CCOCC(C)(C)CCBr", "test") is None
    assert _step(inputs, name, "CCOCCC(C)(C)CBr", "test")["check"] == "exact_match"


@pytest.mark.parametrize("depth", [0, 1])
def test_protected_amino_alcohol_uses_supplied_iodide(depth):
    feeds = ["CNCCO", "CCI"]
    goal = "CCOCCNC"
    route = _plan(goal, feeds, forward_depth=depth)
    assert route["steps"].reaction.tolist() == [
        "Boc amine protection", "Williamson ether synthesis", "Boc deprotection"]
    assert "CCI" in route["steps"].iloc[1].inputs
    for options in (dict(protection=False), dict(max_steps=2),
                    dict(exclude=["Boc amine protection"]), dict(exclude=["Boc deprotection"])):
        assert not _plan(goal, feeds, forward_depth=depth, **options)["found"]
    # Acidic release would also cleave the desired acetal.
    assert not _plan("COCOCCN", ["NCCO", "COCCl"], forward_depth=depth)["found"]
