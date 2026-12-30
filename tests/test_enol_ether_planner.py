from copy import deepcopy

import pytest
from rdkit import Chem

import organic_chemistry_toolkit as octk
from organic_chemistry_toolkit import _route_view
from organic_chemistry_toolkit._route_competition import _competition


NAME = "ketone enolate O-alkylation"
SALT = "CC[O-].[Na+]"
DONOR = "CC(=O)CC(C)=O"
GOAL = "COC(C)=CC(C)=O"


def plan(target, stock, **kwargs):
    return octk.plan_retrosynthesis(target,stock,stock_only=True,carbon_stock=True,max_steps=1,
                                    review_competition=True,show=False,**kwargs)


def test_equal_oxygen_histories_separate_from_carbon_product():
    result = plan(GOAL,[DONOR,"CI",SALT],required_start=SALT,final_reaction=NAME)
    step, = result["steps"].to_dict("records")
    review, = result["competition"].itertuples()
    assert step["inputs"] == (DONOR,"CI",SALT)
    assert set(step["ether_oxygen_origins"]) == {(1,2),(1,6)}
    assert review.preference == "unranked" and review.status == "reproduced"
    assert review.intended_set == (GOAL,"CCO","[Na+]","[I-]")
    assert review.alternative_sets == (("CC(=O)C(C)C(C)=O","CCO","[Na+]","[I-]"),)
    assert not review.major_sets and step["alternatives"] == 1
    assert len(step["route_origins"]) == 6
    assert {v[1] for v in step["route_origins"].values()} == {DONOR,"CI"}
    assert "Ether oxygen histories" in _route_view._details(step)
    assert _route_view._replay(step).count("data:image/png") == 4


def test_stale_order_and_arrows_withheld():
    result = plan(GOAL,[DONOR,"CI",SALT])
    for change in ("order","arrow","origin"):
        step = deepcopy(result["steps"].to_dict("records")[0])
        if change == "order":
            step["conditions"] = "1. CI; 2. CC[O-].[Na+] in dry THF"
        elif change == "arrow":
            step["enolate_paths"][-1]["steps"][1]["arrows"] = ()
        else:
            step["ether_oxygen_origins"] = ((1,6),)
        assert "No arrow replay" in _route_view._replay(step)
        frames = type(result["steps"])([step])
        assert not _competition(frames).iloc[0].exact_match


def test_freeform_transfer_preserves_explicit_salt_and_rechecks_edits():
    import json
    from organic_chemistry_toolkit._scheme_graph import _from_route, _solve
    from organic_chemistry_toolkit._studio_view import _review

    result = plan(GOAL,[DONOR,"CI",SALT])
    board = json.loads(json.dumps(_from_route(result["steps"].to_dict("records"))))
    assert board["arrows"][0][3] == NAME + " | " + SALT
    values, path = _solve(board)["answers"][0]
    s, = path
    assert values[-1] == GOAL and s.settings["alkoxide"] == SALT
    assert "Competing C capture" in " ".join(_review(s))
    html = _route_view._replay(dict(inputs=(s.substrate,s.partner),reaction=s.template,
                                   forward_product=s.product,conditions=s.reagent,settings=s.settings))
    assert html.count("data:image/png") == 4
    board["arrows"][0][3] = NAME + " | CC(C)[O-].[K+]"
    with pytest.raises(ValueError,match="alkoxide"):
        _solve(board)


@pytest.mark.parametrize("salt", [[],["CC[O-]","[Na+]"],["CC(C)[O-].[K+]"],["[Na+].[OH-]"]])
def test_explicit_primary_salt_required(salt):
    assert not plan(GOAL,[DONOR,"CI",*salt],final_reaction=NAME)["found"]


def test_no_exclusion_bypass_or_geometry_assignment():
    stock = [DONOR,"CI",SALT]
    assert not plan(GOAL,stock,exclude=NAME)["found"]
    assert not plan("CO/C(C)=C/C(C)=O",stock,final_reaction=NAME)["found"]


def test_both_ordinary_sites_and_labelled_oxygen():
    ketone = "CCC(=[18O])C"
    expected = {Chem.CanonSmiles(s) for s in ("CC=C([18O]CC)C","CCC([18O]CC)=C")}
    result = octk.reaction_outcomes(ketone,NAME,"CCBr")
    assert {p for p, in result["outcomes"]} == expected and not result["major_outcomes"]
    target = sorted(expected)[0]
    r = plan(target,[ketone,"CCBr",SALT,"[K+].CCC[O-]"],final_reaction=NAME)
    assert len(r["steps"]) == 2
    for step in r["steps"].itertuples():
        assert len(step.enolate_paths) == 4
        assert len(step.other_products) == 3 and step.selectivity == "unranked"
        assert {p["mode"] for p in step.enolate_paths} == {"C","O"}
        assert {p["product"] for p in step.enolate_paths if p["mode"]=="O"} == expected


@pytest.mark.parametrize("donor,partner", [
    ("CC(=O)C(C)(C)C(C)=O","CI"),("O=C1CCCCC1","CI"),("CCC=O","CI"),
    ("CC(=O)CCO","CI"),("CC(=O)CCC(C)=O","CI"),(DONOR,"CC(C)Br"),
    (DONOR,"CC(C)(C)CBr"),(DONOR,"CCl"),(DONOR,"BrCCBr"),
])
def test_outside_scope(donor,partner):
    assert not octk.reaction_outcomes(donor,NAME,partner)["outcomes"]
