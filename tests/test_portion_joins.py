from copy import deepcopy

import pytest
from rdkit import Chem

import organic_chemistry_toolkit as octk
from organic_chemistry_toolkit._route_competition import _competition
from organic_chemistry_toolkit._scheme_graph import _from_route, _solve


def plan(target, stock, **options):
    return octk.plan_retrosynthesis(target, stock, search="bidirectional", first_match=True,
                                    max_nodes=30, carbon_stock=True, review_competition=True,
                                    show=False, **options)


@pytest.mark.parametrize("salt,partner,target,leaving,metal", [
    ("CC[O-].[Na+]", "CCCBr", "CCOCCC", "[Br-]", "[Na+]"),
    ("[K+].CC[18O-]", "CCCOS(=O)(=O)C", "CC[18O]CCC", "CS(=O)(=O)[O-]", "[K+]"),
    ("[Na+].[C-]#C", "CC[C@H](C)CCBr", "CC[C@H](C)CCC#C", "[Br-]", "[Na+]"),
    ("CC#[C-].[K+]", "CCOS(=O)(=O)C", "CCC#CC", "CS(=O)(=O)[O-]", "[K+]"),
])
def test_intact_salts(salt, partner, target, leaving, metal):
    report = plan(target, [partner,salt], max_steps=1)
    step, = report["steps"].itertuples()
    assert step.forward_product == Chem.CanonSmiles(target)
    assert step.input_portions == (1,0)
    assert set(step.coproducts) == {leaving,metal}
    assert step.selectivity == "unranked"
    review, = report["competition"].itertuples()
    assert review.exact_match and review.condition_alternatives
    assert _solve(_from_route(report["steps"].to_dict("records")))["answers"]


@pytest.mark.parametrize("salt,partner", [
    ("CC[O-]", "CCBr"), ("CC[O-].[Li+]", "CCBr"), ("CC[O-].[Na+].O", "CCBr"),
    ("CC[O-].[Na+]", "CC(C)Br"), ("CC[O-].[Na+]", "CC(C)(C)CBr"),
    ("CC[O-].[Na+]", "OCCCBr"), ("CC[O-].[Na+]", "BrCC(=O)C"),
    ("CC[O-].[Na+]", "BrCCC1CO1"), ("CC[O-].[Na+]", "BrCCCl"),
    ("CC[O-].[Na+]", "C=CCBr"), ("CC[O-].[Na+]", "CCBr.C"),
])
def test_salt_scope(salt, partner):
    assert not octk.reaction_outcomes(
        salt, "explicit alkoxide displacement of primary halide", partner)["outcomes"]


def test_hydrogenation_needs_verified_alkyne():
    stock = ["C#C","CCCBr","CCBr"]
    result = plan("CCCCCCC",stock,max_steps=3, final_reaction="alkyne complete hydrogenation")
    assert result["competition"].exact_match.all()
    assert result["steps"].reaction.tolist() == ["acetylide alkylation"]*2 + ["alkyne complete hydrogenation"]
    assert len(set(result["steps"].iloc[-1].traced_portions.values())) == 7
    assert not plan("CCCCCCC",stock,max_steps=2)["found"]
    assert not plan("CCCCCCC",stock,max_steps=3,exclude="acetylide alkylation")["found"]


def test_batched_reagent_must_be_consumed_from_distinct_portions():
    stock = ["CCCC(=O)O","CO","CCBr","BrCC"]
    target = "CCC(O)(CC)CCC"
    result = plan(target,stock,max_steps=4)
    assert result["found"] and result["competition"].exact_match.all()
    steps = result["steps"]
    prep = steps.query("reaction == 'Grignard formation'").iloc[0]
    assert [slots for slots, trace in prep.portion_batches] == [(2,), (3,)]
    assert sorted(i for i,j in steps.iloc[-1].traced_portions.values()) == [0]*4+[2]*2+[3]*2
    assert not plan(target,stock[:-1],max_steps=4)["found"]
    rows = deepcopy(steps.to_dict("records"))
    rows[prep.step-1]["portion_batches"] = prep.portion_batches[:1]*2
    assert not _competition(type(steps)(rows)).exact_match.any()
    with pytest.raises(ValueError,match="Inconsistent"):
        _from_route(rows)
    rows = deepcopy(steps.to_dict("records"))
    rows[-1]["route_origins"][0] = ("starting material", "CO", 0)
    assert not _competition(type(steps)(rows)).exact_match.any()


def test_repeated_oxidation_consumes_both_portions_in_freeform():
    target = "CCC(=O)OC(=O)CC"
    r = plan(target, ["CCCO","OCCC"], max_steps=2, final_reaction="anhydride condensation")
    first, last = r["steps"].itertuples()
    assert len(first.portion_batches)==2 and last.input_portions==(None,None)
    assert len(set(last.traced_portions.values()))==6
    board = _from_route(r["steps"].to_dict("records"))
    left,right,join = board["arrows"]
    assert left[0]!=right[0] and join[:2]==[left[2],right[2]]
    assert _solve(board)["answers"]
    assert not plan(target,["CCCO"], max_steps=2)["found"]


def test_convergent_join_precedes_hydrogenation():
    target, stock = "CCN1CCC(CC)CC1", ["OC(C)C1CCNCC1", "CCO"]
    r = plan(target,stock,max_steps=4)
    assert r["competition"].exact_match.all() and not r["limited"]
    assert r["steps"].iloc[2].depends_on == (1,2)
    assert r["steps"].iloc[-1].reaction == "alkene hydrogenation"
    assert len(set(r["steps"].iloc[-1].traced_portions.values()))==9
    assert not plan(target,stock,max_steps=3,final_reaction="alkene hydrogenation")["found"]


def test_stereo_and_exclusion_apply_to_post_join_reduction():
    stock = ["CC(=O)c1ccc(O)cc1","CI"]
    reduction = "NaBH4 ketone reduction"
    r = plan("CC(O)c1ccc(OC)cc1",stock,max_steps=2,final_reaction=reduction)
    assert r["steps"].reaction.tolist()==["phenol Williamson synthesis",reduction]
    assert not plan("C[C@H](O)c1ccc(OC)cc1",stock,max_steps=2,final_reaction=reduction)["found"]
    assert not plan("CCCCN1CCCCC1",["C=CCCBr","C1CNCCC1"],max_steps=2,
                    exclude="alkene hydrogenation")["found"]
