import pytest
from rdkit import Chem

from organic_chemistry_toolkit import plan_retrosynthesis, reaction_outcomes


def _plan(target, stock, steps, **options):
    return plan_retrosynthesis(target, stock, max_steps=steps, carbon_stock=True,
                               show=False, **options)


def test_methyl_carbon_must_be_supplied_for_traced_routes():
    target = "C[C@H]1[C@H](O)CCC1"
    start = "OC1CCCC1"
    options = {"required_start": start, "max_nodes": 30}
    for stock in ([start], [start, "CC[Mg]Br"]):
        assert not _plan(target, stock, 4, **options)["found"]
    traced = _plan(target, [start, "C[Mg]Br"], 4, **options)
    assert traced["routes"].outside_stock.tolist() == [0]
    assert traced["steps"].reaction.tolist() == [
        "PCC secondary alcohol oxidation", "Grignard addition",
        "alcohol dehydration", "internal alkene hydroboration"]
    named = plan_retrosynthesis(target, [start], stock_only=True, max_steps=4, show=False, **options)
    assert named["routes"].outside_stock.tolist() == [1]
    assert "not traced to stock" in str(named["steps"].iloc[1].cautions)


def test_dehydration_hydrogenation_uses_available_intermediate():
    result = _plan("CCc1ccccc1", ["OCCc1ccccc1"], 2)
    assert result["steps"].reaction.tolist() == ["alcohol dehydration", "alkene hydrogenation"]
    assert result["steps"].iloc[1].inputs == ("C=Cc1ccccc1",)
    assert not result["routes"].outside_stock.any()


@pytest.mark.parametrize("target,stock,steps,ending", [
    ("CCCCc1ccccc1", ["O=Cc1ccccc1", "CCCO"], 4, "Mozingo reduction"),
    ("CCCCC1CCCCC1", ["O=CC1CCCCC1", "CCCO"], 4, "Mozingo reduction"),
    ("CCCCCC", ["CCC=O", "CCCO"], 4, "Mozingo reduction"),
    ("CCCCc1ccc(F)cc1", ["O=Cc1ccc(F)cc1", "CCCO"], 4, "Mozingo reduction"),
    ("CCC[C@@H](C)CC", ["CC=O", "CC[C@H](C)CO"], 4, "Mozingo reduction"),
    ("CCCC(=O)c1ccccc1", ["C1CSC(c2ccccc2)SC1", "CCCO"], 3, "dithiane hydrolysis"),
    ("CCCCC(=O)CC", ["CCC1SCCCS1", "CCCCO"], 3, "dithiane hydrolysis"),
])
def test_autonomous_dithiane_routes_replay_from_exact_stock(target, stock, steps, ending):
    result = _plan(target, stock, steps)
    assert result["status"] == "stock matched"
    assert not result["limited"]
    route = result["routes"].iloc[0]
    assert route.steps == steps and route.outside_stock == 0
    assert route.stock_carbons == sum(a.GetAtomicNum() == 6 for a in Chem.MolFromSmiles(target).GetAtoms())
    if steps == 4:
        assert route.longest_branch == 3
    path = result["steps"].query("route == 1")
    assert list(path.reaction.tail(2)) == ["dithiane alkylation", ending]
    available = {Chem.CanonSmiles(s) for s in stock}
    assert set(route.starting_materials) == available
    for step in path.itertuples():
        assert set(step.inputs) <= available
        replay = reaction_outcomes(step.inputs[0], step.reaction, *step.inputs[1:])
        assert (step.product,) in replay["outcomes"]
        assert step.check == "exact_match"
        available.add(step.product)
    assert path.iloc[-1]["product"] == Chem.CanonSmiles(target)


def test_oxidize_one_alcohol_and_activate_the_other():
    stock = ["OCC1CCCCC1", "CCCO"]
    target = "CCCCC1CCCCC1"
    result = _plan(target, stock, 5)
    assert result["status"] == "stock matched"
    assert result["routes"].iloc[0].longest_branch == 4
    assert "PCC primary alcohol oxidation" in set(result["steps"].reaction)
    assert not _plan(target, stock, 4)["found"]


def test_wrong_hand_and_wrong_chain_do_not_close_the_cut():
    for alcohol in ("CC[C@@H](C)CO", "CCC(C)CO", "CCCO"):
        assert not _plan("CCC[C@@H](C)CC", ["CC=O", alcohol], 4)["found"]


def test_reverse_only_bridge_still_checks_both_branches_and_filters():
    target, stock = "CCCCC1CCCCC1", ["O=CC1CCCCC1", "CCCO"]
    result = _plan(target, stock, 4, forward_depth=0, via="CCCBr")
    assert result["found"] and not result["forward_expanded"]
    for options in ({"exclude": "dithiane formation"}, {"exclude": "dithiane alkylation"},
                    {"exclude": "Mozingo reduction"}, {"protection": False},
                    {"final_reaction": "alkene hydrogenation"}, {"via": "CCBr"}):
        assert not _plan(target, stock, 4, **options)["found"]
    limited = _plan(target, stock, 4, max_nodes=1)
    assert limited["limited"] and limited["expanded"] == 1 and not limited["found"]
