import pytest
from rdkit import Chem
import organic_chemistry_toolkit as octk
from organic_chemistry_toolkit import _partners512 as p


@pytest.mark.parametrize("side", ["CC", "C4CC4"])
def test_polyfluoro_quinolone(side):
    start = f"COC(=O)c1cn({side})c2c(F)c(F)c(F)cc2c1=O"
    amine = "O[C@H]1CC[15NH]C1"
    goal = Chem.CanonSmiles(f"O[C@H]1CC[15N](c2c(F)c3n({side})cc(C(=O)OC)c(=O)c3cc2F)C1")
    result = octk.reaction_outcomes(start, p._QUINOLONE, amine)
    assert (goal, "F") in result["outcomes"]
    assert not result["major_outcomes"]
    assert any(c["forward_reaction"] == p._QUINOLONE and c["forward_status"] == "exact_match"
               and set(c["precursors"]) == set(map(Chem.CanonSmiles, (start, amine)))
               for c in octk.retrosynthesis(goal, return_details=True))


@pytest.mark.parametrize("feed,amine", [
    ("Fc1ccccc1", "C1CNCC1"),
    ("COC(=O)c1cn(CC)c2c(F)c(F)c(F)cc2c1=O", "O=C1CCCN1"),
    ("COC(=O)c1cn(CC)c2c(F)c(F)c(F)cc2c1=O", "NC1CCNC1"),
    ("COC(=O)c1cn(CCCl)c2c(F)c(F)c(F)cc2c1=O", "C1CNCC1"),
    ("COC(=O)c1cn(CC)c2c(F)c(F)c(F)cc2c1=O", "CN1CCCC1"),
])
def test_quinolone_scope(feed, amine):
    assert not octk.reaction_outcomes(feed, p._QUINOLONE, amine)["outcomes"]


@pytest.mark.parametrize("tail", ["O", "[O-]", "OC"])
@pytest.mark.parametrize("reaction,donor,group", [
    ("alcohol mesylation", (), "C"), ("alcohol tosylation", (), "c1ccc(C)cc1"),
    ("alcohol activation with sulfonyl chloride", ("CS(=O)(=O)Cl",), "C"),
])
def test_free_carboxylate_competes_with_alcohol(reaction, donor, group, tail):
    from organic_chemistry_toolkit.route_planner import _step
    alcohol = "OCCc1ccc(C(=O)" + tail + ")cc1"
    goal = Chem.CanonSmiles("O=S(=O)(" + group + ")" + alcohol)
    step = _step((alcohol, *donor), reaction, goal, "competition")
    assert bool(step) == (tail == "OC")
