"""Exact inputs, alternative structures and atom origins for the new net rules."""
import pytest
from rdkit import Chem

import organic_chemistry_toolkit as octk
from organic_chemistry_toolkit import _closures474 as rules


@pytest.mark.parametrize("name,feeds,target", [
    (rules._ACID, ["CC(=O)O", "[15NH2]c1ccccc1[34SH]"], "Cc1[15n]c2ccccc2[34s]1"),
    (rules._ALDEHYDE, ["CC=O", "Nc1ccc(F)cc1S"], "CC1Nc2ccc(F)cc2S1"),
    (rules._OXIDIZE, ["CC1Nc2ccc(F)cc2S1"], "Cc1nc2ccc(F)cc2s1"),
    (rules._OXAZOLINE, ["CC(=O)N[C@H](C)C[18OH]"], "CC1=N[C@H](C)C[18O]1"),
    (rules._THIOL, ["CC(=O)NN", "S=[13C]=S"], "Cc1nn[13c](S)o1"),
    (rules._THIONE, ["CC(=O)NN", "S=[13C]=S"], "Cc1n[nH][13c](=S)o1"),
    (rules._DIAMINE, ["Clc1ccncc1", "NCCN"], "NCCNc1ccncc1"),
])
def test_round_trip(name, feeds, target):
    goal = Chem.CanonSmiles(target)
    assert any(cut["forward_reaction"] == name and cut["forward_status"] == "exact_match"
               and sorted(cut["precursors"]) == sorted(map(Chem.CanonSmiles, feeds))
               for cut in octk.retrosynthesis(goal, return_details=True))
    plan = octk.plan_retrosynthesis(goal, feeds, max_steps=1, stock_only=True,
                                    carbon_stock=True, show=False)
    step, = plan["steps"].itertuples()
    assert step.reaction == name
    assert {v[1] for v in step.route_origins.values()} == set(map(Chem.CanonSmiles, feeds))
    if name in (rules._THIOL, rules._THIONE):
        assert step.selectivity == "unranked" and len(step.other_products) == 1
        assert step.other_products[0] != (goal, "S")


@pytest.mark.parametrize("name,feeds", [
    (rules._ACID, ["CC(=O)O", "Nc1cccc(S)c1"]),
    (rules._ACID, ["CC(=O)O", "Nc1ccccc1SC"]),
    (rules._ACID, ["OC(=O)CS", "Nc1ccccc1S"]),
    (rules._ALDEHYDE, ["CC(C)=O", "Nc1ccccc1S"]),
    (rules._OXIDIZE, ["CC1(C)Nc2ccccc2S1"]),
    (rules._OXAZOLINE, ["CC(=O)NCCC(O)C"]),
    (rules._OXAZOLINE, ["CC(=O)NC(N(C)C)CO"]),
    (rules._THIONE, ["CC(=O)NNC", "S=C=S"]),
    (rules._DIAMINE, ["Clc1cccnc1", "NCCN"]),
    (rules._DIAMINE, ["Clc1ccnc(Cl)c1", "NCCN"]),
    (rules._DIAMINE, ["Clc1ccnc(F)c1", "NCCN"]),
])
def test_outside_scope(name, feeds):
    assert not octk.reaction_outcomes(feeds[0], name, *feeds[1:])["outcomes"]


def test_oxidation_is_separate():
    def plan(limit):
        return octk.plan_retrosynthesis("CCc1nc2ccccc2s1", ["CCC=O", "Nc1ccccc1S"],
            max_steps=limit, stock_only=True, carbon_stock=True, first_match=True, show=False)
    assert not plan(1)["found"]
    assert plan(2)["steps"].reaction.tolist() == [rules._ALDEHYDE, rules._OXIDIZE]
