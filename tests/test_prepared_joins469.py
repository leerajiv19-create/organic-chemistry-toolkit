"""Post-review: verify actual branches and reject missing or asymmetric partners."""
import pytest
from rdkit import Chem

import organic_chemistry_toolkit as octk
from organic_chemistry_toolkit.route_planner import _aryl_alkyne_releases, _step


@pytest.mark.parametrize("halogen", ["Br", "I"])
def test_internal_alkyne_needs_both_steps_and_exact_feeds(halogen):
    target = "CC[C@H](F)CCc1ccc(C)cc1"
    halide = halogen + "c1ccc(C)cc1"
    alkyne = "C#C[C@@H](F)CC"

    def solve(donor, **kw):
        return octk.plan_retrosynthesis(target, [halide, donor], max_nodes=30,
            max_steps=2, stock_only=True, carbon_stock=True, first_match=True,
            strict_stereo=True, show=False, **kw)
    plan = solve(alkyne)
    assert plan["steps"].reaction.tolist() == ["Sonogashira coupling", "alkyne complete hydrogenation"]
    assert len(plan["steps"].iloc[-1].route_origins) == 12
    assert not solve(alkyne.replace("@@", "@"))["found"]
    assert not solve(alkyne, exclude=["Sonogashira coupling"])["found"]


def test_two_preparations_require_four_operations():
    goal = "CCOC(=O)CCCc1ccccc1"
    stock = {"CCO", "C#CCC(=O)O", "Nc1ccccc1"}
    incoming = {"Brc1ccccc1": [(("Nc1ccccc1",), "proposal")],
                "C#CCC(=O)OCC": [(("CCO", "C#CCC(=O)O"), "esterification")]}
    assert not list(_aryl_alkyne_releases(goal, stock, incoming, 3))
    block, = _aryl_alkyne_releases(goal, stock, incoming, 4)
    assert len(block) == 1 and block[0]["inputs"] == (Chem.CanonSmiles("CCOC(=O)CC#Cc1ccccc1"),)
    assert not list(_aryl_alkyne_releases(goal, stock - {"CCO"}, incoming, 4))
    assert not list(_aryl_alkyne_releases(goal.replace("CCCc", "C=CCc"), stock, incoming, 4))


def test_equivalent_piperazine_nitrogens_only():
    rx = "aryl halide amination"
    step = _step(("Brc1ccccc1", "N1CCNCC1"), rx, Chem.CanonSmiles("c1ccccc1N1CCNCC1"), "")
    assert "bis-arylation" in str(step["cautions"])
    for amine in ("N1CCNC(C)C1", "N1CC[15NH]CC1"):
        groups = octk.reaction_outcomes("Brc1ccccc1", rx, amine)["outcomes"]
        assert len(groups) == 2
        for group in groups:
            assert not _step(("Brc1ccccc1", amine), rx, group[0], "")
