"""A matching endpoint cannot turn an acylated nitrogen into a free amine."""

import pytest
import organic_chemistry_toolkit as octk


def _plan(carbonyl, partner, target):
    return octk.plan_retrosynthesis(
        target, inventory=[carbonyl, partner], max_steps=1, max_nodes=20,
        stock_only=True, ai_assist=False, show=False)


@pytest.mark.parametrize("carbonyl, partner, target", [
    ("CC=O", "CC(N)=O", "CCNC(C)=O"),
    ("CC=O", "NC(=O)N", "CCNC(N)=O"),
    ("OCC=O", "CC(N)=O", "OCCNC(C)=O"),
    ("CC(C)=O", "CC(N)=O", "CC(C)NC(C)=O"),
])
def test_acylated_nitrogen_is_not_a_condensation_site(carbonyl, partner, target):
    for name in ("imine formation", "reductive amination"):
        assert not octk.reaction_outcomes(carbonyl, name, second=partner)["outcomes"]
    assert octk.predict_reaction(carbonyl, "primary amine/H+", second=partner)["candidates"].empty
    cuts = octk.retrosynthesis(target, check_forward=False, return_details=True)
    assert all(row["forward_reaction"] != "reductive amination" for row in cuts)
    assert not _plan(carbonyl, partner, target)["found"]


@pytest.mark.parametrize("carbonyl, partner, target", [
    ("CC=O", "CN", "CCNC"),
    ("CC=O", "Nc1ccccc1", "CCNc1ccccc1"),
    ("CC(C)=O", "CN", "CNC(C)C"),
    ("C=O", "Nc1ccccc1", "CNc1ccccc1"),
    ("CC=O", "C[15NH2]", "CC[15NH]C"),
])
def test_free_amine_replays_exactly(carbonyl, partner, target):
    assert octk.reaction_outcomes(carbonyl, "reductive amination", second=partner)["outcomes"] == [(target,)]
    route = _plan(carbonyl, partner, target)
    assert route["found"]
    assert route["steps"]["check"].tolist() == ["exact_match"]


def test_amide_elsewhere_does_not_mask_a_free_amine():
    partner = "NCC(N)=O"
    result = octk.reaction_outcomes("CC=O", "reductive amination", second=partner)
    assert result["outcomes"] == [("CCNCC(N)=O",)]
    prediction = octk.predict_reaction("CC=O", "primary amine/H+", second=partner)
    assert not prediction["candidates"].empty
