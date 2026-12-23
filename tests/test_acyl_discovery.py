"""Whole-mixture ester trajectories, including chemically wrong balanced edits."""

import pytest
from rdkit import Chem

import organic_chemistry_toolkit as octk
from organic_chemistry_toolkit import _acyl_discovery as acyl
from organic_chemistry_toolkit import _discovery as d
from organic_chemistry_toolkit import _path_review as review


def _checked(start, expected, depth):
    result = review._review_search(start, depth, 80)
    assert not result["rejected"]
    path, = [p for p in result["paths"] if p["smiles"] == Chem.CanonSmiles(expected)]
    assert d._replay(start, path["steps"]) == path["smiles"]
    assert all(d._audit_step(s) for s in path["steps"])
    return path["steps"]


@pytest.mark.parametrize("start, expected", [
    ("CC(=O)OCC.[Na+].[18OH-]", "CC(=O)[18O-].CCO.[Na+]"),
    ("COC=O.N", "CO.NC=O"),
    ("CCOC(=O)c1ccccc1.CN", "CCO.CNC(=O)c1ccccc1"),
    ("C[C@H](F)C(=O)OC.CNC", "C[C@H](F)C(=O)N(C)C.CO"),
    ("CC(=O)OC.N1CCCC1", "CC(=O)N1CCCC1.CO"),
])
def test_ester_collapse_and_proton_transfer(start, expected):
    steps = _checked(start, expected, 3)
    assert [s["kind"] for s in steps] == [
        "carbonyl addition", "carbonyl reformation", "proton transfer"]
    assert "[O-]" in steps[0]["after"] and "[O-]" in steps[1]["after"]
    # The transferred H starts on the incoming nucleophile and ends on OR.
    incoming = steps[0]["transfers"][0]["source"]
    leaving = steps[1]["transfers"][1]["target"]
    accept, release = steps[2]["transfers"]
    assert accept["source"] == leaving
    assert release["source"] == [incoming, accept["target"][1]]


def test_acid_hydrolysis_needs_activation_and_returns_catalyst():
    steps = _checked("CC(=O)OC.[OH3+].O", "CC(=O)O.CO.[OH3+]", 6)
    assert [s["kind"] for s in steps] == [
        "proton transfer", "carbonyl addition", "proton transfer",
        "proton transfer", "carbonyl reformation", "proton transfer"]
    assert "=[OH+]" in steps[0]["after"]
    assert steps[3]["transfers"][0]["source"] == steps[4]["transfers"][1]["target"]
    assert "=[OH+]" in steps[4]["after"]


def test_acid_workup_after_saponification():
    # Two inventories: add acid only after base hydrolysis has completed.
    salt = _checked("CC(=O)OC.[OH-].[Na+]", "CC(=O)[O-].CO.[Na+]", 3)[-1]["after"]
    _checked(salt + ".[OH3+].[Cl-]", "CC(=O)O.CO.O.[Na+].[Cl-]", 1)


def test_ammonia_partner_and_leaving_alcohol_replay(monkeypatch):
    ester = "CCOC(=O)c1ccccc1"
    goal = "[15NH2]C(=O)c1ccccc1"
    opts = dict(final_reaction=acyl._AMMONOLYSIS, max_steps=1, stock_only=True,
                carbon_stock=True, forward_depth=0, show=False)
    step, = octk.plan_retrosynthesis(goal, [ester, "[15NH3]"], **opts)["steps"].itertuples()
    assert step.coproducts == ("CCO",) and step.check == "exact_match"
    assert not octk.plan_retrosynthesis(goal, [ester, "N"], **opts)["found"]
    monkeypatch.setattr(acyl, "_verified_ammonolysis", lambda _: {(goal, "CO")})
    assert not octk.reaction_outcomes(ester, acyl._AMMONOLYSIS, "[15NH3]")["outcomes"]


def test_one_equivalent_can_reach_either_ester_site():
    result = review._review_search("COC(=O)CC(=O)OCC.[OH-]", 3, 80)
    assert not result["rejected"] and not result["truncated"]
    endpoints = {p["smiles"] for p in result["paths"] if len(p["steps"]) == 3}
    assert endpoints == {Chem.CanonSmiles(s) for s in (
        "CO.[O-]C(=O)CC(=O)OCC", "CCO.COC(=O)CC(=O)[O-]")}


@pytest.mark.parametrize("start", [
    "CC(=O)OC.O", "CC(=O)OC.C[O-]", "CC(=O)OC.CN(C)C", "CC(=O)OC.[NH4+]",
    "CC(=O)OC.CC(N)=O", "CC(=O)OC.NS(=O)(=O)C", "CC(=O)OC.Nc1ccccc1",
    "CC(=O)O.N", "CC(=O)N.[OH-]", "COC(=O)OC.N", "CC(=O)OC(=O)C.N",
    "CC([O-])(OC)C", "CC([O-])(NC)O", "CC(O)(O)OC",
])
def test_no_unsupported_addition_or_collapse(start):
    assert not any(kind.startswith("carbonyl") for kind, _ in d._moves(d._start(start)))


@pytest.mark.parametrize("start, kind, moves", [
    ("CC(=O)OC.O", "carbonyl addition", [(5, (5, 1)), ((1, 2), 2)]),
    ("CC(=O)OC.CN(C)C", "carbonyl addition", [(6, (6, 1)), ((1, 2), 2)]),
    ("CC([O-])(NC)O", "carbonyl reformation", [(2, (2, 1)), ((1, 3), 3)]),
    ("CC([O-])(OC)O", "carbonyl reformation", [(2, (2, 1)), ((1, 5), 5)]),
    ("CC(O)(OC)O", "carbonyl reformation", [(2, (2, 1)), ((1, 3), 3)]),
])
def test_review_rejects_balanced_but_unsupported_moves(start, kind, moves, monkeypatch):
    _, step = d._step(d._start(start), kind, moves)
    assert d._audit_step(step)
    monkeypatch.setattr(d, "_moves", None)
    with pytest.raises(ValueError):
        review._exam_step(step)
    with pytest.raises(ValueError):
        d._replay(start, [step])
