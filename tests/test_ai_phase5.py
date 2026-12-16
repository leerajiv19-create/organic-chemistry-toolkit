"""Offline checks of simulated AiZynthFinder output, without models or ZINC."""

from types import SimpleNamespace

import pytest

from organic_chemistry_toolkit import _retro_extras as ai


def test_worker_output_checked_against_explicit_stock(monkeypatch):
    monkeypatch.setattr(ai.Path, "is_file", lambda path: True)
    response = SimpleNamespace(returncode=0, stdout='[[["CC", ["C=C"]]]]')
    monkeypatch.setattr(ai.subprocess, "run", lambda *args, **kwargs: response)
    row = ai._ai_routes("CC", 1, inventory=["CCO"]).iloc[0]
    assert row.all_steps_replayed and row.missing_stock == ("C=C",)
    assert not row.exact_stock


def test_branch_replay_and_inventory_are_separate():
    target = "CCOC(C)=O"
    steps = [
        ("CCO", ["CCBr"]),
        ("CC(=O)O", ["CC#N"]),
        (target, ["OCC", "CC(O)=O"]),
    ]
    review = ai._review_routes([steps], target, 1)
    assert review.source.eq("AI proposal").all()
    assert review.all_steps_replayed.all()
    assert review.exact_stock.isna().all()
    assert review.proposal_status.eq("stock unchecked").all()
    missing = ai._audit_inventory(review, ["BrCC"])
    assert missing.missing_stock.tolist() == [("CC#N",)] * 3
    assert not missing.exact_stock.any()
    assert missing.all_steps_replayed.all()
    complete = ai._audit_inventory(review, ["BrCC", "N#CC"])
    assert complete.exact_stock.all()
    assert complete.proposal_status.eq("replayed from stock").all()
    assert review.exact_stock.isna().all()


def test_shared_intermediate_and_empty_inventory():
    target = "CCOC(C)=O"
    steps = [
        ("CCO", ["CCBr"]),
        ("CC(=O)O", ["OCC"]),
        (target, ["CCO", "CC(=O)O"]),
    ]
    review = ai._review_routes([steps], target, 1, inventory=[])
    assert review.connected.all() and review.all_steps_replayed.all()
    assert review.required_stock.tolist() == [("CCBr",)] * 3
    assert review.proposal_status.eq("missing stock").all()


@pytest.mark.parametrize("other", ["C/C=C\\C", "CC=CC", "[13CH3]/C=C/C"])
def test_exact_stock_and_target_include_isotopes_and_geometry(other):
    precursor = "C/C=C/C"
    route = [[("CCCC", [precursor])]]
    review = ai._review_routes(route, "CCCC", 1, inventory=[other])
    assert review.iloc[0].missing_stock == (precursor,)
    with pytest.raises(ValueError, match="requested target"):
        ai._review_routes([[(other, ["CC#CC"])]], precursor, 1)


@pytest.mark.parametrize("steps", [
    [("CCO", ["CCBr"]), ("CC", ["C=C"])],  # unrelated but replayable
    [("CC", ["CC"])],
    [("C=C", ["CC"]), ("CC", ["C=C"])],
    [("C=C", ["CC#C"]), ("C=C", ["C#C"]), ("CC", ["C=C"])],
    [("CCO", ["C=C"]), ("C=C", ["C#C"]), ("CC", ["CCO", "C=C"])],
])
def test_invalid_graph_cannot_supply_planner_hints(steps):
    valid = [("CC", ["C=C"])]
    review = ai._review_routes([valid, steps], "CC", 2, inventory=["C=C"])
    assert review.iloc[0].matching_templates
    bad = review[review.route == 2]
    assert not bad.connected.any()
    assert not bad.all_steps_replayed.any()
    assert not any(bad.matching_templates)
    assert bad.exact_stock.isna().all()


def test_stock_does_not_verify_unspecified_forward_stereo():
    target = "CC[C@H](C)O"
    route = [[(target, ["CCC(C)=O"])]]
    row = ai._review_routes(route, target, 1, inventory=["CC(=O)CC"]).iloc[0]
    assert row.exact_stock and not row.all_steps_replayed
    assert row.proposal_status == "unverified replay"


@pytest.mark.parametrize("inputs", [None, [], "CC", [""], [None], ["C=C garbage"]])
def test_bad_worker_data_fails_as_recoverable_value_error(inputs):
    with pytest.raises(ValueError):
        ai._review_routes([[("CC", inputs)]], "CC", 1)
