import pytest

from organic_chemistry_toolkit import _route_competition as competition
from organic_chemistry_toolkit import plan_retrosynthesis, reaction_outcomes
from organic_chemistry_toolkit._route_competition import _competition


def _steps(target, inventory, max_steps=1, **kwargs):
    return plan_retrosynthesis(
        target, inventory, stock_only=True, show=False, max_steps=max_steps, **kwargs
    )["steps"]


def test_coproducts_keep_multiplicity_and_do_not_compete():
    result = _competition(_steps("CCO", ["CCOC(C)=O"])).set_index("reaction")
    hydrolysis = result.loc["ester hydrolysis"]
    assert hydrolysis.intended_set == ("CC(=O)O", "CCO")
    assert hydrolysis.coproducts == ("CC(=O)O",)
    reduction = result.loc["LiAlH4 ester reduction"]
    assert reduction.intended_set == ("CCO", "CCO")
    assert reduction.coproducts == ("CCO",)
    assert not any(result.alternative_sets) and not any(result.major_sets)
    assert result.preference.eq("unranked").all()


def test_disfavored_template_and_single_match_are_distinct():
    result = _competition(_steps("CCCO", ["C=CC"])).set_index("reaction")
    row = result.loc["alkene hydration"]
    assert row.preference == "disfavored"
    assert row.alternative_sets == row.major_sets == (("CC(C)O",),)
    assert row.alternative_labels == ("major",)
    assert "minor" in row.evidence and "Markovnikov" in row.evidence
    assert result.loc["terminal alkene hydroboration"].preference == "unranked"


@pytest.mark.parametrize("target,other", [("C=CCC", "CC=CC"), ("CC=CC", "C=CCC")])
def test_elimination_compares_under_selected_base(target, other):
    row = _competition(_steps(target, ["CC(Br)CC"])).iloc[0]
    assert row.preference == "major" and row.major_sets == ((target,),)
    assert row.alternative_sets == ((other,),)
    assert row.planner_selectivity == "favored"


def test_forward_replay_is_not_a_stereo_guarantee():
    row = _competition(_steps("C[C@H](O)CC", ["CCC(C)=O"], strict_stereo=False)).iloc[0]
    assert row.status == "reproduced" and not row.exact_match
    assert row.forward_product == "CCC(C)O" and "@" in row["product"]
    steps = _steps("C/C=C/C", ["CC#CC"])
    steps["forward_product"] = steps["product"] = r"C/C=C\C"
    mismatch = _competition(steps).iloc[0]
    assert mismatch.status == "unknown" and not mismatch.exact_match
    assert not mismatch.intended_set and mismatch.alternative_sets == (("C/C=C/C",),)


def test_shared_steps_replayed_once_and_every_displayed_step_retained(monkeypatch):
    steps = _steps("CCOC(C)=O", ["CCBr", "CC#N"], max_steps=3)
    calls = []

    def replay(*args, **kwargs):
        calls.append(args)
        return reaction_outcomes(*args, **kwargs)

    monkeypatch.setattr(competition, "reaction_outcomes", replay)
    result = _competition(steps)
    assert len(calls) == len(set(calls)) < len(steps)
    keys = ["route", "step", "reaction", "product", "forward_product"]
    assert result[keys].equals(steps[keys])
    assert result.exact_match.all() and result.status.eq("reproduced").all()
    empty = _competition(_steps("CCO", ["CCO"]))
    assert empty.empty and empty.columns.equals(result.columns)


def test_blocked_and_unknown_steps_keep_their_rows():
    steps = _steps("CCO", ["CCOC(C)=O"]).copy()
    steps["inputs"] = [("CCC=O", "O=CCC[Mg]Br"), ("CCO",)]
    steps["reaction"] = ["Grignard addition", "unknown template"]
    result = _competition(steps)
    assert result.status.tolist() == ["blocked", "unknown"]
    assert "electrophile" in result.evidence.iloc[0]
    assert not any(result.intended_set) and result.preference.eq("unknown").all()


def test_match_limit_prevents_conclusive_ranking(monkeypatch):
    steps = _steps("CCCO", ["C=CC"]).query("reaction == 'alkene hydration'")

    def limited(*args, **kwargs):
        return reaction_outcomes(*args, **kwargs, max_outcomes=1)

    monkeypatch.setattr(competition, "reaction_outcomes", limited)
    row = _competition(steps).iloc[0]
    assert row.hit_match_cap and row.status == "truncated"
    assert row.preference == "unknown"
