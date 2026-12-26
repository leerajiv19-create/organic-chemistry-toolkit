"""Regression cases for the second Skydive dashboard review."""
import pandas as pd
import pytest

import organic_chemistry_toolkit as octk
from organic_chemistry_toolkit import planning
from organic_chemistry_toolkit._sequence_engine import _simulate_sequence
from organic_chemistry_toolkit.route_planner import _cautions


@pytest.mark.parametrize("start, product", [("CCO", "CC=O"), ("CCCO", "CCC=O")])
def test_pcc_single_alcohol_is_not_its_own_competitor(start, product):
    result = _simulate_sequence(start, [{"reagent": "PCC", "solvent": "CH2Cl2"}])
    branch, = result["branches"]
    assert branch["products"] == [product]
    assert "competing primary alcohol" not in " ".join(branch["history"][0]["notes"])


def test_pcc_still_flags_primary_site_when_secondary_alcohol_is_present():
    result = octk.predict_reaction("OCCC(O)C", "PCC", show=False)
    assert "competing primary alcohol" in " ".join(result["notes"])


@pytest.mark.parametrize("count", [1, 3])
def test_plan_tables_only_show_ranked_routes(monkeypatch, count):
    shown = []
    monkeypatch.setattr(planning, "display", shown.append)
    graph = octk.plan_synthesis("CC(O)CC", "CCC(C)=O", 2, 100, top_n=count)
    summary, details = [x for x in shown if isinstance(x, pd.DataFrame)]
    assert len(details) == len(summary) == count
    assert details.Route.tolist() == list(summary.index)
    assert details.Reaction.tolist() == [r["steps"][0] for r in graph.graph["routes"]]
    if count == 3:
        options = octk.synthesis_route_table(graph, graph.graph["path"])
        assert len(options) > count and graph.graph["hit_node_cap"]


def test_two_ranked_paths_keep_coproduct_with_correct_step(monkeypatch):
    shown = []
    monkeypatch.setattr(planning, "display", shown.append)
    octk.plan_synthesis("CCOC(C)=O", "CC=O", 2, 100, top_n=2, expand_byproducts=True,
                        reactions=["ester hydrolysis", "PCC primary alcohol oxidation",
                                   "primary alcohol to aldehyde"])
    summary, details = shown[:2]
    assert len(summary) == 2
    for number, steps in details.groupby("Route"):
        assert steps.Step.tolist() == [1, 2]
        assert steps.Reaction.tolist() == summary.loc[number, "steps"]
        assert steps["Other products (SMILES)"].tolist() == ["CC(=O)O", ""]


def test_retrosynthesis_headings_not_detached_from_values(monkeypatch, capsys):
    from organic_chemistry_toolkit import dashboard_ui

    shown = []
    monkeypatch.setattr(dashboard_ui, "display", shown.append)
    for allowed in (1, 4):
        result = octk.plan_retrosynthesis("CCCC(=O)NCC", ["C=CCC(=O)OCC", "CCBr"],
            max_steps=allowed, max_nodes=30, stock_only=True, exclude=["halide to primary amine"],
            show=False)
        assert bool(result["found"]) == (allowed == 4)
        dashboard_ui._show_tool_value("plan_retrosynthesis", result)
        assert not set(capsys.readouterr().out.splitlines()).intersection(result)
        assert any("Carbon skeletons" in str(getattr(x, "data", "")) for x in shown)
        shown.clear()


def test_enolate_cautions_follow_donor_and_electrophile():
    notes = " ".join(_cautions("enolate alkylation", ("CC=O", "CC(O)CCBr")))
    assert "free OH" in notes and "self-aldol" in notes
    other = " ".join(_cautions("enolate alkylation", ("CC(C)=O", "CCOCCBr")))
    assert "free OH" not in other and "self-aldol" not in other


def test_workup_and_step_guides():
    from organic_chemistry_toolkit._route_view import _guidance

    rx = "Grignard epoxide opening"
    notes = _cautions(rx, ("CC1(c2ccc[c]([Mg]Br)c2)OCCO1", "C1CO1"))
    assert "ketal prematurely" in " ".join(notes)
    assert "after ring opening" in _guidance(rx)
    assert "carboxylate oxygen" in _guidance("carboxylate SN2 ester formation with a primary alkyl bromide")
