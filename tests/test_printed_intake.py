import pytest

from organic_chemistry_toolkit import dashboard
from organic_chemistry_toolkit._answer_key import _Part
from organic_chemistry_toolkit._problem import _parse_problem
from organic_chemistry_toolkit._worked_reaction import _worked_reaction


def _field(panel, label):
    todo = [panel]
    while todo:
        node = todo.pop()
        if getattr(node, "description", None) == label:
            return node
        todo.extend(reversed(getattr(node, "children", ())))
    raise AssertionError(label)


def test_printed_text_transfers_and_clears_when_switching_back():
    ui = dashboard("Problems")
    tabs = ui.children[1]
    for description, expected in [("1. NaH 2. CH3I", "CCOC"), ("HCl", "CCCl")]:
        tabs.selected_index = tabs.titles.index("Problems")
        panel = tabs.children[tabs.selected_index]
        substrate = "CCO" if description != "HCl" else "C=C"
        _field(panel, "Problem text").value = f"Substrate: {substrate}\nReagent: {description}"
        _field(panel, "Open problem").click()
        assert tabs.titles[tabs.selected_index] == "Reactions"
        reactions = tabs.children[tabs.selected_index]
        assert _field(reactions, "Typed reagent").value == (description if description != "HCl" else "")
        _field(reactions, "Predict reaction").click()
        assert (expected,) in ui.last_result["candidates"].products.tolist()


def test_named_partner_indexing_and_replay():
    _, data = _parse_problem("Substrate: C=CC#N\nReagent: 1,3-butadiene, heat")
    assert "partner" not in data
    report, text, drawings = _worked_reaction(data)
    assert drawings[:2] == [("C=CC=C", "Input 1"), ("C=CC#N", "Input 2")]
    assert "1,3-butadiene, heat" in text and report["mechanism_status"] == "complete"
    _, data = _parse_problem("Substrate: OCCO\nReagent: propanal, TsOH")
    assert _worked_reaction(data)[2][1] == ("CCC=O", "Partner from reagent")


def test_review_redraw_matches_worked_input_order(monkeypatch):
    from rdkit import Chem

    from organic_chemistry_toolkit import _reaction_view

    tabs = dashboard("Problems").children[1]
    panel = tabs.children[tabs.selected_index]
    seen = []
    draw = _reaction_view._drawing

    def record(mol, name, numbered):
        seen.append((Chem.MolToSmiles(mol), name, numbered))
        return draw(mol, name, numbered)

    monkeypatch.setattr(_reaction_view, "_drawing", record)
    _field(panel, "Problem text").value = "Substrate: C=CC#N\nReagent: 1,3-butadiene, heat"
    _field(panel, "Add Problem text").click()
    seen.clear()
    _field(panel, "Preview inputs").click()
    assert seen == [("C=CC=C", "Input 1", True), ("C=CC#N", "Input 2", True)]


def test_scoped_negative_is_not_an_abstention():
    for s, state in [("CC#CC=CC", "Calculated"), ("CC", "Limited")]:
        part = _Part(1, "1", "", f"Substrate: {s}\nReagent: maleic anhydride\nRequest: major product")
        part.review()
        part.run()
        assert part.state == state
        assert ("No reaction expected" in part.explanation) == (state == "Calculated")


@pytest.mark.parametrize("fields", [
    "1,3-butadiene, heat\nPartner: C=C", "1. NaH 3. MeI", "Diels-Alder",
    "propanal, TsOH\nPartner: CC=O", "Br2, 10 °C\nTemperature: 40",
    "N-acetyl-L-alanine, DCC, THF\nSolvent: water",
])
def test_intake_rejects_conflicting_or_incomplete_fields(fields):
    with pytest.raises(ValueError):
        _parse_problem(f"Substrate: C=CC#N\nReagent: {fields}")
