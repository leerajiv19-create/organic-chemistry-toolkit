import ipywidgets as w
import pytest

from organic_chemistry_toolkit import dashboard
from organic_chemistry_toolkit._practice_view import _grade_products


def _walk(node):
    yield node
    for child in getattr(node, "children", ()):
        yield from _walk(child)


def _field(panel, name):
    return next(x for x in _walk(panel) if getattr(x, "description", None) == name)


def _text(panel):
    return " ".join(x.value for x in _walk(panel) if isinstance(x, w.HTML))


def test_answer_grading_is_stereo_sensitive_and_order_independent():
    pair = ("CC[C@H](Br)C", "CC[C@@H](Br)C")
    assert _grade_products("C[C@H](Br)CC; C[C@@H](Br)CC", pair)[0]
    assert not _grade_products("CCC(Br)C", pair)[0]
    assert "mirror" in _grade_products(pair[0], pair)[1]
    assert "stereochemistry" in _grade_products(r"C/C=C\C", ("C/C=C/C",))[1]
    assert not _grade_products("CC", ("[2H]CC",))[0]
    with pytest.raises(ValueError):
        _grade_products("CCO;OCC", ("CCO",))


def test_practice_score_and_concept_recalculation():
    tabs = dashboard("Practice").children[1]
    page = tabs.children[tabs.selected_index]
    _field(page, "Course").value = "Clayden"
    _field(page, "Topic").value = "Acidity"
    question = _field(page, "Question")
    question.value = next(i for name, i in question.options if "Clayden 8.5 " in name)
    assert "Reference:" not in _text(page) and "Live calculation" not in _text(page)
    _field(page, "Your answer").value = "A>A"
    _field(page, "Check answer").click()
    assert "0 / 0 first attempts" in _text(page)
    _field(page, "Your answer").value = "a>b"
    _field(page, "Check answer").click()
    assert "0 / 1 first attempts" in _text(page)
    _field(page, "Your answer").value = "B>A"
    _field(page, "Check answer").click()
    assert "Correct." in _text(page) and "0 / 1 first attempts" in _text(page)
    _field(page, "Show solution").click()
    assert "Live calculation: B &gt; A" in _text(page)
    _field(page, "Try other structures").value = "CC(=O)O; CCO"
    _field(page, "Calculate").click()
    assert "Custom calculation:</b> A &gt; B" in _text(page)
    old = question.value
    _field(page, "Random question").click()
    assert question.value != old and "Custom calculation" not in _text(page)
    _field(page, "Show solution").click()
    assert "1 revealed" in _text(page)
    _field(page, "Your answer").value = "A>B"
    _field(page, "Check answer").click()
    assert "0 / 1 first attempts" in _text(page)
    _field(page, "Course").value = "CHEM 3371"
    assert not question.options and _field(page, "Random question").disabled
    _field(page, "Clear filters").click()
    assert len(question.options) >= 100
    _field(page, "Reset score").click()
    assert "0 / 0 first attempts" in _text(page) and "0 revealed" in _text(page)


def test_practice_transfer_and_quick_quiz_preserve_session():
    ui = dashboard("Practice")
    tabs = ui.children[1]
    index = tabs.selected_index
    page = tabs.children[index]
    question = _field(page, "Question")
    question.value = next(i for name, i in question.options if "Fall 2015 2-2a" in name)
    _field(page, "Run in Reactions").click()
    assert tabs.get_title(tabs.selected_index) == "Reactions"
    assert ui.last_result["reagent"] == "Br2"
    assert _field(tabs.children[tabs.selected_index], "Solvent").value == "MeOH"
    tabs.selected_index = index
    modes = next(x for x in _walk(page) if isinstance(x, w.ToggleButtons))
    modes.value = "Quick quizzes"
    _field(page, "Topic").value = "CHMC42"
    assert _field(page, "Questions").value == 3
    modes.value = "Question library"
    assert "1 revealed" in _text(page)
    _field(page, "Course").value = "CHMB41"
    assert len(question.options) == 12
    choices = next(x for x in _walk(page) if isinstance(x, w.RadioButtons))
    choices.value = "1"
    _field(page, "Check answer").click()
    assert "1 / 1 first attempts" in _text(page)
