import asyncio

import pytest

import organic_chemistry_toolkit as octk
from organic_chemistry_toolkit import _exam


def _controls(widget):
    yield widget
    for child in getattr(widget, "children", ()):
        yield from _controls(child)


def _open():
    tabs = octk.dashboard("Exams").children[1]
    panel = tabs.children[tabs.selected_index]

    def field(label):
        return next(w for w in _controls(panel) if getattr(w, "description", "") == label)

    def output():
        return " ".join(w.value for w in _controls(panel) if type(w).__name__ == "HTML")

    return field, output


def test_structure_grading():
    for card in _exam._bank:
        if not card.alternatives:
            assert _exam._key(card.answer)
    assert _exam._key("OC(C)C") == _exam._key("CC(O)C")
    assert _exam._key("C/C=C/C") != _exam._key("C/C=C\\C")
    assert _exam._key("CC=CC") != _exam._key("C/C=C\\C")
    with pytest.raises(ValueError):
        _exam._key("CCO extra")


def test_practice_retry_and_draw(monkeypatch):
    import ipywidgets as w
    from organic_chemistry_toolkit import _retro_extras

    def editor(target):
        target.value = "N#CC"
        return w.HTML("drawing")

    monkeypatch.setattr(_retro_extras, "_drawing", editor)
    field, output = _open()
    field("Course").value = "CHMC42"
    field("Chapter").value = "28 · Retrosynthesis and route analysis"
    field("Difficulty").value = "Intermediate"
    field("Start session").click()
    field("Hint").click()
    assert "gain one carbon" in output()
    field("Answer SMILES").value = "CC"
    field("Submit answer").click()
    field("View results").click()
    assert "0/1 correct" in output()
    field("Retry missed").click()
    field("Draw answer").click()
    field("Submit answer").click()
    field("View results").click()
    assert "1/1 correct" in output() and "1/2" in output()
    assert field("Retry missed").disabled


def test_exam_hides_feedback_and_expires(monkeypatch):
    now = [0]
    monkeypatch.setattr(_exam, "monotonic", lambda: now[0])

    async def session():
        field, output = _open()
        assert field("Chapter").value == "All"
        field("Course").value = "CHMB42"
        field("Mode").value = "Timed exam"
        field("Minutes").value = 1
        field("Questions").value = 3
        field("Start session").click()
        assert "1:00 remaining" in output()
        field("Skip").click()
        assert "2/3" in output() and "Missed" not in output()
        now[0] = 60
        field("Submit answer").click()
        assert "Time expired · 0/3 correct" in output()
        assert output().count("Unanswered") == 3
        assert not field("Retry missed").disabled

    asyncio.run(session())
