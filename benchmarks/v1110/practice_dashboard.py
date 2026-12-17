"""Replay reference submissions through Practice. This checks UI behavior only."""

import ipywidgets as w

from organic_chemistry_toolkit import dashboard
from organic_chemistry_toolkit._concept_examples import _Concept
from organic_chemistry_toolkit._practice_reactions import _Question
from organic_chemistry_toolkit._practice_view import _library


def walk(node):
    yield node
    for child in getattr(node, "children", ()):
        yield from walk(child)


def check():
    ui = dashboard("Practice")
    tabs = ui.children[1]
    panel = tabs.children[tabs.selected_index]

    def field(name):
        return next(x for x in walk(panel) if getattr(x, "description", None) == name)

    def text():
        return " ".join(x.value for x in walk(panel) if isinstance(x, w.HTML))

    deck = tuple(_library())
    picker = field("Question")
    assert len(deck) == len(picker.options)
    for i, item in enumerate(deck):
        picker.value = i
        q = item.original
        assert "Reference:" not in text() and "Answer:" not in text(), item.source
        if isinstance(q, _Concept):
            field("Your answer").value = q.expected
        elif isinstance(q, _Question):
            field("Your answer").value = "; ".join(reversed(q.answers))
        elif q.alternatives:
            next(x for x in walk(panel) if isinstance(x, w.RadioButtons)).value = q.answer
        else:
            field("Your answer").value = q.answer
        field("Check answer").click()
        assert "Correct." in text(), (item.source, text())
        field("Show solution").click()
        result = text()
        assert "Reference:" in result or "Answer:" in result, item.source
        if isinstance(q, _Concept):
            assert "Live calculation:" in result and "Disagrees" not in result, item.source
    assert f"{len(deck)} / {len(deck)} first attempts" in text()
    print(f"{len(deck)} reference submissions accepted and solutions displayed.")


if __name__ == "__main__":
    check()
