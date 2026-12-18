import asyncio
import json

import ipywidgets as w

from organic_chemistry_toolkit import _exam


def _panel(profile, saved):
    def field(cls, label, **kwargs):
        return cls(description=label, **kwargs)

    panel = _exam._study(
        w, lambda *items: w.HBox(items),
        lambda label, options: field(w.Dropdown, label, options=options),
        lambda label: field(w.Text, label),
        lambda label, *_: field(w.Button, label), field,
        lambda widget, show: setattr(widget.layout, "display", "" if show else "none"),
        profile=profile, save=lambda: saved.append(json.dumps(profile)),
    )

    def walk(widget):
        yield widget
        for child in getattr(widget, "children", ()):
            yield from walk(child)

    def control(label):
        return next(item for item in walk(panel) if getattr(item, "description", "") == label)

    def output():
        return " ".join(item.value for item in walk(panel) if isinstance(item, w.HTML))

    return control, output


def test_tutor_retry_preserves_first_attempt_and_prioritizes_review():
    profile, saved = {}, []
    field, output = _panel(profile, saved)
    field("Mode").value = "Adaptive tutor"
    field("Questions").value = 1
    field("Start session").click()
    field("Hint").click()
    field("Hint").click()
    assert "Next step:" in output()
    field("Answer").value = "0"
    field("Submit answer").click()
    assert "Concept · try again" in output() and "Answer: <b>" not in output()
    field("Answer").value = "1"
    field("Submit answer").click()
    field("View results").click()
    assert "0/1 correct" in output() and "Concept: 1" in output()
    field("Start session").click()
    assert "methylamine" in output()
    field("Answer").value = "1"
    field("Submit answer").click()
    field("View results").click()
    assert "1/1 correct" in output() and "Concept: 1" not in output()


def test_timed_revisit_draft_flags_and_resubmit(monkeypatch):
    monkeypatch.setattr(_exam.random, "sample", lambda cards, n: cards[:n])
    profile, saved = {}, []

    async def session():
        field, output = _panel(profile, saved)
        field("Mode").value = "Timed exam"
        field("Questions").value = 3
        field("Start session").click()
        nav = field("Question navigator")
        field("Answer").value = "0"
        field("Flag question").click()
        nav.value = 2
        field("Answer").value = "Equatorial"
        field("Submit answer").click()
        assert nav.value == 0 and field("Answer").value == "0"
        field("Focus mode").value = True
        assert "remaining" in output() and field("Answer").value == "0"
        field("Focus mode").value = False
        field("Submit answer").click()
        assert nav.value == 1 and "Submitted · Flagged" in nav.options[0][0]
        field("Skip").click()
        assert nav.value == 0 and "Skipped" in nav.options[1][0]
        assert not saved and "Your answer" not in output()
        field("Answer").value = "1"
        field("Submit answer").click()
        field("Unflag question").click()
        field("Finish session").click()
        assert "2/3 correct" in output() and "Session by topic" in output()
        assert profile["courses"]["CHMB41"] == dict(attempted=3, correct=2, total=12)
        assert len(saved) == 1

    asyncio.run(session())


def test_expiry_grades_last_submission_not_changed_draft(monkeypatch):
    now = [0]
    monkeypatch.setattr(_exam, "monotonic", lambda: now[0])
    profile, saved = {}, []

    async def session():
        field, output = _panel(profile, saved)
        field("Chapter").value = _exam._bank[0].topic
        field("Mode").value = "Timed exam"
        field("Minutes").value = 1
        field("Start session").click()
        field("Flag question").click()
        field("Answer").value = "1"
        field("Submit answer").click()
        field("Answer").value = "0"
        now[0] = 60
        field("Focus mode").value = True
        assert "Time expired · 1/1 correct" in output()
        assert "Flagged" in output() and len(saved) == 1

    asyncio.run(session())


def test_saved_miss_exact_stereo_and_retry():
    profile, saved = {}, []
    field, output = _panel(profile, saved)
    mirror = next(c for c in _exam._bank if "mirror image" in c.question)
    field("Chapter").value = mirror.topic
    field("Start session").click()
    field("Answer SMILES").value = mirror.question.split()[-1].rstrip(".")
    field("Submit answer").click()
    assert "Partial-credit feedback (no points)" in output()
    field("View results").click()
    assert "0/1 correct" in output()
    assert not _exam._partial_feedback(mirror, _exam._bank[5].answer)
    assert mirror.answer not in saved[0]

    restored = json.loads(saved[0])
    field, output = _panel(restored, saved)
    assert "Recommended:" in output() and mirror.topic in output()
    field("Review missed").click()
    assert mirror.solution in output()
    field("Course").value = "CHMB42"
    assert field("Review missed").disabled and mirror.solution not in output()
    field("Course").value = "CHMB41"
    field("Mode").value = "Timed exam"
    field("Retry missed").click()
    field("Answer SMILES").value = mirror.answer
    field("Submit answer").click()
    field("View results").click()
    assert "1/2" in output() and "1/1 correct" in output()
    assert restored["courses"]["CHMB41"] == dict(attempted=1, correct=1, total=12)
    assert _panel(json.loads(saved[-1]), saved)[0]("Review missed").disabled
