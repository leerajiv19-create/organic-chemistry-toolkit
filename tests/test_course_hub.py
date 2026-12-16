import pytest

from organic_chemistry_toolkit._course_examples import _course_lessons
from organic_chemistry_toolkit._course_hub import _course_hub
from organic_chemistry_toolkit.chmc42 import _course_topics, course_map

w = pytest.importorskip("ipywidgets")


@pytest.mark.parametrize("course", ["CHMB41", "CHMB42", "CHMC42"])
def test_directory_topics_and_examples_update_without_replacing_controls(course):
    directory = _course_lessons.get(course, _course_topics)
    chapter = w.Dropdown(options=list(directory))
    exercise = w.Dropdown()

    def populate(*_):
        rows = directory[chapter.value]
        exercise.options = rows if course == "CHMC42" else [row[1] for row in rows]

    chapter.observe(populate, names="value")
    populate()
    hub = _course_hub(w, course, chapter, exercise, pytest.fail)
    guide = hub.children[0]
    assert chapter not in hub.children and exercise not in hub.children
    for title in directory:
        chapter.value = title
        assert title.replace("&", "&amp;") in guide.value
        assert "Worked example" in guide.value and "Review question" in guide.value
        for option in exercise.options:
            exercise.value = option
            assert option.replace("&", "&amp;") in guide.value
    exercise.options = [("<b>Custom</b>", 42)]
    assert "&lt;b&gt;Custom&lt;/b&gt;" in guide.value
    exercise.options = []
    assert "Choose an example" in guide.value


def test_advanced_course_review_and_practice_state():
    chapter = w.Dropdown(options=list(_course_topics))
    exercise = w.Dropdown(options=_course_topics[chapter.value])
    calls = []

    def practice(course):
        calls.append(course)
        return w.Text()

    guide, button, quiz = _course_hub(w, "CHMC42", chapter, exercise, practice).children
    assert "7 lecture topics · 10 learning outcomes" in guide.value
    for title in _course_topics:
        if title[0].isdigit():
            assert title.replace("&", "&amp;") in guide.value
    for outcome in course_map().outcome:
        assert outcome in guide.value
    assert not calls
    button.click()
    quiz.children[0].value = "in progress"
    button.click()
    assert quiz.layout.display == "none"
    button.click()
    assert quiz.layout.display != "none"
    assert quiz.children[0].value == "in progress"
    assert calls == ["CHMC42"]


@pytest.mark.parametrize("course", ["CHMB41", "CHMB42"])
def test_course_navigation_callback(course):
    calls = []
    chapter = w.Dropdown(options=list(_course_lessons[course]))
    hub = _course_hub(w, course, chapter, w.Dropdown(), calls.append)
    hub.children[1].click()
    assert calls == [course]
    assert not hub.children[2].children
