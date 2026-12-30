"""Exercise the same live player used by custom and course ledgers."""
import json
from xml.etree import ElementTree

import ipywidgets as w

from organic_chemistry_toolkit import generate_mechanism
from organic_chemistry_toolkit._lecture_view import _chapters, _flow
from organic_chemistry_toolkit._mechanism_cdxml import _cdxml
from organic_chemistry_toolkit._mechanism_player import _player
from organic_chemistry_toolkit._step_animation import _movie


def test_mixed_sodium_prediction_and_export():
    row = next(r for r in _chapters["7"] if r[0] == "32–33")
    report = _flow(row[3:])
    story = w.HTML("worked answer")
    view = _player(w, report, 1, spoilers=(story,))
    _, nav, caption, panels, area, ledger = view.children
    controls, exercise, animation, _ = area.children
    controls.children[1].value = True
    assert all(widget.layout.display == "none" for widget in (story, caption, panels, ledger, animation))
    assert animation.scene["single"] and len(animation.scene["tracks"]) == 3
    attempt, check, reveal = exercise.children[2].children
    attempt.value = "4>1;1-2>1"
    check.click()
    assert "Missing" in exercise.children[-1].value and caption.layout.display == "none"
    attempt.value = "1-2>2;4>1;1-2>1"
    check.click()
    assert "Step 1 correct" in exercise.children[-1].value and not animation.layout.display
    first = animation.scene["after"]
    nav.children[2].click()
    assert not attempt.value and not reveal.disabled and story.layout.display == "none"
    assert not animation.scene["single"] and len(animation.scene["tracks"]) == 2
    assert first != animation.scene["after"]
    reveal.click()
    assert not story.layout.display and not exercise.children[-1].value
    curves = ElementTree.fromstring(_cdxml(report, 1)).findall(".//curve")
    assert [c.get("CurveType") for c in curves] == ["32"]*3+["8"]*2+["32"]+["8"]*2


def test_custom_reaction_clears_prediction_on_path_switch():
    report = generate_mechanism("CC(Br)CC", "NaOH", show=False)
    view = _player(w, report, 2)
    controls, practice, animation, _ = view.children[4].children
    controls.children[1].value = True
    field = practice.children[2].children[0]
    field.value = "0>1"
    view.children[0].children[0].value = 1
    assert not field.value and animation.scene["path"] == 1 and animation.scene["step"] == 1
    assert animation.layout.display == "none"
    controls.children[1].value = False
    assert not view.children[3].layout.display


def test_stale_movie_not_offered_for_changed_product_or_step(tmp_path, monkeypatch):
    monkeypatch.setenv("OCTK_COURSE_VIDEOS", str(tmp_path))
    row = _chapters["2"][0]
    report = _flow(row[3:])
    rows = list(report["steps"].itertuples())
    file = tmp_path/"CHMB41-001-path-01.mp4"
    file.touch()
    info = dict(file=file.name, unit="2", title=row[1], notes=row[2].split("|"),
                guides=[s.arrow_guide for s in rows], actions=[s.action for s in rows],
                products=["CC(=O)[O-]"], conditions="OH⁻")
    sidecar = file.with_suffix(".json")
    sidecar.write_text(json.dumps(info))
    args = ("CHMB41", "2", row, 1, rows, "OH⁻")
    assert _movie(*args, info["products"]) == file
    assert _movie(*args, ["CCO"]) is None
    sidecar.write_text(json.dumps(dict(info, guides=["different"])))
    assert _movie(*args, info["products"]) is None
