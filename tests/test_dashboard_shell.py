"""Cross-workspace behavior, including the opt-in profile lifecycle."""

import json
from pathlib import Path

import pytest

import organic_chemistry_toolkit as kit


def _field(node, name):
    def walk(widget):
        yield widget
        for child in getattr(widget, "children", ()):
            yield from walk(child)
    return next(x for x in walk(node) if getattr(x, "description", None) == name)


@pytest.fixture
def profile(monkeypatch, tmp_path):
    monkeypatch.setattr(Path, "home", lambda: tmp_path)
    return tmp_path / ".octk" / "dashboard.json"


def test_navigation_and_profile(profile):
    ui = kit.dashboard()
    nav, tabs, bar = ui.children
    assert tabs.get_title(tabs.selected_index) == "Home"
    _field(bar, "Menu").click()
    assert "octk-invert" in nav._dom_classes
    _field(bar, "Find").value = "predict reaction"
    _field(bar, "Matches").value = "predict_reaction"
    _field(bar, "Open").click()
    assert _field(tabs.children[tabs.selected_index], "Function").value == "predict_reaction"
    _field(bar, "Favorite").click()
    _field(bar, "Settings").click()
    _field(bar, "Theme").value = "Dark"
    _field(bar, "Mode").value = "Advanced"
    assert not profile.exists()
    _field(bar, "Remember on this computer").value = True
    _field(nav, "Draw & name").click()
    _field(tabs, "Active SMILES").value = "OCC"
    _field(tabs, "Save structure").click()
    assert json.loads(profile.read_text())["structures"] == ["CCO"]
    nav, tabs, bar = kit.dashboard().children
    assert _field(bar, "Theme").value == "Dark"
    _field(nav, "Favorites").click()
    _field(tabs.children[tabs.selected_index], "predict_reaction").click()
    assert _field(tabs, "Function").value == "predict_reaction"
    _field(nav, "Retro").click()
    retro = tabs.children[tabs.selected_index]
    _field(retro, "Reverse search").value = "Compare routes"
    _field(retro, "Draw or recall · Stock molecule").click()
    _field(retro, "Use saved").click()
    _field(retro, "In stock · separate with ;").value = "CCBr"
    _field(retro, "Add to inventory").click()
    assert _field(retro, "In stock · separate with ;").value == "CCBr; CCO"
    _field(retro, "Stock molecule").value = "CCBr"
    _field(retro, "Add to inventory").click()
    assert _field(retro, "In stock · separate with ;").value == "CCBr; CCO; CCBr"
    _field(bar, "Remember on this computer").value = False
    assert not profile.exists()


def test_course_to_exam_and_restart(profile):
    nav, tabs, bar = kit.dashboard("CHMB41").children
    _field(bar, "Remember on this computer").value = True
    _field(tabs, "Practice CHMB41").click()
    panel = tabs.children[tabs.selected_index]
    assert _field(panel, "Course").value == "CHMB41"
    _field(panel, "Chapter").value = "1 · Bonding and molecular structure"
    _field(panel, "Start session").click()
    _field(panel, "Answer").value = "1"
    _field(panel, "Submit answer").click()
    _field(panel, "Finish session").click()
    data = json.loads(profile.read_text())
    assert data["exam"]["courses"]["CHMB41"]["correct"] == 1
    home = kit.dashboard().children[1]
    assert "1 of 12 attempted" in str(home.children[home.selected_index])


def test_reaction_transfers_and_tree(profile):
    ui = kit.dashboard("Reactions")
    nav, tabs, bar = ui.children
    reaction = tabs.children[tabs.selected_index]
    _field(reaction, "Predict reaction").click()
    _field(reaction, "Save to library").click()
    _field(reaction, "3D").click()
    form = tabs.children[tabs.selected_index]
    assert _field(form, "Function").value == "view3D"
    product = _field(form, "name").value
    _field(nav, "Reactions").click()
    _field(reaction, "Workspace").click()
    assert _field(tabs, "Active SMILES").value == product
    assert product in _field(tabs, "Saved structures").options
    _field(nav, "Retro").click()
    retro = tabs.children[tabs.selected_index]
    _field(retro, "Reverse search").value = "Compare routes"
    _field(retro, "Example").value = "Share an intermediate"
    _field(retro, "Load route example").click()
    _field(retro, "Compare routes").click()
    _field(retro, "Step").value = 1
    _field(retro, "Use structure").click()
    assert _field(tabs, "Active SMILES").value == "CCO"
    assert not profile.exists()


def test_unreadable_profile_preserved(profile):
    profile.parent.mkdir()
    profile.write_text('{"version":1,"exam":{"questions":null}}')
    nav, tabs, bar = kit.dashboard().children
    assert _field(bar, "Remember on this computer").disabled
    _field(nav, "Exams").click()
    assert json.loads(profile.read_text())["exam"]["questions"] is None
