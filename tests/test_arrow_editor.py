"""Independent click sequences and text answers for the guided editor."""

import pytest

from organic_chemistry_toolkit import _arrow_editor as editor


def _open():
    w = pytest.importorskip("ipywidgets")
    view = editor._arrow_editor(w, {"structure_picker": lambda field: w.HTML()})
    return view.children


def test_click_sn2_and_compare():
    pytest.importorskip("anywidget")
    ui = _open()
    canvas, text = ui[6:8]
    undo, clear, check, advance = ui[8].children
    product, compare = ui[10].children
    assert "viewBox" in canvas.scene["svg"]
    assert set(canvas.scene["sites"]) == {"0", "1", "2", "3", "0-1", "1-2"}
    epoch = canvas.scene["epoch"]

    def click(source, target):
        canvas._handle_custom_msg({"epoch": epoch, "from": source, "to": target}, [])

    click("3", "1")
    check.click()
    assert "Missing" in ui[9].value and compare.disabled
    click("1-2", "2")
    assert canvas.arrows == [["3", "1"], ["1-2", "2"]]
    check.click()
    assert "Path complete" in ui[9].value and "charge -1 → -1" in ui[9].value
    assert advance.disabled and not compare.disabled
    product.value = "COC"
    compare.click()
    assert "mismatch" in ui[11].value
    product.value = "OCC"
    compare.click()
    assert "Exact product match" in ui[11].value
    undo.click()
    assert text.value == "3>1" and compare.disabled and not ui[11].value
    clear.click()
    click("1-2", "2")  # late event from a discarded drawing
    assert not text.value and not canvas.arrows


def test_text_only_protonation_and_capture(monkeypatch):
    def unavailable():
        raise ImportError

    monkeypatch.setattr(editor, "_canvas", unavailable)
    ui = _open()
    substrate, reagent, load = ui[1].children
    text = ui[7]
    _, _, check, advance = ui[8].children
    product, compare = ui[10].children
    substrate.value, reagent.value = "C=CC", "HBr"
    assert check.disabled and not ui[3].options
    load.click()
    assert "Text mode" in ui[6].value and "3: H" in ui[4].value
    text.value = "3-4>4"
    check.click()
    assert "proton transfer" in ui[9].value and advance.disabled
    text.value = "0-1>3"
    check.click()
    assert "valence one" in ui[9].value
    text.value = "4-3>4; 0-1→3"
    check.click()
    assert not advance.disabled and compare.disabled
    advance.click()
    assert "Step 2/2" in ui[4].value and "4: Br-1" in ui[4].value
    assert not text.value and advance.disabled
    text.value = "4>1"
    check.click()
    product.value = "CC(C)Br"
    compare.click()
    assert "Exact product match" in ui[11].value
    ui[3].value = 2
    assert not text.value and compare.disabled and "Step 1/" in ui[4].value
    reagent.value = "HBr/ROOR"
    load.click()
    assert not check.disabled and "Fishhooks" in ui[4].value
    assert "bound method" not in ui[3].label
    text.value = "3>0-3;0-1>1"
    check.click()
    assert "Missing 1 fishhook" in ui[9].value
    text.value += ";0-1>3-0"
    check.click()
    assert not advance.disabled


def test_course_fishhooks_whole_path_and_invalidation():
    pytest.importorskip("anywidget")
    ui = _open()
    _, course, fields, conditions = ui[0].children
    unit, lesson = fields.children
    progress, tools, clue, solution, _ = ui[5].children
    jump, hint, reveal, submit = tools.children
    canvas, text = ui[6:8]
    course.value = "CHMB42"
    unit.value = "11"
    lesson.index = next(i for i, (name, _) in enumerate(lesson.options)
                        if "Side-chain radical bromination" in name)
    assert "NBS" in conditions.value and canvas.scene["forming"] == ["8-11"]
    hint.click()
    assert "abstracts H" in clue.value
    hint.click()
    assert "Start at:" in clue.value
    text.value = "8>8-11;1-11>8-11;1-11>1"
    submit.click()
    assert "Step 2: Missing" in ui[9].value
    jump.value = 1
    assert not clue.value and not canvas.arrows
    text.value = "1>1-9;9-10>1-9;9-10>10"
    submit.click()
    assert "2/2 steps correct" in progress.value
    reveal.click()
    assert "Step 2 of 2" in solution.children[0].children[2].value
    jump.value = 0
    assert text.value.startswith("8>8-11") and not solution.children
    text.value = "8-11>8"
    submit.click()
    assert "Reversed fishhook" in ui[9].value and ui[10].children[1].disabled
    unit.value = "2"
    lesson.index = next(i for i, (name, _) in enumerate(lesson.options) if "view only" in name)
    assert not canvas.scene and not text.value and not ui[3].options and submit.disabled
    assert "No verified arrow path" in ui[9].value
    course.value = "CHMB41"
    assert lesson.value and canvas.scene and not submit.disabled


def test_course_duplicate_half_arrows_and_branch_change():
    ui = _open()
    _, course, fields, conditions = ui[0].children
    unit, lesson = fields.children
    course.value = "CHMB42"
    unit.value = "3"
    lesson.index = 1
    check = ui[8].children[2]
    ui[7].value = "1-2>2"
    check.click()
    assert "Missing 1 fishhook" in ui[9].value
    ui[7].value += ";2-1>2"
    check.click()
    assert "Path complete" in ui[9].value
    unit.value = "7–8"
    lesson.index = next(i for i, (name, _) in enumerate(lesson.options) if "cyclic aminal" in name)
    assert "pyrrolidine" in conditions.value and not ui[7].value
    ui[7].value = "0>1"
    ui[3].value = 2
    assert "HCHO" in conditions.value and not ui[7].value


@pytest.mark.parametrize("answer, message", [
    ("1>3", "Reversed"),
    ("0>1", "no available lone pair"),
    ("3>0", "Wrong destination"),
    ("3>1;3>1", "Repeated"),
    ("0-2>2", "No site"),
    ("3>3", "different site"),
    ("3=>1", "source"),
])
def test_diagnostics(answer, message):
    ui = _open()
    ui[7].value = answer
    ui[8].children[2].click()
    assert message in ui[9].value
    assert ui[10].children[1].disabled


def test_elimination_existing_bond_target_and_stereo():
    ui = _open()
    ui[3].value = 2
    ui[7].value = "1-2>2; 4-0>0-1; 3>4"
    ui[8].children[2].click()
    assert "Path complete" in ui[9].value
    assert "stereochemistry" in editor._compare("F[C@H](Cl)Br", ("F[C@@H](Cl)Br",))
    assert "Exact product match" in editor._compare("O.CCO", ("OCC", "O"))
