"""Integration checks for editing, inference and exact route transfer."""

from base64 import b64decode
from datetime import datetime, timezone
import json

import ipywidgets as w
from IPython.utils.capture import capture_output
import pytest
from rdkit import Chem

import organic_chemistry_toolkit as kit
from organic_chemistry_toolkit._scheme_graph import (
    _example, _fill, _from_route, _read_project, _remove, _solve, _validate,
)
from organic_chemistry_toolkit._whiteboard import _svg


def test_convergence_with_reversed_input_order():
    board = _example()
    board["arrows"].reverse()
    board["nodes"][1][0] = "formula:C2H6O"
    answer, = _solve(board)["answers"]
    assert answer[0] == ["CCBr", "CCO", "CC#N", "CC(=O)O", "CCOC(C)=O"]
    assert answer[1][-1].partner == "CCO"
    assert _fill(board, answer)["arrows"][-1][-1] == "NaOH"
    assert board["arrows"][-1][-1] == "?"
    assert _solve(board, budget=1)["limited"]
    board["arrows"][0][:2] = [1, 3]
    assert not _solve(board)["answers"]


def test_one_intermediate_cannot_take_two_identities():
    board = _example()
    board["nodes"][2][0] = "CC"
    board["nodes"][3][0] = "CC=O"
    board["arrows"] = [[0, None, 1, "NaOH"], [1, None, 2, "alkene hydrogenation"],
                       [1, None, 3, "PCC"]]
    _remove(board, 4)
    assert not _solve(board)["answers"]
    board["arrows"].pop()
    _remove(board, 3)
    assert _solve(board)["answers"][0][0][1] == "C=C"


def test_board_rejects_unresolved_stereo_and_reports_ambiguity():
    board = dict(version=1, nodes=[["CC=O", 5, 0], ["CCO", 200, 0]],
                 arrows=[[0, None, 1, "?"]], choices="NaBH4; LiAlH4")
    assert len(_solve(board)["answers"]) == 2
    assert _solve(board, top=1)["limited"]
    board["nodes"][0][0], board["nodes"][1][0] = "CCC(C)=O", "CC[C@H](O)C"
    assert not _solve(board)["answers"]


def test_project_validation_and_removal():
    board = _example()
    assert _read_project(json.dumps(board).encode()) == board
    board["nodes"][0][0] = "<script>invalid</script>"
    assert "<script>" not in _svg(board)
    _remove(board, 0)
    assert board["arrows"] == [[1, None, 2, "nitrile hydrolysis"], [2, 0, 3, "esterification"]]
    board["arrows"].append([3, None, 1, "?"])
    with pytest.raises(ValueError, match="Circular"):
        _validate(board)
    board["arrows"][-1][0] = -1
    with pytest.raises(ValueError, match="unknown molecule"):
        _validate(board)
    with pytest.raises(ValueError):
        _read_project(b"not a project")


def test_route_constraints_and_whiteboard_replay():
    p = kit.plan_retrosynthesis("CCOC(C)=O", ["CCBr", "CC#N"], stock_only=True,
                                final_reaction="esterification", via="CCO", diverse_cuts=True, show=False)
    assert p["found"]
    joins = False
    for _, rows in p["steps"].groupby("route"):
        assert rows.iloc[-1].reaction == "esterification" and "CCO" in set(rows.forward_product)
        board = _from_route(rows.to_dict("records"))
        assert _solve(board)["answers"][0][0][-1] == "CCOC(C)=O"
        joins |= len(rows.iloc[-1].depends_on) == 2
    assert joins
    with pytest.raises(ValueError, match="intermediate"):
        kit.plan_retrosynthesis("CCOC(C)=O", ["CCO"], via="CCO", show=False)
    assert not kit.plan_retrosynthesis("CCOC(C)=O", ["CCBr", "CC#N"], final_reaction="esterification",
                                       via="c1ccccc1", show=False)["found"]


@pytest.fixture
def studio():
    with capture_output():
        ui = kit.dashboard("Synthesis")
    tabs = ui.children[1]

    def walk(widget):
        yield widget
        for child in getattr(widget, "children", ()):
            yield from walk(child)

    def widgets():
        return walk(tabs.children[tabs.selected_index])

    def field(label):
        return next(c for c in widgets() if getattr(c, "description", "") == label)

    field("Workflow").value = "Synthesis Studio"
    return ui, field, widgets


def test_studio_presets(studio):
    ui, field, _ = studio
    # Product nodes are zero-based. Check complete alternative sets, not just nonempty output.
    expected = {
        "Fill two gaps": (1, {"CCO"}),
        "Convergent ester": (4, {"CCOC(C)=O"}),
        "One alcohol, two products": (1, {"CCO"}),
        "Find the starting material": (0, {"CCCO"}),
        "Formula clue": (1, {"CCO"}),
        "Two reducing agents": (1, {"CC(C)O"}),
        "Substitution or elimination": (1, {"CC=CC", "C=CCC", "CCC(C)O"}),
        "SN2 inversion": (1, {"CC[C@@H](C)C#N"}),
        "Grignard addition": (1, {"CC(C)O"}),
        "Epoxide opening": (1, {"CC[C@H](O)COC"}),
        "Hydroboration and oxidation": (1, {"CCCO"}),
        "Nitrile chain extension": (1, {"CCC#N"}),
        "Protect a carbonyl": (1, {"CC1OCCO1"}),
        "Beckmann rearrangement": (1, {"O=C1CCCCCN1"}),
        "Baeyer–Villiger migration": (1, {"CC(=O)OC1CCCCC1", "COC(=O)C1CCCCC1"}),
    }
    assert {n for n in field("Studio example").options if not n.startswith("Advanced")} == expected.keys()
    for name, (index, products) in expected.items():
        field("Studio example").value = name
        field("Run example").click()
        assert not field("Export HTML").disabled, name
        answers = ui.last_result["answers"]
        assert {mols[index] for mols, _ in answers} == products, name
        if name == "Two reducing agents":
            assert {path[0].reagent for _, path in answers} == {"NaBH4", "LiAlH4"}


def test_lecture_projects(studio):
    from organic_chemistry_toolkit._course_examples import _course_lessons
    from organic_chemistry_toolkit._studio_examples import _course_projects

    ui, field, _ = studio
    expected = {
        "CHMB41": [
            {"CC=O"}, {"C#CCC"}, {"CCCC"}, {"CC[C@@H](C)N=[N+]=[N-]"}, {"C/C=C/C"},
            {"CC(C)Br", "CCCBr"}, {"C/C=C\\CC"}, {"O=C1OC(=O)[C@@H]2CC=CC[C@H]12"},
            {"CC=CCBr", "C=CC(C)Br"}, {"CCOC(C)C", "C=CC"}, {"CCC(C)=O", "CC(C)C=O"},
            # RDKit releases can reverse both direction markers for the same E alkene.
            {Chem.CanonSmiles("c1ccccc1/C=C/CC1CCCCC1")},
        ],
        "CHMB42": [
            {"O=[N+]([O-])c1ccccc1"},
            {"O=[N+]([O-])c1cccc(Br)c1", "O=[N+]([O-])c1ccc(Br)cc1", "O=[N+]([O-])c1ccccc1Br"},
            {"CCBr"}, {"CCC=O"}, {"CCC=O", "CC(C)=O"}, {"CC(N)=O"}, {"CCCC(=O)CC"},
            {"CCC(C)(O)C1CCCC1"}, {"CCC(C)=O"}, {"C/C=C/C=O", "C/C=C\\C=O", "CC=CC=O"},
            {"CCOC(=O)C(C)C(=O)CC"}, {"CCCN"}, {"Brc1cc[nH]c1", "Brc1ccc[nH]1"},
            {"OCCc1ccccc1", "CC(O)c1ccccc1"}, {"Brc1ccccc1"},
        ],
    }
    for course, entries in _course_projects().items():
        assert {topic for topic, _, _ in entries.values()} == set(_course_lessons[course])
        field("Example collection").value = course
        assert list(field("Studio example").options) == list(entries)
        for name, products in zip(entries, expected[course], strict=True):
            field("Studio example").value = name
            field("Run example").click()
            assert not field("Export HTML").disabled, name
            answers = ui.last_result["answers"]
            assert {path[-1].product for _, path in answers} == products, name
            if name.startswith("L6 "):
                assert answers[0][1][0].product == "CC(=O)O"
            if name.startswith("L7–8 · Assemble"):
                assert [s.product for s in answers[0][1]][:4] == [
                    "CCC=O", "CCCBr", "CC[CH2][Mg][Br]", "CCCC(O)CC"]
    field("Example collection").value = "General"
    assert field("Structure").value == "c1ccccc1"


def test_advanced_examples_and_intermediates(studio):
    ui, field, _ = studio
    expected = {
        "E/Z fork": ["C#CCC", "CCC#CCC", "CC/C=C\\CC", "CC/C=C/CC"],
        "Double Grignard": ["COC(=O)CC(C)O[Si](C)(C)C(C)(C)C", "CC(=O)CC(C)O[Si](C)(C)C(C)(C)C",
                            "CC(CC(C)(C)O)O[Si](C)(C)C(C)(C)C", "CC(O)CC(C)(C)O"],
        "Protect and extend": ["CC1(c2cccc(Br)c2)OCCO1", "CC1(c2ccc[c]([Mg][Br])c2)OCCO1",
                               "CC1(c2cccc(CCO)c2)OCCO1", "CC(=O)c1cccc(CCO)c1"],
        "Masked aldehyde": ["BrCCCC1OCCO1", "[Br][Mg][CH2]CCC1OCCO1", "CC(O)CCCC1OCCO1", "CC(O)CCCC=O"],
        "Build a biaryl": ["CC1(C)OB(c2ccc(C#N)cc2)OC1(C)C", "COc1ccc(-c2ccc(C#N)cc2)cc1"],
        "Convergent ketone": ["CCCO", "CCC=O", "C[CH2][Mg][Br]", "CCC(O)CC", "CCC(=O)CC"],
    }
    for label, products in expected.items():
        field("Studio example").value = "Advanced · " + label
        field("Run example").click()
        assert not field("Export HTML").disabled, label
        (_, path), = ui.last_result["answers"]
        assert [s.product for s in path] == products
        if label == "E/Z fork":
            assert [s.reagent for s in path[-2:]] == ["Lindlar reduction", "dissolving metal reduction"]
        if label == "Convergent ketone":
            assert path[3].partner == path[2].product and path[3].substrate == path[1].product
        field("Apply scheme").click()
        field("Run synthesis").click()
        assert not field("Export HTML").disabled
        assert [s.product for s in ui.last_result["answers"][0][1]] == products


def test_conditions_starts_and_projects(studio):
    ui, field, widgets = studio
    field("Studio example").value = "Find the starting material"
    field("Load example").click()
    assert not any(getattr(c, "description", "") == "Layout" for c in widgets())
    field("X").value = 87
    field("Save project").click()
    link = next(c.value for c in widgets() if isinstance(c, w.HTML) and "application/json;base64" in c.value)
    data = b64decode(link.split("base64,")[1].split('"')[0])
    field("New scheme").click()
    saved = json.loads(data)
    assert saved["layout"] == "Freeform"
    data = json.dumps(dict(saved, layout="Linear")).encode()
    field("Open project").value = (dict(name="synthesis.json", type="application/json", size=len(data),
                                        content=memoryview(data), last_modified=datetime.now(timezone.utc)),)
    assert field("X").value == 87
    field("Run synthesis").click()
    field("Apply scheme").click()
    assert field("Structure").value == "CCCO" and field("Starts").value == ""
    field("Undo").click()
    assert field("Starts").value and field("Structure").value == "?"
    field("Studio example").value = "Substitution or elimination"
    field("Load example").click()
    field("Edit arrow").value = 0
    field("°C").value = "20"
    field("Set arrow").click()
    assert field("Solvent").value == "water" and field("°C").value == "20"
    field("Run synthesis").click()
    assert all(path[0].settings == dict(solvent="water", temperature=20) for _, path in ui.last_result["answers"])
    field("Solvent").value = "DMSO"
    field("Save project").click()
    assert any(isinstance(c, w.HTML) and "Discard edit before saving" in c.value for c in widgets())
    field("Set arrow").click()
    field("Edit arrow").value = -1
    field("Edit arrow").value = 0
    assert field("Solvent").value == "DMSO"


def test_partner_insertion_and_shared_edits(studio):
    ui, field, _ = studio
    field("New scheme").click()
    field("Structure").value = "CC=O"
    field("Add arrow").click()
    field("Add node").click()
    field("Structure").value = "C[Mg]Br"
    field("Edit arrow").value = 0
    field("Operation").value = "Grignard"
    field("Partner").value = 2
    field("Set arrow").click()
    field("Insert arrow").click()
    field("Edit arrow").value = 1
    assert field("Partner").value == 2
    field("Edit arrow").value = 0
    field("Delete arrow").click()
    field("Edit arrow").value = 0
    assert field("Partner").value == 2
    field("Run synthesis").click()
    assert ui.last_result["answers"][0][0][1] == "CC(C)O"
    field("Studio example").value = "One alcohol, two products"
    field("Load example").click()
    field("Node").value = 1
    field("X").value = 275
    field("Structure").value = "CCO"
    field("Node").value = 0
    field("Node").value = 1
    assert field("X").value == 275 and field("Structure").value == "CCO"
    field("Run synthesis").click()
    assert len(ui.last_result["answers"][0][1]) == 3


def test_whiteboard_widget_history_and_project(studio):
    ui, field, widgets = studio
    field("Studio example").value = "Convergent ester"
    field("Load example").click()
    field("Run synthesis").click()
    field("Apply scheme").click()
    field("Node").value = 1
    assert field("Structure").value == "CCO"
    field("Undo").click()
    assert field("Structure").value == "?"
    field("Redo").click()
    field("Save project").click()
    link = next(c.value for c in widgets() if isinstance(c, w.HTML) and "application/json;base64" in c.value)
    saved = _read_project(b64decode(link.split("base64,")[1].split('"')[0]))
    assert saved["nodes"][1][0] == "CCO"
    field("X").value = 450
    assert field("Export HTML").disabled
    field("Node").value = 4
    field("Suggest routes to node").click()
    assert ui.last_result["found"]
    field("Open in Studio").click()
    field("Run synthesis").click()
    assert ui.last_result["answers"][0][0][-1] == "CCOC(C)=O"
