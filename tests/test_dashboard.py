from pathlib import Path

import nbformat
from nbclient import NotebookClient


def test_starter_and_dashboard(tmp_path):
    starter = Path(__file__).parents[1] / "examples" / "Toolkit_Starter.ipynb"
    book = nbformat.read(starter, as_version=4)
    book.cells.append(nbformat.v4.new_code_cell("""
import inspect
import ipywidgets as widgets

def controls(widget):
    yield widget
    for child in getattr(widget, "children", ()):
        yield from controls(child)

def field(label):
    return next(w for w in controls(tabs.children[tabs.selected_index])
                if getattr(w, "description", "") == label)

ui = octk.dashboard("CHMC42")
tabs = ui.children[1]
for topic in field("Course topic").options:
    field("Course topic").value = topic
    field("Run tool").click()
    assert not field("Export HTML").disabled, topic

ui = octk.dashboard("Index")
tabs = ui.children[1]
selector = field("Function")
assert set(selector.options) == set(octk.tool_index().function)
for name in selector.options:
    selector.value = name
    labels = {getattr(w, 'description', None) for w in controls(tabs.children[8])}
    assert set(inspect.signature(getattr(octk, name)).parameters) <= labels, name

selector.value = "melting_range"
field("Run tool").click()
assert ui.last_result["onset_shift_C"] == -5
for name in octk.tool_index().query("category in ['Prediction', 'Composition']").function:
    selector.value = name
    field("Run tool").click()
    assert not field("Export HTML").disabled, name
selector.value = "predict_reaction"
field("reagent").value = "Wittig"
field("Run tool").click()
assert ui.last_result["favored"][0] == r"C/C=C\\C"
field("reagent").value = "NaOEt"
assert field("second").value == ""
field("temperature").value = "80"
field("Run tool").click()
assert ui.last_result["favored"] == ("CC=CC",)
assert set(ui.last_result["candidates"].iloc[0].geometry_options) == {"C/C=C/C", r"C/C=C\\C"}
def shortcut(label):
    next(w for w in controls(ui.children[0]) if getattr(w, "description", "") == label).click()

field("Search").value = "melting_range"
tabs.selected_index = 1
shortcut("Generate mechanism")
assert tabs.selected_index == 8 and selector.value == "generate_mechanism"
field("reagent").value = "HBr"
field("Run tool").click()
assert ui.last_result["steps"].shape[0] == 4
shortcut("Solve spectra")
assert selector.value == "solve_spectra"
field("Run tool").click()
assert ui.last_result["leaders"] == ["CCOC(C)=O"]
shortcut("Solve puzzle")
field("Run tool").click()
assert ui.last_result["steps"]["product"].tolist() == ["CCC#N", "CCC(=O)O"]
field("structures").value = "['CC=O', 'CCO']"
field("reagents").value = "['?']"
field("choices").value = "['NaBH4', 'LiAlH4']"
field("Run tool").click()
assert ui.last_result["status"] == "multiple matches"
shortcut("Plan routes")
assert selector.value == "plan_retrosynthesis"
field("inventory").value = "['CCO', 'CC(=O)O']"
field("stock_only").value = True
field("Run tool").click()
assert ui.last_result["steps"].reaction.tolist() == ["esterification"]
tabs.selected_index = 2
field("Reverse search").value = "Skeletons and cuts"
field("Target").value = "CC(O)CC"
field("Analyse cuts").click()
assert ui.last_result["skeletons"].iloc[0].carbons == 4
assert any(ui.last_result["disconnections"].cuts)
field("Reverse search").value = "Compare routes"
field("Target").value = "CC1CC=CCC1C"
field("In stock · separate with ;").value = "C=CC=C; C/C=C/C"
field("Total steps").value = 1
field("Only from stock").value = True
field("Allow extra final stereo").value = True
field("Compare routes").click()
assert ui.last_result["status"] == "target variant"
field("Allow extra final stereo").value = False
field("Total steps").value = 20
assert field("Total steps").value == 20
field("Search order").value = "astar"
field("Trace all target carbon to stock").value = True
assert field("Only from stock").value and field("Only from stock").disabled
for example in field("Example").options:
    field("Example").value = example
    field("Load route example").click()
    field("Compare routes").click()
    assert not field("Export HTML").disabled, example
    assert ui.last_result["status"] == "stock matched", example
from pathlib import Path
field("Export HTML").click()
exported, = Path().glob("toolkit-*.html")
html = exported.read_text("utf8")
assert "<svg" in html and "esterification" in html and "<details" in html
field("Reverse search").value = "Precursor tree"
assert field("Build tree").description == "Build tree"
shortcut("Draw & name")
field("Active SMILES").value = "CCO"
field("Name structure").click()
assert ui.last_result["name"] == "ethanol"
field("Save structure").click()
field("Active SMILES").value = "CC=O"
assert field("Export HTML").disabled
field("Recall").click()
assert field("Active SMILES").value == "CCO"
field("Send to").value = "Synthesis · Target"
field("Send structure").click()
assert field("Workflow").value == "Plan a route" and field("Target").value == "CCO"
shortcut("Draw & name")
field("Send to").value = "Puzzle · Structure"
field("Puzzle position (start = 1)").value = 2
field("Send structure").click()
import ast
assert ast.literal_eval(field("structures").value)[1] == "CCO"
shortcut("Draw & name")
field("Send to").value = "Retrosynthesis · Target"
field("Send structure").click()
assert field("Target").value == "CCO" and field("Reverse search").value == "Compare routes"
"""))
    NotebookClient(book, timeout=120, kernel_name="python3").execute(cwd=str(tmp_path))
