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
"""))
    NotebookClient(book, timeout=120, kernel_name="python3").execute(cwd=str(tmp_path))
