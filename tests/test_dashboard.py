from pathlib import Path

import nbformat
from nbclient import NotebookClient


class _DashboardClient(NotebookClient):
    def remove_output_hook(self, msg_id, hook):
        # An idle Output widget can re-send msg_id="" during state sync.
        # nbclient only registers nonempty IDs, but pops even on idle → idle.
        if msg_id == "" and not self.output_hook_stack.get(msg_id):
            return
        return super().remove_output_hook(msg_id, hook)


def test_network_during_kernel_parent_update(tmp_path):
    """Reproduce the timing-sensitive publisher failure inside an actual kernel."""
    book = nbformat.v4.new_notebook()
    book.cells.append(nbformat.v4.new_code_cell(r"""
from pathlib import Path
from unittest.mock import patch
import organic_chemistry_toolkit as octk
import organic_chemistry_toolkit.dashboard_ui as dashboard_ui

def walk(widget):
    yield widget
    for child in getattr(widget, "children", ()):
        yield from walk(child)

ui = octk.dashboard("Reaction network")
tabs = ui.children[1]
page = tabs.children[tabs.selected_index]
def field(name):
    return next(w for w in walk(page) if getattr(w, "description", None) == name)

field("Network start").value = "C=CCCC"
field("Templates").value = "terminal alkene hydroboration\nalkene hydration\nalcohol to bromide"
shell = get_ipython()
publisher = shell.display_pub
draw = dashboard_ui.draw_reaction_network
def draw_during_update(*args, **kwargs):
    shell.set_parent(shell.parent_header)
    return draw(*args, **kwargs)

with patch.object(dashboard_ui, "draw_reaction_network", side_effect=draw_during_update) as render:
    for _ in range(2):
        field("Run synthesis").click()
        assert shell.display_pub is publisher
        assert not field("Export HTML").disabled
        assert {x for _, x in field("Destination").options} == {
            "CCCCCO", "CCCC(C)O", "CCCCCBr", "CCCC(C)Br"}
    assert render.call_count == 2
field("Export HTML").click()
report, = Path().glob("toolkit-*.html")
html = report.read_text(encoding="utf8")
assert "Network start: C=CCCC" in html and "CCCCCBr" in html
assert "data:image/png" in html or "<svg" in html
field("Templates").value = ""
field("Run synthesis").click()
assert shell.display_pub is publisher and field("Export HTML").disabled
"""))
    _DashboardClient(book, timeout=120, kernel_name="python3").execute(cwd=str(tmp_path))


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
    params = inspect.signature(getattr(octk, name)).parameters
    assert set(params) <= labels, name
    for key in params:
        assert field(key).tooltip.startswith(key + " · "), (name, key)
    if params:
        assert any("What do these parameters mean?" in str(getattr(w, "value", ""))
                   for w in controls(tabs.children[8])), name

selector.value = "generate_mechanism"
field("reagent").value = "NaCN"
field("Run tool").click()
assert ui.last_result["steps"]["rank"].tolist() == ["favored"] * 2 + ["alternative"] * 2
field("substrate").value = "C[C@H]1[C@H](CC)O1"
field("Run tool").click()
assert ui.last_result["status"] == "unranked"
field("reagent").value = "NaBH4"
field("substrate").value = "CCC(C)=O"
field("enumerate_faces").value = True
field("Run tool").click()
assert set(ui.last_result["candidates"].hydride_face) == {"Re", "Si"}
assert len(ui.last_result["steps"]) == 4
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
selector.value = "reaction_outcomes"
field("name").value = "CC=O"
field("reaction").value = "Wittig reaction"
field("second").value = "C[CH-][P+](c1ccccc1)(c1ccccc1)c1ccccc1"
field("Run tool").click()
assert {g[0] for g in ui.last_result["outcomes"]} == {"CC=CC", "C/C=C/C", r"C/C=C\\C"}
assert {g[0] for g in ui.last_result["product_outcomes"]} == {"C/C=C/C", r"C/C=C\\C"}
def shortcut(label):
    next(w for w in controls(ui.children[0]) if getattr(w, "description", "") == label).click()

shortcut("Exams")
field("Mode").value = "Timed exam"
field("Chapter").value = "1 · Bonding and molecular structure"
field("Start session").click()
field("Answer").value = "1"
field("Submit answer").click()
assert any("1/1 correct" in str(getattr(w, "value", "")) for w in controls(tabs.children[tabs.selected_index]))
shortcut("CHMB41")
assert tabs.get_title(tabs.selected_index) == "CHMB41"
field("Course topic").value = "9 · Substitution and elimination"
field("Run tool").click()
assert set(ui.last_result["candidates"].mechanism) == {"SN2", "E2"}
field("substrate").value = "CCBr"
field("Restore example").click()
assert field("substrate").value == "CC(Cl)C" and field("Export HTML").disabled
shortcut("CHMB42")
field("Course topic").value = "Midterm review · Spectral unknowns"
field("Example").index = 1
assert field("formula").value == "C6H15N" and field("ir").value == ""
field("Run tool").click()
assert ui.last_result["leaders"] == ["CCN(CC)CC"] and not field("Export HTML").disabled
field("Example").index = 0
assert field("c_nmr").value == "" and field("Export HTML").disabled
field("Reset").click()
assert field("Course topic").index == 0
shortcut("CHMB41")
assert field("Course topic").value == "9 · Substitution and elimination"
shortcut("CHMC42")
assert tabs.get_title(tabs.selected_index) == "CHMC42"
tabs.selected_index = 8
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
assert "each arrow" in field("reagents").tooltip
field("Run tool").click()
assert ui.last_result["steps"]["product"].tolist() == ["CCC#N", "CCC(=O)O"]
field("structures").value = "['CC=O', 'CCO']"
field("reagents").value = "['?']"
field("choices").value = "['NaBH4', 'LiAlH4']"
field("Run tool").click()
assert ui.last_result["status"] == "multiple matches"
assert ui.last_result["inferences"].iloc[0].kind == "reagent"
shortcut("Plan routes")
assert "allowed reagent profile" in field("reagents").tooltip
assert selector.value == "plan_retrosynthesis"
field("inventory").value = "['CCO', 'CC(=O)O']"
field("stock_only").value = True
# Include the historical anhydride branch alongside the newer halide routes.
field("top").value = "8"
field("Run tool").click()
routes = ui.last_result["steps"].groupby("route", sort=False)
paths = [tuple(group.reaction) for _, group in routes]
assert paths[0] == ("esterification",)
assert {("alcohol mesylation", "sulfonate to acetate"),
        ("anhydride condensation", "alcohol acetylation with acetic anhydride"),
        ("alcohol to bromide", "carboxylate SN2 ester formation with a primary alkyl bromide")
        } <= set(paths)
assert all(group.forward_product.iloc[-1] == "CCOC(C)=O" for _, group in routes)
assert ui.last_result["steps"].check.eq("exact_match").all()
tabs.selected_index = 2
field("Example level").value = "Challenge"
field("Example").value = "Converge on ethyl pentanoate"
field("Load route example").click()
assert field("Reverse search").value == "Compare routes"
assert field("Total steps").value == 6 and field("Trace all target carbon to stock").value
field("Example level").value = "Beginner"
assert "Converge on ethyl pentanoate" not in field("Example").options
assert field("Total steps").value == 6  # Browsing does not overwrite edits.
field("Example level").value = "All examples"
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
isomer = ui.last_result["steps"].iloc[-1].target_stereoisomers[-1]
field("Structure").value = isomer
assert not field("Set exact target").disabled
field("Set exact target").click()
assert field("Target").value == isomer and not field("Allow extra final stereo").value
field("Search order").value = "learned"
field("Stop at first exact stock match").value = True
assert field("Require exact stereo").disabled and field("Routes to show").disabled
field("Compare routes").click()
assert ui.last_result["search"] == "learned"
assert ui.last_result["first_match"] and ui.last_result["found"] == 1
assert ui.last_result["status"] == "stock matched"
field("Search order").value = "hybrid"
field("Compare routes").click()
assert ui.last_result["search"] == "hybrid" and ui.last_result["status"] == "stock matched"
field("Total steps").value = 20
assert field("Total steps").value == 20
field("Search order").value = "astar"
field("Trace all target carbon to stock").value = True
assert field("Only from stock").value and field("Only from stock").disabled
field("Example").value = "Inspect a competing site"
field("Load route example").click()
assert not field("Stop at first exact stock match").value and not field("Routes to show").disabled
field("Skip disfavored steps").value = True
field("Compare routes").click()
assert ui.last_result["status"] == "no route within limits"
field("Example").value = "Prepare the amine partner"
field("Load route example").click()
field("Exclude templates · separate with ;").value = "ester aminolysis"
field("Compare routes").click()
assert not ui.last_result["found"]
"""))
    book.cells.append(nbformat.v4.new_code_cell("""
def check_route_example(example):
    field("Example").value = example
    field("Load route example").click()
    field("Compare routes").click()
    assert not field("Export HTML").disabled, example
    assert ui.last_result["status"] == "stock matched", example
    if example == "Converge on ethyl pentanoate":
        paths = {g.iloc[-1].reaction: g for _, g in ui.last_result["steps"].groupby("route")}
        path = paths["esterification"]
        assert len(path) == 6 and len(path.iloc[-1].depends_on) == 2
        direct = paths["carboxylate SN2 ester formation with a primary alkyl bromide"]
        assert len(direct) == 5 and direct.iloc[-1].inputs == ("CCCCC(=O)O", "CCBr")
        for branch in (path, direct):
            assert {v[1] for v in branch.iloc[-1].route_origins.values()} == {"CCCC(=O)O", "CCBr", "O=C=O"}
route_examples = tuple(field("Example").options)
assert "Converge on ethyl pentanoate" in route_examples
"""))
    # Bound the work per kernel message on machines sharing CPU with other checks.
    for offset in range(4):
        book.cells.append(nbformat.v4.new_code_cell(
            f"for example in route_examples[{offset}::4]:\n    check_route_example(example)"))
    book.cells.append(nbformat.v4.new_code_cell("""
# Exercise the ester export independently of preset ordering.
field("Example").value = "Compare ester routes"
field("Load route example").click()
field("Compare routes").click()
from pathlib import Path
field("Export HTML").click()
exported, = Path().glob("toolkit-*.html")
html = exported.read_text("utf8")
assert "<svg" in html and "esterification" in html and "<details" in html
assert "Search notes and ranking" in html and "<th>...</th>" not in html
assert "Print / Save PDF" in html and "@media print" in html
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
shortcut("Draw & name")
field("Send to").value = "Spectroscopy · Add candidate"
field("Send structure").click()
assert "CCO" in field("Candidate SMILES").value.splitlines()
field("Restore investigation").click()
field("Compare structures").click()
assert ui.last_result["leaders"] == ["CCOC(C)=O"]
field("Assignment").value = ui.last_result["assignments"].query("spectrum == 'HSQC'").index[0]
assert any("data:image/png" in str(getattr(w, "value", "")) for w in controls(tabs.children[3]))
field("Predict this structure").click()
assert field("Molecule").value == "CCOC(C)=O"
field("Molecule").value = "CCO"
field("Run").click()
field("Export HTML").click()
report, = set(Path().glob("toolkit-*.html")) - {exported}
snapshot = report.read_text("utf8")
assert "HTML(value=" not in snapshot and "splitting" in snapshot and "Signal 3: 1 H" in snapshot
assert snapshot.count("data:image/png;base64,") == 2
from base64 import b64decode
from io import BytesIO
from PIL import Image
plot = snapshot.split('alt="Spectral peak diagram" src="data:image/png;base64,')[1].split('"')[0]
Image.open(BytesIO(b64decode(plot))).verify()
field("Molecule").value = "c1ccc2c(c1)Oc1ccccc1O2"
field("Run").click()
field("Export HTML").click()
aromatic, = set(Path().glob("toolkit-*.html")) - {exported, report}
aromatic_html = aromatic.read_text("utf8")
assert "second-order trace" in aromatic_html and aromatic_html.count("data:image/png;base64,") == 2
field("Molecule").value = "CCO"
field("Analysis").value = "¹³C NMR · drawing + shifts"
field("Run").click()
field("Export HTML").click()
carbon, = set(Path().glob("toolkit-*.html")) - {exported, report, aromatic}
carbon_html = carbon.read_text("utf8")
assert "proton-decoupled" in carbon_html and carbon_html.count("data:image/png;base64,") == 2
field("Investigation").value = "CHMB42 · alcohol IR choices"
field("Compare structures").click()
assert ui.last_result["status"] == "tie"
field("Checked absent").value = ("terminal_alkene",)
assert ui.last_result is None
field("Compare structures").click()
assert ui.last_result["leaders"] == ["CCCCO"]
field("Spectrum").value = "13C"
field("Peak data").value = "ppm,height\\n61,2\\n14,4"
field("Plot peaks").click()
field("Use peak list").click()
assert field("¹³C ppm").value == "61.0, 14.0" and ui.last_result is None
field("Spectrum").value = "IR"
assert "3370" in field("Peak data").value and "ppm" not in field("Peak data").value
field("Peak data").value = "ppm,integral\\n1.25,3"
original = field("IR cm⁻¹").value
field("Use peak list").click()
assert field("IR cm⁻¹").value == original
field("IR example").value = "2-Butanone"
field("Load IR example").click()
assert "1715" in field("Peak data").value
field("IR data").index = 1
assert field("Use peak list").disabled and field("Peak data").value == ""
field("Spectrum").value = "13C"
assert field("Peak data").value == "ppm,height\\n61,2\\n14,4"
field("Spectrum").value = "1H"
field("Peak data").value = "1.25,3,triplet\\n2.05,3\\n4.12,2,q"
field("Plot peaks").click()
field("Use peak list").click()
assert field("¹H peaks").value.splitlines() == ["1.25 t 3.0", "2.05 ? 3.0", "4.12 q 2.0"]
lab = next(t for t in controls(ui) if isinstance(t, widgets.Tab) and "Coupled CH₂" in t.titles)
lab.selected_index = lab.titles.index("Coupled CH₂")
fragment = {t.description: t for t in controls(lab.children[lab.selected_index]) if hasattr(t, "description")}
fragment["Field (MHz)"].value = 600
fragment["Simulate fragment"].click()
fragment["Export HTML"].click()
abx, = set(Path().glob("toolkit-*.html")) - {exported, report, aromatic, carbon}
assert all(key in abx.read_text("utf8") for key in ("600 MHz", "-11.5", "3.68", "data:image/png"))
tabs.selected_index = 8
selector.value = "organic_quiz"
field("Run tool").click()
quiz = ui.last_result
choices = next(w for w in controls(quiz) if isinstance(w, widgets.RadioButtons))
choices.index = 0
field("Check answer").click()
field("Export HTML").click()
quiz_report, = set(Path().glob("toolkit-*.html")) - {exported, report, aromatic, carbon, abx}
text = quiz_report.read_text("utf8")
assert 'alt="Quiz structure"' in text and "(selected)" in text and "Score:" in text
assert "VBox(" not in text

# A dashboard run must not borrow the notebook's current axes or show other plots.
import matplotlib.pyplot as plt
from unittest.mock import patch
user_plot, user_axes = plt.subplots()
user_axes.plot([0, 1])
before = plt.get_fignums()
tabs.selected_index = tabs.titles.index("Quantum")
previous = set(Path().glob("toolkit-*.html"))
with patch.object(plt, "show", side_effect=AssertionError("unexpected window")):
    field("Run").click()
    assert not field("Export HTML").disabled
    field("Export HTML").click()
assert plt.get_fignums() == before and plt.gcf() is user_plot
assert len(user_axes.lines) == 1 and not user_axes.collections
plt.close(user_plot)
diagram, = set(Path().glob("toolkit-*.html")) - previous
html = diagram.read_text("utf8")
assert "Hückel diagram" in html and html.count("data:image/png;base64,iVBOR") == 1
"""))
    _DashboardClient(book, timeout=120, kernel_name="python3").execute(cwd=str(tmp_path))
