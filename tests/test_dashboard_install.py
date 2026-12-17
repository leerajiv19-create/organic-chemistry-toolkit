"""Every new dashboard tab needs an installed-package exercise before release."""

from pathlib import Path

import ipywidgets as w
import matplotlib.pyplot as plt
import requests
from IPython.utils.capture import capture_output

import organic_chemistry_toolkit as kit


def _walk(node):
    yield node
    for child in getattr(node, "children", ()):
        yield from _walk(child)


def test_dashboard_workflows_in_empty_home(monkeypatch, tmp_path):
    monkeypatch.setattr(Path, "home", lambda: tmp_path)
    monkeypatch.chdir(tmp_path)
    ui = kit.dashboard()
    tabs = ui.children[1]
    visited = set()

    def visit(name):
        tabs.selected_index = tabs.titles.index(name)
        assert tabs.children[tabs.selected_index].children, name
        visited.add(name)

    def field(name):
        return next(x for x in _walk(tabs.children[tabs.selected_index])
                    if getattr(x, "description", None) == name)

    def text():
        return " ".join(x.value for x in _walk(tabs.children[tabs.selected_index]) if isinstance(x, w.HTML))

    visit("Home")
    field("Draw a molecule").click()
    assert tabs.titles[tabs.selected_index] == "Draw"
    visit("Draw")
    assert not field("Load into editor").disabled
    field("Active SMILES").value = "CCO"
    field("Name structure").click()
    assert ui.last_result["name"] == "ethanol"
    next(x for x in _walk(ui) if getattr(x, "description", "") == "Favorite").click()
    visit("Favorites")
    assert field("Workspace")

    for name, action in {
        "Molecules": "Run", "Synthesis": "Run synthesis", "Retro": "Build tree",
        "Stereo": "Run", "Quantum": "Run", "Lab": "Calculate",
        "CHMB41": "Run tool", "CHMB42": "Run tool", "CHMC42": "Run tool",
    }.items():
        visit(name)
        field(action).click()
        assert not field("Export HTML").disabled, (name, text())

    visit("Index")
    assert set(field("Function").options) == set(kit.tool_index().function)
    visit("Spectra")
    field("Compare structures").click()
    assert ui.last_result["leaders"] == ["CCOC(C)=O"]
    visit("Reactions")
    field("Predict reaction").click()
    assert not ui.last_result["candidates"].empty
    visit("Problems")
    field("Problem example").value = "Predict products"
    for action in ("Load problem example", "Add Problem text", "Confirm inputs",
                   "Solve reviewed", "Build answer PDF"):
        field(action).click()
    assert "Mechanism replay: complete" in text()
    assert "data:application/pdf;base64,JVBER" in text()
    for example, marker in (("Combined spectra", "Candidate 1: CCOC(C)=O"),
                            ("Proton NMR", "Proton NMR prediction"),
                            ("Stock to target", "Forward replay: exact")):
        field("Problem example").value = example
        for action in ("Load problem example", "Add Problem text", "Confirm inputs", "Solve reviewed"):
            field(action).click()
        assert marker in text(), example
    field("Build answer PDF").click()
    assert "data:application/pdf;base64,JVBER" in text()
    visit("Practice")
    field("Show solution").click()
    assert "Reference:" in text()
    visit("Exams")
    field("Start session").click()
    assert not field("Submit answer").disabled
    assert visited == set(tabs.titles), "Add a release exercise for each new tab."


def test_workspace_transfer_invalidates_previous_product_and_route():
    ui = kit.dashboard("Workspace")
    tabs = ui.children[1]

    def field(name):
        return next(x for x in _walk(tabs.children[tabs.selected_index])
                    if getattr(x, "description", None) == name)

    def send(smiles, destination):
        tabs.selected_index = tabs.titles.index("Draw")
        field("Active SMILES").value = smiles
        field("Send to").value = destination
        field("Send structure").click()

    send("CC(O)C", "Synthesis · Starting material")
    field("Run synthesis").click()
    assert field("Product or intermediate").value == "CC(C)=O"
    assert not field("Export HTML").disabled
    send("C[C@H](O)CC", "Synthesis · Starting material")
    assert not field("Product or intermediate").options
    assert field("Export HTML").disabled
    field("Predict spectra").click()
    assert tabs.titles[tabs.selected_index] == "Synthesis"
    send("CCC(C)=O", "Synthesis · Target")
    assert field("Workflow").value == "Plan a route"
    assert field("Starting material").value == "CC[C@H](C)O"
    field("Restrict to listed templates").value = True
    field("Templates").value = "secondary alcohol to ketone"
    field("Run synthesis").click()
    assert any(isinstance(x, w.HTML) and "Route found" in x.value
               for x in _walk(tabs.children[tabs.selected_index]))
    field("Target").value = "CCO"
    assert field("Export HTML").disabled
    send("CCOC(C)=O", "Retrosynthesis · Target")
    field("Compare routes").click()
    assert not field("Export HTML").disabled
    send("CCBr", "Retrosynthesis · Add to stock")
    assert field("Export HTML").disabled


def test_offline_index_examples(monkeypatch, tmp_path):
    """Use the actual form defaults; network, PySCF and notebook files are separate integrations."""
    monkeypatch.setattr(Path, "home", lambda: tmp_path)
    monkeypatch.chdir(tmp_path)

    def offline(*args, **kwargs):
        raise RuntimeError("Unexpected network request in offline example")

    monkeypatch.setattr(requests.sessions.Session, "request", offline)
    monkeypatch.setattr(plt, "show", lambda *a, **kw: None)
    tabs = kit.dashboard("Index").children[1]
    panel = tabs.children[tabs.selected_index]
    fields = {x.description: x for x in _walk(panel) if getattr(x, "description", "")}
    failed = {}
    for name, category in kit.tool_index()[["function", "category"]].itertuples(index=False):
        if category == "PubChem" or name in {"export_selected_cells", "clear_cache"}:
            continue
        if category == "Quantum chemistry" and name not in {"huckel", "electrostatic_surface"}:
            continue
        with capture_output():
            fields["Function"].value = name
            fields["Run tool"].click()
        if fields["Export HTML"].disabled:
            failed[name] = [x.value for x in _walk(panel) if isinstance(x, w.HTML) and "Check inputs" in x.value]
        plt.close("all")
    assert not failed, failed
