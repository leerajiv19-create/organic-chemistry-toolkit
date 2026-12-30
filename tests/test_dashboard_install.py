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


def test_aromaticity_run_tool_keeps_drawn_layout_and_bonds():
    from rdkit import Chem
    from rdkit.Chem import Draw

    ui = kit.dashboard("Index")
    tabs = ui.children[1]
    panel = tabs.children[tabs.selected_index]

    def field(label):
        return next(x for x in _walk(panel) if getattr(x, "description", "") == label)

    field("Function").value = "aromaticity"
    field("Draw or recall · name").click()
    canvas = next(x for x in _walk(panel) if hasattr(x, "molfile"))
    # Identical perimeter coordinates, but zero, double or single central bond.
    points = [(0, .5), (.866, 1), (1.732, .5), (1.732, -.5), (.866, -1),
              (0, -.5), (-.866, -1), (-1.732, -.5), (-1.732, .5), (-.866, 1)]
    for smiles, label in [("C1C=CC=C=CC=CC=C1", "nonaromatic"),
                          ("C12C=CC=CC=2C=CC=C1", "aromatic"),
                          ("C12C=CC=CC2C=CC=C1", "nonaromatic")]:
        drawing = Chem.MolFromSmiles(smiles, sanitize=False)
        drawing.UpdatePropertyCache()
        Chem.GetSymmSSSR(drawing)
        conf = Chem.Conformer(10)
        conf.Set3D(False)
        for i, (x, y) in enumerate(points):
            conf.SetAtomPosition(i, (x, y, 0))
        drawing.AddConformer(conf)
        canvas.smiles = Chem.CanonSmiles(smiles)
        canvas.molfile = Chem.MolToMolBlock(drawing, kekulize=False)
        canvas.revision += 1
        with capture_output():
            field("Run tool").click()
        assert ui.last_result["classification"] == label
        expected = Draw.MolToImage(drawing, size=(500, 400),
                                   highlightAtoms=list(range(10)) if label == "aromatic" else [])
        assert ui.last_result["image"].tobytes() == expected.tobytes()
    field("name").value = "c1ccccc1"
    assert field("Export HTML").disabled
    with capture_output():
        field("Run tool").click()
    assert len(ui.last_result["aromatic_atoms"]) == 6


def test_carbohydrate_picker():
    tabs = kit.dashboard("Index").children[1]
    panel = tabs.children[tabs.selected_index]

    def field(label):
        return next(x for x in _walk(panel) if getattr(x, "description", "") == label)

    field("Function").value = "carbohydrate"
    sugar, ring, entry = field("Sugar"), field("ring"), field("name")
    assert sugar.value == "D-Glucose"
    assert {"Sucrose", "Lactose", "Maltose", "Trehalose", "Cellobiose",
            "L-Psicose", "D-Allulose", "Dihydroxyacetone"} <= set(sugar.options)
    sugar.value = "L-Ribose"
    ring.value = "pyranose"
    with capture_output():
        field("Run tool").click()
    assert not field("Export HTML").disabled
    sugar.value = "D-Xylulose"
    assert field("Export HTML").disabled
    assert ring.options == ("auto", "furanose") and ring.value == "auto"
    sugar.value = "Lactose"
    assert entry.value == "Lactose" and ring.disabled
    with capture_output():
        field("Run tool").click()
    assert not field("Export HTML").disabled
    entry.value = "OCC(=O)CO"
    assert sugar.value == "Custom input" and entry.value == "OCC(=O)CO"
    sugar.value = "Dihydroxyacetone"
    assert ring.disabled and entry.value == "Dihydroxyacetone"


def test_sequence_shortcuts_open_studio():
    for shortcut in ("Sequences", "Reaction sequences"):
        tabs = kit.dashboard(shortcut).children[1]
        assert tabs.titles[tabs.selected_index] == "Synthesis"
        controls = {x.description: x for x in _walk(tabs.children[tabs.selected_index])
                    if hasattr(x, "description")}
        assert controls["Studio"].value == "Sequences" and "Run sequence" in controls


def test_synthesis_studio():
    with capture_output():
        ui = kit.dashboard("Synthesis")
    tabs = ui.children[1]
    frame = tabs.children[tabs.selected_index]

    def field(label):
        return next(x for x in _walk(frame) if getattr(x, "description", None) == label)

    def html():
        return "".join(x.value for x in _walk(frame) if isinstance(x, w.HTML))

    field("Workflow").value = "Synthesis Studio"
    field("Insert arrow").click()
    field("Edit arrow").value = 1
    assert field("Operation").value == "NaOH"
    field("Node").value = 2
    assert field("Structure").value == "CC=O"
    field("Node").value = 3
    assert field("Structure").value == "?"
    field("Edit arrow").value = 0
    field("Delete arrow").click()
    field("Run synthesis").click()
    assert ui.last_result["answers"][0][0] == ["CCBr", "CCO", "CC=O"]
    field("Replay arrow").click()
    assert "Matching model: NaOH" in html()
    field("Build route PDF").click()
    assert "application/pdf;base64,JVBER" in html()
    field("Apply scheme").click()
    field("Node").value = 1
    field("Edit arrow").value = 1
    assert field("Structure").value == "CCO" and field("Operation").value == "PCC"
    assert "application/pdf" not in html() and field("Export HTML").disabled
    field("Node").value = 2
    field("Structure").value = "CCC=O"
    field("Run synthesis").click()
    assert "Arrow 2: product connectivity differs" in html()

    field("Studio example").value = "Advanced · Double Grignard"
    field("Run example").click()
    for edge, wording in (("A2", "transient ketone"), ("A3", "second equivalent")):
        field("Inspect").value = dict(field("Inspect").options)[edge]
        assert 'alt="Electron flow"' not in html()
        field("Replay arrow").click()
        assert f"Arrow {edge}" in html() and wording in html()
        assert html().count('alt="Electron flow"') == 2
    assert "tertiary alcohol" in html() and "secondary alcohol" not in html()
    field("Build route PDF").click()
    assert "application/pdf;base64,JVBER" in html()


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

    for course, unit, first in (("CHMB41", "7 · Alkynes and synthesis", "Ch 7"),
                                ("CHMB42", "7–8 · Aldehydes, ketones and carbon donors", "L7–8")):
        visit(course)
        field("Course topic").value = unit
        field("Open topic in Synthesis Studio").click()
        assert field("Example collection").value == course
        assert field("Studio example").value.startswith(first)
        field("Run synthesis").click()
        assert ui.last_result["answers"]
    visit("Index")
    assert set(field("Function").options) == set(kit.tool_index().function)
    field("Function").value = "fischer_projection"
    field("name").value = "N[C@@H](C)C(=O)O"
    field("backbone").value = "[3, 1, 2]"
    field("Run tool").click()
    assert ui.last_result["rows"][0]["left"] == "NH2"
    visit("Retro")
    field("Reverse search").value = "Compare routes"
    field("Example").value = "Protect an aldehyde"
    field("Load route example").click()
    field("Compare routes").click()
    assert ui.last_result["steps"].reagent_profile.tolist() == ["ethylene glycol/H+", "NaBH4", "H2O/H+"]
    field("Step").value = 2
    field("Replay arrows").click()
    assert "Matching model: NaBH4" in text() and "data:image/png;base64,iVBOR" in text()
    intermediate = field("Structure").value
    field("Edit & replan").click()
    assert field("Required start").value == intermediate and field("Export HTML").disabled
    field("Compare routes").click()
    assert ui.last_result["steps"].iloc[0].inputs == (intermediate,)
    visit("Spectra")
    field("Compare structures").click()
    assert ui.last_result["leaders"] == ["CCOC(C)=O"]
    visit("Reactions")
    field("Predict reaction").click()
    assert not ui.last_result["candidates"].empty
    field("Substrate").value = "CCCBr"
    field("Typed reagent").value = "[Na+].CCCC[O-]"
    field("Predict reaction").click()
    assert ui.last_result["favored"] == ("CCCCOCCC",)
    field("Substrate").value = "CC=CC(=O)C"
    field("Typed reagent").value = "LDA (gamma)"
    field("Predict reaction").click()
    assert ui.last_result["candidates"].products.tolist() == [("C=CC=C(C)[O-]",)]
    field("Substrate").value = "CC(=O)C=C"
    field("Typed reagent").value = "1) KCN 2) H3O+ 3) BH3 4) H3O+"
    field("Predict reaction").click()
    assert ui.last_result["candidates"].products.tolist() == [("CC(=O)CCCO",)]
    assert not ui.last_result["favored_groups"]
    visit("Validation")
    field("Run validation").click()
    assert not field("Export HTML").disabled
    visit("Synthesis")
    field("Studio").value = "Sequences"
    field("Run sequence").click()
    events = ui.last_result["branches"][0]["history"]
    assert [event["products"][0] for event in events] == ["CC=O", "CC(C)[O-]", "CC(C)O"]
    field("Sequence example").value = "Compare both carbonyl faces"
    field("Load sequence").click()
    field("Run sequence").click()
    field("Inspect branch").value = 1
    assert len(ui.last_result["branches"]) == 2
    field("Studio").value = "Scheme"
    assert field("Example collection").value == "CHMB42"
    field("Studio").value = "Sequences"
    assert field("Inspect branch").value == 1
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
    visit("Elucidation")
    field("Compare candidates").click()
    assert ui.last_result["leaders"] == ["CCOC(C)=O"]
    field("Inspect candidate").value = "CCC(=O)OC"
    assert "ester methoxy" in text()
    field("Elucidation example").value = "Same formula and mass"
    field("Load evidence").click()
    field("Compare candidates").click()
    assert ui.last_result["status"] == "tie"
    field("Elucidation example").value = "Generate from symmetry"
    field("Load evidence").click()
    field("Compare candidates").click()
    assert ui.last_result["leaders"] == ["CC(C)=O"]
    visit("Reasoning")
    field("Map electrons").click()
    assert ui.last_result["atoms"][1]["partial"] is not None
    field("Discover paths").click()
    assert len(ui.last_result["paths"]) == 2
    for example, product in (("Ring closure with inversion", "C[C@H]1CCCO1.[Br-]"),
                             ("Ammonium before workup", "C1CC[NH2+]C1.[Br-]")):
        field("Reasoning example").value = example
        field("Load mixture").click()
        field("Move depth").value = 1
        field("Discover paths").click()
        field("Inspect path").value = product
        assert any(p["smiles"] == product and p["moves"] == "intramolecular substitution"
                   for p in ui.last_result["paths"])
    for example, product in (("Ester hydrolysis with labelled hydroxide", "CC(=O)[18O-].CCO.[Na+]"),
                             ("Ester aminolysis", "CCO.CNC(=O)c1ccccc1")):
        field("Reasoning example").value = example
        field("Load mixture").click()
        assert field("Move depth").value == 3
        field("Discover paths").click()
        field("Inspect path").value = product
        path, = [p for p in ui.last_result["paths"] if p["smiles"] == product]
        assert len(path["checks"]) == 3 and not ui.last_result["rejected"]
    field("Compare energies").click()
    assert [r["larger"] for r in ui.last_result["comparisons"]] == ["B", "A"]
    visit("Approach")
    field("Analyze approach").click()
    assert ui.last_result["converged"] > 0
    visit("Blind test")
    field("Grade favored set").value = True
    field("Lock prediction").click()
    assert "prediction.json" in text() and ui.last_result["grade"] is None
    field("Expected groups").value = "CCO"
    field("Compare with key").click()
    assert ui.last_result["grade"]["stereo"]["favored"]
    field("Build assessment PDF").click()
    assert "data:application/pdf;base64,JVBER" in text()
    field("New question").click()
    assert "assessments.json" in text() and "assessment.pdf" not in text()
    from base64 import b64decode
    data = text().split('download="assessments.json" href="data:application/json;base64,')[1].split('"')[0]
    field("Saved assessments").value = b64decode(data).decode()
    field("Recheck saved predictions").click()
    assert "gained none; lost none" in text() and "development.json" in text()
    visit("Exams")
    field("Start session").click()
    assert not field("Submit answer").disabled
    assert visited == set(tabs.titles), "Add a release exercise for each new tab."


def test_product_picker_excludes_replay_geometry_and_keeps_coproducts():
    ui = kit.dashboard("Reactions")

    def field(name):
        return next(x for x in _walk(ui) if getattr(x, "description", None) == name)

    field("Use").value = "Named template"
    field("Workflow").value = "Coupling"
    field("Reaction").value = "Doebner condensation with malonic acid"
    field("Starting material").value = "CCC=O"
    field("Second reactant").value = "O=C(O)CC(=O)O"
    field("Run template").click()
    assert set(field("Product or intermediate").options) == {
        "CC/C=C/C(=O)O", r"CC/C=C\C(=O)O", "O", "O=C=O",
    }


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

    send("CC(O)C", "Reactions · Starting material")
    assert field("Use").value == "Named template"
    field("Run template").click()
    assert field("Product or intermediate").value == "CC(C)=O"
    assert not field("Export HTML").disabled
    send("C[C@H](O)CC", "Reactions · Starting material")
    assert not field("Product or intermediate").options
    assert field("Export HTML").disabled
    field("Predict spectra").click()
    assert tabs.titles[tabs.selected_index] == "Reactions"
    send("CCO", "Reactions · Second reactant")
    assert field("Workflow").value == "Coupling" and field("Second reactant").value == "CCO"
    send("C[C@H](O)CC", "Synthesis · Starting material")
    send("CCBr", "Synthesis · Studio node")
    assert field("Workflow").value == "Synthesis Studio"
    field("Node").value = 1
    send("CCO", "Synthesis · Studio node")
    assert field("Structure").value == "CCO"
    field("Node").value = 0
    assert field("Structure").value == "CCBr"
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
    send("CCBr", "Retrosynthesis · Add to stock")
    assert field("In stock · separate with ;").value.split("; ")[-2:] == ["CCBr", "CCBr"]


def test_offline_index_examples(monkeypatch, tmp_path):
    """Use the actual form defaults; network, PySCF and notebook files are separate integrations."""
    monkeypatch.setattr(Path, "home", lambda: tmp_path)
    monkeypatch.chdir(tmp_path)

    def offline(*args, **kwargs):
        raise RuntimeError("Unexpected network request in offline example")

    monkeypatch.setattr(requests.sessions.Session, "request", offline)
    def desktop_plot(*args, **kwargs):
        raise AssertionError("A dashboard example tried to use a desktop plot")

    monkeypatch.setattr(plt, "show", desktop_plot)
    monkeypatch.setattr(plt, "figure", desktop_plot)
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
    assert not failed, failed
