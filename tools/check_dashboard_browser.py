"""Run the installed widget and its local Ketcher iframe in a real JupyterLab."""
import os
import re
from pathlib import Path
import secrets
import socket
import subprocess
import sys
from tempfile import TemporaryDirectory
from time import monotonic, sleep
from urllib.request import Request, urlopen

import nbformat
from jupyter_server.serverapp import list_running_servers
from playwright.sync_api import expect, sync_playwright


def touch_drawing(page, frame):
    """Use actual Chromium touch input, not a synthetic mouse drag or SMILES load."""
    tools = frame.locator("#touch-tools")
    canvas = frame.locator('svg[data-testid="canvas"]')
    expect(tools).to_be_visible()
    tools.get_by_text("Clear", exact=True).tap()
    expect(tools.get_by_text("Single", exact=True)).to_have_attribute("aria-pressed", "true")
    expect(canvas.locator("text").filter(has_text="O").first).not_to_be_visible()
    canvas.scroll_into_view_if_needed()
    box = canvas.bounding_box()
    x, y = round(box["x"] + box["width"] * .35), round(box["y"] + box["height"] * .5)
    session = page.context.new_cdp_session(page)
    try:
        for end in ("touchCancel", "touchEnd"):
            for kind, points in (("touchStart", [{"x": x, "y": y}]),
                                 ("touchMove", [{"x": x+26, "y": y-15}]),
                                 ("touchMove", [{"x": x+53, "y": y-30}]), (end, [])):
                session.send("Input.dispatchTouchEvent", {"type": kind, "touchPoints": points})
    finally:
        session.detach()
    # A cancelled stroke must leave no fragment. Extend the rightmost carbon
    # by tapping, then change the new terminal atom to oxygen.
    carbons = canvas.locator("text:visible").filter(has_text=re.compile("^C$"))
    expect(carbons).to_have_count(2)

    def rightmost():
        atoms = [atom.bounding_box() for atom in carbons.all()]
        atom = max(atoms, key=lambda a: a["x"])
        return round(atom["x"] + atom["width"]/2), round(atom["y"] + atom["height"]/2)

    first = rightmost()
    page.touchscreen.tap(*first)
    expect(carbons).to_have_count(2)
    last = rightmost()
    assert last[0] > first[0] + 10, (first, last)
    tools.get_by_text("O", exact=True).tap()
    page.touchscreen.tap(*last)
    expect(carbons).to_have_count(1)
    tools.get_by_text("Undo", exact=True).tap()
    expect(carbons).to_have_count(2)
    assert rightmost() == last
    tools.get_by_text("Redo", exact=True).tap()
    expect(carbons).to_have_count(1)
    frame.locator("#use").tap()
    frame.get_by_text("SMILES updated.", exact=True).wait_for()
    expect(frame.locator("#structure")).to_have_value("CCO")


def check(root):
    from PIL import Image

    folder = root / "test problems + data" / "CHMB41"
    folder.mkdir(parents=True)
    slide = Image.new("RGB", (120, 90), "white")
    slide.save(folder / "Chapter 6.pdf", save_all=True, append_images=[slide] * 13)
    token = secrets.token_hex(24)
    runtime = root / "runtime"
    runtime.mkdir()
    notebook = nbformat.v4.new_notebook(cells=[nbformat.v4.new_code_cell(
        "import organic_chemistry_toolkit as octk\n"
        "ui = octk.dashboard('Workspace')\nui"
    )])
    notebook.metadata.kernelspec = dict(name="python3", display_name="Python 3 (ipykernel)", language="python")
    nbformat.write(notebook, root / "release.ipynb")
    env = dict(os.environ, JUPYTER_TOKEN=token, JUPYTER_RUNTIME_DIR=str(runtime),
               JUPYTER_CONFIG_DIR=str(root / "config"), IPYTHONDIR=str(root / "ipython"),
               HOME=str(root), USERPROFILE=str(root), PYTHONNOUSERSITE="1")
    env.pop("PYTHONPATH", None)
    info = None
    # Concurrent wheel and source checks must not compete for the default port.
    with socket.socket() as probe:
        probe.bind(("127.0.0.1", 0))
        port = probe.getsockname()[1]
    with subprocess.Popen([sys.executable, "-m", "jupyterlab", "--no-browser", "--ServerApp.ip=127.0.0.1",
                           f"--ServerApp.port={port}", "--ServerApp.log_level=ERROR"], cwd=root, env=env) as server:
        try:
            deadline = monotonic() + 120
            while not (info := next(list_running_servers(runtime_dir=str(runtime)), None)):
                if server.poll() is not None or monotonic() > deadline:
                    raise RuntimeError("JupyterLab did not start.")
                sleep(.25)
            with sync_playwright() as pw:
                browser = pw.chromium.launch(channel=os.environ.get("OCTK_BROWSER_CHANNEL"))
                page = browser.new_page(viewport={"width": 1500, "height": 1100}, has_touch=True)
                page.set_default_timeout(60000)
                page.goto(info["url"] + "lab/tree/release.ipynb?token=" + token)
                page.get_by_text("Python 3 (ipykernel) | Idle", exact=True).first.wait_for(timeout=120000)
                cell = page.locator(".jp-Notebook .jp-CodeCell .cm-content").first
                cell.click()
                page.keyboard.press("Shift+Enter")
                frame = page.frame_locator('iframe[title="Draw a molecule"]')
                try:
                    page.locator('iframe[title="Draw a molecule"]').wait_for(timeout=90000)
                    frame.get_by_text("Edit the molecule, then choose Use drawing.", exact=True).wait_for(timeout=90000)
                except Exception:
                    print(page.locator("body").inner_text()[-1800:].replace(token, "[redacted]"))
                    print("Frames:", len(page.frames))
                    for child in page.main_frame.child_frames:
                        print("Frame content:", child.locator("body").inner_text(timeout=3000)[-400:].replace(token, "[redacted]"))
                    raise
                # Start with a different molecule so stale input cannot pass
                # the touch-to-SMILES transfer check.
                frame.locator("#structure").fill("CO")
                frame.locator("#load").click()
                # Wait for the actual structure to change, not just the text box.
                expect(frame.locator("#editor svg text").filter(has_text="O").first).to_be_visible(timeout=15000)
                touch_drawing(page, frame)
                expect(page.locator(".widget-text").filter(has_text="Active SMILES").locator("input")
                       ).to_have_value("CCO", timeout=15000)
                page.locator("button.widget-button").filter(has_text="Name structure").click(timeout=15000)
                page.get_by_text("Systematic name: ethanol", exact=False).first.wait_for(timeout=15000)
                def dropdown(label):
                    return page.locator(".widget-dropdown:visible").filter(
                        has=page.get_by_text(label, exact=True)).locator("select")

                dropdown("Send to").select_option(label="Reactions · Starting material")
                page.locator("button.widget-button").filter(has_text="Send structure").click()
                start = page.locator(".widget-text:visible").filter(has_text="Starting material").locator("input")
                expect(start).to_have_value("CCO", timeout=15000)
                dropdown("Reaction").select_option(label="primary alcohol to aldehyde")
                page.locator("button.widget-button:visible").filter(has_text="Run template").click()
                product = dropdown("Product or intermediate")
                expect(product.locator("option:checked")).to_have_text("CC=O", timeout=15000)
                start.fill("CCCO")
                start.press("Tab")
                expect(product).to_have_count(0, timeout=15000)
                dropdown("Workflow").select_option(label="Coupling")
                expect(page.locator(".widget-text:visible").filter(has_text="Second reactant").locator("input")
                       ).to_be_visible(timeout=15000)
                page.locator("button.octk-nav").filter(has_text=re.compile(r"^\s*Synthesis\s*$")).click()

                def click(label):
                    page.locator("button.widget-button:visible").filter(
                        has_text=re.compile(r"^\s*" + re.escape(label) + r"\s*$")).click(timeout=20000)

                # The previous tab also has a Workflow dropdown. Wait for
                # the synthesis options before Playwright binds to its select.
                workflow = dropdown("Workflow")
                expect(workflow.locator("option").filter(has_text="Compare reactions")).to_have_count(
                    1, timeout=45000)
                workflow.select_option(label="Compare reactions")
                expect(start).to_have_value("CC(O)CC")
                click("Run synthesis")
                expect(page.get_by_text("Showing 3 of 4 product sets", exact=False).filter(
                    visible=True).first).to_be_visible(timeout=15000)
                sets = page.get_by_text("Product sets per reaction", exact=True).filter(
                    visible=True).locator("..").locator("input")
                sets.fill("4")
                sets.press("Tab")
                click("Run synthesis")
                expect(page.get_by_text("Product set: C=CCC", exact=False).filter(
                    visible=True).first).to_be_visible(timeout=15000)
                dropdown("Workflow").select_option(label="Synthesis Studio")
                click("Field guide")
                page.locator("summary:visible").filter(has_text=re.compile("^Synthesis Studio$")).click()
                expect(page.locator("dd:visible").filter(has_text="Second molecule consumed")).to_be_visible()
                click("Field guide")
                studio_help = page.locator("summary:visible").filter(has_text="How to fill in Operation")
                studio_help.click()
                expect(page.locator("dd:visible").filter(has_text="Make ethyl acetate:")).to_be_visible()
                studio_help.click()
                dropdown("Studio example").select_option(label="Fill two gaps")
                click("Run example")
                page.locator('svg[aria-label="Solved scheme"]:visible [data-edge="0"] text').click(timeout=15000)
                page.get_by_text("Matching model: NaOH", exact=False).first.wait_for(timeout=15000)
                click("Build route PDF")
                pdf = page.locator('a[download="synthesis.pdf"]')
                expect(pdf).to_have_attribute("href", re.compile("^data:application/pdf;base64,JVBER"))
                click("Apply scheme")
                expect(pdf).to_have_count(0)
                dropdown("Node").select_option(label="M2")
                node = page.locator(".widget-text:visible").filter(
                    has=page.get_by_text("Structure", exact=True)).locator("input")
                expect(node).to_have_value("CCO")
                click("Draw node")
                sketch = page.frame_locator('iframe[title="Draw a molecule"]:visible').last
                expect(sketch.locator("#editor svg text").filter(has_text="O").first).to_be_visible(timeout=20000)
                sketch.locator("#structure").fill("CCCO")
                sketch.locator("#load").click()
                sketch.locator("#use").click()
                expect(node).to_have_value("CCCO", timeout=15000)
                dropdown("Node").select_option(label="M1")
                expect(node).to_have_value("CCBr")
                dropdown("Node").select_option(label="M2")
                expect(node).to_have_value("CCCO")
                def apply_example(expected_edge=None):
                    click("Run example")
                    # The preceding answer can still have an active Apply
                    # button while the kernel computes the new scheme.
                    if expected_edge:
                        expect(page.locator('svg[aria-label="Solved scheme"]:visible [data-edge="3"] title')
                               ).to_have_text(expected_edge, timeout=30000)
                    click("Apply scheme")
                    expect(page.locator('svg[aria-label="Solved scheme"]:visible')).to_have_count(0)
                    if expected_edge:
                        expect(page.locator('svg[aria-label="Reaction board"]:visible [data-edge="3"] title')
                               ).to_have_text(expected_edge, timeout=30000)

                dropdown("Example collection").select_option(label="CHMB41")
                dropdown("Studio example").select_option(label="Ch 7 · Assemble Z-pent-2-ene")
                apply_example()
                dropdown("Node").select_option(label="M2")
                expect(node).to_have_value("CC#CCC", timeout=15000)
                dropdown("Example collection").select_option(label="CHMB42")
                dropdown("Studio example").select_option(label="L11 · Build a primary amine")
                apply_example()
                dropdown("Node").select_option(label="M2")
                expect(node).to_have_value("CCC#N", timeout=15000)
                dropdown("Example collection").select_option(label="General")
                dropdown("Studio example").select_option(label="Advanced · Double Grignard")
                click("Run example")
                for edge in ("A2", "A3"):
                    dropdown("Inspect").select_option(label=edge)
                    click("Replay arrow")
                    expect(page.get_by_text(f"Arrow {edge}", exact=True).first).to_be_visible(timeout=20000)
                    panels = page.locator('img[alt="Electron flow"]:visible')
                    expect(panels).to_have_count(2)
                    for panel in panels.all():
                        expect(panel).to_have_js_property("complete", True)
                        assert panel.evaluate("img => img.naturalWidth > 0")
                dropdown("Studio example").select_option(label="Advanced · E/Z fork")
                expect(page.get_by_text("Use two portions of the same alkyne", exact=False).filter(
                    visible=True).first).to_be_visible(timeout=15000)
                apply_example("A4: dissolving metal reduction")
                dropdown("Edit arrow").select_option(label="A4")
                expect(page.get_by_role("combobox", name="Operation", exact=True)).to_have_value(
                    "dissolving metal reduction", timeout=15000)
                dropdown("Studio example").select_option(label="Convergent ester")
                click("Load example")
                first = page.locator('svg[aria-label="Reaction board"]:visible [data-node="0"]').first
                # Both projects have M1. Wait for the ester board to replace the E/Z fork.
                expect(first).to_have_attribute("transform", "translate(20 25)", timeout=20000)
                first.scroll_into_view_if_needed()
                box = first.bounding_box()
                page.mouse.move(box["x"]+40, box["y"]+45)
                page.mouse.down()
                page.mouse.move(box["x"]+60, box["y"]+65, steps=5)
                page.mouse.up()
                undo = page.locator("button.widget-button:visible").filter(has_text=re.compile(r"^\s*Undo\s*$"))
                expect(undo).to_be_enabled(timeout=10000)
                click("Undo")
                expect(first).to_have_attribute("transform", "translate(20 25)")
                click("Save project")
                expect(page.locator('a[download="synthesis.json"]')).to_be_visible()
                click("Run synthesis")
                click("Apply scheme")
                dropdown("Node").select_option(label="M2")
                structure = page.locator(".widget-text:visible").filter(
                    has=page.get_by_text("Structure", exact=True)).locator("input")
                expect(structure).to_have_value("CCO", timeout=15000)

                def visit(name):
                    page.locator("button.octk-nav").filter(has_text=re.compile(r"^\s*" + name + r"\s*$")).click()

                dropdown("Node").select_option(label="M5")
                click("Suggest routes to node")
                click("Open in Studio")
                click("Run synthesis")
                expect(page.locator("button.widget-button:visible").filter(
                    has_text="Apply scheme")).to_be_visible(timeout=15000)
                visit("CHMB41")
                dropdown("Lecture mechanism").select_option(label="Ch. 6 · 1,2-Hydride shift")
                net = page.locator("img.octk-lecture-reaction:visible")
                expect(net).to_be_visible(timeout=15000)
                click("View lecture page")
                caption = page.get_by_text("Chapter 6.pdf · PDF page 13", exact=True)
                expect(caption).to_be_visible(timeout=15000)
                slide_image = page.locator("img.octk-lecture-page:visible")
                expect(slide_image).to_be_visible()
                expect(slide_image).to_have_js_property("naturalWidth", 240)
                click("Hide lecture")
                expect(caption).to_be_hidden()
                page.get_by_text("Full mechanism", exact=True).filter(visible=True).click()
                expect(net).to_have_count(0)
                expect(page.get_by_text("All 3 arrow steps", exact=False).first).to_be_visible(timeout=30000)
                click("Next step")
                expect(page.get_by_text("Step 2 of 3", exact=False).first).to_be_visible()
                page.locator("button:visible").filter(has_text="Predict first").click(timeout=20000)
                expect(page.get_by_text("All 3 arrow steps", exact=False).first).to_be_hidden()
                for site in ("2-10", "1"):
                    page.locator(f'circle[data-site="{site}"]:visible').click()
                click("Check prediction")
                expect(page.get_by_text("Step 2 correct.", exact=False).filter(visible=True)).to_be_visible()
                transfer = page.locator('input[aria-label="Transfer position"]:visible')
                expect(transfer).to_be_enabled()
                page.get_by_role("button", name="Play transfer", exact=True).click()
                expect(page.get_by_text("After transfer", exact=True).filter(visible=True)).to_be_visible(timeout=15000)
                transfer.press("Home")
                expect(transfer).to_have_value("0")
                click("Next step")
                expect(transfer).to_have_count(0)
                click("Reveal transfer")
                expect(transfer).to_be_visible()
                if os.environ.get("OCTK_COURSE_VIDEOS"):
                    click("Watch path video")
                    expect(page.locator("video:visible")).to_have_js_property("videoWidth", 1280, timeout=15000)
                    click("Hide path video")
                visit("CHMB42")
                # Both course tabs have this selector; wait for the new course's options.
                lecture = dropdown("Lecture mechanism")
                expect(lecture.locator("option").filter(has_text="Robinson annulation")).to_have_count(1, timeout=20000)
                lecture.select_option(label="L. 10 · Robinson annulation")
                expect(net).to_be_visible(timeout=15000)
                click("View lecture page")
                with page.expect_file_chooser() as picker:
                    page.get_by_role("button", name=re.compile("Choose PDF")).click(timeout=15000)
                slides = root / "My slides.pdf"
                slide.save(slides, save_all=True, append_images=[slide] * 20)
                picker.value.set_files(slides)
                expect(page.get_by_text("My slides.pdf · PDF page 21", exact=True)).to_be_visible()
                expect(slide_image).to_have_js_property("naturalWidth", 240)
                click("Hide lecture")
                page.get_by_text("Full mechanism", exact=True).filter(visible=True).click()
                expect(page.get_by_text("All 8 arrow steps", exact=False).filter(
                    visible=True).first).to_be_visible(timeout=45000)
                click("Next step")
                expect(page.get_by_text("Step 2 of 8", exact=False).filter(visible=True).first).to_be_visible()
                lecture.select_option(label="L. 2 · Aromatic directing effects")
                expect(net).to_be_visible(timeout=20000)
                page.get_by_text("Full mechanism", exact=True).filter(visible=True).click()
                click("Resonance after")
                comparison = page.get_by_text("Same nuclei, different electron placement", exact=False)
                expect(comparison.filter(visible=True)).to_be_visible(timeout=30000)
                dropdown("Compare").select_option(index=1)
                page.get_by_text("Animate electron pairs", exact=True).filter(visible=True).click()
                expect(page.get_by_text("Gold dots trace pairs", exact=False).filter(visible=True)).to_be_visible()
                click("Next step")
                expect(comparison.filter(visible=True)).to_have_count(0)
                lecture.select_option(label="L. 11 · Side-chain radical bromination")
                expect(net).to_be_visible(timeout=20000)
                page.get_by_text("Full mechanism", exact=True).filter(visible=True).click()
                expect(page.get_by_text("Br radical abstracts H", exact=False).filter(
                    visible=True).first).to_be_visible(timeout=30000)
                lecture.select_option(label="L. 7–8 · Formaldehyde: iminium and cyclic aminal")
                expect(net).to_be_visible(timeout=20000)
                page.get_by_text("Full mechanism", exact=True).filter(visible=True).click()
                paths = dropdown("Replay path")
                expect(paths.locator("option:checked")).to_contain_text("Pyrrolidine", timeout=45000)
                paths.select_option(index=1)
                expect(page.get_by_text("HCHO, mild acid", exact=False).filter(
                    visible=True).first).to_be_visible(timeout=45000)
                lecture.select_option(label="L. 2 · Diazotization and diazonium substitution")
                expect(net.first).to_be_visible(timeout=20000)
                page.get_by_text("Full mechanism", exact=True).filter(visible=True).click()
                expect(page.get_by_text("Acidify nitrite", exact=False).filter(
                    visible=True).first).to_be_visible(timeout=30000)
                lecture.select_option(label="L. 2 · Convert a nitroarene to a phenol")
                expect(net.first).to_be_visible(timeout=20000)
                page.get_by_text("Full mechanism", exact=True).filter(visible=True).click()
                expect(page.get_by_text("Follow the numbered structures", exact=False).filter(
                    visible=True).first).to_be_visible(timeout=20000)
                visit("Retro")
                dropdown("Example level").select_option(label="Challenge")
                dropdown("Example").select_option(label="Converge on ethyl pentanoate")
                click("Load route example")
                expect(dropdown("Reverse search").locator("option:checked")).to_have_text("Compare routes")
                click("Compare routes")
                expect(dropdown("Step").locator("option:checked")).to_have_text(
                    "5 · carboxylate SN2 ester formation with a primary alkyl bromide", timeout=45000)
                dropdown("Route").select_option(index=1)
                expect(dropdown("Step").locator("option:checked")).to_have_text("6 · esterification")
                # The static report has independent disclosure controls.
                page.locator("summary:visible").filter(has_text="Route 2 · 6 steps").click()
                expect(page.locator("details[open] b:visible").filter(
                    has_text="esterification").first).to_be_visible(timeout=45000)
                dropdown("Example level").select_option(label="All examples")
                dropdown("Example").select_option(label="Meet at a primary alcohol")
                click("Load route example")
                if not dropdown("Search order").is_visible():
                    page.get_by_text("Search limits & strategy", exact=True).click()
                dropdown("Search order").select_option(label="learned")
                page.get_by_text("Stop at first exact stock match", exact=True).click()
                expect(dropdown("Route priority")).to_be_disabled()
                click("Compare routes")
                expect(page.locator("details[open] b:visible").filter(
                    has_text="PCC primary alcohol oxidation").first).to_be_visible(timeout=45000)
                dropdown("Search order").select_option(label="hybrid")
                click("Compare routes")
                expect(page.get_by_text("Experimental graph model ranks mapped bond changes.",
                                        exact=False).first).to_be_attached(timeout=45000)
                expect(page.locator("details[open] b:visible").filter(
                    has_text="PCC primary alcohol oxidation").first).to_be_visible(timeout=45000)
                dropdown("Search order").select_option(label="bidirectional")
                click("Compare routes")
                expect(page.get_by_text("Target-cut replay:", exact=False).first
                       ).to_be_attached(timeout=45000)
                expect(page.get_by_text("Input portions", exact=False).first
                       ).to_be_attached(timeout=45000)
                for label, text in (("Target", "COC(C)=C(C)C(C)=O"),
                                    ("In stock · separate with ;",
                                     "CC(=O)CC(C)=O; CI; CC[O-].[Na+]; CI; CC[O-].[Na+]")):
                    field = page.locator(".widget-text:visible").filter(
                        has=page.get_by_text(label, exact=True)).locator("input")
                    field.fill(text)
                    field.press("Tab")
                click("Compare routes")
                expect(page.get_by_text("ketone enolate O-alkylation", exact=False).first
                       ).to_be_attached(timeout=45000)
                click("Replay arrows")
                player = page.frame_locator('iframe[title*="alpha C"]:visible').first
                expect(player.get_by_label("Transfer position")).to_be_enabled(timeout=30000)
                player.get_by_role("button", name="Play transfer").click()
                player.get_by_role("button", name=re.compile(r"^2\.")).click()
                expect(player.locator("canvas")).to_be_visible()
                dropdown("Search order").select_option(label="guided")
                for example, reactions in (
                    ("Prepare both amide partners", ("azide reduction", "ester aminolysis")),
                    ("Trace carbon from labelled CO2", ("Grignard formation", "Grignard addition to CO2")),
                    ("Add to a ketone beside an aldehyde", ("cyclic acetal protection", "Grignard addition",
                                                            "cyclic acetal deprotection")),
                ):
                    dropdown("Example").select_option(label=example)
                    click("Load route example")
                    click("Compare routes")
                    for reaction in reactions:
                        expect(page.locator("details[open] b:visible").filter(
                            has_text=reaction).first).to_be_visible(timeout=45000)
                dropdown("Example").select_option(label="Fuse rings by conjugate addition")
                click("Load route example")
                click("Compare routes")
                expect(page.get_by_text("branches skipped by carbon tracing", exact=False).first
                       ).to_be_visible(timeout=45000)
                expect(page.locator("details[open] b:visible").filter(
                    has_text="fused intramolecular Michael addition").first).to_be_visible(timeout=15000)
                dropdown("Example").select_option(label="Compare ester routes")
                click("Load route example")
                click("Compare routes")
                click("Open in Studio")
                expect(dropdown("Workflow").locator("option:checked")).to_have_text("Synthesis Studio")
                expect(dropdown("Node").locator("option")).to_have_count(3)
                click("Run synthesis")
                expect(page.locator("button.widget-button:visible").filter(
                    has_text="Apply scheme")).to_be_visible(timeout=15000)
                visit("Reactions")
                dropdown("Reagent").select_option(label="HBr")
                expect(page.get_by_text("Compare stereochemistry", exact=True).first).to_be_visible()
                page.locator(".widget-text:visible").filter(has_text="Substrate").locator("input").fill("CC#CCCC")
                page.get_by_text("Compare stereochemistry", exact=True).first.click()
                page.get_by_role("button", name="Predict reaction", exact=True).click(timeout=20000)
                expect(dropdown("Product").locator("option")).to_have_count(4, timeout=15000)
                expect(dropdown("Product").locator("option:checked")).to_contain_text("C6H11Br")
                dropdown("Reagent").select_option(label="Na2CO3")
                click("Load example")
                expect(page.locator(".widget-text:visible").filter(has_text="Substrate").locator("input")
                       ).to_have_value("C[C@H](O)[C@H](Br)CC")
                page.get_by_role("button", name="Predict reaction", exact=True).click(timeout=20000)
                expect(dropdown("Product").locator("option:checked")).to_contain_text("C5H10O")
                page.locator(".widget-text:visible").filter(has_text="Substrate").locator("input").fill("CC(C)O")
                page.locator(".widget-text:visible").filter(has_text="Typed reagent").locator("input").fill(
                    "1. NaH; 2. CH3I")
                page.get_by_role("button", name="Predict reaction", exact=True).click(timeout=20000)
                expect(dropdown("Product").locator("option:checked")).to_contain_text("C4H10O", timeout=15000)
                page.locator(".widget-text:visible").filter(has_text="Substrate").locator("input").fill("CCC1CO1")
                page.locator(".widget-text:visible").filter(has_text="Typed reagent").locator("input").fill(
                    "MeMgBr, ether then mild H3O+")
                page.get_by_role("button", name="Predict reaction", exact=True).click(timeout=20000)
                expect(dropdown("Product").locator("option:checked")).to_contain_text("C5H12O", timeout=15000)
                expect(page.get_by_text("attacks terminal", exact=False).first).to_be_visible(timeout=15000)
                page.locator(".widget-text:visible").filter(has_text="Substrate").locator("input").fill("CCCC=O")
                page.locator(".widget-text:visible").filter(has_text="Typed reagent").locator("input").fill(
                    "EtMgBr in dry ether from 4 °C to room temperature for 20 min followed by water")
                page.get_by_role("button", name="Predict reaction", exact=True).click(timeout=20000)
                expect(dropdown("Product").locator("option:checked")).to_contain_text("C6H14O", timeout=15000)
                thermal = page.locator("details").filter(has_text="Stage 1: 4 °C → room temperature").last
                thermal.locator("summary").click(timeout=15000)
                expect(thermal).to_contain_text("20 min")
                dropdown("Reagent").select_option(label="LiAlH4 (first addition)")
                click("Load example")
                expect(page.locator(".widget-text:visible").filter(has_text="Substrate").locator("input")
                       ).to_have_value("O=C1OCCC1")
                page.get_by_text("Compare stereochemistry", exact=True).first.click()
                page.get_by_role("button", name="Predict reaction", exact=True).click(timeout=20000)
                # Both tetrahedral faces, each paired with its lithium counterion.
                expect(dropdown("Product").locator("option")).to_have_count(4, timeout=15000)
                expect(dropdown("Product").locator("option").filter(has_text="[Li+]")).to_have_count(2)
                expect(page.get_by_text("the carbonyl π pair forms O–Al", exact=False).first).to_be_visible(timeout=15000)
                page.get_by_text("Compare stereochemistry", exact=True).first.click()
                page.locator(".widget-text:visible").filter(has_text="Substrate").locator("input").fill("OCCCC1CO1")
                page.locator(".widget-text:visible").filter(has_text="Typed reagent").locator("input").fill("H+")
                page.get_by_role("button", name="Predict reaction", exact=True).click(timeout=20000)
                expect(dropdown("Product").locator("option")).to_have_count(2, timeout=15000)
                expect(page.get_by_text("as the ring closes", exact=False).first).to_be_visible(timeout=15000)
                for structure, conditions, formula in [
                    ("CC=CC(C)=O", "Luche", "C5H10O"),
                    ("OCCO", "butanal, TsOH", "C6H12O2"),
                    ("C=CC#N", "1,3-butadiene, heat", "C7H9N"),
                    ("NCC(=O)OC", "N-acetyl-L-alanine, DCC, THF", "C8H14N2O4"),
                    ("OCCCC=C", "1. TBSCl, imidazole 2. mCPBA 3. EtMgBr 4. mild H3O+ 5. TBAF", "C7H16O2"),
                ]:
                    page.locator(".widget-text:visible").filter(has_text="Substrate").locator("input").fill(structure)
                    page.locator(".widget-text:visible").filter(has_text="Typed reagent").locator("input").fill(conditions)
                    page.get_by_role("button", name="Predict reaction", exact=True).click(timeout=20000)
                    expect(dropdown("Product").locator("option:checked")).to_contain_text(formula, timeout=15000)
                    if conditions == "Luche":
                        click("Show mechanisms")
                        expect(page.get_by_text("1,2 addition: transfer hydride", exact=False).filter(
                            visible=True).first).to_be_visible(timeout=30000)
                page.locator(".widget-text:visible").filter(has_text="Substrate").locator("input").fill("CCC#CC=CC")
                page.locator(".widget-text:visible").filter(has_text="Typed reagent").locator("input").fill("maleic anhydride")
                page.get_by_role("button", name="Predict reaction", exact=True).click(timeout=20000)
                expect(page.get_by_text("six-membered cyclic allene", exact=False).first).to_be_visible(timeout=15000)
                visit("Open problem")
                page.locator(".widget-textarea:visible").filter(has_text="Problem text").locator("textarea").fill(
                    "Substrate: CCO\nReagent: 1. NaH 2. CH3I")
                page.locator("button.widget-button:visible:not(.octk-nav)").filter(
                    has_text=re.compile(r"^\s*Open problem\s*$")).click()
                expect(page.locator(".widget-text:visible").filter(has_text="Typed reagent").locator("input")
                       ).to_have_value("1. NaH 2. CH3I", timeout=15000)
                page.get_by_role("button", name="Predict reaction", exact=True).click(timeout=20000)
                expect(dropdown("Product").locator("option:checked")).to_contain_text("C3H8O", timeout=15000)
                dropdown("Reagent").select_option(label="LDA then alkyl halide then water")
                click("Load example")
                expect(page.locator(".widget-text:visible").filter(has_text="Partner").locator("input")
                       ).to_have_value("CCBr")
                page.get_by_text("Compare stereochemistry", exact=True).first.click()
                # The navigation shortcut has the same text as the form action.
                page.get_by_role("button", name="Predict reaction", exact=True).click(timeout=20000)
                expect(dropdown("Product").locator("option")).to_have_count(2, timeout=15000)
                dropdown("Reagent").select_option(label="Br2 excess/NaOMe")
                click("Load example")
                expect(page.locator(".widget-text:visible").filter(has_text="Substrate").locator("input")
                       ).to_have_value("CC(C)(C)C(=O)CC")
                page.get_by_role("button", name="Predict reaction", exact=True).click(timeout=20000)
                expect(dropdown("Product").locator("option:checked")).to_contain_text("C7H12Br2O")
                expect(page.get_by_text("Ordered steps", exact=True)).to_be_visible(timeout=15000)
                dropdown("Reagent").select_option(label="NaOEt then H3O+")
                click("Load example")
                expect(page.locator(".widget-text:visible").filter(has_text="Substrate").locator("input")
                       ).to_have_value("CCOC(C)=O")
                page.get_by_role("button", name="Predict reaction", exact=True).click(timeout=20000)
                expect(dropdown("Product").locator("option:checked")).to_contain_text("CCOC(=O)CC(C)=O")
                expect(page.get_by_text("Deprotonated condensation product", exact=False).first
                       ).to_be_visible(timeout=15000)
                dropdown("Reagent").select_option(label="NaBH4 (excess)")
                click("Load example")
                expect(page.locator(".widget-text:visible").filter(has_text="Substrate").locator("input")
                       ).to_have_value("CC(=O)CCC=O")
                page.get_by_role("button", name="Predict reaction", exact=True).click(timeout=20000)
                expect(page.get_by_text("Carbonyl comparison · input indices", exact=True)
                       ).to_be_visible(timeout=15000)
                click("Explain selected path")
                expect(page.locator("li:visible").filter(has_text="Path 1, step 4: Protonate")
                       .filter(has_text="Independent electron count: pass").last).to_be_visible(timeout=30000)
                click("Next step")
                expect(page.get_by_text("Step 2 of 4", exact=False).filter(visible=True).first
                       ).to_be_visible(timeout=15000)
                click("Previous step")
                expect(page.get_by_text("Step 1 of 4", exact=False).filter(visible=True).first
                       ).to_be_visible(timeout=15000)
                click("Export CDXML")
                link = page.locator('a[download="mechanism-path-1.cdxml"]:visible')
                expect(link).to_have_attribute("href", re.compile("^data:chemical/x-cdxml;base64,"), timeout=15000)
                with page.expect_download(timeout=15000) as started:
                    link.click()
                from xml.etree import ElementTree

                document = ElementTree.parse(started.value.path())
                assert len(document.findall(".//scheme/step")) == 4
                assert document.findall(".//curve") and document.findall(".//n")
                click("Load example")
                expect(link).to_have_count(0, timeout=15000)
                overrides = {"NaOH": "OCC(CCl)CBr", "RLi": "ClCCCC1CO1",
                             "MeOH/H+": "C=CC(C)CC",
                             "intramolecular aldol addition": "CC(=O)CCC1(C)C(=O)CCCC1=O",
                             "NaNH2": "CC[C@@H](Br)[C@H](C)C(C)=O"}
                # Adjacent examples must have distinct initial values. Otherwise
                # to_have_value can pass before the kernel handles Load example.
                for label, example, step in [
                    ("nitrone [3+2]", "C=[N+](C)[O-]", "Concerted [3+2]"),
                    ("thermal cyclohexadiene opening", "C[C@H]1C=CC=C[C@H]1C", "disrotatory electrocyclic opening"),
                    ("thermal pentadienyl cation closure", "C/C=C/[CH+]/C=C/C", "conrotatory electrocyclic closure"),
                    ("cyclic imine (catalytic acid)", "NCCCC=O", "cyclic carbinolamine"),
                    ("mCPBA then aqueous hydroxide", "C1=CCCCC1", "Hydroxide opens the epoxide from behind"),
                    ("H2SO4 (site-selective dehydration)", "CC(O)C1CCC1", "expanding the ring"),
                    ("DMSO/heat", "CCC(Br)(c1ccccc1)c1ccccc1", "Solvent removes a beta proton"),
                    ("tetrahydridoaluminate", "C[NH+]=C1CCCC1", "the C=N pi pair returns to nitrogen"),
                    ("ethynyl anion", "C[O+](C)C", "the C–O pair leaves with the ether"),
                    ("NBS/hv", "C=CC", "Br radical abstracts H"),
                    ("Br2/hv", "CCC(C)CC", "Br radical abstracts H"),
                    ("H2SO4 (catalytic dehydration)", "CCC(O)C(C)C", "Hydronium protonates the alcohol"),
                    ("HgSO4/H2SO4/H2O", "CCC#C", "Hydronium protonolyzes"),
                    ("hydroxide (first addition)", "CCOC(C)=O", "the C=O pi pair moves to oxygen"),
                    ("H3O+ (first protonation)", "CCOC(C)=O", "Hydronium protonates the carbonyl oxygen"),
                    ("aluminate collapse", "[Li+].CCCC(N)O[AlH3-]", "Nitrogen forms C=N"),
                    ("alkyl metal then aqueous workup", "CC1(C)CO1", "Open the epoxide at CH2"),
                    ("aqueous HCl, heat (amide)", "CCC(N)=O", "Acid traps the released amine"),
                    ("Excess H2O, catalytic H+", "C12(OCCO1)CC=CCC2", "Hydronium protonates a ketal oxygen"),
                    ("LDA (1 equiv)", "CCOC(=O)CCc1ccccc1", "Diisopropylamide takes the alpha H"),
                    ("drawn ylide olefination", "CCC=O", "oxaphosphetane"),
                    ("primary alcohol/H+", "CCC(=O)O", "Protonate the carbonyl oxygen"),
                    ("imidic acid tautomerization", "CC(O)=NC", "Hydronium protonates imidic nitrogen"),
                    ("enol tautomerization", "CC(O)=CC", "regenerates hydronium"),
                    ("enol protonation (first step)", "CC=CO", "protonate carbon as oxygen forms"),
                    ("carbocation rearrangement", "C[CH+]C(C)C", "hydride shift from"),
                    ("MeOH/H+", "CCC(=O)O", "Alcohol captures the cation"),
                    ("acetylide then aqueous workup", "CC=O", "Anionic carbon attacks"),
                    ("HCN", "CC(C)=O", "Anionic carbon attacks"),
                    ("AlCl3", "O=C(Cl)CCc1ccccc1", "A ring pi pair closes onto acylium"),
                    ("bromide ion", "CC[OH+]P(Br)Br", "the C–O pair returns to oxygen"),
                    ("NaOMe/MeOH then neutralize", "CC1C=CC=C1", "Methoxide removes the bis-allylic H"),
                    ("MeOH/heat", "ClC1CCCCO1", "Ring oxygen stabilizes departure"),
                    ("NaI/acetone/heat", "CCCl", "Backside attack displaces halide"),
                    ("H2O/heat", "CCC(Br)C", "Water traps the cation"),
                    ("self-aldol addition", "CCC=O", "Water protonates the alkoxide"),
                    ("NaOH/H2O (excess)", "CCOC(C)=O", "Collapse restores C=O"),
                    ("EtOH/H+", "CCC(=O)O", "Return the carbonyl proton to water"),
                    ("KH", "COC(=O)CC(=O)OC", "Hydride removes H"),
                    ("self-aldol condensation", "CCC=O", "Form the conjugated double bond"),
                    ("KF", "C=CC(CC)(CC)OC(C)=O", "Remote fluoride attack"),
                    ("intramolecular aldol condensation", "CC(=O)CCCC(C)=O", "Expel hydroxide"),
                    ("HOAc", "CC(C)(Br)CC", "Trap the cation with acetic acid"),
                    ("intramolecular aldol addition", "CC(=O)CCCC(C)=O", "Close the ring by attack"),
                    ("DCl", "C=CC=C", "Transfer D to the diene end"),
                    ("AgNO3", "C=CCC(Br)C=C", "Remove a beta H to extend conjugation"),
                    ("NaNH2", "CCC#C", "Concerted anti elimination"),
                    ("NaOH", "CC(Br)CC", "Alkoxide attacks"),
                    ("RLi", "CC=O", "Open the epoxide at"),
                    ("Gilman then H3O+", "CC(=O)C=C", "Formal carbon transfer to beta carbon"),
                    ("2 RLi then aqueous workup (lactone)", "O=C1OCCC1", "Add the second RLi to the ketone"),
                    ("aza-Michael", "O=C1C=CCCC1", "A second amine shuttles a proton"),
                ]:
                    dropdown("Reagent").select_option(label=label)
                    click("Load example")
                    substrate = page.locator(".widget-text:visible").filter(has_text="Substrate").locator("input")
                    expect(substrate).to_have_value(example, timeout=15000)
                    if label in overrides:
                        substrate.fill(overrides[label])
                        substrate.press("Tab")
                    page.get_by_role("button", name="Predict reaction", exact=True).click(timeout=20000)
                    expect(dropdown("Product").locator("option:checked")).to_contain_text("1 ·", timeout=20000)
                    if label == "NaOH":
                        expect(page.get_by_text("Preferred within ring closure only:", exact=True)
                               ).to_be_visible(timeout=15000)
                    if label == "AgNO3":
                        expect(page.get_by_text("Separate thermal possibilities · heating not specified", exact=True)
                               ).to_be_visible(timeout=15000)
                    click("Explain selected path")
                    expect(page.locator("li:visible").filter(has_text=step)
                           .filter(has_text="Independent electron count: pass").last).to_be_visible(timeout=30000)
                for reagent, example, expected in [
                    ("H2/RhCl(PPh3)3", "C=CCC(C)=CC", "homogeneous hydrogenation"),
                    ("Zn/AcOH", "CC(=O)CBr", "reductive debromination"),
                    ("BH3.SMe2/catalytic (S)-2-methyl-CBS", "CC(=O)c1ccccc1", "C[C@@H](O)c1ccccc1"),
                    ("H2/Pd-C", "CC=C", "Cbz hydrogenolysis"),
                ]:
                    dropdown("Reagent").select_option(label=reagent)
                    click("Load example")
                    expect(substrate).to_have_value(example, timeout=15000)
                    if reagent == "H2/Pd-C":
                        substrate.fill("C=CCNC(=O)OCc1ccccc1")
                        substrate.press("Tab")
                    page.get_by_role("button", name="Predict reaction", exact=True).click(timeout=20000)
                    expect(dropdown("Product").locator("option:checked")).to_contain_text(expected, timeout=20000)
                    expect(page.get_by_text("Net reaction balance: pass", exact=True)).to_be_visible(timeout=15000)
                dropdown("Reagent").select_option(label="Ag2CO3 on Celite")
                click("Load example")
                expect(substrate).to_have_value("OCCC(=C)CO", timeout=15000)
                page.get_by_role("button", name="Predict reaction", exact=True).click(timeout=20000)
                expect(dropdown("Product").locator("option:checked")).to_contain_text("C=C1CCOC1=O", timeout=20000)
                expect(page.locator("li:visible").filter(has_text="Cyclic hemiacetal: C=C1CCOC1O").last
                       ).to_be_visible(timeout=15000)
                dropdown("Product").select_option(index=1)
                expect(page.locator("li:visible").filter(has_text="Cyclic hemiacetal: C=C1COC(O)C1").last
                       ).to_be_visible(timeout=15000)
                page.get_by_text("Mechanism editor", exact=True).first.click(timeout=15000)
                arrows = page.locator(".octk-arrow-editor:visible")
                for site in ("3", "1", "1-2", "2"):
                    arrows.locator(f'[data-site="{site}"]').click(timeout=15000)
                expect(arrows.locator("path.octk-flow")).to_have_count(2)
                click("Check step")
                expect(arrows).to_contain_text("Path complete")
                answer = arrows.locator(".widget-text").filter(has_text="Product").locator("input")
                answer.fill("CCO")
                answer.press("Tab")
                click("Compare product")
                expect(arrows).to_contain_text("Exact product match: CCO")
                dropdown("Practice").select_option(label="CHMB42")
                dropdown("Lecture").select_option(label="11")
                dropdown("Lesson").select_option(label="68–69 · Side-chain radical bromination")
                expect(arrows).to_contain_text("Fishhooks")
                click("Hint")
                expect(arrows).to_contain_text("Br radical abstracts H")
                for site in ("8", "8-11", "1-11", "8-11", "1-11", "1"):
                    arrows.locator(f'[data-site="{site}"]').tap()
                expect(arrows.locator("path.octk-flow")).to_have_count(3)
                click("Check mechanism")
                expect(arrows).to_contain_text("Step 2: Missing")
                dropdown("Edit step").select_option(label="2")
                entry = arrows.locator(".widget-text:visible").filter(has_text="Arrows").locator("input")
                expect(entry).to_have_value("")
                entry.fill("1>1-9;9-10>1-9;9-10>10")
                entry.press("Tab")
                click("Check mechanism")
                expect(arrows).to_contain_text("2/2 steps correct")
                click("Show solution")
                expect(arrows).to_contain_text("Step 2 of 2", timeout=20000)
                click("Hide solution")
                dropdown("Practice").select_option(label="Custom")
                expect(entry).to_have_value("")
                visit("Validation")
                click("Run validation")
                expect(page.get_by_text("Complete", exact=True).filter(visible=True).first).to_be_visible(timeout=30000)
                visit("Synthesis")
                page.get_by_text("Sequences", exact=True).filter(visible=True).first.click()
                click("Run sequence")
                expect(page.locator("code:visible").filter(has_text="CC(C)[O-]")).to_be_visible(timeout=15000)
                expect(dropdown("Inspect branch").locator("option:checked")).to_contain_text("CC(C)O")
                expect(page.get_by_text("competing primary alcohol", exact=False).filter(
                    visible=True)).to_have_count(0)
                dropdown("Sequence example").select_option(label="Invert an alcohol via acetate")
                click("Load sequence")
                expect(page.locator(".widget-text:visible").filter(has_text="Starting SMILES").locator("input")
                       ).to_have_value("C[C@H](O)CCC", timeout=15000)
                click("Run sequence")
                expect(dropdown("Inspect branch").locator("option:checked")).to_contain_text("CCC[C@@H](C)O")
                expect(page.locator("code:visible").filter(has_text="OC(C)=O").first).to_be_visible(timeout=15000)
                dropdown("Sequence example").select_option(label="Compare both carbonyl faces")
                click("Load sequence")
                click("Run sequence")
                expect(dropdown("Inspect branch").locator("option")).to_have_count(2)
                dropdown("Sequence example").select_option(label="Protect OH and extend an alkene")
                click("Load sequence")
                expect(page.locator(".widget-text:visible").filter(has_text="Starting SMILES").locator("input")
                       ).to_have_value("C[C@H](O)CCC=C", timeout=15000)
                click("Run sequence")
                expect(page.get_by_text("Step 4 · TBAF · net", exact=True).filter(visible=True).first
                       ).to_be_visible(timeout=20000)
                branches = dropdown("Inspect branch")
                expect(branches.locator("option")).to_have_count(2)
                labels = branches.locator("option").all_text_contents()
                products = [label.rsplit("·", 1)[-1].strip() for label in labels]
                assert set(products) == {"CC[C@H](O)CC[C@H](C)O", "CC[C@@H](O)CC[C@H](C)O"}, repr(labels)
                for i, product in enumerate(products):
                    branches.select_option(index=i)
                    # The protected intermediate can start with the full diol SMILES.
                    exact_product = re.compile(rf"^{re.escape(product)}$")
                    expect(page.locator("code:visible").filter(has_text=exact_product)).to_be_visible(timeout=15000)
                dropdown("Sequence example").select_option(label="Ester → isolated acid → amide")
                click("Load sequence")
                expect(page.locator(".widget-text:visible").filter(has_text="Isolate SMILES").locator("input")
                       ).to_have_value("CCCC(=O)O", timeout=15000)
                click("Run sequence")
                expect(dropdown("Inspect branch").locator("option:checked")).to_contain_text("CCCC(=O)NC")
                expect(page.get_by_text("Step 2 · Isolate and dry · isolation", exact=True).filter(visible=True).first
                       ).to_be_visible(timeout=15000)
                visit("Blind Test Studio")
                click("Lock prediction")
                expect(page.locator('a[download="prediction.json"]:visible')).to_be_visible(timeout=15000)
                page.locator(".widget-textarea:visible").filter(has_text="Expected groups").locator("textarea").fill("CCO")
                click("Compare with key")
                click("Build assessment PDF")
                expect(page.locator('a[download="assessment.pdf"]:visible')).to_have_attribute(
                    "href", re.compile("^data:application/pdf;base64,JVBER"), timeout=15000)
                click("New question")
                expect(page.locator('a[download="assessments.json"]:visible')).to_be_visible()
                visit("Spectra")
                dropdown("Investigation").select_option(label="EI · distinguish alcohol isomers")
                click("Compare structures")
                page.get_by_text("leaders: CCCO", exact=False).first.wait_for(timeout=20000)
                visit("Exams")
                dropdown("Mode").select_option(label="Adaptive tutor")
                click("Start session")
                click("Hint")
                click("Hint")
                page.get_by_text("Next step:", exact=False).filter(visible=True).first.wait_for(timeout=10000)
                click("Finish session")
                for tab, analysis in (("Quantum", "Hückel diagram"), ("Stereo", "Fischer projection")):
                    page.locator("button.octk-nav").filter(has_text=tab).click()
                    chooser = page.locator(".widget-dropdown select:visible").filter(
                        has=page.locator("option").filter(has_text=analysis))
                    chooser.select_option(label=analysis, timeout=15000)
                    page.locator("button.widget-button:visible").filter(
                        has_text=re.compile(r"^\s*Run\s*$")).first.click(timeout=15000)
                    plot = page.locator('.widget-output:visible img[src^="data:image/png"]:visible').first
                    expect(plot).to_be_visible(timeout=15000)
                    assert plot.evaluate("async img => {await img.decode(); return img.naturalWidth > 200}"), analysis
                page.get_by_text("Stereo studio", exact=True).first.click()
                click("Update stereo")
                page.get_by_text("180° · anti", exact=False).first.wait_for(timeout=15000)
                dropdown("Exercise").select_option(label="Haworth and chair")
                page.get_by_text("beta", exact=True).filter(visible=True).first.click()
                page.get_by_text("C1: up equatorial", exact=False).first.wait_for(timeout=15000)
                dropdown("Sugar").select_option(label="D-fructose")
                page.get_by_text("Anomeric C2: OH up", exact=False).first.wait_for(timeout=15000)
                expect(page.locator('.widget-output:visible img[src^="data:image/png"]:visible').first
                       ).to_be_visible(timeout=15000)
                page.get_by_text("alpha", exact=True).filter(visible=True).first.click()
                page.get_by_text("Anomeric C2: OH down", exact=False).first.wait_for(timeout=15000)
                dropdown("Sugar").select_option(label="D-ribose")
                page.get_by_text("C4 oxygen closes the furanose", exact=False).first.wait_for(timeout=15000)
                dropdown("Sugar").select_option(label="dihydroxyacetone")
                page.get_by_text("Achiral: no D/L series", exact=False).first.wait_for(timeout=15000)
                dropdown("Exercise").select_option(label="Disaccharides")
                click("Update stereo")
                page.get_by_text("Nonreducing: both anomeric", exact=False).first.wait_for(timeout=15000)
                dropdown("Sugar").select_option(label="Lactose")
                page.get_by_text("Reducing: glucose C1 is free", exact=False).first.wait_for(timeout=15000)
                page.get_by_text("Fischer", exact=True).filter(visible=True).first.click()
                dropdown("Sugar").select_option(label="Trehalose")
                page.get_by_text("Showing separate sugars after hydrolysis", exact=False).first.wait_for(timeout=15000)
                expect(page.locator('.widget-output:visible img[src^="data:image/png"]:visible').first
                       ).to_be_visible(timeout=15000)
                for exercise, marker in (("Meso recognition", "Meso. Mirror matches"),
                                         ("Newman accessibility", "Sampled minimum within"),
                                         ("Carbonyl faces", "Diastereotopic faces")):
                    dropdown("Exercise").select_option(label=exercise)
                    click("Update stereo")
                    page.get_by_text(marker, exact=False).filter(visible=True).first.wait_for(timeout=15000)
                visit("Index")
                dropdown("Function").select_option(label="carbohydrate")
                dropdown("Sugar").select_option(label="Lactose")
                expect(dropdown("ring")).to_be_disabled()
                click("Run tool")
                expect(page.locator('.widget-output:visible img[src^="data:image/png"]:visible').first
                       ).to_be_visible(timeout=15000)
                visit("Elucidation")
                click("Compare candidates")
                expect(dropdown("Inspect candidate").locator("option:checked")).to_have_text("CCOC(C)=O")
                dropdown("Inspect candidate").select_option(label="CCC(=O)OC")
                page.get_by_text("ester methoxy", exact=False).filter(visible=True).first.wait_for(timeout=15000)
                dropdown("Elucidation example").select_option(label="Same formula and mass")
                click("Load evidence")
                click("Compare candidates")
                page.get_by_text("Comparison: tie", exact=False).first.wait_for(timeout=15000)
                dropdown("Elucidation example").select_option(label="Generate from symmetry")
                click("Load evidence")
                click("Compare candidates")
                expect(dropdown("Inspect candidate").locator("option:checked")).to_have_text("CC(C)=O")
                visit("Reasoning")
                click("Map electrons")
                page.get_by_text("Gasteiger estimates", exact=False).first.wait_for(timeout=15000)
                click("Discover paths")
                page.get_by_text("2 checked paths", exact=False).first.wait_for(timeout=15000)
                for example, product in (("Ester hydrolysis with labelled hydroxide", "CC(=O)[18O-].CCO.[Na+]"),
                                         ("Ester aminolysis", "CCO.CNC(=O)c1ccccc1")):
                    dropdown("Reasoning example").select_option(label=example)
                    click("Load mixture")
                    click("Discover paths")
                    dropdown("Inspect path").select_option(label=product)
                    page.get_by_text("carbonyl reformation", exact=True).first.wait_for(timeout=15000)
                click("Compare energies")
                page.get_by_text("initial rate constants", exact=False).first.wait_for(timeout=15000)
                dropdown("Screen solvent").select_option(label="DMF")
                click("Compare ligands")
                page.get_by_text("Suzuki ligand comparison", exact=False).first.wait_for(timeout=15000)
                page.get_by_text("CataCXium A", exact=True).first.wait_for(timeout=15000)
                visit("Approach")
                click("Analyze approach")
                page.get_by_text("ETKDGv3 seed 42", exact=False).first.wait_for(timeout=30000)
                browser.close()
                print("JupyterLab: canvas loaded, drawing named and transferred to Named template; "
                      "ethanal predicted and cleared on edit; Studio examples, replay, PDF, gap filling, "
                      "drawing transfer and Freeform editing verified; route suggestions, Retro transfer, mechanism editor, EI, tutor, "
                      "stereo studio, protected alkenol branches, mechanism playback, CDXML download, "
                      "self-aldol, Hückel and Fischer plots verified.")
        finally:
            if info and server.poll() is None:
                try:
                    with urlopen(Request(info["url"] + "api/shutdown", method="POST",
                                         headers={"Authorization": "token " + token}), timeout=5):
                        pass
                except OSError:
                    server.terminate()
            else:
                server.terminate()
            try:
                server.wait(timeout=15)
            except subprocess.TimeoutExpired:
                server.kill()


if __name__ == "__main__":
    with TemporaryDirectory() as folder:
        check(Path(folder))
