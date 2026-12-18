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


def check(root):
    token = secrets.token_hex(24)
    runtime = root / "runtime"
    runtime.mkdir()
    notebook = nbformat.v4.new_notebook(cells=[nbformat.v4.new_code_cell(
        "import organic_chemistry_toolkit as kit\n"
        "ui = kit.dashboard('Workspace')\nui"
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
            deadline = monotonic() + 60
            while not (info := next(list_running_servers(runtime_dir=str(runtime)), None)):
                if server.poll() is not None or monotonic() > deadline:
                    raise RuntimeError("JupyterLab did not start.")
                sleep(.25)
            with sync_playwright() as pw:
                browser = pw.chromium.launch(channel=os.environ.get("OCTK_BROWSER_CHANNEL"))
                page = browser.new_page(viewport={"width": 1500, "height": 1100})
                page.set_default_timeout(60000)
                page.goto(info["url"] + "lab/tree/release.ipynb?token=" + token)
                page.get_by_text("Python 3 (ipykernel) | Idle", exact=True).first.wait_for()
                cell = page.locator(".jp-Notebook .jp-CodeCell .cm-content").first
                cell.click()
                page.keyboard.press("Shift+Enter")
                frame = page.frame_locator('iframe[title="Draw a molecule"]')
                try:
                    frame.get_by_text("Edit the molecule, then choose Use drawing.", exact=True).wait_for(timeout=30000)
                except Exception:
                    print(page.locator("body").inner_text()[-1800:].replace(token, "[redacted]"))
                    print("Frames:", len(page.frames))
                    raise
                frame.locator("#structure").fill("CCO")
                frame.locator("#load").click()
                # Wait for the actual structure to change, not just the text box.
                expect(frame.locator("#editor svg text").filter(has_text="O").first).to_be_visible(timeout=15000)
                frame.locator("#use").click()
                frame.get_by_text("SMILES updated.", exact=True).wait_for()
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
                node = page.locator(".widget-text:visible").filter(
                    has=page.get_by_text("M2", exact=True)).locator("input")
                expect(node).to_have_value("CCO")
                click("Draw M2")
                sketch = page.frame_locator('iframe[title="Draw a molecule"]:visible').last
                expect(sketch.locator("#editor svg text").filter(has_text="O").first).to_be_visible(timeout=20000)
                sketch.locator("#structure").fill("CCCO")
                sketch.locator("#load").click()
                sketch.locator("#use").click()
                expect(node).to_have_value("CCCO", timeout=15000)
                page.get_by_text("Freeform", exact=True).filter(visible=True).first.click()
                dropdown("Node").select_option(label="M2")
                structure = page.locator(".widget-text:visible").filter(
                    has=page.get_by_text("Structure", exact=True)).locator("input")
                expect(structure).to_have_value("CCCO", timeout=15000)
                page.get_by_text("Linear", exact=True).filter(visible=True).first.click()
                expect(node).to_have_value("CCCO")
                dropdown("Example collection").select_option(label="CHMB41")
                dropdown("Studio example").select_option(label="Ch 7 · Assemble Z-pent-2-ene")
                click("Run example")
                click("Apply scheme")
                expect(node).to_have_value("CC#CCC", timeout=15000)
                dropdown("Example collection").select_option(label="CHMB42")
                dropdown("Studio example").select_option(label="L11 · Build a primary amine")
                click("Run example")
                click("Apply scheme")
                expect(node).to_have_value("CCC#N", timeout=15000)
                dropdown("Example collection").select_option(label="General")
                dropdown("Studio example").select_option(label="Advanced · E/Z fork")
                click("Run example")
                click("Apply scheme")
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
                visit("Retro")
                dropdown("Reverse search").select_option(label="Compare routes")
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
                dropdown("Reagent").select_option(label="LDA then alkyl halide then water")
                click("Load example")
                expect(page.locator(".widget-text:visible").filter(has_text="Partner").locator("input")
                       ).to_have_value("CCBr")
                page.get_by_text("Compare ketone faces", exact=True).first.click()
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
                overrides = {"NaOH": "OCC(CCl)CBr", "RLi": "ClCCCC1CO1",
                             "intramolecular aldol addition": "CC(=O)CCC1(C)C(=O)CCCC1=O",
                             "NaNH2": "CC[C@@H](Br)[C@H](C)C(C)=O"}
                # Adjacent examples must have distinct initial values. Otherwise
                # to_have_value can pass before the kernel handles Load example.
                for label, example, step in [
                    ("KH", "COC(=O)CC(=O)OC", "Hydride removes H"),
                    ("KF", "C=CC(CC)(CC)OC(C)=O", "Remote fluoride attack"),
                    ("intramolecular aldol condensation", "CC(=O)CCCC(C)=O", "Expel hydroxide"),
                    ("HOAc", "CC(C)(Br)CC", "Trap the cation with acetic acid"),
                    ("intramolecular aldol addition", "CC(=O)CCCC(C)=O", "Close the ring by attack"),
                    ("DCl", "C=CC=C", "Transfer D to the diene end"),
                    ("AgNO3", "C=CCC(Br)C=C", "Remove a beta H to extend conjugation"),
                    ("NaNH2", "CCC#C", "Concerted anti elimination"),
                    ("NaOH", "CC(Br)CC", "Alkoxide attacks"),
                    ("RLi", "CC=O", "Open the epoxide at"),
                    ("Gilman then H3O+", "CC(=O)C=C", "Formal alkyl transfer to beta carbon"),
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
                visit("Validation")
                click("Run validation")
                expect(page.get_by_text("Complete", exact=True).filter(visible=True).first).to_be_visible(timeout=30000)
                visit("Synthesis")
                page.get_by_text("Sequences", exact=True).filter(visible=True).first.click()
                click("Run sequence")
                expect(page.locator("code:visible").filter(has_text="CC(C)[O-]")).to_be_visible(timeout=15000)
                expect(dropdown("Inspect branch").locator("option:checked")).to_contain_text("CC(C)O")
                dropdown("Sequence example").select_option(label="Compare both carbonyl faces")
                click("Load sequence")
                click("Run sequence")
                expect(dropdown("Inspect branch").locator("option")).to_have_count(2)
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
                for exercise, marker in (("Meso recognition", "Meso. Mirror matches"),
                                         ("Newman accessibility", "Sampled minimum within"),
                                         ("Carbonyl faces", "Diastereotopic faces")):
                    dropdown("Exercise").select_option(label=exercise)
                    click("Update stereo")
                    page.get_by_text(marker, exact=False).filter(visible=True).first.wait_for(timeout=15000)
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
                      "drawing transfer and layout changes verified; route suggestions, Retro transfer, mechanism editor, EI, tutor, "
                      "stereo studio, Hückel and Fischer plots verified.")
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
