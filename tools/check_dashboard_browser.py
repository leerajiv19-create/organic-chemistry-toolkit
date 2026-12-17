"""Run the installed widget and its local Ketcher iframe in a real JupyterLab."""
import os
from pathlib import Path
import secrets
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
    with subprocess.Popen([sys.executable, "-m", "jupyterlab", "--no-browser", "--ServerApp.ip=127.0.0.1",
                           "--ServerApp.log_level=ERROR"], cwd=root, env=env) as server:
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

                dropdown("Send to").select_option(label="Synthesis · Starting material")
                page.locator("button.widget-button").filter(has_text="Send structure").click()
                start = page.locator(".widget-text:visible").filter(has_text="Starting material").locator("input")
                expect(start).to_have_value("CCO", timeout=15000)
                dropdown("Reaction").select_option(label="primary alcohol to aldehyde")
                page.locator("button.widget-button:visible").filter(has_text="Run synthesis").click()
                product = dropdown("Product or intermediate")
                expect(product.locator("option:checked")).to_have_text("CC=O", timeout=15000)
                start.fill("CCCO")
                start.press("Tab")
                expect(product).to_have_count(0, timeout=15000)
                browser.close()
                print("JupyterLab: canvas loaded, drawing named and transferred to Synthesis; "
                      "ethanal predicted and cleared on edit.")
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
