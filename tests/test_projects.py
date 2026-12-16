from base64 import b64decode
import datetime
import json

import pytest

from organic_chemistry_toolkit._project import _project_panel
from organic_chemistry_toolkit import structure_name


def test_project_roundtrip_and_bad_import_is_atomic():
    w = pytest.importorskip("ipywidgets")
    active = w.Text(value="C/C=C/C")
    saved = w.Dropdown(options=["C[C@H](O)CC", "C[C@@H](O)CC"])
    project = _project_panel(w, active, saved, lambda s: setattr(active, "value", s))
    _, notes, actions, link, status = project.children[0].children
    save, upload = actions.children
    notes.value = "Compare both faces · Δ"
    save.click()
    raw = b64decode(link.value.split("base64,")[1].split('"')[0])
    active.value = "CCO"
    saved.options = ["CCO"]
    notes.value = ""
    assert not link.value

    def send(content):
        upload.value = (dict(name="test.json", content=memoryview(content), type="application/json",
                             size=len(content), last_modified=datetime.datetime.now(datetime.timezone.utc)),)

    send(json.dumps({**json.loads(raw), "structures": ["C", "*"]}).encode())
    assert "Cannot open" in status.value
    assert active.value == "CCO" and saved.options == ("CCO",) and not notes.value
    send(raw)
    assert active.value == "C/C=C/C" and "Δ" in notes.value
    assert {structure_name(s)["name"] for s in saved.options} == {"ethanol", "(2R)-butan-2-ol", "(2S)-butan-2-ol"}


def test_aromatic_positions_and_branched_names():
    for i, s in enumerate(("Oc1ccccc1Br", "Oc1cccc(Br)c1", "Oc1ccc(Br)cc1"), 2):
        assert structure_name(s)["name"] == f"{i}-bromophenol"
    assert structure_name("CCC(C)C")["name"] == "2-methylbutane"
    assert structure_name("CCCOC")["name"] == "1-methoxypropane"
