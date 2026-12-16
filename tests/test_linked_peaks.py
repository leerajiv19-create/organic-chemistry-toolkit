"""Exercise both notebook click messages and keyboard/manual selection."""

from base64 import b64decode
from xml.etree import ElementTree as ET

import pandas as pd
import pytest
from rdkit import Chem

from organic_chemistry_toolkit._linked_peaks import _linked_peaks
from organic_chemistry_toolkit._overlay import _positions


pytest.importorskip("anywidget")


def _highlights(view):
    molecule, plot = [ET.fromstring(b64decode(data)) for data in view.children[1].pictures]
    circles = molecule.findall(".//{*}circle")
    sticks = plot.findall(".//{*}path[@stroke='#b51b69']")
    return len(circles), len(sticks)


def test_equivalent_carbons_and_snapshot():
    mol = Chem.MolFromSmiles("CC(C)O")
    view = _linked_peaks(mol, _positions(mol, "13C"), "13C")
    _, diagram, control, _ = view.children
    original = view._report_html()
    targets = diagram.panels[1]["targets"]
    assert targets[0][2] < targets[1][2]  # downfield on the left
    diagram._handle_custom_msg({"pick": targets[1][0]}, [])
    assert _highlights(view) == (2, 1)
    assert "Selected: Row 2" in view._report_html()
    assert diagram.pictures[0] in view._report_html()
    control.value = "atom:2"
    assert _highlights(view) == (2, 1)
    control.value = "clear"
    assert view._report_html() == original


def test_shared_line_does_not_collapse_split_rows_or_force_transitive_links():
    mol = Chem.MolFromSmiles("CC[C@H](O)C")
    # Synthetic collisions, including a shift shared by just one member of a CH2 pair.
    frame = pd.DataFrame({"atoms": [(1,), (1,), (0,), (3,)],
                          "position": [1.8, 1.2, 1.2, None],
                          "environment": ["CH₂", "CH₂", "alkyl", "<script>bad()</script>"]},
                         index=[5, 7, 8, 9])
    view = _linked_peaks(mol, frame, "1H")
    _, diagram, control, _ = view.children
    assert len(diagram.panels[1]["targets"]) == 2
    diagram._handle_custom_msg({"pick": "atom:1"}, [])
    assert _highlights(view) == (1, 2)
    diagram._handle_custom_msg({"pick": "line:1"}, [])
    assert _highlights(view) == (2, 1)
    assert "Selected: Row 1" not in view._report_html()
    control.value = "row:1"
    assert _highlights(view) == (1, 1)
    control.value = "atom:3"
    assert _highlights(view) == (1, 0)
    saved = view._report_html()
    assert "Selected: Row 4 · unplaced" in saved
    assert "<script>" not in saved and "&lt;script&gt;" in saved
    for invalid in ("row:99", ["atom:1"], None):
        diagram._handle_custom_msg({"pick": invalid}, [])
        assert view._report_html() == saved


def test_no_fabricated_sticks_for_empty_or_unplaced_frame():
    mol = Chem.MolFromSmiles("C")
    frame = _positions(mol, "1H")
    frame["position"] = pd.NA
    view = _linked_peaks(mol, frame, "1H")
    assert not view.children[1].panels[1]["targets"]
    view.children[2].value = "row:0"
    assert _highlights(view) == (1, 0)
    assert "No predicted signals" in _linked_peaks(mol, frame.iloc[:0], "1H")._report_html()
