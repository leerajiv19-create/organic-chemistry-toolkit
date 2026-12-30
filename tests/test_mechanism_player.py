from base64 import b64decode
from xml.etree import ElementTree as ET

import ipywidgets as w
import numpy as np
import pytest

from organic_chemistry_toolkit import generate_mechanism
from organic_chemistry_toolkit._mechanism_player import _changes, _player
from organic_chemistry_toolkit.mechanisms import _clear_arc


def test_playback_proton_shuttle_and_editable_export():
    flow = generate_mechanism("CC(=O)[18OH]", "EtOH, H+, heat", show=False)
    view = _player(w, flow, 1)
    controls, nav, caption, panels, animation, ledger = view.children
    back, play, forward, slider = nav.children
    assert back.disabled and slider.max == 6 and "moves from atom" in ledger.value
    start = bytes(panels.children[0].value)
    assert start.startswith(b"\x89PNG")
    forward.click()
    assert "Step 2 of 6" in caption.value and play.value == 2
    assert start != bytes(panels.children[0].value)
    play.value = 6
    assert forward.disabled and slider.value == 6
    assert flow["steps"].iloc[-1].mapped_after in ledger.value
    back.click()
    assert "18O" in ledger.value
    controls.children[1].click()
    payload = controls.children[2].value.split("base64,")[1].split('"')[0]
    document = ET.fromstring(b64decode(payload))
    assert len(document.findall(".//scheme/step")) == 6
    assert document.findall(".//n[@Isotope='18']")


def test_path_switch_clears_export_and_restarts():
    flow = generate_mechanism("CC(Br)CC", "NaOH", show=False)
    view = _player(w, flow, 2)
    path, export, link = view.children[0].children
    export.click()
    assert "mechanism-path-2.cdxml" in link.value
    path.value = 1
    assert not link.value and view.children[1].children[1].disabled
    assert flow["steps"].iloc[0].mapped_after in view.children[-1].value


def test_exchange_replays_both_steps_and_exports_tracer():
    flow = generate_mechanism("CCBr", "[K+].[13CH3][O-]", "methanol", show=False)
    selected, = [r.Index + 1 for r in flow["candidates"].itertuples()
                 if r.mechanism == "SN2" and r.changes["alcohol_exchange"]]
    view = _player(w, flow, selected)
    controls, nav, caption, panels, _, ledger = view.children
    assert "Step 1 of 2" in caption.value and "13C" in ledger.value
    nav.children[2].click()
    assert "Step 2 of 2" in caption.value and bytes(panels.children[0].value).startswith(b"\x89PNG")
    controls.children[1].click()
    payload = controls.children[2].value.split("base64,")[1].split('"')[0]
    document = ET.fromstring(b64decode(payload))
    assert len(document.findall(".//scheme/step")) == 2
    assert document.findall(".//n[@Isotope='13']")


def test_misassigned_isotope_is_not_shown_as_a_proton_transfer():
    item = generate_mechanism("[13CH3]CBr", "NaOH", show=False)["steps"].iloc[0].copy()
    item.mapped_after = item.mapped_after.replace("13C", "12C")
    with pytest.raises(ValueError, match="identity"):
        _changes(item)


def test_bend_avoids_occupied_side_of_bond():
    a, b = np.array([50, 100]), np.array([250, 100])
    ink = np.zeros((200, 300), dtype=bool)
    ink[100:, 90:210] = True
    assert _clear_arc(a, b, .35, ink) < 0
