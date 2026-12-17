"""Synthetic controls for editable OCR review. No model or private PDFs required."""

from PIL import Image
import numpy as np
import pytest
from rdkit import Chem

from organic_chemistry_toolkit import dashboard
from organic_chemistry_toolkit import _hand_labels as labels, _handwriting as hand
from organic_chemistry_toolkit._problem import _parse_problem


@pytest.mark.parametrize("label,expected", [
    ("MeOH", "CO"), ("CH₃OH", "CO"), ("CH3CH2OH", "CCO"), ("EtOH", "CCO"),
    ("NH3", "N"), ("CH3Br", "CBr"), ("PhCl", "Clc1ccccc1"), ("MeCN", "CC#N"),
])
def test_whole_labels_and_typed_problem(label, expected):
    assert Chem.CanonSmiles(labels._resolve(label)) == expected
    assert _parse_problem(label) == ("Workspace", expected)


@pytest.mark.parametrize("text", ["Me", "EtO", "Et", "MEOH", "MeOH+HCl", "CHsOH", "C2H6O", ""])
def test_do_not_guess_partial_groups_or_unconfirmed_corrections(text):
    with pytest.raises(ValueError):
        labels._resolve(text)


def test_no_implicit_download_or_unverified_model(tmp_path, monkeypatch):
    path = tmp_path / "test.onnx"
    monkeypatch.setattr(labels, "_path", lambda: path)
    image = Image.new("L", (80, 40), 255)
    image.paste(0, (10, 10, 70, 30))
    with pytest.raises(ValueError, match="Download"):
        labels._read(image)
    path.write_bytes(b"bad")
    with pytest.raises(ValueError, match="checksum"):
        labels._read(image)


def test_detected_group_filters():
    assert hand._consistent("C=CCBr", ["Br"])
    assert not hand._consistent("C=CCN", ["Br"])
    assert not hand._consistent("CC#N", ["NH2"])
    assert not hand._consistent("CC(=O)OC", ["COOH"])


def test_raw_label_and_flagged_correction_remain_distinct(tmp_path, monkeypatch):
    class Model:
        def run(self, _, inputs):
            # Duplicate C peaks collapse; the raw s must remain visible.
            return [np.eye(6)[[[1, 1, 2, 3, 4, 2, 0]] * len(inputs["x"])]]

    path = tmp_path / "fake.onnx"
    path.touch()
    monkeypatch.setattr(labels, "_path", lambda: path)
    monkeypatch.setattr(labels, "_session", lambda *_: (Model(), " CHsOX"))
    image = Image.new("L", (120, 60), 255)
    image.paste(0, (10, 10, 100, 50))
    assert labels._read(image) == (["CHsOH"], [("CH3OH", "CO", True)])


def _walk(widget):
    yield widget
    for child in getattr(widget, "children", ()):
        yield from _walk(child)


def test_label_correction_and_hand_drawing_require_preview(monkeypatch):
    ui = dashboard("Problems")
    tabs = ui.children[1]
    panel = tabs.children[tabs.selected_index]

    def field(name):
        return next(w for w in _walk(panel) if getattr(w, "description", None) == name)

    monkeypatch.setattr(labels, "_read", lambda _: (["CHsOH"], [("CH3OH", "CO", True)]))
    field("Try arrow example").click()
    before = field("Problem text").value
    field("Read chemical label").click()
    field("Use reviewed drawing").click()
    assert field("Problem text").value == before and not field("Drawing SMILES").value
    field("Preview CH3OH (correction)").click()
    assert field("Drawing SMILES").value == "CO"
    field("Chemical label").value = "EtOH"
    assert not field("Drawing SMILES").value
    field("Preview label").click()
    field("Use reviewed drawing").click()
    assert field("Problem text").value == "CCO"
    monkeypatch.setattr(hand, "_proposals", lambda _: ([("geometry 1", "C1CCCCC1")], []))
    field("Read hand drawing").click()
    assert not field("Drawing SMILES").value
    field("Preview geometry 1").click()
    field("Use reviewed drawing").click()
    assert field("Problem text").value == "C1CCCCC1"
