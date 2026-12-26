"""A report must always describe the current fields in its own panel."""
from pathlib import Path
from types import SimpleNamespace

import pytest
from rdkit import Chem

import organic_chemistry_toolkit as octk
from organic_chemistry_toolkit import core

w = pytest.importorskip("ipywidgets")


def _walk(widget):
    yield widget
    for child in getattr(widget, "children", ()):
        yield from _walk(child)


def _controls(page, tmp_path, monkeypatch):
    monkeypatch.chdir(tmp_path)
    monkeypatch.setattr(Path, "home", lambda: tmp_path)
    ui = octk.dashboard(page)
    tabs = ui.children[1]
    host = tabs.children[tabs.selected_index]

    def field(name, kind=w.Widget):
        return next(item for item in _walk(host)
                    if isinstance(item, kind) and getattr(item, "description", "") == name)

    def status():
        return " ".join(x.value for x in _walk(host) if isinstance(x, w.HTML))

    return field, status


def test_synthesis_reports_and_drawing_limit(tmp_path, monkeypatch):
    field, status = _controls("Synthesis", tmp_path, monkeypatch)
    workflow, run = field("Workflow"), field("Run synthesis")
    workflow.value = "Compare reactions"
    limit = field("Product sets per reaction")
    assert limit.layout.display != "none"
    run.click()
    assert not field("Export HTML").disabled
    field("Export HTML").click()
    report, = tmp_path.glob("toolkit-*.html")
    assert "Showing 3 of 4" in report.read_text("utf8")
    limit.value = 4
    assert field("Export HTML").disabled
    run.click()
    field("Export HTML").click()
    expanded, = set(tmp_path.glob("toolkit-*.html")) - {report}
    text = expanded.read_text("utf8")
    assert "Showing 3 of 4" not in text and "Product set: C=CCC" in text
    assert "Replay only: CC=CC" in text

    workflow.value = "Multistep synthesis"
    field("Starting material").value = "CCO"
    field("Steps", w.Textarea).value = "secondary alcohol to ketone"
    run.click()
    assert "No matching product at step 1" in status()
    workflow.value = "Compatibility & classification"
    field("Reaction").value = "secondary alcohol to ketone"
    run.click()
    assert "No matching template site" in status()
    workflow.value = "Reactive sites & elimination"
    field("Starting material").value = "CC(Br)CC"
    field("Analysis").value = "Alpha and beta carbons"
    run.click()
    assert "No carbonyl found" in status()


@pytest.mark.parametrize("page", ["Molecules", "Spectroscopy", "Stereochemistry", "Quantum chemistry"])
def test_edit_and_analysis_invalidate_export(page, tmp_path, monkeypatch):
    field, status = _controls(page, tmp_path, monkeypatch)
    run, export = field("Run"), field("Export HTML")
    run.click()
    assert not export.disabled and "<b>Complete</b>" in status()
    edited = "C=CC=C" if page == "Quantum chemistry" else "CCO"
    field("Molecule").value = edited
    assert export.disabled and "<b>Complete</b>" not in status()
    export.click()  # Python can invoke a disabled button; the snapshot must be gone too.
    assert not list(tmp_path.glob("toolkit-*.html"))
    run.click()
    assert not export.disabled
    export.click()
    report, = tmp_path.glob("toolkit-*.html")
    assert edited in report.read_text("utf8")
    field("Analysis").index = 1
    assert export.disabled and "<b>Complete</b>" not in status()


def test_lab_workflow_clears_errors_and_watches_replaced_fields(tmp_path, monkeypatch):
    field, status = _controls("Laboratory", tmp_path, monkeypatch)
    run, export = field("Calculate"), field("Export HTML")
    mass = field("Actual mass · g (optional)")
    run.click()
    assert not export.disabled
    mass.value = "-1"
    assert export.disabled and "Complete" not in status()
    run.click()
    assert "nonnegative" in status()
    field("Calculation").value = "Dilution"
    assert "nonnegative" not in status() and "Check inputs" not in status()
    run.click()
    assert not export.disabled
    field("Final volume · mL").value = 200
    assert export.disabled
    field("Calculation").value = "Reaction yield"
    assert mass.value == "-1"
    mass.value = "2"
    run.click()
    assert not export.disabled
    field("Reactants").value = "CCO, 1, 1"
    assert export.disabled


def test_ring_error_disappears_on_correction(tmp_path, monkeypatch):
    field, status = _controls("Molecules", tmp_path, monkeypatch)
    field("Molecule").value = "C1CC"
    field("Run").click()
    assert "unclosed ring 1" in status() and field("Export HTML").disabled
    field("Molecule").value = "C1CC1"
    assert "Check inputs" not in status()
    field("Run").click()
    assert not field("Export HTML").disabled


@pytest.mark.parametrize("smiles,label", [("C1CC", "1"), ("C%12CC", "%12"),
                                           ("[13CH2:4]1CC", "1"), ("C1CC1C2CC", "2")])
def test_unclosed_ring_does_not_require_pubchem(smiles, label, monkeypatch):
    monkeypatch.setattr(core, "_require_module", lambda *args: pytest.fail("unexpected name lookup"))
    with pytest.raises(ValueError, match=f"unclosed ring {label}"):
        octk.molecule(smiles)
    assert Chem.MolToSmiles(octk.molecule("C1CC1")) == "C1CC1"


@pytest.mark.parametrize("name", ["vitamin B12", "B12", "N2O", "1,2-dichloroethane", "2-butanol"])
def test_numbered_names_still_use_pubchem(name, monkeypatch):
    requested = []
    def lookup(key, mode):
        requested.append((key, mode))
        return []
    monkeypatch.setattr(core, "_MOLECULE_CACHE", {})
    monkeypatch.setattr(core, "_require_module", lambda *args: SimpleNamespace(get_compounds=lookup))
    with pytest.raises(ValueError, match="not found"):
        octk.molecule(name)
    assert requested == [(name, "name")]
