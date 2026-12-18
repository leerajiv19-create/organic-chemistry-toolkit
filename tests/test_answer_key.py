from base64 import b64decode

import ipywidgets as w
import pytest

from organic_chemistry_toolkit import dashboard
from organic_chemistry_toolkit._answer_key import _Part, _pdf
from organic_chemistry_toolkit._problem import _SAMPLES


def _text(raw):
    pdf = pytest.importorskip("pypdfium2")
    with pdf.PdfDocument(raw) as doc:
        return " ".join(" ".join(p.get_textpage().get_text_range().split()) for p in doc)


def _widgets(node):
    yield node
    for child in getattr(node, "children", ()):
        yield from _widgets(child)


def test_manual_review_export_and_edit():
    ui = dashboard("Problems")
    tabs = ui.children[1]
    panel = tabs.children[tabs.selected_index]

    def field(name):
        return next(x for x in _widgets(panel) if getattr(x, "description", None) == name)

    def download():
        return next((x.value for x in _widgets(panel) if isinstance(x, w.HTML)
                     and "data:application/pdf" in x.value), "")

    assert not {"Exam PDF", "Scan paper", "First page", "Last page"}.intersection(
        getattr(x, "description", "") for x in _widgets(panel))
    for draft in (_SAMPLES["Basicity"], ""):
        field("Problem text").value = draft
        field("Add Problem text").click()
    picker = field("Exam part")
    assert len(picker.options) == 2
    picker.index = 0
    assert field("Solve reviewed").disabled
    field("Exclude part").click()
    field("Next part").click()
    assert not field("Part inputs").value
    field("Confirm inputs").click()
    assert field("Solve reviewed").disabled
    field("Problem text").value = _SAMPLES["Resonance"]
    field("Use Problem text").click()
    field("Confirm inputs").click()
    assert len(picker.options) == 2
    field("Solve reviewed").click()
    assert "Calculated" in picker.label
    field("Build answer PDF").click()
    text = _text(b64decode(download().split("base64,")[1].split('"')[0]))
    assert "Pages scanned" not in text and "carboxylate" in text
    assert "Excluded" in text and "No calculation" in text
    field("Part inputs").value = _SAMPLES["Basicity"]
    assert not download() and "Review" in picker.label
    assert field("Solve reviewed").disabled
    field("Clear paper").click()
    assert not picker.options and field("Build answer PDF").disabled


def test_invalid_part_does_not_erase_worked_answers_or_invent_a_rank():
    parts = [_Part(0, str(i), "", draft) for i, draft in enumerate((
        "Task: mechanism\nSubstrate: CCBr\nReagent: unknown",
        _SAMPLES["Predict products"] + "\nRequest: major product",
        "Task: basicity\nStructures: CCN; CN",
        _SAMPLES["Missing reagent and intermediate"],
    ))]
    for part in parts:
        part.review()
        part.run()
    assert [p.state for p in parts] == ["Check input", "Calculated", "Limited", "Calculated"]
    assert "No basicity ranking" in parts[2].explanation
    assert "Mechanism replay: complete" in parts[1].explanation
    text = _text(_pdf(parts))
    assert "anti-periplanar" in text and "Route 1, step 2" in text
    assert "Check input" in text and "No basicity ranking" in text


def test_arrow_panels_match_explicit_hydrogen_indices(monkeypatch):
    from organic_chemistry_toolkit import mechanisms
    from organic_chemistry_toolkit._exam_sheet import _solve
    from organic_chemistry_toolkit._problem import _parse_problem

    captured = []
    render = mechanisms._mechanism_figure

    def record(mol, arrows, *args, **kwargs):
        captured.append((mol, arrows))
        return render(mol, arrows, *args, **kwargs)

    monkeypatch.setattr(mechanisms, "_mechanism_figure", record)
    part = _Part(1, "A", "", _SAMPLES["Mechanism steps"])
    part.review()
    part.run()
    steps = _solve(_parse_problem(part.draft)[1])[0]["steps"]
    assert part.state == "Calculated" and len(captured) == len(steps) == 2
    for (mol, arrows), row in zip(captured, steps.itertuples()):
        assert len(arrows) == len(row.transfers)
        for atom in mol.GetAtoms():
            atom.SetAtomMapNum(atom.GetIdx()+1)
        from rdkit import Chem
        assert Chem.MolToSmiles(mol) == row.mapped_before
