from datetime import datetime, timezone
from io import BytesIO

import pytest
from rdkit import Chem

from organic_chemistry_toolkit import dashboard
from organic_chemistry_toolkit._problem import _parse_problem, _png_problem


def test_png_text_retains_stereo_and_ignores_binary_metadata():
    from rdkit.Chem.Draw import rdMolDraw2D
    mol = Chem.MolFromSmiles("C[C@H](O)CC")
    drawing = rdMolDraw2D.MolDraw2DCairo(350, 230)
    drawing.DrawMolecule(mol)
    drawing.FinishDrawing()
    assert _png_problem(drawing.GetDrawingText()) == Chem.MolToSmiles(mol)


def test_mol_and_mapped_scheme_preserve_configuration():
    mol = Chem.MolFromSmiles("C[C@H](O)CC")
    assert _parse_problem(Chem.MolToMolBlock(mol)) == ("Workspace", Chem.MolToSmiles(mol))
    _, (target, stocks) = _parse_problem("[CH3:1]Br.C/C=C/C>>C[C@H](O)CC")
    assert stocks == ["CBr", "C/C=C/C"]
    assert target == Chem.MolToSmiles(mol)


@pytest.mark.parametrize("text", [
    "Mass: 88\nHRMS: [M+H]+ 89", "HRMS: [M+2H]2+ 45", "HRMS: [M+Na]+ nan",
    "1H: 2 s 3\n1H: 4 s 2", "CCO>>CC.O", "CC>O>CCO", "Substrate: CCO\nReagent: unknown",
    "Formula: C2H6O\nunlabelled data", "CCO title", "C*",
])
def test_ambiguous_problem_does_not_drop_evidence(text):
    with pytest.raises(ValueError):
        _parse_problem(text)


def _widgets(root):
    yield root
    for child in getattr(root, "children", ()):
        yield from _widgets(child)


def test_local_shift_buttons_keep_their_own_model(tmp_path, monkeypatch):
    folder = tmp_path / "test problems + data" / "Spectra"
    folder.mkdir(parents=True)
    for filename in ("shift-model-v2.json", "shift-model-v2-shell.json"):
        (folder / filename).touch()
    monkeypatch.chdir(tmp_path)
    ui = dashboard("Spectroscopy")
    controls = {w.description: w for w in _widgets(ui) if hasattr(w, "description")}
    for button, name in (("Load extended V2", "shift-model-v2-shell.json"),
                         ("Load V2 model", "shift-model-v2.json")):
        controls[button].click()
        assert controls["Shift model JSON"].value == str(folder / name)
        assert controls["Shift estimates"].value == "V2 pooled"


def test_open_and_run_examples():
    ui = dashboard("Problems")
    tabs = ui.children[1]

    def field(name):
        return next(w for w in _widgets(tabs.children[tabs.selected_index])
                    if getattr(w, "description", None) == name)

    def example(name):
        tabs.selected_index = tabs.titles.index("Problems")
        field("Problem example").value = name
        field("Load problem example").click()
        field("Open problem").click()

    example("Combined spectra")
    assert float(field("Neutral exact mass (Da)").value) == pytest.approx(88.05243)
    assert not field("Candidate SMILES").value
    field("Compare structures").click()
    assert list(ui.last_result["leaders"]) == ["CCOC(C)=O"]
    example("Predict products")
    assert field("Temp (°C)").value == "80"
    field("Predict reaction").click()
    assert not ui.last_result["candidates"].empty
    example("Stock to target")
    assert field("Require exact stereo").value and not field("Allow extra final stereo").value
    assert field("Trace all target carbon to stock").value
    field("Compare routes").click()
    assert ui.last_result["status"] == "stock matched"

    from organic_chemistry_toolkit._image_lab import _demo
    tabs.selected_index = tabs.titles.index("Problems")
    buf = BytesIO()
    _demo().save(buf, format="PNG")
    field("Import problem").value = (dict(name="test.png", type="image/png",
                                          content=buf.getbuffer(), size=buf.tell(),
                                          last_modified=datetime.now(timezone.utc)),)
    assert not field("Extract peaks").disabled
    assert field("Left / right pixels").value == (0, 1100)
