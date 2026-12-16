import ipywidgets as w
import pytest

from organic_chemistry_toolkit._reaction_view import _reaction_view


def _walk(widget):
    yield widget
    for child in getattr(widget, "children", ()):
        yield from _walk(child)


@pytest.fixture
def view():
    reports, saved, sent, pickers = [], [], [], []

    def picker(field):
        pickers.append(field)
        return w.Label(field.description)

    panel = _reaction_view(
        w,
        {"structure_picker": picker, "result_callback": reports.append},
        saved.append,
        lambda smiles, name: sent.append((smiles, name)),
    )
    fields = {item.description: item for item in _walk(panel) if getattr(item, "description", "")}
    assert pickers == [fields["Substrate"], fields["Partner"]]
    return fields, reports, saved, sent, panel


def _html(panel):
    return " ".join(item.value for item in _walk(panel) if isinstance(item, w.HTML))


def test_competition_and_arrows(view, monkeypatch):
    from organic_chemistry_toolkit import electron_flow

    fields, reports, _, _, panel = view
    drawings = []
    monkeypatch.setattr(electron_flow, "draw_mechanism", lambda *a, **kw: drawings.append(a))
    fields["Predict reaction"].click()
    assert reports[-1]["status"] == "unranked"
    assert {item.mechanism for item in reports[-1]["candidates"].itertuples()} == {"SN2", "E2"}
    assert sum(bool(item.value) for item in _walk(panel) if isinstance(item, w.Image)) == 2
    fields["Product"].index = 1
    assert "Unranked geometries" in _html(panel)
    fields["Show mechanisms"].click()
    assert drawings
    assert set(reports[-1]["steps"].path) == {1, 2, 3}
    assert reports[-1]["steps"].verified.all()
    assert "Path 2, step 1" in _html(panel)


def test_reuse_exact_selected_stereoisomer(view):
    fields, reports, saved, sent, _ = view
    fields["Reagent"].value = "NaBH4"
    fields["Substrate"].value = "CCC(C)=O"
    fields["Compare ketone faces"].value = True
    fields["Solvent"].value = "MeOH"
    fields["Temp (°C)"].value = "0"
    fields["Predict reaction"].click()
    candidates = reports[-1]["candidates"]
    assert set(candidates.hydride_face) == {"Re", "Si"}
    second = candidates.iloc[1].products[0]
    assert "@" in second
    fields["Product"].index = 1
    fields["Save to library"].click()
    assert saved == [second]
    for destination in ("Spectroscopy", "Workspace", "3D"):
        fields[destination].click()
        assert sent[-1] == (second, destination)
    fields["Use as substrate"].click()
    assert fields["Substrate"].value == second
    assert fields["Solvent"].value == fields["Temp (°C)"].value == ""
    assert fields["Product"].value is None


def test_partner_and_blocked_medium(view):
    fields, reports, _, _, panel = view
    fields["Reagent"].value = "Grignard"
    fields["Load example"].click()
    assert fields["Partner"].value == "C[Mg]Br"
    fields["Predict reaction"].click()
    assert fields["Product"].value[1] == "CC(C)O"
    assert fields["Show mechanisms"].disabled
    fields["Solvent"].value = "water"
    assert fields["Product"].value is None
    fields["Predict reaction"].click()
    assert reports[-1]["status"] == "no prediction"
    assert "Incompatible reaction medium" in _html(panel)


def test_invalid_input_stays_offline(view, monkeypatch):
    from organic_chemistry_toolkit import core

    monkeypatch.setattr(core, "_require_module", lambda *args: pytest.fail("Network lookup attempted"))
    fields, reports, _, _, panel = view
    fields["Substrate"].value = "ethanol"
    fields["Predict reaction"].click()
    assert "valid substrate SMILES" in _html(panel)
    assert not reports
