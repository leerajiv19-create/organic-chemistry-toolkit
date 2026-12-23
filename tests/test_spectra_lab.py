"""Interactive NMR lab: exercises the widget callbacks without a browser."""

import sys

import ipywidgets as w
import pytest

import organic_chemistry_toolkit as octk
from organic_chemistry_toolkit import _spectra_workspace as lab
from organic_chemistry_toolkit._spectrum_plot import _plot_spectrum


def _controls(widget):
    yield widget
    for child in getattr(widget, "children", ()):
        yield from _controls(child)


def test_prediction_solvent_controls():
    ui = octk.dashboard("Spectroscopy")
    panel = next(item for item in _controls(ui) if hasattr(item, "run_button")
                 and any(getattr(c, "description", "") == "Prediction solvent" for c in item.children))
    fields = {c.description: c for c in _controls(panel) if hasattr(c, "description")}
    fields["Molecule"].value = "CCO"
    fields["Prediction solvent"].value = "D2O"
    if "Load neighbor model" in fields:
        fields["Load neighbor model"].click()
        assert fields["Proton model JSON"].value.endswith("shift-model-v2-neighbors.json")
    panel.run_button.click()
    assert not fields["Export HTML"].disabled
    fields["Analysis"].value = "¹³C predicted shifts"
    assert fields["Prediction solvent"].layout.display == "none"
    assert fields["Export HTML"].disabled


def test_integral_compound_spacing_and_linewidth():
    fig = _plot_spectrum("1H", [(1, 3, "s"), (4, 1, "dd")], frequency=500,
                         couplings=(10, 3), linewidth=2, integrate=True)
    overview, _, singlet, integral = fig.axes
    offsets = [(s[0, 0] - 4) * 500 for s in overview.collections[0].get_segments()[1:]]
    assert offsets == pytest.approx([-6.5, -3.5, 3.5, 6.5])
    hz, y = singlet.lines[0].get_data()
    assert hz[y >= 0.5][-1] - hz[y >= 0.5][0] == pytest.approx(2, abs=0.025)
    x, area = integral.lines[0].get_data()
    assert list(x) == sorted(x, reverse=True)
    assert list(area) == [0, 0.25, 0.5, 0.75, 1, 4, 4]


def test_selection_and_comparison():
    ui = octk.dashboard("Spectroscopy")
    widgets = list(_controls(ui))
    fields = {item.description: item for item in widgets if hasattr(item, "description")}
    fields["Compare structures"].click()
    assignments = ui.last_result["assignments"]
    detail = next(item for item in widgets if "Predicted · estimated shifts" in str(getattr(item, "value", "")))
    assert detail.value.count("data:image/png") == 2
    atom, signal = fields["Assigned atom"], fields["Assignment"]
    atom.value = 4
    assert assignments.loc[signal.value].observed == (2.05, "s", 3)
    previous = detail.value
    fields["Comparison zoom"].value = 5
    assert detail.value != previous
    hsqc = assignments[assignments.spectrum == "HSQC"]
    fields["2D peak"].value = hsqc.index[0]
    assert signal.value == hsqc.index[0] and atom.value == 0
    assert f'data-pick="row:{hsqc.index[2]}"' in detail.value
    if not isinstance(detail, w.HTML):
        detail._handle_custom_msg({"pick": f"row:{hsqc.index[2]}"}, [])
        assert atom.value == 1 and signal.value == hsqc.index[2]
        detail._handle_custom_msg({"pick": "atom:4"}, [])
        assert signal.value == hsqc.index[1]
        fields["Enable plot and atom clicks"].value = False
        detail = next(item for item in _controls(ui) if isinstance(item, w.HTML) and "data-pick" in item.value)
        assert "data:image/png" in detail.value
    fields["Inspect structure"].index = 1
    assert assignments.loc[signal.value].smiles == fields["Inspect structure"].value
    fields["Candidate SMILES"].value = ""
    assert not atom.options and not detail.value and not fields["2D peak"].options


def test_viewer_controls_and_static_fallback(monkeypatch):
    monkeypatch.setitem(sys.modules, "anywidget", None)
    assert isinstance(lab._interactive_html(w, None), w.HTML)
    figs = []
    monkeypatch.setattr(lab, "_figure_html", lambda fig: figs.append(fig) or "plot")
    viewer = lab._peak_viewer(w, lambda cls, label, **kw: cls(description=label, **kw),
                              lambda label, options: w.Dropdown(description=label, options=options),
                              lambda label, *_: w.Button(description=label),
                              lambda *items: w.HBox(items), {}, w.Tab())
    fields = {item.description: item for item in _controls(viewer) if hasattr(item, "description")}
    fields["J₁ (Hz)"].value = 12
    fields["Highlight row"].value = 3
    fields["Zoom around row"].value = 20
    ax = figs[-1].axes[0]
    assert sum(ax.get_xlim()) / 2 == pytest.approx(4.12)
    assert ax.get_xlim()[0] - ax.get_xlim()[1] < 0.2
    assert "12 Hz" in ax.get_title(loc="left")
    fields["Show integral"].value = False
    assert len(figs[-1].axes) == len(figs[-2].axes) - 1
