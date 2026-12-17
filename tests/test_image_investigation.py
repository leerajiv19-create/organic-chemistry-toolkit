"""Exercise spectrum transfers through notebook callbacks, not just the peak finder."""

import ipywidgets as w
import pytest
from IPython.utils.capture import capture_output

import organic_chemistry_toolkit as kit
from organic_chemistry_toolkit._image_lab import _reviewed


def _walk(widget):
    yield widget
    for child in getattr(widget, "children", ()):
        yield from _walk(child)


def test_piecewise_nmr_edits_clear_stale_transfers():
    with capture_output():
        ui = kit.dashboard("Spectroscopy")
        f = {t.description: t for t in _walk(ui) if hasattr(t, "description")}
        f["Try carbon example"].click()
        inner = f["Interior ticks"]
        f["Find intermediate ticks"].click()
        assert "250 160" in inner.value.splitlines()
        inner.value = "550 120"
        f["Extract peaks"].click()
        assert list(map(float, f["Reviewed peaks"].value.split())) == pytest.approx(
            [176.8, 72, 25.2, 16.8], abs=.4)
        for bad in ("550 120; 550 110", "550 nan", "10 120", "650 40\n700 80", "550"):
            inner.value = bad
            f["Extract peaks"].click()
            assert f["Send to overlay"].disabled and not f["Reviewed peaks"].value
        inner.value = "550 120"
        f["Left axis value"].value = 210
        assert not inner.value


def test_review_to_mass_search_and_linked_overlay():
    with capture_output():
        ui = kit.dashboard("Spectroscopy")
        tabs = next(t for t in _walk(ui) if isinstance(t, w.Tab) and "Read image" in t.titles)
        f = {t.description: t for t in _walk(tabs) if hasattr(t, "description")}
        f["Try carbon example"].click()
        f["Extract peaks"].click()
        assert list(map(float, f["Reviewed peaks"].value.split())) == pytest.approx([171, 60, 21, 14], abs=.3)
        f["Reviewed peaks"].value = "171.2\n60\n21\n14"
        f["Send to unknowns"].click()
        assert f["¹³C ppm"].value.startswith("171.2") and not f["Cross-peaks"].value
        assert not f["Candidate SMILES"].value
        f["Neutral exact mass (Da)"].value = "88.05243"
        f["Find CHNO formulas"].click()
        f["Use formula"].click()
        assert f["Formula"].value == "C4H8O2"
        f["¹H peaks"].value = "1.25 t 3\n2.05 s 3\n4.12 q 2"
        f["Compare structures"].click()
        assert ui.last_result["leaders"] == ["CCOC(C)=O"]
        assert any("Evidence and next checks" in x.value for x in _walk(tabs) if isinstance(x, w.HTML))
        f["Neutral exact mass (Da)"].value = "46.04"
        assert f["Use formula"].disabled and ui.last_result is None
        f["Send to overlay"].click()
        assert tabs.titles[tabs.selected_index] == "Overlay"
        assert f["Method"].value == "13C" and f["Observed positions"].value.startswith("171.2")
        f["Compare molecule"].value = "CCOC(C)=O"
        f["Compare positions"].click()
        assert any("data:image/svg+xml" in x._report_html() for x in _walk(tabs.children[tabs.selected_index])
                   if hasattr(x, "_report_html"))
        f["Left axis value"].value = 210
        assert f["Send to overlay"].disabled and not f["Reviewed peaks"].value


def test_proton_positions_require_review_for_unknowns():
    assert _reviewed("3.6", "1H") == [(3.6,)]
    assert _reviewed("3.6 d ?", "1H") == [(3.6,)]
    with pytest.raises(ValueError, match="H count"):
        _reviewed("3.6 d ?", "1H", True)
    with pytest.raises(ValueError, match="H count"):
        _reviewed("3.6", "1H", True)
    assert _reviewed("3.6 ? 2", "1H", True) == [(3.6, "?", 2)]


def test_group_review_preserves_draft_and_requires_integral_scale(monkeypatch):
    from organic_chemistry_toolkit import _integral_reader

    # Two printed areas; one does not justify rounding to a whole H count.
    monkeypatch.setattr(_integral_reader, "_integrals",
                        lambda image, box: [(175, 215, 1.97), (730, 770, 2.30)])
    with capture_output():
        ui = kit.dashboard("Spectroscopy")
        lab = next(t for t in _walk(ui) if isinstance(t, w.Tab) and "Read image" in t.titles)
        panel = lab.children[lab.titles.index("Read image")]
        f = {t.description: t for t in _walk(panel) if hasattr(t, "description")}
        f["Try carbon example"].click()
        f["Image type"].value = "1H"
        f["Left axis value"].value = 10
        f["Extract peaks"].click()
        raw = f["Reviewed peaks"].value
        f["Reviewed peaks"].value = "1.11 s 3"
        f["Suggest groups"].click()
        assert f["Reviewed peaks"].value == "1.11 s 3"
        f["Use selected groups"].click()
        assert all(s.endswith(" ?") for s in f["Reviewed peaks"].value.splitlines())
        f["Area per 1 H (0 = unknown)"].value = 1
        f["Use selected groups"].click()
        rows = f["Reviewed peaks"].value.splitlines()
        assert any(s.startswith("8.55 ") and s.endswith(" 2") for s in rows)
        assert any(s.startswith("3 ") and s.endswith(" ?") for s in rows)
        f["Restore raw lines"].click()
        assert f["Reviewed peaks"].value == raw
        f["Prominence"].value = .25
        assert not f["Reviewed peaks"].value and f["Use selected groups"].disabled


@pytest.mark.parametrize("formula,h,c,ir,leader", [
    ("C2H3N", [(2, "s", 3)], [2, 118], [2250], "CC#N"),
    ("C2H5NO", [(2.05, "s", 3), (6, "exchange", 2)], [22, 173], [1680, 3350], "CC(N)=O"),
])
def test_small_nitrogen_unknowns(formula, h, c, ir, leader):
    result = kit.solve_spectra(formula, h, c, ir)
    assert result["searched"] > 1 and not result["rejected"]
    assert result["leaders"] == [leader] and result["status"] == "best fit"
