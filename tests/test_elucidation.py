import json

import pytest

from organic_chemistry_toolkit._elucidation import _compare_candidates


_ESTERS = ["CCC(=O)OC", "CCOC(C)=O"]


def test_composition_is_a_filter_not_spectral_support():
    result = _compare_candidates([*_ESTERS, "CCO"], formula="H8C4O2")
    assert result["dbe"] == 1
    assert result["excluded"][0]["reason"] == "formula mismatch"
    assert result["status"] == "no spectral evidence"
    assert not result["leaders"] and len(result["candidates"]) == 2
    assert _compare_candidates(_ESTERS, dbe=0, ir=[1740])["status"] == "no candidates"


def test_partial_data_preserves_enantiomers_and_ties():
    result = _compare_candidates(["C[C@H](O)CC", "C[C@@H](O)CC"], h_nmr=[(0.9, "t", 3)])
    assert result["status"] == "tie" and len(result["leaders"]) == 2
    assert all(not r["conflicts"] for r in result["candidates"])
    assert "DEPT-135" in result["missing"]
    assert _compare_candidates(["CC(O)CC"], h_nmr=[(0.9, "t", 3)], partial=False)["status"] == "conflicts"


def test_incompatible_links_dept_and_mass_are_visible():
    result = _compare_candidates(["CCO"], c_nmr=[18, 58], dept135=[1, 1], mass=60)
    assert result["status"] == "conflicts"
    assert any("DEPT" in r["issue"] for r in result["assignments"])
    assert any("tolerance" in r["issue"] for r in result["assignments"])
    result = _compare_candidates(["CCO"], h_nmr=[(1.2, "t", 3)], c_nmr=[18],
                                 correlations=[("HMBC", 1, 1)])
    assert any("unsupported" in r["issue"] for r in result["assignments"])
    assert _compare_candidates(["CCO"], ei_mz=[99])["status"] == "inconclusive EI"


@pytest.mark.parametrize("kwargs, message", [
    (dict(formula="C4H8O2", dbe=0), "implies DBE"),
    (dict(c_nmr=[14], dept135=[0, 1]), "DEPT"),
    (dict(h_nmr=[(1, "?", 3)], correlations=[("HMBC", 1, 1)]), "starting at 1"),
    (dict(ir=[float("nan")]), "finite"),
])
def test_invalid_evidence(kwargs, message):
    with pytest.raises(ValueError, match=message):
        _compare_candidates(_ESTERS, **kwargs)


def test_dashboard_examples_export_edit_and_inspect():
    w = pytest.importorskip("ipywidgets")
    from organic_chemistry_toolkit._elucidation_view import _elucidation_view

    reports = []
    view = _elucidation_view(
        w, {"result_callback": reports.append}, lambda cls, label, **kw: cls(description=label, **kw),
        lambda label, *args: w.Button(description=label), lambda *children: w.HBox(children))

    def controls(widget):
        if getattr(widget, "description", ""):
            yield widget.description, widget
        for child in getattr(widget, "children", ()):
            yield from controls(child)

    fields = dict(controls(view))
    fields["Compare candidates"].click()
    report = reports[-1]
    assert json.loads(json.dumps(report, allow_nan=False)) == report
    assert report["leaders"] == ["CCOC(C)=O"] and not report["missing"]
    assert report["candidates"][0]["penalty"] == 0 < report["candidates"][1]["penalty"]
    assert {a["spectrum"] for a in report["assignments"]} == {
        "1H", "13C", "IR", "MS", "EI", "COSY", "HSQC", "HMBC"}
    inspect = dict(controls(view))["Inspect candidate"]
    inspect.index = 1
    assert "ester methoxy" in view.children[-1].children[-1].children[-1].value
    fields["Known DBE"].value = "2"
    assert reports[-1] is None
    fields["Compare candidates"].click()
    assert "implies DBE" in view.children[-1].children[0].value
    fields["Elucidation example"].value = "Same formula and mass"
    fields["Load evidence"].click()
    fields["Compare candidates"].click()
    assert reports[-1]["status"] == "tie" and len(reports[-1]["leaders"]) == 2
