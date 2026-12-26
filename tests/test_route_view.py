import pytest

from organic_chemistry_toolkit import plan_retrosynthesis
from organic_chemistry_toolkit._route_view import _route_view

w = pytest.importorskip("ipywidgets")


def _find(widget, kind, description=None):
    if isinstance(widget, kind) and (description is None or widget.description == description):
        yield widget
    for child in getattr(widget, "children", ()):
        yield from _find(child, kind, description)


def _text(widget):
    return "\n".join(field.value for field in _find(widget, w.HTML))


def test_compare_independent_branches_and_select_inputs():
    result = plan_retrosynthesis("CCOC(C)=O", ["CCBr", "CC#N"], stock_only=True, show=False)
    sent = []
    view = _route_view(w, result, sent.append)
    steps = result["steps"]
    route = next(i for i, chain in steps.groupby("route")
                 if set(chain.reaction) == {"halide to alcohol", "nitrile hydrolysis", "esterification"})
    next(_find(view, w.Dropdown, "Route")).value = route
    tree = next(field.value for field in _find(view, w.HTML) if "Step " in field.value and "<svg" in field.value)
    assert tree.count("<svg") == 5
    assert "CCBr" in tree and "CC#N" in tree and "bond-0" in tree
    assert "starting material CCBr" in _text(view) and "starting material CC#N" in _text(view)
    compare = next(_find(view, w.Checkbox))
    compare.value = True
    other = next(_find(view, w.Dropdown, "Compare")).value
    assert other != route
    first, second = _find(view, w.Dropdown, "Step")
    last_step = steps.loc[steps.route == other, "step"].max()
    assert second.value == last_step
    first.value = int(steps[(steps.route == route) & (steps.reaction == "halide to alcohol")].step.iloc[0])
    assert second.value == last_step and "broken:" in _text(view) and "NaOH" in _text(view)
    assert view._report_html().count("Longest branch:") == 2
    assert "NaOH" in view._report_html()
    next(_find(view, w.Dropdown, "Structure")).value = "CCBr"
    next(_find(view, w.Button, "Use structure")).click()
    assert sent == ["CCBr"]
    compare.value = False
    assert view._report_html().count("Longest branch:") == 1
    assert len(list(_find(view, w.Dropdown, "Step"))) == 1


def test_variant_is_not_replaced_by_requested_target():
    result = plan_retrosynthesis("CC1CC=CCC1C", ["C=CC=C", "C/C=C/C"], max_steps=1,
                                 stock_only=True, allow_target_variants=True, show=False)
    sent = []
    view = _route_view(w, result, sent.append)
    step = result["steps"].iloc[0]
    text = _text(view)
    assert "target variant" in text and "additional product stereo" in text
    assert "Compatible final stereoisomers" in text
    assert set(step.target_stereoisomers) == {step.forward_product, step.other_products[0][0]}
    assert "Required structure" in text and "schematic example" in text
    assert step.other_products[0][0] in text and step.cautions[0] in text
    assert "New mapped C–C bonds" in text and "input 2 atom" in text
    button = next(_find(view, w.Button, "Use structure"))
    button.click()
    next(_find(view, w.Dropdown, "Structure")).value = result["target"]
    button.click()
    assert sent == [step.forward_product, result["target"]]
    assert sent[0] != sent[1]


def test_no_routes_preserves_target_and_escapes_notes():
    result = plan_retrosynthesis("CCO", ["CCO"], show=False)
    result["notes"].append("<test>")
    sent = []
    view = _route_view(w, result, sent.append)
    assert "already in stock" in _text(view) and "&lt;test&gt;" in _text(view)
    next(_find(view, w.Button)).click()
    assert sent == ["CCO"]


def test_missing_stereo_is_conditional_and_not_a_variant():
    result = plan_retrosynthesis("CC[C@H](C)O", ["CCC(C)=O"], strict_stereo=False,
                                 max_steps=1, stock_only=True, show=False)
    view = _route_view(w, result, lambda _: None)
    assert "Conditional route" in _text(view) and "missing target stereo" in _text(view)
    assert next(_find(view, w.Dropdown, "Structure")).value == "CCC(C)O"
    assert "unresolved stereo" in next(_find(view, w.Dropdown, "Route")).label
