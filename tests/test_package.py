import inspect

import organic_chemistry_toolkit as octk
from organic_chemistry_toolkit.registry import _exercise_checks, _exercise_routes


def test_catalogue():
    tools = {name for name in octk.__all__ if inspect.isfunction(getattr(octk, name))}
    assert len(tools) >= 183
    assert set(octk.tool_index().function) == tools
    assert len(octk.reaction_registry) >= 243
    assert octk.reaction_outcomes("CC=C", "alkene hydrogenation")["outcomes"] == [("CCC",)]


def test_chemistry():
    octk.synthesis_regression_tests()
    octk.synthesis_improvement_tests()
    octk.synthesis_explanation_tests()
    octk.toolkit_tests()
    assert not octk.validate_mechanisms()
    course = octk.course_checks()
    assert len(course) >= 48 and course.passed.all(), course[~course.passed]
    checks = _exercise_checks()
    assert len(checks) >= 169 and checks.Result.eq("Pass").all()


def test_routes():
    presets = _exercise_routes()
    assert len(presets) >= 63
    for label, params in presets.items():
        graph = octk.plan_synthesis(**params, show=False)
        path = graph.graph["path"]
        assert path and path[0] == graph.graph["start"], label
        goal = octk.molecule(graph.graph["target"])
        product = octk.molecule(path[-1])
        assert product.HasSubstructMatch(goal, useChirality=True), label
        assert goal.HasSubstructMatch(product), label
