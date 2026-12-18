import json

import pytest

from organic_chemistry_toolkit._blind import _lock, _score, _unpack


def test_grade_snapshot_not_live_prediction(monkeypatch):
    from organic_chemistry_toolkit import _blind

    args = {"substrate": "CCBr", "reagent": "NaOH", "solvent": "water", "temperature": 20}
    frozen = _lock("Example", args, major=True)
    args["substrate"] = "CCCl"
    monkeypatch.setattr(_blind, "predict_reaction", lambda **kw: pytest.fail("Grading reran prediction"))
    report = _score(frozen, "OCC")
    assert report["connectivity"]["favored"] and not report["connectivity"]["equal"]
    assert _unpack(frozen)["request"]["substrate"] == "CCBr"
    changed = json.loads(frozen)
    changed["prediction"]["paths"].clear()
    with pytest.raises(ValueError, match="digest"):
        _score(json.dumps(changed), "CCO")


def test_joint_outcomes_multiplicity_and_isotopes():
    frozen = _lock("", {"substrate": "C=CCC=C", "reagent": "O3/DMS"}, stereo=False)
    assert _score(frozen, "O=CCC=O.C=O.C=O")["connectivity"]["equal"]
    for key in ("C=O.O=CCC=O", "C=O\nO=CCC=O", "O=CCC=O.[13CH2]=O.C=O"):
        assert not _score(frozen, key)["connectivity"]["included"]
    with pytest.raises(ValueError):
        _score(frozen, "C=O invalid name")


def test_separate_stereo_and_major_grades():
    frozen = _lock("", {"substrate": "C/C=C/C", "reagent": "D2/Pd-C"}, major=True)
    paths = _unpack(frozen)["paths"]
    key = "\n".join(p["products"][0] for p in paths)
    score = _score(frozen, key)
    assert score["stereo"]["equal"] and not score["stereo"]["favored"]
    partial = _score(frozen, paths[0]["products"][0])
    assert partial["connectivity"]["equal"] and not partial["stereo"]["equal"]
    with pytest.raises(ValueError, match="unspecified"):
        _score(frozen, "CC([2H])C([2H])C")
    assert not _score(frozen, "CCCC")["connectivity"]["included"]


def test_within_elimination_does_not_pass_as_overall_major():
    frozen = _lock("", {"substrate": "CC(Cl)CC", "reagent": "NaOH"}, stereo=False, major=True)
    assert not _score(frozen, "CC=CC\nCCC(C)O")["connectivity"]["favored"]
    assert any("within elimination only" in note for note in _unpack(frozen)["notes"])


def test_regression_comparison_regrades_original_and_preserves_lock(monkeypatch):
    from organic_chemistry_toolkit import _blind
    original = _lock("control", {"substrate": "CCBr", "reagent": "NaCN"}, stereo=False)
    other = _lock("changed", {"substrate": "CCBr", "reagent": "NaOH"}, stereo=False)
    record = {"lock": json.loads(original), "grade": {"expected": ["CCC#N"]}}
    monkeypatch.setattr(_blind, "_lock", lambda *a, **kw: other)
    comparison = _blind._recheck(record)
    assert comparison["lost"] == ["connectivity.included", "connectivity.equal"]
    assert "missing connectivity" in comparison["development_grade"]["categories"]
    assert record["lock"] == json.loads(original)
    record["lock"]["prediction"]["paths"].clear()
    with pytest.raises(ValueError, match="digest"):
        _blind._recheck(record)


def test_classify_failures_separately():
    frozen = _lock("", {"substrate": "C=CCC=C", "reagent": "O3/DMS"}, stereo=False)
    assert "isotope mismatch" in _score(frozen, "O=CCC=O.[13CH2]=O.C=O")["categories"]
    assert "co-product count mismatch" in _score(frozen, "O=CCC=O.C=O")["categories"]
    blocked = _lock("", {"substrate": "O=CCCO", "reagent": "CH3MgBr"}, stereo=False)
    assert _score(blocked, "CC(O)CCO")["categories"] == ["compatibility block"]
