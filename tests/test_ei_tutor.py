import pytest

from organic_chemistry_toolkit import solve_spectra
from organic_chemistry_toolkit._exam import _bank
from organic_chemistry_toolkit._tutor import _diagnosis, _lesson_guess, _priority
from organic_chemistry_toolkit._unknown_review import _review


def test_ei_tiebreaker_is_not_an_exclusion():
    pool = ["CCCO", "CC(C)O"]
    result = solve_spectra("C3H8O", candidates=pool, ei_mz=[31, 31, 99], mass=60.057515, ir=[3350])
    assert result["leaders"] == ["CCCO"]
    assert result["candidates"].ei_matches.tolist() == [1, 0]
    assert result["candidates"].conflicts.tolist() == [0, 0]
    assert _review(result)[0]["rank"].tolist() == [1, 2]
    assert solve_spectra(candidates=pool, ei_mz=[45])["status"] == "tie"
    assert solve_spectra(candidates=pool, ei_mz=[31], c_nmr=[25, 65])["leaders"] == ["CC(C)O"]
    with pytest.raises(ValueError, match="nominal"):
        solve_spectra(candidates=pool, ei_mz=[31.1])


def test_tutor_identifies_the_type_of_mistake():
    card = next(c for c in _bank if "mirror image" in c.question)
    assert _diagnosis(card, "C[C@H](F)CO")[0] == "Stereo"
    assert _diagnosis(card, "CC(O)CF")[0] == "Connectivity"
    assert _diagnosis(card, "CCO")[0] == "Composition"
    assert _diagnosis(card, "CC[O-]")[0] == "Charge"
    assert all(_lesson_guess(c, _bank) for c in _bank)
    assert _priority(dict(attempted=1, correct=0, latest=False)) < _priority(None)
    assert _priority(None) < _priority(dict(attempted=1, correct=1, latest=True))
