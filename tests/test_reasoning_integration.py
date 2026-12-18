from copy import deepcopy
import json

import pytest

from organic_chemistry_toolkit import plan_retrosynthesis
from organic_chemistry_toolkit._elucidation import _compare_candidates
from organic_chemistry_toolkit._path_review import _exam_step, _review_search


def test_analogue_ranking_preserves_checked_paths():
    s = "CCBr.[OH-]"
    plain = _review_search(s, 2, 60)
    ranked = _review_search(s, 2, 60, "CCCBr.[OH-] | E2 | +\nCCCBr.[OH-] | substitution | -", "CCO")
    assert not ranked["rejected"]
    assert {r["smiles"] for r in plain["paths"]} == {r["smiles"] for r in ranked["paths"]}
    first, second = ranked["paths"]
    assert first["moves"] == "E2" and first["vote"] > 0 > second["vote"]
    assert first["key"] == "absent" and second["key"] == "exact"
    with pytest.raises(ValueError, match="connectivity"):
        _review_search(s, 2, 60, "[OH-].BrCC | E2 | +")
    json.dumps(ranked, allow_nan=False)


def test_examiner_rejects_lost_label_wrong_arrow_and_retention():
    data = _review_search("C[C@H](Br)[13CH2]C.[OH-]", 1, 60)
    path = next(p for p in data["paths"] if p["moves"] == "substitution")
    assert path["checks"][0]["inversion"] == "inverted"
    step = path["steps"][0]
    for token, new in [("13C", "C"), ("@@", "@") if "@@" in step["indexed_after"] else ("@", "@@")]:
        with pytest.raises(ValueError):
            _exam_step(dict(step, indexed_after=step["indexed_after"].replace(token, new)))
    wrong = deepcopy(step)
    wrong["transfers"][0]["source"] = 0
    with pytest.raises(ValueError, match="Arrows"):
        _exam_step(wrong)


def test_generation_includes_rings_and_challenges_wrong_isotope_ratio():
    pool = _compare_candidates([], formula="C3H6O")["candidates"]
    assert {"C1COC1", "CC(C)=O", "CCC=O"} <= {r["smiles"] for r in pool}
    assert _compare_candidates([], formula="C2H5Br", isotope_ratio=1)["candidates"]
    assert not _compare_candidates([], formula="C2H5Cl", isotope_ratio=1)["candidates"]


def test_checked_acyl_intermediate_and_strained_ring():
    data = _review_search("CC(=O)Cl.C[O-]", 2, 60)
    path = next(p for p in data["paths"] if p["smiles"] == "COC(C)=O.[Cl-]")
    assert path["moves"] == "carbonyl addition → carbonyl reformation"
    assert "[O-]" in path["steps"][0]["after"]
    data = _review_search("C[C@H]1CO1.[OH-]", 1, 60)
    assert len(data["paths"]) == 2 and not data["rejected"]
    assert {p["checks"][0]["inversion"] for p in data["paths"]} == {"inverted", "not tested"}
    assert not _review_search("C1CCOC1.[OH-]", 1, 60)["paths"]


def test_analogue_can_distinguish_two_substitution_centers():
    data = _review_search("CC(Br)CCBr.[OH-]", 1, 60, "CCCBr.[OH-] | substitution | +")
    a, b = [p for p in data["paths"] if p["moves"] == "substitution"]
    assert a["smiles"] == "CC(Br)CCO.[Br-]" and a["vote"] > b["vote"]
    with pytest.raises(ValueError, match="exactly one"):
        _review_search("CCBr.[OH-]", 1, 60, "CC(Br)CCBr.[OH-] | substitution | +")


def test_equivalents_follow_cut_before_oxidation():
    result = plan_retrosynthesis("CCC(=O)CC", ["CCC=O", "CC[Mg]Br"], stock_only=True,
                                 max_steps=2, route_priority="convergent", show=False)
    row = next(r for r in result["routes"].itertuples()
               if r.strategic_disconnections[0]["reaction"] == "Grignard addition")
    assert row.longest_branch == 2
    cut, = row.strategic_disconnections
    assert cut["step"] == 1 and cut["later_steps"] == 1
    assert any("carbon donor" in roles for _, roles in cut["equivalents"])
